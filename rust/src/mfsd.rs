//! Mutant Fragment Size Distribution (mFSD) calculation
//!
//! Analyzes fragment size distributions around variant positions to detect
//! tumor-derived cfDNA. Supports all small variant types with CIGAR-aware extraction.
//!
//! ## Variant Types Supported
//! - **SNV**: Single nucleotide variants
//! - **MNV**: Multi-nucleotide variants
//! - **Insertion**: Pure insertions (A→ATG)
//! - **Deletion**: Pure deletions (ATG→A)
//! - **Complex**: Combined substitution + indel
//!
//! ## Fragment Classification (4-way)
//! - **REF**: Supports reference allele (healthy baseline)
//! - **ALT**: Supports alternate allele (tumor signal)
//! - **NonREF**: Non-REF, non-ALT (sequencing errors, subclones)
//! - **N**: Contains N at variant position (low quality)
//!
//! ## Output
//! - {sample}.mFSD.tsv: Summary statistics per variant (46 columns)
//! - {sample}.mFSD.distributions.tsv: Per-size counts (optional)

use pyo3::prelude::*;
use std::path::PathBuf;
use std::fs::File;
use std::io::{BufRead, Write};
use rust_htslib::bam::{self, Read};
use rust_htslib::bam::record::Cigar;
use rayon::prelude::*;
use indicatif::{ProgressBar, ProgressStyle};
use std::time::Duration;
use std::collections::HashMap;
use std::hash::{Hash, Hasher};
use log::{info, warn, debug};
use crate::contigs::ContigNames;
use crate::fragment::{is_marianas, tlen_span, Placement, MARIANAS_TRIM};
use crate::inputs::{open_bam, open_reference, Reference};

// ============================================================================
// Module-level constants
// ============================================================================

/// mFSD output TSV header (46 columns).
/// Defined once to avoid duplication between 0-variant early-exit and normal output.
const MFSD_HEADER: &[&str] = &[
    // Variant info (5)
    "Chrom", "Pos", "Ref", "Alt", "VarType",
    // Counts (5)
    "REF_Count", "ALT_Count", "NonREF_Count", "N_Count", "Total_Count",
    // GC-Weighted Counts (5)
    "REF_Weighted", "ALT_Weighted", "NonREF_Weighted", "N_Weighted", "VAF_GC_Corrected",
    // Log-Likelihood Ratio (2)
    "ALT_LLR", "REF_LLR",
    // Mean sizes (4)
    "REF_MeanSize", "ALT_MeanSize", "NonREF_MeanSize", "N_MeanSize",
    // Primary: ALT vs REF (3)
    "Delta_ALT_REF", "KS_ALT_REF", "KS_Pval_ALT_REF",
    // Secondary: ALT vs NonREF (3)
    "Delta_ALT_NonREF", "KS_ALT_NonREF", "KS_Pval_ALT_NonREF",
    // REF vs NonREF (3)
    "Delta_REF_NonREF", "KS_REF_NonREF", "KS_Pval_REF_NonREF",
    // ALT vs N (3)
    "Delta_ALT_N", "KS_ALT_N", "KS_Pval_ALT_N",
    // Tertiary: REF vs N (3)
    "Delta_REF_N", "KS_REF_N", "KS_Pval_REF_N",
    // NonREF vs N (3)
    "Delta_NonREF_N", "KS_NonREF_N", "KS_Pval_NonREF_N",
    // Derived (5)
    "VAF_Proxy", "Error_Rate", "N_Rate", "Size_Ratio", "Quality_Score",
    // Quality flags (2)
    "ALT_Confidence", "KS_Valid",
];

/// mFSD distributions TSV header.
const MFSD_DIST_HEADER: &[&str] = &[
    "Chrom", "Pos", "Ref", "Alt", "Category", "Size", "Count",
];

// ============================================================================
// PHASE 1: Data Structures
// ============================================================================

/// Classification of variant type based on REF/ALT alleles
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum VariantType {
    Snv,       // Single nucleotide variant (A>T)
    Mnv,       // Multi-nucleotide variant (AT>GC)
    Insertion, // Insertion (A>ATG)
    Deletion,  // Deletion (ATG>A)
    Complex,   // Complex (ATG>CT)
}

impl VariantType {
    pub fn as_str(&self) -> &'static str {
        match self {
            VariantType::Snv => "SNV",
            VariantType::Mnv => "MNV",
            VariantType::Insertion => "INS",
            VariantType::Deletion => "DEL",
            VariantType::Complex => "COMPLEX",
        }
    }
}

/// Classification of a fragment's allele support
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FragmentClass {
    Ref,    // Supports reference allele
    Alt,    // Supports alternate allele
    NonRef, // Non-REF, non-ALT, non-N (errors, subclones)
    N,      // Contains N at variant position
}

/// Parsed variant with type classification
#[derive(Debug, Clone)]
struct Variant {
    chrom: String,
    pos: i64,           // 0-based
    ref_allele: String,
    alt_allele: String,
    var_type: VariantType,
}

/// Result accumulator for a single variant - 4-way classification
/// Supports both unweighted counts and GC-weighted counts
#[derive(Debug, Clone, Default)]
struct VariantResult {
    ref_lengths: Vec<f64>,
    alt_lengths: Vec<f64>,
    nonref_lengths: Vec<f64>,
    n_lengths: Vec<f64>,
    // Weighted counts (sum of weights, not raw counts)
    ref_weighted: f64,
    alt_weighted: f64,
    nonref_weighted: f64,
    n_weighted: f64,
    // Debug: filter counters
    skipped_proper_pair: usize,
    skipped_size: usize,
    skipped_extreme: usize,  // Discordant reads with TLEN > 10000
    skipped_low_bq: usize,   // Fragments with base quality below min_baseq
    n_restored: usize,       // Of the fragments counted, those whose size includes the bases Marianas trimmed
    // Duplex tag tracking (for --duplex warning)
    duplex_tags_found: usize,
    // Diagnostics: BAM I/O monitoring (added for mFSD hang investigation)
    had_read_errors: bool,    // True if consecutive BAM read errors exceeded threshold
    records_processed: u64,   // Total BAM records iterated for this variant
}

// ============================================================================
// P4: Fragment-Level Evidence Tracking (inspired by py-gbcms FragmentEvidence)
// ============================================================================

/// Hash a QNAME to u64 for memory-efficient fragment tracking.
/// Same approach as py-gbcms's `hash_qname` (fragment.rs:113-121).
#[inline]
fn hash_qname(qname: &[u8]) -> u64 {
    let mut hasher = std::collections::hash_map::DefaultHasher::new();
    qname.hash(&mut hasher);
    hasher.finish()
}

/// Per-fragment evidence for mFSD classification.
///
/// Tracks the best (highest base quality) allele classification across R1/R2
/// reads of a fragment. When R1 and R2 agree, confidence is high. When they
/// disagree, the read with higher base quality at the variant position wins.
///
/// Inspired by py-gbcms's `FragmentEvidence` but simplified for mFSD's needs:
/// mFSD only needs fragment class + size, not per-allele strand orientation.
#[derive(Debug, Clone)]
struct FragmentMfsdEvidence {
    /// Best classification seen so far
    best_class: FragmentClass,
    /// Base quality at variant position for the best classification
    best_qual: u8,
    /// Fragment length (same for R1/R2 of a pair)
    frag_len: f64,
    /// Whether any read had N at variant position
    has_n: bool,
    /// Combined weight (GC * duplex)
    weight: f64,
}

impl VariantResult {
    fn new() -> Self {
        Self::default()
    }
    
    fn total_count(&self) -> usize {
        self.ref_lengths.len() + self.alt_lengths.len() + 
        self.nonref_lengths.len() + self.n_lengths.len()
    }
    
    /// Add a fragment to the result with optional GC correction weight
    fn add_fragment(&mut self, class: FragmentClass, frag_len: f64, weight: f64) {
        match class {
            FragmentClass::Ref => {
                self.ref_lengths.push(frag_len);
                self.ref_weighted += weight;
            },
            FragmentClass::Alt => {
                self.alt_lengths.push(frag_len);
                self.alt_weighted += weight;
            },
            FragmentClass::NonRef => {
                self.nonref_lengths.push(frag_len);
                self.nonref_weighted += weight;
            },
            FragmentClass::N => {
                self.n_lengths.push(frag_len);
                self.n_weighted += weight;
            },
        }
    }
}

// ============================================================================
// DUPLEX CONSENSUS WEIGHTING
// ============================================================================
//
// Duplex sequencing produces high-confidence consensus reads from multiple
// raw observations. The family size (number of raw reads) indicates confidence.
// We apply log-weighting to prioritize high-confidence duplex families.
//
// Supported formats:
// 1. fgbio/picard (XS2): Uses SAM tags aD/bD/cD for depths
//    - cD = duplex consensus depth (primary weight source)
//    - See: https://fulcrumgenomics.github.io/fgbio/tools/latest/CallDuplexConsensusReads.html
//
// 2. Marianas (XS1): Encodes family size in read name
//    - Format: Marianas:UMI:chr:start:posCount:negCount:chr2:start2:pos2:neg2
//    - Family size = posCount + negCount
//    - See: https://cmo-ci.gitbook.io/marianas/read-name-information
// ============================================================================

/// Get duplex consensus weight from BAM record
/// 
/// Returns a log-scaled weight based on duplex family size.
/// Higher family size = more sequencing evidence = higher weight.
/// 
/// Weight formula: ln(family_size).max(1.0)
/// - Family size 1: weight 1.0
/// - Family size 3: weight 1.1
/// - Family size 10: weight 2.3
/// - Family size 50: weight 3.9
fn get_duplex_weight(record: &bam::Record) -> f64 {
    use rust_htslib::bam::record::Aux;
    
    // Method 1: fgbio/picard cD tag (duplex consensus depth)
    // cD = maximum depth of raw reads at any point in the duplex consensus
    if let Ok(aux) = record.aux(b"cD") {
        let depth = match aux {
            Aux::I8(v) => v as f64,
            Aux::U8(v) => v as f64,
            Aux::I16(v) => v as f64,
            Aux::U16(v) => v as f64,
            Aux::I32(v) => v as f64,
            Aux::U32(v) => v as f64,
            _ => 0.0,
        };
        if depth > 0.0 {
            return depth.ln().max(1.0);
        }
    }
    
    // Method 2: Marianas read name format
    // Format: Marianas:UMI:chr:start:posCount:negCount:chr2:start2:pos2:neg2
    if is_marianas(record.qname()) {
        if let Some(family_size) = std::str::from_utf8(record.qname()).ok().and_then(parse_marianas_family) {
            if family_size > 0 {
                return (family_size as f64).ln().max(1.0);
            }
        }
    }
    
    1.0  // Default: no duplex weighting
}

/// Parse Marianas read name to extract family size
/// 
/// Read name format: Marianas:UMI:contig:start:posCount:negCount:contig2:start2:pos2:neg2
/// Family size = posCount + negCount (for read1, fields 4 and 5)
/// 
/// Example: "Marianas:ACT+TTA:2:48033828:4:3:2:48033899:4:3"
/// → posCount=4, negCount=3, family_size=7
fn parse_marianas_family(qname: &str) -> Option<u32> {
    let parts: Vec<&str> = qname.split(':').collect();
    if parts.len() >= 6 {
        let pos_count: u32 = parts[4].parse().ok()?;
        let neg_count: u32 = parts[5].parse().ok()?;
        Some(pos_count + neg_count)
    } else {
        None
    }
}


// ============================================================================
// PHASE 1b: MAF Header Parsing & Input Validation
// ============================================================================

/// Column index map resolved from MAF header.
///
/// MAF files can have variable column ordering (e.g., cBioPortal adds a
/// `Consequence` column at index 8, shifting all subsequent indices).
/// This struct resolves required columns by name from the header line,
/// making the parser resilient to any column layout.
#[derive(Debug, Clone)]
struct MafColumnMap {
    chrom: usize,
    pos: usize,
    ref_allele: usize,
    alt_allele: usize,
    max_idx: usize, // Maximum required index (for bounds checking)
}

/// Parse MAF header line to resolve column indices by name.
///
/// Required columns: Chromosome, Start_Position, Reference_Allele, Tumor_Seq_Allele2.
/// Returns None with a warning if any required column is missing.
fn parse_maf_header(header_line: &str) -> Option<MafColumnMap> {
    let fields: Vec<&str> = header_line.split('\t').collect();
    let col_map: std::collections::HashMap<&str, usize> = fields.iter()
        .enumerate()
        .map(|(i, &name)| (name, i))
        .collect();

    let chrom = match col_map.get("Chromosome") {
        Some(&idx) => idx,
        None => {
            warn!("MAF header missing required column: Chromosome");
            return None;
        }
    };

    let pos = match col_map.get("Start_Position") {
        Some(&idx) => idx,
        None => {
            warn!("MAF header missing required column: Start_Position");
            return None;
        }
    };

    let ref_allele = match col_map.get("Reference_Allele") {
        Some(&idx) => idx,
        None => {
            warn!("MAF header missing required column: Reference_Allele");
            return None;
        }
    };

    let alt_allele = match col_map.get("Tumor_Seq_Allele2") {
        Some(&idx) => idx,
        None => {
            warn!("MAF header missing required column: Tumor_Seq_Allele2");
            return None;
        }
    };

    let max_idx = *[chrom, pos, ref_allele, alt_allele].iter().max().unwrap();

    debug!("MAF columns resolved: Chromosome={}, Start_Position={}, Reference_Allele={}, Tumor_Seq_Allele2={}",
        chrom, pos, ref_allele, alt_allele);

    Some(MafColumnMap { chrom, pos, ref_allele, alt_allele, max_idx })
}

/// Validate that an allele string contains only valid nucleotide characters.
///
/// Valid characters: A, C, G, T, N (case-insensitive) and `-` (MAF convention
/// for empty alleles in insertions/deletions).
///
/// Rejects non-nucleotide strings like "SNP", "DEL", "Missense_Mutation", etc.
/// which would indicate a MAF column mapping error.
fn is_valid_allele(allele: &str) -> bool {
    !allele.is_empty() && allele.chars().all(|c| "ACGTNacgtn-".contains(c))
}

// ============================================================================
// PHASE 2: Variant Type Classification
// ============================================================================

/// Classify variant type from REF and ALT alleles
fn classify_variant(ref_allele: &str, alt_allele: &str) -> VariantType {
    let ref_len = ref_allele.len();
    let alt_len = alt_allele.len();
    
    if ref_len == 1 && alt_len == 1 {
        VariantType::Snv
    } else if ref_len == alt_len {
        VariantType::Mnv
    } else if ref_len < alt_len && alt_allele.starts_with(ref_allele) {
        // Pure insertion: A -> ATG (ref is prefix of alt)
        VariantType::Insertion
    } else if ref_len > alt_len && ref_allele.starts_with(alt_allele) {
        // Pure deletion: ATG -> A (alt is prefix of ref)
        VariantType::Deletion
    } else {
        // Complex: substitution + indel
        VariantType::Complex
    }
}

// ============================================================================
// PHASE 3: CIGAR-aware Sequence Extraction
// ============================================================================

/// Extract sequence from a read at a variant position
/// Returns: (extracted_sequence, has_n_base, min_base_quality)
///
/// The quality returned is the minimum base quality across all extracted
/// positions, following py-gbcms's min-BQ-across-block strategy for MNPs.
fn extract_sequence_at_variant(
    record: &bam::Record,
    var: &Variant,
) -> Option<(String, bool, u8)> {
    let read_start = record.pos();
    let seq = record.seq();
    
    // Quick check: does the read even overlap the variant?
    let read_end = {
        let mut end = read_start;
        for op in record.cigar().iter() {
            match op {
                Cigar::Match(len) | Cigar::Equal(len) | Cigar::Diff(len) | Cigar::Del(len) | Cigar::RefSkip(len) => {
                    end += *len as i64;
                },
                _ => {},
            }
        }
        end
    };
    if var.pos >= read_end || var.pos < read_start {
        return None;
    }
    
    match var.var_type {
        VariantType::Snv => {
            extract_snv_sequence(record, var.pos, read_start, &seq)
        },
        VariantType::Mnv => {
            extract_mnv_sequence(record, var.pos, var.ref_allele.len(), read_start, &seq)
        },
        VariantType::Insertion => {
            extract_insertion_sequence(record, var, read_start, &seq)
        },
        VariantType::Deletion => {
            extract_deletion_sequence(record, var, read_start, &seq)
        },
        VariantType::Complex => {
            // For complex variants, extract the full REF-length region
            extract_mnv_sequence(record, var.pos, var.ref_allele.len(), read_start, &seq)
        },
    }
}

/// Extract single base for SNV
/// Returns: (base, has_n, base_quality)
fn extract_snv_sequence(
    record: &bam::Record,
    var_pos: i64,
    read_start: i64,
    seq: &rust_htslib::bam::record::Seq,
) -> Option<(String, bool, u8)> {
    if var_pos < read_start { return None; }
    
    let target_offset = (var_pos - read_start) as usize;
    let mut ref_offset = 0usize;
    let mut query_offset = 0usize;
    
    for op in record.cigar().iter() {
        match op {
            Cigar::Match(len) | Cigar::Equal(len) | Cigar::Diff(len) => {
                let len = *len as usize;
                if target_offset >= ref_offset && target_offset < ref_offset + len {
                    let dist = target_offset - ref_offset;
                    let q_idx = query_offset + dist;
                    if q_idx < seq.len() {
                        let base = seq[q_idx] as char;
                        let has_n = base == 'N' || base == 'n';
                        let qual = record.qual()[q_idx];
                        return Some((base.to_string().to_uppercase(), has_n, qual));
                    }
                    return None;
                }
                ref_offset += len;
                query_offset += len;
            },
            Cigar::Ins(len) => { query_offset += *len as usize; },
            Cigar::Del(len) | Cigar::RefSkip(len) => {
                let len = *len as usize;
                // If variant position falls within deletion, read doesn't span
                if target_offset >= ref_offset && target_offset < ref_offset + len {
                    return None;
                }
                ref_offset += len;
            },
            Cigar::SoftClip(len) => { query_offset += *len as usize; },
            Cigar::HardClip(_) | Cigar::Pad(_) => {},
        }
    }
    None
}

/// Extract multiple bases for MNV/Complex
/// Returns min(base_quality) across the block (py-gbcms min-BQ strategy)
fn extract_mnv_sequence(
    record: &bam::Record,
    var_pos: i64,
    ref_len: usize,
    read_start: i64,
    seq: &rust_htslib::bam::record::Seq,
) -> Option<(String, bool, u8)> {
    if var_pos < read_start { return None; }
    
    let mut extracted = String::with_capacity(ref_len);
    let mut has_n = false;
    let mut min_qual = u8::MAX;
    
    for offset in 0..ref_len as i64 {
        let pos = var_pos + offset;
        if let Some((base, is_n, qual)) = extract_snv_sequence(record, pos, read_start, seq) {
            extracted.push_str(&base);
            if is_n { has_n = true; }
            min_qual = min_qual.min(qual);
        } else {
            return None; // Read doesn't span this position
        }
    }
    
    Some((extracted, has_n, min_qual))
}

/// Check for insertion at variant position with windowed scanning.
///
/// Inspired by py-gbcms's `check_insertion` (variant_checks.rs:614-879):
/// 1. **Strict match (fast path)**: Insertion immediately after anchor base —
///    checks both length and inserted sequence match.
/// 2. **Windowed scan**: Any insertion within ±5bp of expected position,
///    validated by both length AND sequence content match. This handles
///    aligners shifting insertions in repeat/homopolymer regions.
///
/// Returns anchor base quality for quality gating.
fn extract_insertion_sequence(
    record: &bam::Record,
    var: &Variant,
    read_start: i64,
    seq: &rust_htslib::bam::record::Seq,
) -> Option<(String, bool, u8)> {
    if var.pos < read_start { return None; }
    
    let target_offset = (var.pos - read_start) as usize;
    let expected_ins_len = var.alt_allele.len() - var.ref_allele.len();
    let expected_ins_seq = &var.alt_allele.as_bytes()[1..]; // ALT without anchor base
    let window: i64 = 5; // ±5bp scan window (matches py-gbcms default)
    
    let mut ref_offset = 0usize;
    let mut query_offset = 0usize;
    let quals = record.qual();
    let seq_bytes = seq.as_bytes();
    
    // State tracked across the CIGAR walk
    let mut anchor_found = false;
    let mut anchor_query_pos = 0usize;
    
    // Windowed scan: track best match (closest to expected position)
    let mut best_windowed_result: Option<(String, bool, u8, i64)> = None; // (result, has_n, qual, distance)
    
    for (i, op) in record.cigar().iter().enumerate() {
        match op {
            Cigar::Match(len) | Cigar::Equal(len) | Cigar::Diff(len) => {
                let len_usize = *len as usize;
                let len_i64 = *len as i64;
                let block_end_ref = ref_offset + len_usize;
                
                // Track anchor position
                if !anchor_found && target_offset >= ref_offset && target_offset < block_end_ref {
                    let dist = target_offset - ref_offset;
                    anchor_query_pos = query_offset + dist;
                    anchor_found = true;
                }
                
                // Check if next CIGAR op is an insertion
                if let Some(Cigar::Ins(ins_len)) = record.cigar().get(i + 1) {
                    let ins_len_usize = *ins_len as usize;
                    let ins_ref_pos = ref_offset as i64 + len_i64; // genomic position where insertion occurs
                    let ins_read_start = query_offset + len_usize;
                    
                    if ins_len_usize == expected_ins_len {
                        // Compute distance from expected anchor position
                        let distance = ((ins_ref_pos - 1) - var.pos).abs();
                        
                        // Strict match: insertion is at the exact expected position
                        let is_strict = ins_ref_pos - 1 == var.pos
                            || target_offset + 1 == block_end_ref;
                        
                        // Windowed match: within ±5bp window
                        let in_window = distance <= window;
                        
                        if (is_strict || in_window) && ins_read_start + ins_len_usize <= seq_bytes.len() {
                            // Verify inserted sequence matches expected ALT bases
                            let ins_seq = &seq_bytes[ins_read_start..ins_read_start + ins_len_usize];
                            let seq_matches = ins_seq.iter().zip(expected_ins_seq.iter()).all(
                                |(a, b)| a.eq_ignore_ascii_case(b)
                            );
                            
                            if seq_matches {
                                // Build the result string: anchor + inserted bases
                                let shifted_anchor_pos = ins_ref_pos as usize - 1;
                                let anchor_qpos = if shifted_anchor_pos >= ref_offset
                                    && shifted_anchor_pos < block_end_ref {
                                    let dist_in_block = shifted_anchor_pos - ref_offset;
                                    Some(query_offset + dist_in_block)
                                } else if anchor_found {
                                    Some(anchor_query_pos)
                                } else {
                                    None
                                };
                                
                                if let Some(aqp) = anchor_qpos {
                                    let mut result = String::new();
                                    let mut has_n = false;
                                    let anchor_qual = if aqp < quals.len() { quals[aqp] } else { 0 };
                                    
                                    // Anchor base
                                    if aqp < seq_bytes.len() {
                                        let b = seq_bytes[aqp] as char;
                                        result.push(b.to_ascii_uppercase());
                                        if b == 'N' || b == 'n' { has_n = true; }
                                    }
                                    
                                    // Inserted bases
                                    for j in 0..ins_len_usize {
                                        let idx = ins_read_start + j;
                                        let b = seq_bytes[idx] as char;
                                        result.push(b.to_ascii_uppercase());
                                        if b == 'N' || b == 'n' { has_n = true; }
                                    }
                                    
                                    // Strict match: return immediately (fast path)
                                    if is_strict {
                                        debug!("Insertion strict match at pos {} (distance={})", var.pos + 1, distance);
                                        return Some((result, has_n, anchor_qual));
                                    }
                                    
                                    // Windowed match: track closest
                                    if best_windowed_result.as_ref().is_none_or(|prev| distance < prev.3) {
                                        debug!("Insertion windowed match at pos {} (distance={}, shifted from {})", 
                                            var.pos + 1, distance, ins_ref_pos);
                                        best_windowed_result = Some((result, has_n, anchor_qual, distance));
                                    }
                                }
                            }
                        }
                    }
                }
                
                ref_offset += len_usize;
                query_offset += len_usize;
            },
            Cigar::Ins(len) => {
                query_offset += *len as usize;
            },
            Cigar::Del(len) | Cigar::RefSkip(len) => {
                ref_offset += *len as usize;
            },
            Cigar::SoftClip(len) => { query_offset += *len as usize; },
            Cigar::HardClip(_) | Cigar::Pad(_) => {},
        }
    }
    
    // Return windowed match if found
    if let Some((result, has_n, qual, _distance)) = best_windowed_result {
        return Some((result, has_n, qual));
    }
    
    // No insertion found - extract just the REF base to compare
    if anchor_found && anchor_query_pos < seq.as_bytes().len() {
        let b = seq[anchor_query_pos] as char;
        let has_n = b == 'N' || b == 'n';
        let qual = if anchor_query_pos < quals.len() { quals[anchor_query_pos] } else { 0 };
        Some((b.to_ascii_uppercase().to_string(), has_n, qual))
    } else {
        None
    }
}

/// Check for deletion at variant position with windowed scanning.
///
/// Inspired by py-gbcms's `check_deletion` (variant_checks.rs:881-1199):
/// 1. **Strict match (fast path)**: Deletion starts immediately after anchor
///    with exact length match.
/// 2. **Windowed scan**: Any deletion within ±5bp of expected position
///    with matching length. Unlike insertions, deletions don't have
///    inserted bases to verify — length within the window is sufficient.
///
/// Returns anchor base quality for quality gating.
fn extract_deletion_sequence(
    record: &bam::Record,
    var: &Variant,
    read_start: i64,
    seq: &rust_htslib::bam::record::Seq,
) -> Option<(String, bool, u8)> {
    if var.pos < read_start { return None; }
    
    let target_offset = (var.pos - read_start) as usize;
    let expected_del_len = var.ref_allele.len() - var.alt_allele.len();
    let window: i64 = 5; // ±5bp scan window
    let quals = record.qual();
    
    let mut ref_offset = 0usize;
    let mut query_offset = 0usize;
    
    // Windowed scan: track best match (closest to expected position)
    let mut best_windowed: Option<(usize, i64)> = None; // (anchor_query_pos, distance)
    
    for op in record.cigar().iter() {
        match op {
            Cigar::Match(len) | Cigar::Equal(len) | Cigar::Diff(len) => {
                let len = *len as usize;
                ref_offset += len;
                query_offset += len;
            },
            Cigar::Ins(len) => { query_offset += *len as usize; },
            Cigar::Del(len) => {
                let del_len = *len as usize;
                
                if del_len == expected_del_len {
                    // Distance from expected position (VCF POS + 1 = start of deleted bases)
                    let del_start_ref = ref_offset; // ref position where deletion starts
                    let expected_del_start = target_offset + 1; // one past anchor
                    let distance = (del_start_ref as i64 - expected_del_start as i64).abs();
                    
                    // Strict match: deletion at exact expected position
                    let is_strict = del_start_ref == expected_del_start;
                    
                    // Windowed match: within ±5bp
                    let in_window = distance <= window;
                    
                    if is_strict || in_window {
                        let anchor_idx = query_offset.saturating_sub(1);
                        if anchor_idx < seq.len() {
                            if is_strict {
                                // Fast path: exact position match
                                let b = seq[anchor_idx] as char;
                                let has_n = b == 'N' || b == 'n';
                                let qual = if anchor_idx < quals.len() { quals[anchor_idx] } else { 0 };
                                debug!("Deletion strict match at pos {} (len={})", var.pos + 1, del_len);
                                return Some((format!("DEL{}", del_len), has_n, qual));
                            }
                            
                            // Track closest windowed match
                            if best_windowed.as_ref().is_none_or(|prev| distance < prev.1) {
                                debug!("Deletion windowed match at pos {} (distance={}, shifted from ref_offset={})",
                                    var.pos + 1, distance, del_start_ref);
                                best_windowed = Some((anchor_idx, distance));
                            }
                        }
                    }
                }
                ref_offset += del_len;
            },
            Cigar::RefSkip(len) => { ref_offset += *len as usize; },
            Cigar::SoftClip(len) => { query_offset += *len as usize; },
            Cigar::HardClip(_) | Cigar::Pad(_) => {},
        }
    }
    
    // Return windowed match if found
    if let Some((anchor_idx, _distance)) = best_windowed {
        let b = seq[anchor_idx] as char;
        let has_n = b == 'N' || b == 'n';
        let qual = if anchor_idx < quals.len() { quals[anchor_idx] } else { 0 };
        return Some((format!("DEL{}", expected_del_len), has_n, qual));
    }
    
    // No deletion found - extract REF-length sequence
    extract_mnv_sequence(record, var.pos, var.ref_allele.len(), read_start, seq)
}

// ============================================================================
// PHASE 4: Fragment Classification
// ============================================================================

/// Classify a fragment based on extracted sequence
fn classify_fragment(extracted: &str, var: &Variant) -> FragmentClass {
    let ref_upper = var.ref_allele.to_uppercase();
    let alt_upper = var.alt_allele.to_uppercase();
    
    match var.var_type {
        VariantType::Snv | VariantType::Mnv | VariantType::Complex => {
            if extracted == ref_upper {
                FragmentClass::Ref
            } else if extracted == alt_upper {
                FragmentClass::Alt
            } else {
                FragmentClass::NonRef
            }
        },
        VariantType::Insertion => {
            if extracted == alt_upper {
                FragmentClass::Alt
            } else if extracted == ref_upper || extracted.len() == 1 {
                // Single base = no insertion = REF
                FragmentClass::Ref
            } else {
                FragmentClass::NonRef
            }
        },
        VariantType::Deletion => {
            let expected_del_len = var.ref_allele.len() - var.alt_allele.len();
            if extracted == format!("DEL{}", expected_del_len) {
                FragmentClass::Alt
            } else if extracted == ref_upper {
                FragmentClass::Ref
            } else {
                FragmentClass::NonRef
            }
        },
    }
}

// ============================================================================
// PHASE 5: Statistics Calculation
// ============================================================================

const MIN_FOR_KS: usize = 2;

// ============================================================================
// LOG-LIKELIHOOD RATIO (LLR) SCORING
// ============================================================================
//
// For duplex/panel mode with very low fragment counts (N<5), traditional
// statistical tests (KS, t-test) are unreliable. We use a probabilistic
// approach that answers: "Are these fragments more likely tumor or healthy?"
//
// Model: Gaussian size distributions for tumor vs healthy cfDNA
// Default (Human): Healthy=167bp, Tumor=145bp
// Canine (Favaro et al.): Healthy=153bp, Tumor=130bp
// ssDNA library prep: Shift both by -10bp
//
// LLR > 0 → fragments are tumor-like
// LLR < 0 → fragments are healthy-like
// ============================================================================

/// LLR Model parameters for cross-species/assay support
/// 
/// Default: Human cfDNA (167bp healthy, 145bp tumor)
/// 
/// # Use Cases
/// - Human cfDNA: LLRModelParams::default() or ::human()
/// - Canine cfDNA: LLRModelParams::canine() - peaks at 153bp (Favaro et al.)
/// - ssDNA library: LLRModelParams::ssdna() - 10bp shorter due to ligation
/// - FFPE samples: Consider wider sigma values
#[derive(Clone, Debug)]
pub struct LLRModelParams {
    pub healthy_mu: f64,
    pub healthy_sigma: f64,
    pub tumor_mu: f64,
    pub tumor_sigma: f64,
}

impl Default for LLRModelParams {
    fn default() -> Self {
        Self::human()
    }
}

impl LLRModelParams {
    /// Human cfDNA defaults (most common use case)
    /// Peak at 167bp for healthy mono-nucleosome, 145bp for tumor-derived
    pub fn human() -> Self {
        Self {
            healthy_mu: 167.0,
            healthy_sigma: 30.0,
            tumor_mu: 145.0,
            tumor_sigma: 35.0,
        }
    }
    
    /// Canine cfDNA model (Favaro et al.)
    /// Dog cfDNA peaks at 153bp (shorter than human due to smaller nucleosomes)
    pub fn canine() -> Self {
        Self {
            healthy_mu: 153.0,
            healthy_sigma: 25.0,
            tumor_mu: 130.0,
            tumor_sigma: 30.0,
        }
    }
    
    /// ssDNA ligation library prep (peaks shifted -10bp)
    /// Single-strand library preps produce shorter fragments
    pub fn ssdna() -> Self {
        Self {
            healthy_mu: 157.0,
            healthy_sigma: 30.0,
            tumor_mu: 135.0,
            tumor_sigma: 35.0,
        }
    }
    
    /// Custom model from explicit parameters
    pub fn custom(healthy_mu: f64, healthy_sigma: f64, tumor_mu: f64, tumor_sigma: f64) -> Self {
        Self { healthy_mu, healthy_sigma, tumor_mu, tumor_sigma }
    }
}

/// Probability density function for healthy cfDNA fragment sizes (parameterized)
fn prob_healthy_param(length: f64, model: &LLRModelParams) -> f64 {
    let z = (length - model.healthy_mu) / model.healthy_sigma;
    let norm_const = model.healthy_sigma * (2.0 * std::f64::consts::PI).sqrt();
    (-0.5 * z * z).exp() / norm_const
}

/// Probability density function for tumor-derived cfDNA fragment sizes (parameterized)
fn prob_tumor_param(length: f64, model: &LLRModelParams) -> f64 {
    let z = (length - model.tumor_mu) / model.tumor_sigma;
    let norm_const = model.tumor_sigma * (2.0 * std::f64::consts::PI).sqrt();
    (-0.5 * z * z).exp() / norm_const
}

/// Calculate Log-Likelihood Ratio for a set of fragment lengths (parameterized)
/// 
/// Uses configurable model parameters for cross-species/assay support.
/// 
/// Returns: sum of log(P_tumor / P_healthy) for each fragment
fn calc_log_likelihood_ratio_param(lengths: &[f64], model: &LLRModelParams) -> f64 {
    if lengths.is_empty() {
        return 0.0;
    }
    
    lengths.iter().map(|&len| {
        let p_h = prob_healthy_param(len, model).max(1e-15);
        let p_t = prob_tumor_param(len, model).max(1e-15);
        p_t.ln() - p_h.ln()  // Positive = tumor-like
    }).sum()
}

/// Calculate Log-Likelihood Ratio for a set of fragment lengths
/// 
/// Returns: sum of log(P_tumor / P_healthy) for each fragment
/// 
/// Interpretation:
/// - LLR > +1.0: Strong tumor signature
/// - LLR > +0.5: Weak tumor signature  
/// - LLR between -0.5 and +0.5: Inconclusive
/// - LLR < -0.5: Healthy-like
/// 
/// Works well even with N=1-5 fragments (unlike KS test)
/// Uses default human model (167bp healthy, 145bp tumor)
fn calc_log_likelihood_ratio(lengths: &[f64]) -> f64 {
    calc_log_likelihood_ratio_param(lengths, &LLRModelParams::human())
}

/// Calculate mean of a vector, returns 0.0 if empty
fn calc_mean(v: &[f64]) -> f64 {
    if v.is_empty() { 0.0 } else { v.iter().sum::<f64>() / v.len() as f64 }
}

/// Two-sample Kolmogorov-Smirnov test
/// Returns (D statistic, p-value)
fn ks_test(a: &[f64], b: &[f64]) -> (f64, f64) {
    if a.len() < MIN_FOR_KS || b.len() < MIN_FOR_KS {
        return (f64::NAN, 1.0);
    }
    
    let mut a_sorted = a.to_vec();
    let mut b_sorted = b.to_vec();
    a_sorted.sort_by(|x, y| x.partial_cmp(y).unwrap());
    b_sorted.sort_by(|x, y| x.partial_cmp(y).unwrap());
    
    let n_a = a_sorted.len();
    let n_b = b_sorted.len();
    let mut i = 0;
    let mut j = 0;
    let mut d_max: f64 = 0.0;
    let mut cdf_a: f64 = 0.0;
    let mut cdf_b: f64 = 0.0;
    
    while i < n_a && j < n_b {
        let v_a = a_sorted[i];
        let v_b = b_sorted[j];
        if v_a < v_b {
            cdf_a += 1.0 / n_a as f64;
            i += 1;
        } else if v_b < v_a {
            cdf_b += 1.0 / n_b as f64;
            j += 1;
        } else {
            cdf_a += 1.0 / n_a as f64;
            cdf_b += 1.0 / n_b as f64;
            i += 1;
            j += 1;
        }
        d_max = d_max.max((cdf_a - cdf_b).abs());
    }
    
    // P-value approximation
    let m = n_a as f64;
    let n = n_b as f64;
    let en = (m * n) / (m + n);
    let lambda = (en.sqrt() + 0.12 + 0.11 / en.sqrt()) * d_max;
    
    let mut p_val = 0.0;
    for k in 1..=100 {
        let term = (-1.0_f64).powi(k - 1) * (-2.0 * (k as f64).powi(2) * lambda.powi(2)).exp();
        p_val += term;
    }
    let p_val = (2.0 * p_val).clamp(0.0, 1.0);
    
    (d_max, p_val)
}

/// Confidence level based on count
fn confidence_level(n: usize) -> &'static str {
    if n >= 5 { "HIGH" }
    else if n >= 1 { "LOW" }
    else { "NONE" }
}

// ============================================================================
// PHASE 6: Main Entry Point
// ============================================================================

/// The variants of a VCF or MAF that mFSD scores. A MAF row whose allele is not a nucleotide is
/// skipped, with a warning.
///
/// [`count_variants`] reads a file through this too, so run-all's choice between running mFSD and
/// recording `no_variants` comes from the same reading of the file as mFSD's own.
fn read_variants(input_file: &std::path::Path, input_format: &str) -> PyResult<Vec<Variant>> {
    let mut variants = Vec::new();
    let reader = crate::bed::get_reader(input_file)
        .map_err(|e| pyo3::exceptions::PyIOError::new_err(format!("mfsd: {}", e)))?;
    
    let is_vcf = input_format == "vcf" || 
        (input_format == "auto" && input_file.extension().is_some_and(|e| e == "vcf" || e == "gz"));
    
    info!("Parsing variants from {:?}...", input_file);
    
    // A MAF's columns come from its header, read for them at the first row: a MAF with a header
    // and no rows has no variants whatever its columns (the pipeline's placeholder has no allele
    // columns), so it is neither refused nor warned about.
    let mut maf_header: Option<String> = None;
    let mut maf_cols: Option<MafColumnMap> = None;
    let mut skipped_invalid_alleles: usize = 0;
    
    for (n_read, line) in reader.lines().enumerate() {
        let line = line.map_err(|e| pyo3::exceptions::PyIOError::new_err(format!(
            "mfsd: {} cannot be read past line {} ({:?}): it is damaged or cut short there, so \
             its variants cannot all be scored",
            crate::bed::shown(input_file), n_read, e.kind())))?;
        if line.starts_with('#') || line.trim().is_empty() { continue; } // a blank line is no row
        
        let fields: Vec<&str> = line.split('\t').collect();
        
        let (chrom, pos, ref_allele, alt_allele) = if is_vcf {
            if fields.len() < 5 { continue; }
            let pos: i64 = fields[1].parse().unwrap_or(0) - 1;
            (fields[0].to_string(), pos, fields[3].to_string(), fields[4].to_string())
        } else {
            // MAF Parsing: header-based column lookup
            let Some(header) = maf_header.as_deref() else {
                if fields[0].starts_with("Hugo_Symbol") {
                    maf_header = Some(line.clone());
                    continue; // Header line, not a data row
                }
                return Err(pyo3::exceptions::PyValueError::new_err(
                    "MAF file missing header line (expected first non-comment line to start with Hugo_Symbol)"
                ));
            };
            if maf_cols.is_none() {
                maf_cols = Some(parse_maf_header(header).ok_or_else(|| {
                    pyo3::exceptions::PyValueError::new_err(format!(
                        "mfsd: {} has variant rows, but its MAF header lacks a required column \
                         (Chromosome, Start_Position, Reference_Allele, Tumor_Seq_Allele2)",
                        crate::bed::shown(input_file)))
                })?);
                info!("MAF header parsed: {} columns detected", header.split('\t').count());
            }
            let cols = maf_cols.as_ref().unwrap();
            
            // Bounds check using resolved max index
            if fields.len() <= cols.max_idx { continue; }
            
            let pos: i64 = fields[cols.pos].parse().unwrap_or(0) - 1;
            let ref_allele = fields[cols.ref_allele].to_string();
            let alt_allele = fields[cols.alt_allele].to_string();
            
            // Allele validation — catch column mapping errors early
            if !is_valid_allele(&ref_allele) || !is_valid_allele(&alt_allele) {
                if skipped_invalid_alleles == 0 {
                    // Log first occurrence with details for debugging
                    warn!("Invalid allele at {}:{}: REF='{}' ALT='{}' — skipping (possible MAF column mismatch)",
                        fields[cols.chrom], fields[cols.pos], ref_allele, alt_allele);
                }
                skipped_invalid_alleles += 1;
                continue;
            }
            
            // Handle MAF dash convention: '-' represents empty allele for indels
            // Convert to VCF-style representation for downstream processing
            let ref_allele = if ref_allele == "-" { String::new() } else { ref_allele };
            let alt_allele = if alt_allele == "-" { String::new() } else { alt_allele };
            
            (fields[cols.chrom].to_string(), pos, ref_allele, alt_allele)
        };
        
        let var_type = classify_variant(&ref_allele, &alt_allele);
        
        variants.push(Variant {
            chrom,
            pos,
            ref_allele,
            alt_allele,
            var_type,
        });
    }
    
    // Log invalid allele summary
    if skipped_invalid_alleles > 0 {
        warn!("Skipped {} variants with invalid alleles (non-nucleotide characters in REF/ALT)", 
            skipped_invalid_alleles);
    }
    
    Ok(variants)
}

/// How many variants mFSD would score in a VCF or MAF. A file mFSD cannot read to the end is an
/// error naming it, never a count of the variants before the damage.
#[pyfunction]
#[pyo3(signature = (input_file, input_format))]
pub fn count_variants(input_file: PathBuf, input_format: &str) -> PyResult<usize> {
    Ok(read_variants(&input_file, input_format)?.len())
}

/// Why a read is not used, or none when it is. The read filters a caller chooses (mapq,
/// duplicates, proper pairs) and the ones it does not (unmapped, secondary, supplementary).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ReadRejection {
    LowMapq,
    Duplicate,
    Unmapped,
    Secondary,
    Supplementary,
    ImproperPair,
}

/// The read filters of `calculate_mfsd`, applied to R1 and R2 alike: the run's mapq, duplicate and
/// proper-pair settings, as extraction applies them, and the fixed exclusions.
fn read_rejection(
    record: &bam::Record,
    map_quality: u8,
    skip_duplicates: bool,
    require_proper_pair: bool,
) -> Option<ReadRejection> {
    if record.mapq() < map_quality {
        return Some(ReadRejection::LowMapq);
    }
    if skip_duplicates && record.is_duplicate() {
        return Some(ReadRejection::Duplicate);
    }
    if record.is_unmapped() {
        return Some(ReadRejection::Unmapped);
    }
    if record.is_secondary() {
        return Some(ReadRejection::Secondary);
    }
    if record.is_supplementary() {
        return Some(ReadRejection::Supplementary);
    }
    // As extraction reads it: an unpaired read is no proper pair. Consensus BAMs carry no
    // proper-pair flag; they are run with the filter off.
    if require_proper_pair && (!record.is_paired() || !record.is_proper_pair()) {
        return Some(ReadRejection::ImproperPair);
    }
    None
}

/// Calculate Mutant Fragment Size Distribution (mFSD) - Enhanced Version
/// 
/// Supports: SNV, MNV, Insertion, Deletion, Complex variants
/// Classification: REF, ALT, NonREF, N (4-way)
/// 
/// # Arguments
/// * `bam_path` - Path to the input BAM file
/// * `input_file` - Path to VCF/MAF file containing variants
/// * `output_file` - Path to output TSV
/// * `input_format` - "vcf" or "maf" (or "auto")
/// * `map_quality` - Minimum mapping quality
/// * `min_frag_len` - Minimum fragment length (filters discordant reads)
/// * `max_frag_len` - Maximum fragment length
/// * `output_distributions` - If true, write per-variant size distributions
/// * `reference_path` - Optional path to reference FASTA (for GC computation)
/// * `correction_factors_path` - The off-target (genome-wide) GC model extraction fitted, if any
/// * `correction_ontarget_path` - The on-target GC model extraction fitted on a panel, if any
/// * `target_regions_path` - The panel's targets: a fragment sharing a base with one is on target
///   and weighted by the on-target model; any other by the off-target one. A population without
///   its model runs uncorrected, never with the other's.
/// * `require_proper_pair` - Drop paired reads not flagged a proper pair (0x2), the run's setting.
///   Consensus BAMs carry no such flag: run them with it off.
/// * `duplex_mode` - Enable duplex weighting (fgbio cD tag / Marianas)
/// * `silent` - Suppress progress bar output
/// * `min_baseq` - Minimum base quality at variant position (P1: quality gating)
/// * `skip_duplicates` - Drop reads flagged duplicate (0x400). Consensus BAMs carry no such flag,
///   so there it changes nothing.
#[pyfunction]
#[pyo3(signature = (bam_path, input_file, output_file, input_format, map_quality, min_frag_len=65, max_frag_len=400, output_distributions=false, reference_path=None, correction_factors_path=None, correction_ontarget_path=None, target_regions_path=None, require_proper_pair=false, duplex_mode=false, silent=false, min_baseq=20, skip_duplicates=true))]
pub fn calculate_mfsd(
    py: Python<'_>,
    bam_path: PathBuf,
    input_file: PathBuf,
    output_file: PathBuf,
    input_format: String,
    map_quality: u8,
    min_frag_len: i64,
    max_frag_len: i64,
    output_distributions: bool,
    reference_path: Option<PathBuf>,
    correction_factors_path: Option<PathBuf>,
    correction_ontarget_path: Option<PathBuf>,
    target_regions_path: Option<PathBuf>,
    require_proper_pair: bool,
    duplex_mode: bool,
    silent: bool,
    min_baseq: u8,
    skip_duplicates: bool,
) -> PyResult<()> {
    use crate::gc_correction::PopulationModels;
    use crate::targets::Targets;

    // Each population's model, exactly the tables the caller resolved; one that cannot be read
    // is an error naming its population.
    let models = PopulationModels::load(correction_factors_path.as_deref(), correction_ontarget_path.as_deref())
        .map_err(|e| pyo3::exceptions::PyValueError::new_err(format!("mfsd: {:#}", e)))?;
    if models.is_empty() {
        debug!("mfsd: no GC model given; GC correction disabled");
    }
    // A fragment is on target when it shares a base with a target, by the same rule as extraction.
    let targets: Option<Targets> = target_regions_path.as_deref().map(Targets::read).transpose()
        .map_err(|e| pyo3::exceptions::PyValueError::new_err(format!("mfsd: {}", e)))?;
    if let (Some(t), false) = (&targets, models.is_empty()) {
        info!("mfsd: {} target intervals; a fragment sharing a base with one is weighted by the on-target GC model", t.len());
    }
    
    // Contigs, through the one rule in contigs.rs: a variant's contig to the BAM's spelling, and the
    // BAM's to the reference's for GC. Only GC correction reads the reference, so it is resolved
    // only with a model; a reference that cannot serve it is an error, as a factor table that
    // cannot load is.
    let bam_contigs: Vec<(String, u64)> = {
        let bam = open_bam(&bam_path).map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(
            format!("mfsd: {}", e)))?;
        let header = bam.header();
        header.target_names().iter().enumerate()
            .map(|(tid, name)| (String::from_utf8_lossy(name).to_string(), header.target_len(tid as u32).unwrap_or(0)))
            .collect()
    };
    let bam_names = ContigNames::new(bam_contigs.iter().cloned());
    // The reference's name per BAM tid; None for a contig it lacks (its fragments get no GC weight).
    let fasta_names: Option<Vec<Option<String>>> = match (models.is_empty(), &reference_path) {
        (true, _) => None,
        (false, None) => return Err(pyo3::exceptions::PyValueError::new_err(
            "mfsd: GC correction factors were given without a reference FASTA, so no fragment's GC can be computed")),
        (false, Some(ref_path)) => {
            let fa = open_reference(ref_path).map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(
                format!("mfsd: {}", e)))?;
            info!("Loaded reference FASTA: {:?}", ref_path);
            Some(ContigNames::from_faidx(&fa).resolve_header(&bam_contigs)
                .map_err(|e| pyo3::exceptions::PyValueError::new_err(
                    format!("mfsd: {:?} against reference {:?}: {}", bam_path, ref_path, e)))?)
        }
    };
    // 1. Parse Variants
    let variants = read_variants(&input_file, &input_format)?;
    let total_vars = variants.len();

    // Early exit: 0 variants → write header-only output, skip BAM access entirely
    if total_vars == 0 {
        info!("No variants found in input file — writing header-only output to {:?}", output_file);
        let mut out_file = File::create(&output_file)?;
        writeln!(out_file, "{}", MFSD_HEADER.join("\t"))?;

        if output_distributions {
            let dist_path = output_file.with_extension("distributions.tsv");
            let mut f = File::create(&dist_path)?;
            writeln!(f, "{}", MFSD_DIST_HEADER.join("\t"))?;
        }
        return Ok(());
    }

    info!("Found {} variants. Processing in parallel...", total_vars);
    
    // Debug: variant type breakdown
    let snv_count = variants.iter().filter(|v| v.var_type == VariantType::Snv).count();
    let mnv_count = variants.iter().filter(|v| v.var_type == VariantType::Mnv).count();
    let ins_count = variants.iter().filter(|v| v.var_type == VariantType::Insertion).count();
    let del_count = variants.iter().filter(|v| v.var_type == VariantType::Deletion).count();
    let complex_count = variants.iter().filter(|v| v.var_type == VariantType::Complex).count();
    debug!("Variant types: {} SNV, {} MNV, {} INS, {} DEL, {} Complex", 
        snv_count, mnv_count, ins_count, del_count, complex_count);
    
    // Log filter settings
    info!("Fragment filters: length {}-{}bp, min_baseq={}, skip_duplicates={}, proper_pair={}, duplex_mode={}",
        min_frag_len, max_frag_len, min_baseq, skip_duplicates, require_proper_pair, duplex_mode);

    // Progress Bar (hidden when called from wrapper)
    let pb = if silent {
        ProgressBar::hidden()
    } else {
        let pb = ProgressBar::new(total_vars as u64);
        pb.set_style(ProgressStyle::default_bar()
            .template("{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} ({eta})")
            .unwrap()
            .progress_chars("#>-"));
        pb.enable_steady_tick(Duration::from_millis(100));
        pb
    };

    // 2. Process Variants (Parallel)
    // CRITICAL: Release the GIL before entering rayon par_iter.
    // pyo3-log is the global Rust logger and attempts to acquire the GIL
    // from worker threads to forward log messages to Python. Without
    // allow_threads(), this creates a deadlock:
    //   main thread: holds GIL, blocked waiting for par_iter results
    //   worker thread: blocked waiting for GIL to forward a log message
    // This was the root cause of the 16-hour production hangs.
    let results: Vec<(Variant, VariantResult)> = py.allow_threads(|| {
        variants.par_iter()
        .map(|var| {
            let mut result = VariantResult::new();
            let variant_start = std::time::Instant::now();
            
            // Thread-local BAM reader (with open timing)
            debug!("Variant {}:{} — opening BAM...", var.chrom, var.pos + 1);
            let bam_open_start = std::time::Instant::now();
            let mut bam = match open_bam(&bam_path) {
                Ok(b) => {
                    let open_ms = bam_open_start.elapsed().as_millis();
                    if open_ms > 500 {
                        warn!("BAM open took {}ms for variant {}:{} — possible I/O contention",
                            open_ms, var.chrom, var.pos + 1);
                    }
                    b
                },
                Err(e) => {
                    warn!("Failed to open BAM for variant {}:{}: {}",
                        var.chrom, var.pos + 1, e);
                    return (var.clone(), result);
                },
            };
            
            // Thread-local FASTA reader (for GC correction)
            let thread_fasta: Option<Reference> = if !models.is_empty() {
                reference_path.as_ref().and_then(|p| {
                    match open_reference(p) {
                        Ok(r) => Some(r),
                        Err(e) => {
                            warn!("Failed to open reference FASTA {:?} for variant {}:{}: {} — GC correction disabled for this variant",
                                p, var.chrom, var.pos + 1, e);
                            None
                        }
                    }
                })
            } else {
                None
            };

            // The variant's contig in the BAM's spelling (contigs.rs: exact, then either `chr`).
            let tid = match bam_names.resolve(&var.chrom, 0).name().and_then(|n| bam.header().tid(n.as_bytes())) {
                Some(t) => t,
                None => {
                    warn!("Chromosome {} not found in BAM for variant at pos {}", var.chrom, var.pos + 1);
                    return (var.clone(), result);
                }
            };
            let fasta_name = fasta_names.as_ref().and_then(|names| names[tid as usize].as_deref());
            let contig_len = bam_contigs[tid as usize].1;
            
            // Fetch reads overlapping the variant anchor position only.
            // For indels, any read carrying the variant in its CIGAR must
            // overlap the anchor base (var.pos). Fetching the full REF span
            // (e.g., 1500bp for a large deletion) would pull thousands of
            // irrelevant reads that can't inform the classification.
            let fetch_start = std::time::Instant::now();
            debug!("Variant {}:{} — BAM opened in {}ms, fetching region...",
                var.chrom, var.pos + 1, bam_open_start.elapsed().as_millis());
            if let Err(e) = bam.fetch((tid, var.pos as u64, var.pos as u64 + 1)) {
                warn!("BAM fetch failed for variant {}:{}: {}", var.chrom, var.pos + 1, e);
                return (var.clone(), result);
            }
            let fetch_ms = fetch_start.elapsed().as_millis();
            if fetch_ms > 500 {
                warn!("BAM fetch took {}ms for variant {}:{} — index seek stall",
                    fetch_ms, var.chrom, var.pos + 1);
            }
            
            // P4: Process ALL reads (R1 and R2), track per-fragment evidence
            // via QNAME hash, then resolve after the read loop.
            // This replaces the old R1-only filter, recovering fragments where
            // only R2 covers the variant position.
            let mut fragment_evidence: HashMap<u64, FragmentMfsdEvidence> = HashMap::new();
            
            let mut consecutive_errors: u32 = 0;
            const MAX_CONSECUTIVE_ERRORS: u32 = 1000;

            debug!("Variant {}:{} — fetch complete in {}ms, iterating records...",
                var.chrom, var.pos + 1, fetch_ms);

            for record_res in bam.records() {
                // Heartbeat: log progress every 10,000 records (visible with --verbose)
                if result.records_processed > 0 && result.records_processed.is_multiple_of(10_000) {
                    debug!("Variant {}:{} — {} records processed ({:.1}s)...",
                        var.chrom, var.pos + 1, result.records_processed,
                        variant_start.elapsed().as_secs_f64());
                }

                let record = match record_res {
                    Ok(r) => {
                        consecutive_errors = 0;  // Reset on successful read
                        r
                    },
                    Err(e) => {
                        consecutive_errors += 1;
                        if consecutive_errors == 1 {
                            // Log the first error with full detail
                            warn!("BAM read error at {}:{} record #{}: {}",
                                var.chrom, var.pos + 1, result.records_processed, e);
                        }
                        if consecutive_errors >= MAX_CONSECUTIVE_ERRORS {
                            warn!("BAM error storm: {} consecutive errors at {}:{} — aborting variant (last: {})",
                                consecutive_errors, var.chrom, var.pos + 1, e);
                            result.had_read_errors = true;
                            break;
                        }
                        continue;
                    },
                };
                result.records_processed += 1;
                
                // Filters (applied to both R1 and R2)
                match read_rejection(&record, map_quality, skip_duplicates, require_proper_pair) {
                    Some(ReadRejection::ImproperPair) => {
                        result.skipped_proper_pair += 1;
                        continue;
                    }
                    Some(_) => continue,
                    None => {}
                }
                
                // Get fragment length first to apply size filter early. A read with a TLEN of 0 is
                // its own fragment: its bases, and those put back at its ends.
                let at = Placement::of(&record, contig_len);
                let frag_len = match at.length() as i64 {
                    0 => record.seq().len() as i64 + at.bases_put_back(&record),
                    length => length,
                };
                
                // Fragment size filter - skip discordant/chimeric reads with extreme TLEN
                if frag_len < min_frag_len || frag_len > max_frag_len {
                    result.skipped_size += 1;
                    // Track extreme outliers (discordant reads) for summary logging
                    if frag_len > 10000 {
                        result.skipped_extreme += 1;
                    }
                    continue;
                }
                
                let frag_len_f64 = frag_len as f64;
                
                // Extract sequence at variant (returns min base quality across extracted region)
                let (extracted, has_n, base_qual) = match extract_sequence_at_variant(&record, var) {
                    Some((s, n, q)) => (s, n, q),
                    None => continue, // Read doesn't span variant
                };
                
                // P1: Base quality gating — skip fragments where the base quality
                // at the variant position is below threshold. This prevents low-quality
                // bases from corrupting REF/ALT classification. Inspired by py-gbcms's
                // min_baseq check in check_snp/check_mnp.
                if base_qual < min_baseq {
                    result.skipped_low_bq += 1;
                    continue;
                }
                
                // GC correction weight: the fragment's population's factor at the fragment's GC,
                // both from the fragment's span (either read gives the same one) as extraction
                // computes them. Weight 1.0 without a model, without a FASTA reader (the
                // reference could not be opened), or for a contig the reference lacks.
                let gc_weight = match (&thread_fasta, fasta_name) {
                    (Some(fasta), Some(fasta_name)) => {
                        let (frag_start, frag_end) = tlen_span(at.pos, at.end, at.tlen, frag_len as u64);
                        let on_target = targets.as_ref().is_some_and(|t| t.overlaps(&var.chrom, frag_start, frag_end));
                        crate::extract_motif::fragment_gc(fasta, fasta_name, frag_start, frag_end)
                            .map_or(1.0, |gc| models.factor(on_target, frag_len as u64, gc))
                    }
                    _ => 1.0,
                };
                
                // Compute duplex consensus weight (for fgbio/Marianas duplex BAMs)
                // Only applied when --duplex flag is set
                let duplex_weight = if duplex_mode {
                    get_duplex_weight(&record)
                } else {
                    1.0  // No duplex weighting for non-duplex data
                };
                
                // Track duplex tags found (weight != 1.0 means a tag was found)
                if duplex_mode && duplex_weight != 1.0 {
                    result.duplex_tags_found += 1;
                }
                
                // Combined weight: GC correction * duplex confidence
                let weight = gc_weight * duplex_weight;
                
                // Classify this read's evidence
                let class = if has_n {
                    FragmentClass::N
                } else {
                    classify_fragment(&extracted, var)
                };
                
                // P4: QNAME-based fragment tracking — accumulate evidence from
                // both R1 and R2. Higher base quality wins when they disagree.
                let qname_hash = hash_qname(record.qname());
                match fragment_evidence.entry(qname_hash) {
                    std::collections::hash_map::Entry::Vacant(e) => {
                        result.n_restored += usize::from(at.is_restored());
                        e.insert(FragmentMfsdEvidence {
                            best_class: class,
                            best_qual: base_qual,
                            frag_len: frag_len_f64,
                            has_n,
                            weight,
                        });
                    }
                    std::collections::hash_map::Entry::Occupied(mut e) => {
                        let ev = e.get_mut();
                        // Update classification if this read has higher base quality
                        // (quality-weighted consensus, same principle as py-gbcms)
                        if base_qual > ev.best_qual {
                            ev.best_class = class;
                            ev.best_qual = base_qual;
                            ev.has_n = has_n;
                            // Keep the higher GC/duplex weight
                            if weight > ev.weight {
                                ev.weight = weight;
                            }
                        }
                    }
                }
            }
            
            // P4: Resolve fragments — each fragment contributes exactly one classification
            for evidence in fragment_evidence.values() {
                result.add_fragment(evidence.best_class, evidence.frag_len, evidence.weight);
            }
            
            // Per-variant diagnostic logging
            let elapsed = variant_start.elapsed();
            let n_fragments = fragment_evidence.len();
            info!("Variant {}:{} {}>{} {:.2}s {} records {} fragments ({}R {}A {}NR)",
                var.chrom, var.pos + 1, var.ref_allele, var.alt_allele,
                elapsed.as_secs_f64(), result.records_processed, n_fragments,
                result.ref_lengths.len(), result.alt_lengths.len(), result.nonref_lengths.len());

            if elapsed.as_secs() > 30 {
                warn!("SLOW variant {}:{} took {:.1}s ({} records) — potential I/O stall",
                    var.chrom, var.pos + 1, elapsed.as_secs_f64(), result.records_processed);
            }

            pb.inc(1);
            (var.clone(), result)
        })
        .collect()
    }); // end py.allow_threads
        
    pb.finish_with_message("Done!");

    // Diagnostic summary: aggregate BAM I/O health metrics
    let total_records: u64 = results.iter().map(|(_, r)| r.records_processed).sum();
    let error_variants = results.iter().filter(|(_, r)| r.had_read_errors).count();
    info!("mFSD diagnostics: {} total BAM records across {} variants",
        total_records, results.len());
    if error_variants > 0 {
        warn!("{}/{} variants had excessive BAM read errors — check BAM file integrity",
            error_variants, results.len());
    }

    // Calculate summary statistics
    let mut total_ref = 0usize;
    let mut total_alt = 0usize;
    let mut total_nonref = 0usize;
    let mut total_n = 0usize;
    let mut variants_with_alt = 0usize;
    let mut variants_no_coverage = 0usize;
    let mut variants_suspicious = 0usize; // 0 REF + 0 ALT + high NonREF = likely parsing error
    let mut total_skipped_proper_pair = 0usize;
    let mut total_skipped_size = 0usize;
    let mut total_skipped_extreme = 0usize;
    let mut total_skipped_low_bq = 0usize;
    
    for (var, res) in &results {
        total_ref += res.ref_lengths.len();
        total_alt += res.alt_lengths.len();
        total_nonref += res.nonref_lengths.len();
        total_n += res.n_lengths.len();
        total_skipped_proper_pair += res.skipped_proper_pair;
        total_skipped_size += res.skipped_size;
        total_skipped_extreme += res.skipped_extreme;
        total_skipped_low_bq += res.skipped_low_bq;
        if !res.alt_lengths.is_empty() {
            variants_with_alt += 1;
        }
        if res.total_count() == 0 {
            variants_no_coverage += 1;
        }
        // Sanity check: 0 REF + 0 ALT but many NonREF strongly suggests allele parsing error
        if res.ref_lengths.is_empty() && res.alt_lengths.is_empty() && res.nonref_lengths.len() > 10 {
            if variants_suspicious == 0 {
                warn!("Suspicious: variant {}:{} has {} NonREF but 0 REF/0 ALT — possible allele parsing error (REF='{}', ALT='{}')",
                    var.chrom, var.pos + 1, res.nonref_lengths.len(), var.ref_allele, var.alt_allele);
            }
            variants_suspicious += 1;
        }
    }
    
    info!("Summary: {} REF, {} ALT, {} NonREF, {} N fragments", total_ref, total_alt, total_nonref, total_n);
    info!("Variants with ALT support: {}/{} ({:.1}%)", 
        variants_with_alt, results.len(), 
        if !results.is_empty() { variants_with_alt as f64 / results.len() as f64 * 100.0 } else { 0.0 });
    
    let total_restored: usize = results.iter().map(|(_, r)| r.n_restored).sum();
    if total_restored > 0 {
        info!("Marianas consensus reads: {total_restored} of these sizes, one per fragment and variant, include \
               the {MARIANAS_TRIM} bases trimmed at each end; no allele is read from those bases");
    }

    // Log filter statistics
    if total_skipped_proper_pair > 0 || total_skipped_size > 0 || total_skipped_low_bq > 0 {
        info!("Filtered: {} improper-pair, {} out-of-size-range ({}-{}bp), {} low-baseq (<{})", 
            total_skipped_proper_pair, total_skipped_size, min_frag_len, max_frag_len,
            total_skipped_low_bq, min_baseq);
    }
    
    // Log extreme outliers if any (discordant reads with TLEN > 10000bp)
    if total_skipped_extreme > 0 {
        debug!("Skipped {} discordant reads with TLEN > 10000bp", total_skipped_extreme);
    }
    
    if variants_no_coverage > 0 {
        warn!("{} variants had no fragment coverage", variants_no_coverage);
    }
    
    // Sanity: warn if many variants have 0 REF + 0 ALT (suggests systemic allele parsing issue)
    if variants_suspicious > 0 {
        warn!("{}/{} variants have 0 REF + 0 ALT but high NonREF — check MAF allele columns",
            variants_suspicious, results.len());
    }
    
    // Duplex tag warning: alert user if --duplex was set but no tags were found
    if duplex_mode {
        let total_fragments = total_ref + total_alt + total_nonref + total_n;
        let total_duplex_tags: usize = results.iter().map(|(_, res)| res.duplex_tags_found).sum();
        if total_duplex_tags == 0 && total_fragments > 0 {
            warn!("--duplex mode enabled but NO cD/Marianas tags found in {} fragments. \
                   Ensure BAM was processed by fgbio/Marianas consensus caller.", total_fragments);
        } else {
            info!("Duplex tags found in {}/{} ({:.1}%) fragments", 
                total_duplex_tags, total_fragments,
                if total_fragments > 0 { total_duplex_tags as f64 / total_fragments as f64 * 100.0 } else { 0.0 });
        }
    }

    // 3. Write Main Output
    info!("Writing output to {:?}...", output_file);
    let mut out_file = File::create(&output_file)?;
    
    // Header (46 columns — uses module-level MFSD_HEADER constant)
    writeln!(out_file, "{}", MFSD_HEADER.join("\t"))?;
    
    // Optional: distributions file
    let mut dist_file = if output_distributions {
        let dist_path = output_file.with_extension("distributions.tsv");
        info!("Writing distributions to {:?}...", dist_path);
        let f = File::create(&dist_path)?;
        let mut f = std::io::BufWriter::new(f);
        writeln!(f, "{}", MFSD_DIST_HEADER.join("\t"))?;
        Some(f)
    } else {
        None
    };
    
    for (var, res) in &results {
        // Counts
        let n_ref = res.ref_lengths.len();
        let n_alt = res.alt_lengths.len();
        let n_nonref = res.nonref_lengths.len();
        let n_n = res.n_lengths.len();
        let n_total = res.total_count();
        
        // Means
        let mean_ref = calc_mean(&res.ref_lengths);
        let mean_alt = calc_mean(&res.alt_lengths);
        let mean_nonref = calc_mean(&res.nonref_lengths);
        let mean_n = calc_mean(&res.n_lengths);
        
        // Pairwise comparisons
        let (ks_alt_ref, pval_alt_ref) = ks_test(&res.alt_lengths, &res.ref_lengths);
        let delta_alt_ref = if n_alt > 0 && n_ref > 0 { mean_alt - mean_ref } else { f64::NAN };
        
        let (ks_alt_nonref, pval_alt_nonref) = ks_test(&res.alt_lengths, &res.nonref_lengths);
        let delta_alt_nonref = if n_alt > 0 && n_nonref > 0 { mean_alt - mean_nonref } else { f64::NAN };
        
        let (ks_ref_nonref, pval_ref_nonref) = ks_test(&res.ref_lengths, &res.nonref_lengths);
        let delta_ref_nonref = if n_ref > 0 && n_nonref > 0 { mean_ref - mean_nonref } else { f64::NAN };
        
        let (ks_alt_n, pval_alt_n) = ks_test(&res.alt_lengths, &res.n_lengths);
        let delta_alt_n = if n_alt > 0 && n_n > 0 { mean_alt - mean_n } else { f64::NAN };
        
        let (ks_ref_n, pval_ref_n) = ks_test(&res.ref_lengths, &res.n_lengths);
        let delta_ref_n = if n_ref > 0 && n_n > 0 { mean_ref - mean_n } else { f64::NAN };
        
        let (ks_nonref_n, pval_nonref_n) = ks_test(&res.nonref_lengths, &res.n_lengths);
        let delta_nonref_n = if n_nonref > 0 && n_n > 0 { mean_nonref - mean_n } else { f64::NAN };
        
        // Derived metrics
        let vaf_proxy = if n_alt + n_ref > 0 { n_alt as f64 / (n_alt + n_ref) as f64 } else { 0.0 };
        let error_rate = if n_total > 0 { n_nonref as f64 / n_total as f64 } else { 0.0 };
        let n_rate = if n_total > 0 { n_n as f64 / n_total as f64 } else { 0.0 };
        let size_ratio = if mean_ref > 0.0 { mean_alt / mean_ref } else { f64::NAN };
        let quality_score = 1.0 - n_rate - error_rate;
        
        // Quality flags
        let alt_confidence = confidence_level(n_alt);
        let ks_valid = n_alt >= MIN_FOR_KS && n_ref >= MIN_FOR_KS;
        
        let w_ref = res.ref_weighted;
        let w_alt = res.alt_weighted;
        let w_nonref = res.nonref_weighted;
        let w_n = res.n_weighted;
        let vaf_gc_corrected = if w_alt + w_ref > 0.0 { w_alt / (w_alt + w_ref) } else { 0.0 };
        
        // LLR scores - for low-N duplex/panel mode
        // Positive = tumor-like, Negative = healthy-like
        let alt_llr = calc_log_likelihood_ratio(&res.alt_lengths);
        let ref_llr = calc_log_likelihood_ratio(&res.ref_lengths);
        
        // Format NaN as "NA"
        let fmt = |v: f64| if v.is_nan() { "NA".to_string() } else { format!("{:.4}", v) };
        
        writeln!(out_file, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            // Variant info (5)
            var.chrom, var.pos + 1, var.ref_allele, var.alt_allele, var.var_type.as_str(),
            // Raw Counts (5)
            n_ref, n_alt, n_nonref, n_n, n_total,
            // GC-Weighted Counts (5)
            fmt(w_ref), fmt(w_alt), fmt(w_nonref), fmt(w_n), fmt(vaf_gc_corrected),
            // LLR scores (2)
            fmt(alt_llr), fmt(ref_llr),
            // Mean sizes (4)
            fmt(mean_ref), fmt(mean_alt), fmt(mean_nonref), fmt(mean_n),
            // Primary: ALT vs REF (3)
            fmt(delta_alt_ref), fmt(ks_alt_ref), fmt(pval_alt_ref),
            // ALT vs NonREF (3)
            fmt(delta_alt_nonref), fmt(ks_alt_nonref), fmt(pval_alt_nonref),
            // REF vs NonREF (3)
            fmt(delta_ref_nonref), fmt(ks_ref_nonref), fmt(pval_ref_nonref),
            // ALT vs N (3)
            fmt(delta_alt_n), fmt(ks_alt_n), fmt(pval_alt_n),
            // REF vs N (3)
            fmt(delta_ref_n), fmt(ks_ref_n), fmt(pval_ref_n),
            // NonREF vs N (3)
            fmt(delta_nonref_n), fmt(ks_nonref_n), fmt(pval_nonref_n),
            // Derived (5)
            fmt(vaf_proxy), fmt(error_rate), fmt(n_rate), fmt(size_ratio), fmt(quality_score),
            // Quality flags (2)
            alt_confidence, ks_valid,
        )?;
        
        // Write distributions if requested
        if let Some(ref mut df) = dist_file {
            // Group sizes by count for compact output
            let write_dist = |df: &mut std::io::BufWriter<File>, category: &str, lengths: &[f64]| -> std::io::Result<()> {
                use std::collections::HashMap;
                let mut counts: HashMap<i64, u64> = HashMap::new();
                for &len in lengths {
                    *counts.entry(len as i64).or_default() += 1;
                }
                for (size, count) in counts {
                    writeln!(df, "{}\t{}\t{}\t{}\t{}\t{}\t{}", 
                        var.chrom, var.pos + 1, var.ref_allele, var.alt_allele, category, size, count)?;
                }
                Ok(())
            };
            
            write_dist(df, "REF", &res.ref_lengths)?;
            write_dist(df, "ALT", &res.alt_lengths)?;
            write_dist(df, "NonREF", &res.nonref_lengths)?;
            write_dist(df, "N", &res.n_lengths)?;
        }
    }

    info!("Done! Processed {} variants.", results.len());
    Ok(())
}

// ============================================================================
// TESTS
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    fn read_with(flags: u16, mapq: u8) -> bam::Record {
        let mut record = bam::Record::new();
        record.set_flags(flags);
        record.set_mapq(mapq);
        record
    }

    #[test]
    fn test_read_rejection_duplicates_follow_the_flag() {
        // Paired R1, flagged duplicate as MarkDuplicates does.
        let dup = read_with(0x41 | 0x400, 60);
        assert_eq!(read_rejection(&dup, 20, true, false), Some(ReadRejection::Duplicate));
        assert_eq!(read_rejection(&dup, 20, false, false), None);
        // Unflagged (a consensus read): the flag decides nothing.
        let read = read_with(0x41, 60);
        assert_eq!(read_rejection(&read, 20, true, false), None);
        assert_eq!(read_rejection(&read, 20, false, false), None);
    }

    #[test]
    fn test_read_rejection_proper_pair_and_fixed_filters() {
        let improper = read_with(0x41, 60);
        assert_eq!(read_rejection(&improper, 20, true, true), Some(ReadRejection::ImproperPair));
        assert_eq!(read_rejection(&read_with(0x43, 60), 20, true, true), None);
        // Unpaired reads are no proper pair either, as extraction reads the flag.
        let unpaired = read_with(0x0, 60);
        assert_eq!(read_rejection(&unpaired, 20, true, true), Some(ReadRejection::ImproperPair));
        assert_eq!(read_rejection(&unpaired, 20, true, false), None);
        assert_eq!(read_rejection(&read_with(0x41, 10), 20, true, false), Some(ReadRejection::LowMapq));
        assert_eq!(read_rejection(&read_with(0x45, 60), 20, true, false), Some(ReadRejection::Unmapped));
        assert_eq!(read_rejection(&read_with(0x141, 60), 20, true, false), Some(ReadRejection::Secondary));
        assert_eq!(read_rejection(&read_with(0x841, 60), 20, true, false), Some(ReadRejection::Supplementary));
        // Unmapped, secondary and supplementary go whatever the caller's filters say.
        assert_eq!(read_rejection(&read_with(0x145, 60), 0, false, false), Some(ReadRejection::Unmapped));
    }

    // ======================================================================
    // Variant file opening
    // ======================================================================

    const VCF: &str = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\n1\t100\t.\tA\tT\n2\t200\t.\tC\tG\n";

    fn gzip(text: &str) -> Vec<u8> {
        use flate2::{write::GzEncoder, Compression};
        let mut enc = GzEncoder::new(Vec::new(), Compression::default());
        enc.write_all(text.as_bytes()).unwrap();
        enc.finish().unwrap()
    }

    /// mFSD opens a VCF or MAF with `bed::get_reader`: these tests hold it to what one needs.
    fn lines_of(path: &std::path::Path) -> Vec<String> {
        crate::bed::get_reader(path).unwrap().lines().map(|l| l.unwrap()).collect()
    }

    #[test]
    fn a_gzipped_vcf_reads_the_same_lines_as_the_plain_one() {
        // A `.vcf.gz` was read as raw bytes: the first line failed UTF-8
        // decoding and mFSD failed for the sample.
        let dir = tempfile::tempdir().unwrap();
        let plain = dir.path().join("s.vcf");
        let gz = dir.path().join("s.vcf.gz");
        std::fs::write(&plain, VCF).unwrap();
        std::fs::write(&gz, gzip(VCF)).unwrap();
        assert_eq!(lines_of(&gz), lines_of(&plain));
        assert_eq!(lines_of(&plain).len(), 4);
    }

    #[test]
    fn a_bgzipped_vcf_is_read_past_its_first_block() {
        // bgzip writes concatenated gzip members. A single-member decoder
        // stops after the first and silently loses every later variant.
        let dir = tempfile::tempdir().unwrap();
        let (head, tail) = VCF.split_at(VCF.find("2\t200").unwrap());
        let mut bytes = gzip(head);
        bytes.extend(gzip(tail));
        let gz = dir.path().join("s.vcf.gz");
        std::fs::write(&gz, bytes).unwrap();
        assert_eq!(lines_of(&gz).last().unwrap(), "2\t200\t.\tC\tG");
    }

    #[test]
    fn a_compressed_file_is_recognised_by_content_not_name() {
        // Nextflow stages inputs under their own names, so the extension is
        // whatever the samplesheet gave; gzip's magic bytes are not.
        let dir = tempfile::tempdir().unwrap();
        let misnamed = dir.path().join("s.vcf");
        std::fs::write(&misnamed, gzip(VCF)).unwrap();
        assert_eq!(lines_of(&misnamed).len(), 4);
    }

    // ======================================================================
    // MAF Header Parsing Tests
    // ======================================================================

    #[test]
    fn test_parse_maf_header_standard() {
        // Standard GDC MAF without Consequence column
        let header = "Hugo_Symbol\tEntrez_Gene_Id\tCenter\tNCBI_Build\tChromosome\tStart_Position\tEnd_Position\tStrand\tVariant_Classification\tVariant_Type\tReference_Allele\tTumor_Seq_Allele1\tTumor_Seq_Allele2";
        let cols = parse_maf_header(header).expect("Should parse standard MAF header");
        assert_eq!(cols.chrom, 4, "Chromosome should be at index 4");
        assert_eq!(cols.pos, 5, "Start_Position should be at index 5");
        assert_eq!(cols.ref_allele, 10, "Reference_Allele should be at index 10");
        assert_eq!(cols.alt_allele, 12, "Tumor_Seq_Allele2 should be at index 12");
    }

    #[test]
    fn test_parse_maf_header_cbio() {
        // cBioPortal MAF with extra Consequence column at index 8
        // This is the exact format that caused the original bug
        let header = "Hugo_Symbol\tEntrez_Gene_Id\tCenter\tNCBI_Build\tChromosome\tStart_Position\tEnd_Position\tStrand\tConsequence\tVariant_Classification\tVariant_Type\tReference_Allele\tTumor_Seq_Allele1\tTumor_Seq_Allele2";
        let cols = parse_maf_header(header).expect("Should parse cBioPortal MAF header");
        assert_eq!(cols.chrom, 4, "Chromosome should be at index 4");
        assert_eq!(cols.pos, 5, "Start_Position should be at index 5");
        assert_eq!(cols.ref_allele, 11, "Reference_Allele should be at index 11 (shifted by Consequence)");
        assert_eq!(cols.alt_allele, 13, "Tumor_Seq_Allele2 should be at index 13 (shifted by Consequence)");
    }

    #[test]
    fn test_parse_maf_header_minimal() {
        // Minimal MAF with only required columns (in non-standard order)
        let header = "Reference_Allele\tChromosome\tStart_Position\tTumor_Seq_Allele2";
        let cols = parse_maf_header(header).expect("Should parse minimal MAF header");
        assert_eq!(cols.chrom, 1);
        assert_eq!(cols.pos, 2);
        assert_eq!(cols.ref_allele, 0);
        assert_eq!(cols.alt_allele, 3);
    }

    #[test]
    fn test_parse_maf_header_missing_col() {
        // Missing Tumor_Seq_Allele2
        let header = "Hugo_Symbol\tChromosome\tStart_Position\tReference_Allele";
        assert!(parse_maf_header(header).is_none(), "Should return None for missing required column");
    }

    // ======================================================================
    // Allele Validation Tests
    // ======================================================================

    #[test]
    fn test_validate_allele_valid() {
        assert!(is_valid_allele("A"), "Single base A");
        assert!(is_valid_allele("ATG"), "Multi-base ATG");
        assert!(is_valid_allele("a"), "Lowercase base");
        assert!(is_valid_allele("N"), "Ambiguous base N");
        assert!(is_valid_allele("ACGTN"), "All valid bases");
    }

    #[test]
    fn test_validate_allele_invalid() {
        assert!(!is_valid_allele("SNP"), "Variant_Type value SNP");
        assert!(!is_valid_allele("DEL"), "Variant_Type value DEL");
        assert!(!is_valid_allele("123"), "Numeric string");
        assert!(!is_valid_allele(""), "Empty string");
        assert!(!is_valid_allele("Missense_Mutation"), "Classification value");
        assert!(!is_valid_allele("A T"), "Contains space");
    }

    #[test]
    fn test_validate_allele_maf_dash() {
        // MAF uses '-' for empty alleles in indels
        assert!(is_valid_allele("-"), "MAF dash for insertion REF or deletion ALT");
        assert!(is_valid_allele("A-T"), "Should not appear but is technically valid chars");
    }

    // ======================================================================
    // Variant Classification Tests
    // ======================================================================

    #[test]
    fn test_classify_variant_snv() {
        assert_eq!(classify_variant("A", "T"), VariantType::Snv);
        assert_eq!(classify_variant("C", "G"), VariantType::Snv);
    }

    #[test]
    fn test_classify_variant_mnv() {
        assert_eq!(classify_variant("AT", "GC"), VariantType::Mnv);
        assert_eq!(classify_variant("ATG", "CCT"), VariantType::Mnv);
    }

    #[test]
    fn test_classify_variant_insertion() {
        assert_eq!(classify_variant("A", "ATG"), VariantType::Insertion);
        assert_eq!(classify_variant("T", "TCCG"), VariantType::Insertion);
    }

    #[test]
    fn test_classify_variant_deletion() {
        assert_eq!(classify_variant("ATG", "A"), VariantType::Deletion);
        assert_eq!(classify_variant("TCCG", "T"), VariantType::Deletion);
    }

    #[test]
    fn test_classify_variant_complex() {
        assert_eq!(classify_variant("ATG", "CT"), VariantType::Complex);
        assert_eq!(classify_variant("AT", "GCT"), VariantType::Complex);
    }

    // ======================================================================
    // Fragment Classification Tests
    // ======================================================================

    #[test]
    fn test_classify_fragment_snv_ref() {
        let var = Variant {
            chrom: "chr1".to_string(), pos: 1000,
            ref_allele: "A".to_string(), alt_allele: "T".to_string(),
            var_type: VariantType::Snv,
        };
        assert_eq!(classify_fragment("A", &var), FragmentClass::Ref);
    }

    #[test]
    fn test_classify_fragment_snv_alt() {
        let var = Variant {
            chrom: "chr1".to_string(), pos: 1000,
            ref_allele: "A".to_string(), alt_allele: "T".to_string(),
            var_type: VariantType::Snv,
        };
        assert_eq!(classify_fragment("T", &var), FragmentClass::Alt);
    }

    #[test]
    fn test_classify_fragment_snv_nonref() {
        let var = Variant {
            chrom: "chr1".to_string(), pos: 1000,
            ref_allele: "A".to_string(), alt_allele: "T".to_string(),
            var_type: VariantType::Snv,
        };
        assert_eq!(classify_fragment("G", &var), FragmentClass::NonRef);
    }

    #[test]
    fn test_classify_fragment_deletion_alt() {
        let var = Variant {
            chrom: "chr1".to_string(), pos: 1000,
            ref_allele: "ATG".to_string(), alt_allele: "A".to_string(),
            var_type: VariantType::Deletion,
        };
        assert_eq!(classify_fragment("DEL2", &var), FragmentClass::Alt);
    }

    // ======================================================================
    // P1: Base Quality Gating Tests
    // ======================================================================

    #[test]
    fn test_hash_qname_deterministic() {
        // Same QNAME should always produce the same hash
        let qname = b"D00123:456:ABCDEF:1:1101:1234:5678";
        let hash1 = hash_qname(qname);
        let hash2 = hash_qname(qname);
        assert_eq!(hash1, hash2, "hash_qname should be deterministic");
    }

    #[test]
    fn test_hash_qname_different_names() {
        // Different QNAMEs should produce different hashes (with high probability)
        let hash1 = hash_qname(b"read1");
        let hash2 = hash_qname(b"read2");
        assert_ne!(hash1, hash2, "Different QNAMEs should produce different hashes");
    }

    // ======================================================================
    // P4: Fragment Consensus Evidence Tests
    // ======================================================================

    #[test]
    fn test_fragment_evidence_construction() {
        let ev = FragmentMfsdEvidence {
            best_class: FragmentClass::Alt,
            best_qual: 30,
            frag_len: 167.0,
            has_n: false,
            weight: 1.0,
        };
        assert_eq!(ev.best_class, FragmentClass::Alt);
        assert_eq!(ev.best_qual, 30);
        assert!((ev.frag_len - 167.0).abs() < f64::EPSILON);
    }

    #[test]
    fn test_fragment_evidence_quality_wins() {
        // Simulates R1 sees REF (qual=20), R2 sees ALT (qual=35)
        // Higher quality R2 should win
        let mut ev = FragmentMfsdEvidence {
            best_class: FragmentClass::Ref,
            best_qual: 20,
            frag_len: 150.0,
            has_n: false,
            weight: 1.0,
        };

        // R2 has higher quality → update
        let r2_qual: u8 = 35;
        let r2_class = FragmentClass::Alt;
        if r2_qual > ev.best_qual {
            ev.best_class = r2_class;
            ev.best_qual = r2_qual;
        }

        assert_eq!(ev.best_class, FragmentClass::Alt, "Higher quality R2 should win");
        assert_eq!(ev.best_qual, 35);
    }

    #[test]
    fn test_fragment_evidence_same_quality_keeps_first() {
        // R1 and R2 at same quality → keep R1's classification
        let mut ev = FragmentMfsdEvidence {
            best_class: FragmentClass::Ref,
            best_qual: 30,
            frag_len: 160.0,
            has_n: false,
            weight: 1.0,
        };

        let r2_qual: u8 = 30;
        let r2_class = FragmentClass::Alt;
        if r2_qual > ev.best_qual {
            ev.best_class = r2_class;
            ev.best_qual = r2_qual;
        }

        assert_eq!(ev.best_class, FragmentClass::Ref, "Equal quality should keep first read");
    }

    #[test]
    fn test_fragment_evidence_low_quality_ignored() {
        // R1 sees ALT (qual=35), R2 sees REF (qual=15 — below typical min_baseq)
        // R1 should be kept
        let mut ev = FragmentMfsdEvidence {
            best_class: FragmentClass::Alt,
            best_qual: 35,
            frag_len: 145.0,
            has_n: false,
            weight: 1.0,
        };

        let r2_qual: u8 = 15;
        let r2_class = FragmentClass::Ref;
        if r2_qual > ev.best_qual {
            ev.best_class = r2_class;
            ev.best_qual = r2_qual;
        }

        assert_eq!(ev.best_class, FragmentClass::Alt, "Lower quality R2 should not override");
    }

    // ======================================================================
    // P2/P3: Insertion & Deletion Classification Tests
    // ======================================================================

    #[test]
    fn test_classify_fragment_insertion_alt() {
        // Insertion: REF=A, ALT=ATG → extracted should be "ATG"
        let var = Variant {
            chrom: "chr1".to_string(), pos: 1000,
            ref_allele: "A".to_string(), alt_allele: "ATG".to_string(),
            var_type: VariantType::Insertion,
        };
        assert_eq!(classify_fragment("ATG", &var), FragmentClass::Alt);
    }

    #[test]
    fn test_classify_fragment_insertion_ref() {
        // Insertion: REF=A, ALT=ATG → read shows just "A" (no insertion)
        let var = Variant {
            chrom: "chr1".to_string(), pos: 1000,
            ref_allele: "A".to_string(), alt_allele: "ATG".to_string(),
            var_type: VariantType::Insertion,
        };
        assert_eq!(classify_fragment("A", &var), FragmentClass::Ref);
    }

    #[test]
    fn test_classify_fragment_deletion_ref() {
        // Deletion: REF=ATG, ALT=A → read shows "ATG" (no deletion = REF)
        let var = Variant {
            chrom: "chr1".to_string(), pos: 1000,
            ref_allele: "ATG".to_string(), alt_allele: "A".to_string(),
            var_type: VariantType::Deletion,
        };
        assert_eq!(classify_fragment("ATG", &var), FragmentClass::Ref);
    }

    #[test]
    fn test_classify_fragment_complex_ref() {
        // Complex: REF=ATG, ALT=CT → read shows "ATG" = REF
        let var = Variant {
            chrom: "chr1".to_string(), pos: 1000,
            ref_allele: "ATG".to_string(), alt_allele: "CT".to_string(),
            var_type: VariantType::Complex,
        };
        assert_eq!(classify_fragment("ATG", &var), FragmentClass::Ref);
    }

    #[test]
    fn test_classify_fragment_mnv_alt() {
        // MNV: REF=AT, ALT=GC → read shows "GC" = ALT
        let var = Variant {
            chrom: "chr1".to_string(), pos: 1000,
            ref_allele: "AT".to_string(), alt_allele: "GC".to_string(),
            var_type: VariantType::Mnv,
        };
        assert_eq!(classify_fragment("GC", &var), FragmentClass::Alt);
    }

    #[test]
    fn test_classify_fragment_case_handling() {
        // classify_fragment compares to uppercase REF/ALT.
        // extract_*_sequence() always uppercases, so classify_fragment
        // normally only sees uppercase input. Verify uppercase works.
        let var = Variant {
            chrom: "chr1".to_string(), pos: 1000,
            ref_allele: "A".to_string(), alt_allele: "T".to_string(),
            var_type: VariantType::Snv,
        };
        // Uppercase inputs (normal path from extract functions)
        assert_eq!(classify_fragment("A", &var), FragmentClass::Ref);
        assert_eq!(classify_fragment("T", &var), FragmentClass::Alt);
        // Lowercase would be NonRef since classify_fragment compares to
        // uppercase REF/ALT — this is fine because extract functions
        // always return uppercase sequences.
        assert_eq!(classify_fragment("a", &var), FragmentClass::NonRef);
    }

    // ======================================================================
    // Variant Classification Edge Cases
    // ======================================================================

    #[test]
    fn test_classify_variant_empty_ref_insertion() {
        // MAF-style where REF="-" → empty string after conversion
        // Empty REF is prefix of any ALT → classified as Insertion
        // (empty string ".starts_with(\"\")" is always true)
        let result = classify_variant("", "ATG");
        assert_eq!(result, VariantType::Insertion, "Empty REF + non-empty ALT = Insertion");
    }
}

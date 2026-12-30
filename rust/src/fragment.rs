//! One cfDNA fragment: the two reads that sequenced its ends, joined into one record.
//!
//! Extraction reads a BAM in chunks, on several threads. Every read belongs to exactly one chunk,
//! the one that holds its [`owner_position`], whatever else the read says of its fragment; and two
//! reads that agree on where they lie, starting no further apart than the longest fragment, belong
//! to the same one. There [`MatePairer`] joins them by name. A read that none joins is a record of
//! its own: no read is dropped here.

use std::collections::HashMap;

use rust_htslib::bam::record::{Aux, Cigar, Record};

use crate::molecule::{count_tag, int_tag, MarianasCounts};
use crate::motif_utils::{kmer4_to_index, reverse_complement};

/// How many bases Marianas deletes from each end of every consensus read it writes, after it has
/// removed the UMI, so that a fragment's ends lie this much outside its reads'.
pub const MARIANAS_TRIM: u64 = 3;

/// How many bases of a read's end [`ReadDetail`] keeps.
pub const READ_KMER: usize = 8;

/// Whether Marianas wrote the read of this name.
pub fn is_marianas(name: &[u8]) -> bool {
    name.starts_with(b"Marianas:")
}

/// Where the fragment end that a read was read from lies: its 5' end.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OwnEnd {
    /// At the read's own first base, so the read holds the end's motif.
    AsRead,
    /// Outside the read, whose first bases were deleted: at this reference position, the start of a
    /// forward read's fragment and the end of a reverse one's. The reference holds the motif.
    Restored(u64),
    /// Likewise, but the contig ends before it.
    OffContig,
}

/// Where a read lies, and what it says of its fragment: as aligned, or, for a read whose ends were
/// trimmed, as it was before.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Placement {
    /// The reference bases it covers, `[pos, end)`.
    pub pos: i64,
    pub end: i64,
    pub tlen: i64,
    pub own_end: OwnEnd,
}

impl Placement {
    /// Of `read`, on a contig of `contig_len` bases. A Marianas read, and the fragment its TLEN
    /// gives, reach [`MARIANAS_TRIM`] bases further at both ends, or as far as the contig goes. A
    /// TLEN of 0 names no fragment, and stays 0.
    pub fn of(read: &Record, contig_len: u64) -> Self {
        let (pos, end, tlen) = (read.pos(), read.cigar().end_pos(), read.insert_size());
        if !is_marianas(read.qname()) {
            return Self { pos, end, tlen, own_end: OwnEnd::AsRead };
        }
        let before = |start: u64| start.min(MARIANAS_TRIM) as i64;
        let after = |end: u64| contig_len.saturating_sub(end).min(MARIANAS_TRIM) as i64;
        let (start, stop) = tlen_span(pos, end, tlen, tlen.unsigned_abs());
        let own_end = if read.is_reverse() {
            Some(end as u64 + MARIANAS_TRIM).filter(|&at| at <= contig_len)
        } else {
            (pos as u64).checked_sub(MARIANAS_TRIM)
        };
        Self {
            pos: pos - before(pos as u64),
            end: end + after(end as u64),
            tlen: tlen + tlen.signum() * (before(start) + after(stop)),
            own_end: own_end.map_or(OwnEnd::OffContig, OwnEnd::Restored),
        }
    }

    /// The fragment as this read alone places it: see [`tlen_span`].
    pub fn span(&self) -> (u64, u64) {
        tlen_span(self.pos, self.end, self.tlen, self.length())
    }

    /// The fragment's length; 0 when the read names none.
    pub fn length(&self) -> u64 {
        self.tlen.unsigned_abs()
    }

    /// How many bases further than `read`, whose placement this is, it reaches in all.
    pub fn bases_put_back(&self, read: &Record) -> i64 {
        (self.end - self.pos) - (read.cigar().end_pos() - read.pos())
    }

    /// Whether the ends were trimmed, and are given as they were before.
    pub fn is_restored(&self) -> bool {
        self.own_end != OwnEnd::AsRead
    }
}

/// What a fragment's record keeps of one read.
#[derive(Debug, Clone, PartialEq)]
pub struct Mate {
    /// Its position in the BAM, which orders reads and pairs them. Where it lies is `at`.
    pub pos: i64,
    pub at: Placement,
    pub reverse: bool,
    /// Whether the filter passes it. One that it refuses only shows that the mate was there.
    pub passes: bool,
    /// How many reads before it in the BAM start at `pos`, whatever they are. With `pos`, its place
    /// in the BAM, which is the same seen from any chunk.
    pub nth_at_pos: u32,
    /// The first bases of the fragment at its own end, 5' to 3'. `None` when motifs are not counted,
    /// or neither the read nor, for a trimmed one, the reference holds them.
    pub end_motif: Option<Vec<u8>>,
    /// What else the fragments file holds of it; `None` when the run writes none.
    pub detail: Option<Box<ReadDetail>>,
}

/// What the fragments file holds of one read and is lost once the BAM has been read. Its 5' end is
/// the fragment's end, the other lies inside the fragment. Nothing here is moved for a trimmed read:
/// it is the read as aligned.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ReadDetail {
    /// Reference bases from its first aligned one to its last.
    pub span: u32,
    pub ins_bp: u32,
    pub del_bp: u32,
    /// Bases clipped at its 5' end and at its 3' end: soft, which the read still holds, and hard,
    /// which it does not.
    pub soft_clip_end: u32,
    pub soft_clip_inner: u32,
    pub hard_clip_end: u32,
    pub hard_clip_inner: u32,
    pub mapq: u8,
    /// Over all the bases it holds, to the nearest whole number.
    pub mean_bq: Option<u8>,
    /// Its `NM` and `AS` tags.
    pub nm: Option<u32>,
    pub alignment_score: Option<i32>,
    /// It has an `SA` tag: the aligner split it.
    pub supplementary: bool,
    pub proper_pair: bool,
    pub duplicate: bool,
    /// Its [`READ_KMER`] bases from the first aligned one inward, 5' to 3', two bits each (A C G T =
    /// 0 1 2 3, the first the highest), and where the leftmost of them lies. `None` when one is not
    /// A, C, G or T, they do not align one to one, or the BAM holds the read without its bases.
    pub end_kmer: Option<(u16, u64)>,
    /// The raw reads behind it on the positive and the negative strand: Marianas's counts, or
    /// fgbio's `aD` and `bD`.
    pub family: Option<(u32, u32)>,
    /// fgbio's `cD`, `cM` and `cE`.
    pub depth_max: Option<u32>,
    pub depth_min: Option<u32>,
    pub error: Option<f32>,
}

impl ReadDetail {
    pub fn of(read: &Record) -> Self {
        let cigar = read.cigar();
        let total = |wanted: fn(&Cigar) -> bool| cigar.iter().filter(|op| wanted(op)).map(|op| op.len()).sum();
        let (left, right) = (Clips::of(cigar.iter()), Clips::of(cigar.iter().rev()));
        let (end, inner) = if read.is_reverse() { (right, left) } else { (left, right) };
        Self {
            span: (cigar.end_pos() - read.pos()) as u32,
            ins_bp: total(|op| matches!(op, Cigar::Ins(_))),
            del_bp: total(|op| matches!(op, Cigar::Del(_))),
            soft_clip_end: end.soft,
            soft_clip_inner: inner.soft,
            hard_clip_end: end.hard,
            hard_clip_inner: inner.hard,
            mapq: read.mapq(),
            mean_bq: mean_quality(read.qual()),
            nm: count_tag(read, b"NM"),
            alignment_score: int_tag(read, b"AS").and_then(|v| i32::try_from(v).ok()),
            supplementary: read.aux(b"SA").is_ok(),
            proper_pair: read.is_proper_pair(),
            duplicate: read.is_duplicate(),
            end_kmer: end_kmer(read, end.soft as usize),
            family: family(read),
            depth_max: count_tag(read, b"cD"),
            depth_min: count_tag(read, b"cM"),
            error: match read.aux(b"cE") {
                Ok(Aux::Float(v)) => Some(v),
                _ => None,
            },
        }
    }
}

/// The bases clipped at one end of a read.
struct Clips {
    soft: u32,
    hard: u32,
}

impl Clips {
    /// From the CIGAR's operations, that end's first.
    fn of<'a>(ops: impl Iterator<Item = &'a Cigar>) -> Self {
        let mut clips = Self { soft: 0, hard: 0 };
        for op in ops {
            match op {
                Cigar::SoftClip(n) => clips.soft += n,
                Cigar::HardClip(n) => clips.hard += n,
                _ => break,
            }
        }
        clips
    }
}

/// `None` without qualities, which a BAM writes as 255.
fn mean_quality(qualities: &[u8]) -> Option<u8> {
    if qualities.first().is_none_or(|&q| q == 255) {
        return None;
    }
    let sum: u64 = qualities.iter().map(|&q| u64::from(q)).sum();
    Some((sum as f64 / qualities.len() as f64).round() as u8)
}

/// [`ReadDetail::end_kmer`] of a read whose 5' end has `clipped` soft-clipped bases.
fn end_kmer(read: &Record, clipped: usize) -> Option<(u16, u64)> {
    let (cigar, seq) = (read.cigar(), read.seq());
    let mut ops: Vec<&Cigar> = cigar.iter().collect();
    if read.is_reverse() {
        ops.reverse();
    }
    let one_to_one: u32 = ops.into_iter()
        .skip_while(|op| matches!(op, Cigar::SoftClip(_) | Cigar::HardClip(_)))
        .take_while(|op| matches!(op, Cigar::Match(_) | Cigar::Equal(_) | Cigar::Diff(_)))
        .map(|op| op.len())
        .sum();
    // A BAM can hold a mapped read without its bases.
    if (one_to_one as usize) < READ_KMER || seq.len() < clipped + READ_KMER {
        return None;
    }
    let (first, at) = if read.is_reverse() {
        (seq.len() - clipped - READ_KMER, cigar.end_pos() as u64 - READ_KMER as u64)
    } else {
        (clipped, read.pos() as u64)
    };
    let mut bases: Vec<u8> = (first..first + READ_KMER).map(|i| seq[i]).collect();
    if read.is_reverse() {
        bases = reverse_complement(&bases);
    }
    let (outer, inner) = bases.split_at(4);
    Some(((kmer4_to_index(outer)? << 8 | kmer4_to_index(inner)?) as u16, at))
}

/// [`ReadDetail::family`]. A Marianas name gives read 1's counts first, wherever that read lies.
fn family(read: &Record) -> Option<(u32, u32)> {
    if is_marianas(read.qname()) {
        let counts = MarianasCounts::of(read.qname())?;
        return if read.is_first_in_template() { Some(counts.first) } else { counts.second };
    }
    count_tag(read, b"aD").zip(count_tag(read, b"bD"))
}

/// The reference interval `[start, end)` of a fragment `length` bases long, from one read of it, at
/// `[pos, end)` with template length `tlen`: extraction's definition, which region MDS and mFSD share.
///
/// The fragment spans the outermost bases of the pair, which is not `pos + length` when this
/// read is the rightmost one: there `pos` is near the fragment's 3' end and the interval lands
/// ~(length - read_length) too far right. Consensus BAMs normalise R1 to forward so this is rare
/// there (<1%), but uncollapsed and WGS input run ~50%.
///
/// Branch on the TLEN sign, not on the strand. htslib gives the rightmost segment of a pair a
/// negative TLEN, and "am I the rightmost read" is exactly the question here. The two agree for
/// well-formed FR pairs and diverge for malformed ones -- data contains records flagged forward
/// whose mate lies to their left. A read with TLEN 0 is its own fragment, from its start.
pub fn tlen_span(pos: i64, end: i64, tlen: i64, length: u64) -> (u64, u64) {
    if tlen >= 0 {
        (pos as u64, pos as u64 + length)
    } else {
        ((end as u64).saturating_sub(length), end as u64)
    }
}

/// How a fragment's two reads stand to each other, and to extraction's rule that a fragment is
/// written from its read 1, at the interval that read's TLEN gives.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Joined {
    /// Both reads pass, and their outermost bases are the interval written.
    PairsAgree,
    /// Both reads pass, and their outermost bases are another interval than the one written.
    PairsDisagree,
    /// Written from read 1; no read 2 joined it. The BAM lacks one that a record takes, or the two
    /// do not lead to each other: see [`owner_position`] and [`MatePairer`].
    MateAbsent,
    /// Written from read 1; the filter refuses read 2.
    MateRejected,
    /// Not written: read 2 passes, and no read 1 joined it, for either of those reasons.
    FirstAbsent,
    /// Not written: the filter refuses read 1, and read 2 passes.
    FirstRejected,
}

impl Joined {
    /// Each with the name its count goes by.
    pub const ALL: [(Self, &'static str); 6] = [
        (Self::PairsAgree, "pairs_agree"),
        (Self::PairsDisagree, "pairs_disagree"),
        (Self::MateAbsent, "mate_absent"),
        (Self::MateRejected, "mate_rejected"),
        (Self::FirstAbsent, "first_absent"),
        (Self::FirstRejected, "first_rejected"),
    ];

    pub fn name(self) -> &'static str {
        Self::ALL.iter().find(|(how, _)| *how == self).map_or("", |&(_, name)| name)
    }

    /// Whether extraction writes the fragment.
    pub fn has_row(self) -> bool {
        !matches!(self, Self::FirstAbsent | Self::FirstRejected)
    }
}

/// A fragment's reads: read 1, and the other. At least one is there.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct FragmentRecord {
    pub first: Option<Mate>,
    pub second: Option<Mate>,
}

impl FragmentRecord {
    fn of_one(is_first: bool, mate: Mate) -> Self {
        if is_first {
            Self { first: Some(mate), second: None }
        } else {
            Self { first: None, second: Some(mate) }
        }
    }

    pub fn mates(&self) -> impl Iterator<Item = &Mate> {
        self.first.iter().chain(&self.second)
    }

    /// Whether its reads are at `position` in the BAM or after it.
    fn starts_from(&self, position: i64) -> bool {
        self.mates().all(|m| m.pos >= position)
    }

    /// The outermost reference bases of its reads.
    pub fn outermost(&self) -> (i64, i64) {
        self.mates().fold((i64::MAX, 0), |(start, end), m| (start.min(m.at.pos), end.max(m.at.end)))
    }

    /// The read its count goes by, and how its reads joined: read 1 when it passes, else read 2.
    /// `None` when neither passes.
    pub fn joined(&self) -> Option<(&Mate, Joined)> {
        match (&self.first, &self.second) {
            (Some(first), second) if first.passes => {
                let (start, end) = self.outermost();
                let joined = match second {
                    None => Joined::MateAbsent,
                    Some(m) if !m.passes => Joined::MateRejected,
                    Some(_) if (start as u64, end as u64) == first.at.span() => Joined::PairsAgree,
                    Some(_) => Joined::PairsDisagree,
                };
                Some((first, joined))
            }
            (first, Some(second)) if second.passes => {
                Some((second, if first.is_some() { Joined::FirstRejected } else { Joined::FirstAbsent }))
            }
            _ => None,
        }
    }
}

/// The position that decides which chunk `read` belongs to: the leftmost of its own and the one it
/// reports for its mate, when that is within `max_len`, else its own. It is never past the read's
/// own position, nor more than `max_len` before it, so a chunk that also reads `max_len` past its
/// end sees every read it owns.
pub fn owner_position(read: &Record, max_len: u32) -> i64 {
    let (pos, mate) = (read.pos(), read.mpos());
    if mate >= 0 && (pos - mate).abs() <= i64::from(max_len) {
        pos.min(mate)
    } else {
        pos
    }
}

/// Joins reads into fragment records by name, for one chunk, given in the BAM's order.
///
/// Two reads are one fragment when their names match, one is read 1 and the other is not, and they
/// start within the longest fragment of each other. The proper-pair flag has no part in it:
/// consensus BAMs do not set it.
pub struct MatePairer {
    max_len: i64,
    waiting: HashMap<Vec<u8>, FragmentRecord>,
    /// How many reads may wait before those whose mate can no longer come are let go.
    sweep_at: usize,
}

const MIN_SWEEP: usize = 1024;

impl MatePairer {
    pub fn new(max_len: u32) -> Self {
        Self { max_len: i64::from(max_len), waiting: HashMap::new(), sweep_at: MIN_SWEEP }
    }

    /// Take the next read, and add to `out` every record that is complete with it.
    pub fn push(&mut self, name: &[u8], is_first: bool, mate: Mate, out: &mut Vec<FragmentRecord>) {
        let reach = mate.pos - self.max_len;
        if self.waiting.len() >= self.sweep_at {
            self.waiting.retain(|_, waited| {
                let may_join = waited.starts_from(reach);
                if !may_join {
                    out.push(std::mem::take(waited));
                }
                may_join
            });
            // Swept again only once it has doubled, so that a read costs the same however many wait.
            self.sweep_at = MIN_SWEEP.max(2 * self.waiting.len());
        }
        let one = FragmentRecord::of_one(is_first, mate);
        match self.waiting.remove(name) {
            Some(waited) if waited.first.is_some() != is_first && waited.starts_from(reach) => {
                out.push(FragmentRecord {
                    first: waited.first.or(one.first),
                    second: waited.second.or(one.second),
                });
            }
            unjoined => {
                out.extend(unjoined);
                self.waiting.insert(name.to_vec(), one);
            }
        }
    }

    /// Every read still waiting, each a record of its own.
    pub fn finish(self, out: &mut Vec<FragmentRecord>) {
        out.extend(self.waiting.into_values());
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::record::CigarString;

    const MAX_LEN: u32 = 1_000;

    /// A read at `[pos, end)` that passes the filter. `nth_at_pos` names it in these tests.
    fn mate(id: u32, pos: i64, end: i64, tlen: i64) -> Mate {
        let at = Placement { pos, end, tlen, own_end: OwnEnd::AsRead };
        Mate { pos, at, reverse: tlen < 0, passes: true, nth_at_pos: id, end_motif: None, detail: None }
    }

    fn refused(mate: Mate) -> Mate {
        Mate { passes: false, ..mate }
    }

    /// `(read 1, read 2)` of each record, by the reads' ids, sorted.
    fn ids(records: &[FragmentRecord]) -> Vec<(Option<u32>, Option<u32>)> {
        let id = |m: &Option<Mate>| m.as_ref().map(|m| m.nth_at_pos);
        let mut ids: Vec<_> = records.iter().map(|r| (id(&r.first), id(&r.second))).collect();
        ids.sort_unstable();
        ids
    }

    #[test]
    fn a_trimmed_read_is_placed_where_it_lay_before_the_trim() {
        use OwnEnd::{AsRead, OffContig, Restored};
        const M: &str = "Marianas:ACG+TTA:1:101:2:1:1:168:1:2";
        for (what, name, reverse, (pos, end, tlen), placed, own_end, span) in [
            ("left read", M, false, (103, 197, 161), (100, 200, 167), Restored(100), (100, 267)),
            ("right read", M, true, (170, 264, -161), (167, 267, -167), Restored(267), (100, 267)),
            ("another caller's", "read1", false, (103, 197, 161), (103, 197, 161), AsRead, (103, 264)),
            ("3 bases from the contig's start", M, false, (3, 97, 161), (0, 100, 167), Restored(0), (0, 167)),
            ("1 base from it", M, false, (1, 95, 161), (0, 98, 165), OffContig, (0, 165)),
            ("3 bases from its end", M, true, (903, 997, -161), (900, 1_000, -167), Restored(1_000), (833, 1_000)),
            ("1 base from it", M, true, (905, 999, -161), (902, 1_000, -165), OffContig, (835, 1_000)),
            ("no TLEN", M, false, (103, 197, 0), (100, 200, 0), Restored(100), (100, 100)),
        ] {
            let mut read = Record::new();
            let aligned = CigarString(vec![Cigar::Match((end - pos) as u32)]);
            let bases = vec![b'A'; (end - pos) as usize];
            read.set(name.as_bytes(), Some(&aligned), &bases, &bases);
            read.set_pos(pos);
            read.set_insert_size(tlen);
            if reverse {
                read.set_reverse();
            }
            let at = Placement::of(&read, 1_000);
            assert_eq!((at.pos, at.end, at.tlen), placed, "{what}");
            assert_eq!(at.own_end, own_end, "{what}");
            assert_eq!(at.span(), span, "{what}");
        }
    }

    /// A read of `cigar` at 100, its bases `A` but for those `bases` gives from its start, qualities 40.
    fn aligned(cigar: Vec<Cigar>, bases: &[u8], reverse: bool) -> Record {
        let cigar = CigarString(cigar);
        let length: usize = cigar.iter().map(|op| match op {
            Cigar::Match(n) | Cigar::Ins(n) | Cigar::SoftClip(n) => *n as usize,
            _ => 0,
        }).sum();
        let mut seq = vec![b'A'; length];
        seq[..bases.len()].copy_from_slice(bases);
        let mut read = Record::new();
        read.set(b"read1", Some(&cigar), &seq, &vec![40; length]);
        read.set_pos(100);
        if reverse {
            read.set_reverse();
        }
        read
    }

    #[test]
    fn a_read_gives_each_detail_as_the_bam_holds_it() {
        use Cigar::{Del, HardClip, Ins, Match, SoftClip};
        let of = |cigar: Vec<Cigar>, reverse| ReadDetail::of(&aligned(cigar, b"", reverse));

        // The clips of its 5' end first, then those of its 3' end: soft, hard, soft, hard.
        let clips = |cigar, reverse| {
            let d = of(cigar, reverse);
            (d.soft_clip_end, d.hard_clip_end, d.soft_clip_inner, d.hard_clip_inner)
        };
        let both = || vec![HardClip(4), SoftClip(3), Match(40), SoftClip(2), HardClip(1)];
        assert_eq!(clips(vec![SoftClip(5), Match(45)], false), (5, 0, 0, 0));
        assert_eq!(clips(vec![SoftClip(5), Match(45)], true), (0, 0, 5, 0));
        assert_eq!(clips(both(), false), (3, 4, 2, 1));
        assert_eq!(clips(both(), true), (2, 1, 3, 4));

        for (cigar, inserted, deleted, span) in [
            (vec![Match(50)], 0, 0, 50),
            (vec![Match(25), Ins(3), Match(20)], 3, 0, 45),
            (vec![Match(20), Del(300), Match(30)], 0, 300, 350),
            (vec![Match(20), Ins(1), Match(9), Ins(2), Match(18)], 3, 0, 47),
        ] {
            let d = of(cigar.clone(), false);
            assert_eq!((d.ins_bp, d.del_bp, d.span), (inserted, deleted, span), "{cigar:?}");
        }

        let read = || aligned(vec![Cigar::Match(4)], b"", false);
        let bare = ReadDetail::of(&read());
        assert_eq!((bare.nm, bare.alignment_score, bare.family), (None, None, None));
        assert_eq!((bare.depth_max, bare.depth_min, bare.error), (None, None, None));
        assert_eq!((bare.supplementary, bare.proper_pair, bare.duplicate), (false, false, false));

        let mut tagged = read();
        tagged.set_flags(0x1 | 0x2 | 0x400);
        tagged.set_mapq(37);
        for (tag, value) in [
            (b"NM", Aux::U16(300)), (b"AS", Aux::I8(-7)), (b"aD", Aux::U8(3)), (b"bD", Aux::I32(2)),
            (b"cD", Aux::I16(5)), (b"cM", Aux::U32(2)), (b"cE", Aux::Float(0.01)), (b"SA", Aux::String("2,1,+,4M,60,0;")),
        ] {
            tagged.push_aux(tag, value).unwrap();
        }
        let d = ReadDetail::of(&tagged);
        assert_eq!((d.mapq, d.nm, d.alignment_score, d.family), (37, Some(300), Some(-7), Some((3, 2))));
        assert_eq!((d.depth_max, d.depth_min, d.error), (Some(5), Some(2), Some(0.01)));
        assert_eq!((d.supplementary, d.proper_pair, d.duplicate), (true, true, true));

        // Half of a pair of counts is no count of the molecule.
        let mut one_strand = read();
        one_strand.push_aux(b"aD", Aux::U8(3)).unwrap();
        assert_eq!(ReadDetail::of(&one_strand).family, None);

        for (qualities, want) in [([30, 31, 30, 31], Some(31)), ([30, 30, 30, 31], Some(30)), ([255; 4], None)] {
            let mut read = read();
            read.set(b"read1", Some(&CigarString(vec![Cigar::Match(4)])), b"AAAA", &qualities);
            assert_eq!(ReadDetail::of(&read).mean_bq, want, "{qualities:?}");
        }

        // Marianas names both reads of a pair, read 1 first, wherever it lies.
        for (name, tlen, is_first, want) in [
            ("Marianas:ACT+TTA:2:101:4:3:2:168:1:2", 161, true, Some((4, 3))),
            ("Marianas:ACT+TTA:2:101:4:3:2:168:1:2", -161, false, Some((1, 2))),
            ("Marianas:ACT+TTA:2:168:4:3:2:101:1:2", -161, true, Some((4, 3))),
            ("Marianas:ACT+TTA:2:168:4:3:2:101:1:2", 161, false, Some((1, 2))),
            ("Marianas:ACT+TTA:2:101:4:3", -161, false, None),
        ] {
            let mut read = aligned(vec![Cigar::Match(50)], b"", tlen < 0);
            read.set_qname(name.as_bytes());
            read.set_insert_size(tlen);
            if is_first { read.set_first_in_template() } else { read.set_last_in_template() }
            assert_eq!(ReadDetail::of(&read).family, want, "{name} {tlen}");
        }
    }

    /// The 8 bases from the first aligned one inward, 5' to 3', and where they lie; none where the
    /// read does not hold 8 that align one to one.
    #[test]
    fn a_reads_end_is_the_8_bases_from_its_first_aligned_one() {
        use Cigar::{Del, Diff, Equal, Ins, Match, SoftClip};
        let right = |tail: &[u8]| [vec![b'A'; 50 - tail.len()], tail.to_vec()].concat();
        let kmer = 0xC5AF; // TACCGGTT, whose reverse complement is AACCGGTA
        for (what, cigar, bases, reverse, want) in [
            ("forward", vec![Match(50)], b"TACCGGTT".to_vec(), false, Some((kmer, 100))),
            ("reverse", vec![Match(50)], right(b"AACCGGTA"), true, Some((kmer, 142))),
            ("clipped", vec![SoftClip(3), Match(47)], b"GGGTACCGGTT".to_vec(), false, Some((kmer, 100))),
            ("clipped, reverse", vec![Match(47), SoftClip(3)], right(b"AACCGGTAGGG"), true, Some((kmer, 139))),
            ("an N among them", vec![Match(50)], b"TACCGGTN".to_vec(), false, None),
            ("an N after them", vec![Match(50)], b"TACCGGTTN".to_vec(), false, Some((kmer, 100))),
            ("an insertion among them", vec![Match(4), Ins(1), Match(45)], b"TACCGGTT".to_vec(), false, None),
            ("an insertion after them", vec![Match(8), Ins(1), Match(41)], b"TACCGGTT".to_vec(), false, Some((kmer, 100))),
            ("a deletion among them, reverse", vec![Match(46), Del(1), Match(4)], right(b"AACCGGTA"), true, None),
            ("fewer than 8 aligned", vec![Match(7), SoftClip(43)], b"TACCGGTT".to_vec(), false, None),
        ] {
            assert_eq!(ReadDetail::of(&aligned(cigar, &bases, reverse)).end_kmer, want, "{what}");
        }
        // `=` and `X` align a base as `M` does.
        let mut split = aligned(vec![Match(50)], b"TACCGGTT", false);
        let (seq, qual) = (split.seq().as_bytes(), split.qual().to_vec());
        split.set(b"read1", Some(&CigarString(vec![Equal(4), Diff(1), Equal(45)])), &seq, &qual);
        assert_eq!(ReadDetail::of(&split).end_kmer, Some((kmer, 100)));
        // A BAM can hold a mapped read without its bases (`SEQ` is `*`).
        for (cigar, reverse) in [(vec![Match(50)], false), (vec![Match(47), SoftClip(3)], true)] {
            let mut bare = aligned(cigar.clone(), b"", reverse);
            bare.set(b"read1", Some(&CigarString(cigar)), b"", b"");
            let detail = ReadDetail::of(&bare);
            assert_eq!((detail.end_kmer, detail.mean_bq), (None, None), "reverse: {reverse}");
        }
    }

    #[test]
    fn a_record_says_how_its_reads_joined_and_which_one_it_goes_by() {
        // A fragment at [100, 270), its left read over [100, 150) and its right over [220, 270).
        let (left, right) = (|tlen| mate(1, 100, 150, tlen), |tlen| mate(2, 220, 270, tlen));
        for (what, first, second, want) in [
            ("read 1 left", Some(left(170)), Some(right(-170)), Some((1, Joined::PairsAgree))),
            ("read 1 right", Some(right(-170)), Some(left(170)), Some((2, Joined::PairsAgree))),
            ("read 2's TLEN is not asked", Some(left(170)), Some(right(-90)), Some((1, Joined::PairsAgree))),
            ("read 1's TLEN too long", Some(left(171)), Some(right(-170)), Some((1, Joined::PairsDisagree))),
            ("read 1's TLEN too short", Some(right(-169)), Some(left(170)), Some((2, Joined::PairsDisagree))),
            ("read 2 runs past read 1", Some(left(50)), Some(mate(2, 90, 140, -50)), Some((1, Joined::PairsDisagree))),
            ("no read 2", Some(left(170)), None, Some((1, Joined::MateAbsent))),
            ("read 2 refused", Some(left(170)), Some(refused(right(-170))), Some((1, Joined::MateRejected))),
            ("no read 1", None, Some(right(-170)), Some((2, Joined::FirstAbsent))),
            ("read 1 refused", Some(refused(left(170))), Some(right(-170)), Some((2, Joined::FirstRejected))),
            ("both refused", Some(refused(left(170))), Some(refused(right(-170))), None),
            ("alone and refused", Some(refused(left(170))), None, None),
        ] {
            let record = FragmentRecord { first, second };
            assert_eq!(record.joined().map(|(m, j)| (m.nth_at_pos, j)), want, "{what}");
        }
    }

    /// Reads in the BAM's order as (name, is read 1, position), named 0, 1, 2 ... by their order, and
    /// the records they make.
    #[test]
    fn no_read_is_lost_or_joined_to_another_fragments() {
        let far = i64::from(MAX_LEN);
        let cases: [(&str, &[(&str, bool, i64)], &[(Option<u32>, Option<u32>)]); 8] = [
            ("read 1 left", &[("a", true, 0), ("a", false, 100)], &[(Some(0), Some(1))]),
            ("read 1 right", &[("a", false, 0), ("a", true, 100)], &[(Some(1), Some(0))]),
            ("both at one position", &[("a", false, 0), ("a", true, 0)], &[(Some(1), Some(0))]),
            ("two fragments", &[("a", true, 0), ("b", false, 10), ("a", false, 50), ("b", true, 90)],
             &[(Some(0), Some(2)), (Some(3), Some(1))]),
            ("no mate", &[("a", true, 0), ("b", false, 10)], &[(None, Some(1)), (Some(0), None)]),
            ("two fragments of one name", &[("a", true, 0), ("a", true, 10), ("a", false, 50), ("a", false, 90)],
             &[(None, Some(3)), (Some(0), None), (Some(1), Some(2))]),
            ("as far apart as a fragment is long", &[("a", true, 0), ("a", false, far)], &[(Some(0), Some(1))]),
            ("one base further", &[("a", true, 0), ("a", false, far + 1)], &[(None, Some(1)), (Some(0), None)]),
        ];
        for (what, reads, want) in cases {
            let (mut pairer, mut out) = (MatePairer::new(MAX_LEN), Vec::new());
            for (id, &(name, is_first, pos)) in (0..).zip(reads) {
                pairer.push(name.as_bytes(), is_first, mate(id, pos, pos + 50, 170), &mut out);
            }
            pairer.finish(&mut out);
            assert_eq!(ids(&out), want, "{what}");
        }
    }

    /// 200 fragments in 6,000 bases, some of whose reads give a wrong mate position or TLEN, or none,
    /// read as two chunks cut at every position in turn. Each read is in one record, and
    /// two reads that agree on their positions are in the same one.
    #[test]
    fn every_read_has_one_owner_wherever_the_chunk_is_cut() {
        let mut x: u32 = 2_463_534_242;
        let mut draw = |n: u32| {
            x ^= x << 13;
            x ^= x >> 17;
            x ^= x << 5;
            i64::from(x % n)
        };
        let mut reads: Vec<(u32, bool, Record)> = Vec::new(); // (fragment, is read 1, read)
        let mut agreeing = Vec::new();
        for fragment in 0..200 {
            let left = draw(5_000);
            let positions = [left, left + draw(950)];
            let first = draw(2) as usize;
            let mut wrong = false;
            for side in 0..2 {
                let mut read = Record::new();
                read.set_pos(positions[side]);
                read.set_insert_size(draw(2_000) - 1_000);
                read.set_mpos(match draw(10) {
                    0 => draw(6_000),
                    1 => -1,
                    _ => positions[1 - side],
                });
                wrong |= read.mpos() != positions[1 - side];
                reads.push((fragment, side == first, read));
            }
            if !wrong {
                agreeing.push(fragment);
            }
        }
        reads.sort_by_key(|(_, _, read)| read.pos());
        assert!(agreeing.len() > 100 && agreeing.len() < 190, "{} agreeing pairs", agreeing.len());

        for cut in 0..=6_000 {
            let mut out = Vec::new();
            for (start, end) in [(0, cut), (cut, 6_000)] {
                let mut pairer = MatePairer::new(MAX_LEN);
                for (fragment, is_first, read) in &reads {
                    // What a fetch of the chunk and `MAX_LEN` past its end returns, reads of 50 bases.
                    let fetched = read.pos() < end + i64::from(MAX_LEN) && read.pos() + 50 > start;
                    if fetched && (start..end).contains(&owner_position(read, MAX_LEN)) {
                        let this = mate(*fragment, read.pos(), read.pos() + 50, read.insert_size());
                        pairer.push(&fragment.to_le_bytes(), *is_first, this, &mut out);
                    }
                }
                pairer.finish(&mut out);
            }
            let (firsts, seconds): (Vec<_>, Vec<_>) = ids(&out).into_iter().unzip();
            for mut role in [firsts, seconds] {
                role.sort_unstable();
                let found: Vec<u32> = role.into_iter().flatten().collect();
                assert!(found.iter().copied().eq(0..200), "cut at {cut}: a read lost or in two records");
            }
            let joined = |f: &u32| out.iter().any(|r| r.mates().filter(|m| m.nth_at_pos == *f).count() == 2);
            assert!(agreeing.iter().all(joined), "cut at {cut}: two reads that agree are not joined");
        }
    }

    /// Every ten bases one read whose mate never comes, and the first of a pair as far apart as a
    /// fragment is long. The single reads leave once their mate can no longer come, so what waits is
    /// bounded by the depth, not by the chunk; the pairs, which wait beside them, are all joined.
    #[test]
    fn reads_whose_mate_is_gone_do_not_pile_up() {
        let (mut pairer, mut out) = (MatePairer::new(MAX_LEN), Vec::new());
        for id in 0..10_000u32 {
            let pos = i64::from(id) * 10;
            let mut push = |name: String, is_first| {
                pairer.push(name.as_bytes(), is_first, mate(id, pos, pos + 50, 170), &mut out);
            };
            push(format!("single{id}"), true);
            push(format!("pair{id}"), true);
            if let Some(left) = id.checked_sub(MAX_LEN / 10) {
                push(format!("pair{left}"), false);
            }
        }
        let singles = out.iter().filter(|r| r.second.is_none()).count();
        assert!(singles >= 8_000, "only {singles} of 10,000 single reads are out");
        pairer.finish(&mut out);
        assert_eq!(out.iter().filter(|r| r.second.is_some()).count(), 9_900);
        assert_eq!(out.len(), 20_000);
    }
}

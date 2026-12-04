"""
Motif processor for End Motif (EDM), Breakpoint Motif (BPM), and Motif Diversity Score (MDS).

Shared processing logic for writing motif output files.
Used by both standalone motif.py and run-all wrapper.py.
"""

from pathlib import Path
from typing import Dict, Optional
import numpy as np
import itertools
import gzip
import logging
import pandas as pd

from .output_utils import write_table  # Unified TSV/Parquet I/O

logger = logging.getLogger("core.motif_processor")

#: The decimals EndMotif frequencies and 1-mer fractions are written at. `validate.checks`
#: judges their sums at this precision, so the writer and the gate cannot drift apart.
MOTIF_DECIMALS = 6


def _write_motif_helper(
    counts: Dict[str, int],
    output_path: Path,
    motif_type: str,
    kmer: int = 4,
    include_header: bool = True,
    output_format: str = "tsv",
    compress: bool = False,
) -> int:
    """
    Write motif frequencies to TSV/Parquet file (shared helper).

    Only valid ACGT k-mers are included (256 for k=4).

    Args:
        counts: Dictionary of k-mer -> count
        output_path: Base path to write output (extension added by write_table)
        motif_type: Type name for logging (e.g., "End Motif", "Breakpoint Motif")
        kmer: K-mer size for initializing all possible k-mers
        include_header: Whether to include header line (always True for Parquet)
        output_format: "tsv", "parquet", or "both"
        compress: Gzip TSV output when True

    Returns:
        Total fragment count
    """
    bases = ["A", "C", "T", "G"]
    valid_kmers = set("".join(i) for i in itertools.product(bases, repeat=kmer))

    # Initialize all valid k-mers to 0, then update with counts
    all_kmers = {k: 0 for k in sorted(valid_kmers)}
    for k, v in counts.items():
        if k in valid_kmers:
            all_kmers[k] = v

    total = sum(all_kmers.values())
    logger.info(
        f"Writing {motif_type}: {output_path} ({len(all_kmers)} k-mers, {total:,} total)"
    )

    # Build DataFrame and write via unified writer
    rows = []
    for k, v in all_kmers.items():
        freq = v / total if total else 0
        rows.append({"Motif": k, "Frequency": round(freq, MOTIF_DECIMALS)})
    df = pd.DataFrame(rows)

    # output_path is already the base (no extension); callers pass e.g. 'sample.EndMotif'.
    # Do NOT call .with_suffix('') — that would strip the last dot-segment as an extension,
    # e.g. Path('test.EndMotif').with_suffix('') → Path('test').
    base = Path(output_path)
    write_table(df, base, output_format=output_format, compress=compress)

    return total


def write_end_motif(
    em_counts: Dict[str, int],
    output_path: Path,
    kmer: int = 4,
    include_header: bool = True,
    output_format: str = "tsv",
    compress: bool = False,
) -> int:
    """Write End Motif frequencies to TSV/Parquet file."""
    return _write_motif_helper(
        em_counts,
        output_path,
        "End Motif",
        kmer,
        include_header,
        output_format=output_format,
        compress=compress,
    )


def write_breakpoint_motif(
    bpm_counts: Dict[str, int],
    output_path: Path,
    kmer: int = 4,
    include_header: bool = True,
    output_format: str = "tsv",
    compress: bool = False,
) -> int:
    """Write Breakpoint Motif frequencies to TSV/Parquet file."""
    return _write_motif_helper(
        bpm_counts,
        output_path,
        "Breakpoint Motif",
        kmer,
        include_header,
        output_format=output_format,
        compress=compress,
    )


def compute_mds(em_counts: Dict[str, int], kmer: int = 4) -> float:
    """
    Compute Motif Diversity Score from k-mer counts.

    MDS is the normalized Shannon entropy of the k-mer distribution,
    measuring diversity of fragment end sequences. Higher values indicate
    more diverse (healthy) samples; lower values may indicate tumor-derived
    cell-free DNA with altered fragmentation patterns.

    Only valid ACGT k-mers are used (256 for k=4).

    Args:
        em_counts: Dictionary of k-mer -> count
        kmer: K-mer size (default 4)

    Returns:
        MDS value normalized to [0.0, 1.0]
    """
    # Every ACGT k-mer in one fixed order, so the sum below runs in the same order every run. This
    # was a set: a set of strings iterates in the per-process hash-seed order, and identical counts
    # gave MDS values differing in the last digit from one run to the next.
    valid_kmers = ["".join(i) for i in itertools.product("ACGT", repeat=kmer)]
    counts = np.array([em_counts.get(k, 0) for k in valid_kmers], dtype=float)

    total = counts.sum()
    n_kmers = len(valid_kmers)  # 256 for k=4

    if total == 0:
        return 0.0

    freq = counts / total

    # MDS = -sum(p * log2(p)) / log2(N) where N = 4^k
    entropy = -np.sum(freq * np.log2(freq + 1e-12))
    mds = entropy / np.log2(n_kmers)

    return mds


def write_mds(
    em_counts: Dict[str, int],
    output_path: Path,
    sample_name: Optional[str] = None,
    kmer: int = 4,
    include_header: bool = True,
    output_format: str = "tsv",
    compress: bool = False,
) -> float:
    """
    Calculate and write Motif Diversity Score to TSV/Parquet file.

    MDS is calculated as normalized Shannon entropy of end motif frequencies.
    Only valid ACGT k-mers are used (256 for k=4).

    Args:
        em_counts: Dictionary of k-mer -> count (End Motif)
        output_path: Base path to write output (extension added by write_table)
        sample_name: Optional sample name for output
        kmer: K-mer size
        include_header: Whether to include header line
        output_format: "tsv", "parquet", or "both"
        compress: Gzip TSV output when True

    Returns:
        MDS value (0.0 to 1.0, normalized by log2(4^k))
    """
    mds = compute_mds(em_counts, kmer)
    logger.info(f"Writing MDS: {output_path} (MDS={mds:.6f})")

    row = {"Sample": sample_name or "", "MDS": round(mds, 6)}
    df = pd.DataFrame([row])

    # output_path is already the base (no extension); callers pass e.g. 'sample.MDS'.
    # Do NOT call .with_suffix('') — that would strip the last dot-segment as an extension.
    base = Path(output_path)
    write_table(df, base, output_format=output_format, compress=compress)

    return mds


def process_motif_outputs(
    em_counts: Dict[str, int],
    bpm_counts: Dict[str, int],
    edm_output: Path,
    bpm_output: Path,
    mds_output: Path,
    sample_name: Optional[str] = None,
    kmer: int = 4,
    include_headers: bool = True,
    output_format: str = "tsv",
    compress: bool = False,
) -> tuple:
    """
    Write all motif outputs (EDM, BPM, MDS) in the selected format.

    This is the main entry point for both standalone and run-all.

    Args:
        em_counts: End motif k-mer counts
        bpm_counts: Breakpoint motif k-mer counts
        edm_output: Base path for End Motif output (extension added by write_table)
        bpm_output: Base path for Breakpoint Motif output
        mds_output: Base path for MDS output
        sample_name: Optional sample name for MDS output
        kmer: K-mer size (default 4)
        include_headers: Include headers in TSV output files (default True)
        output_format: "tsv", "parquet", or "both" (default "tsv")
        compress: Gzip TSV output when True (default False)

    Returns:
        Tuple of (total_em, total_bpm, mds_value)
    """
    total_em = write_end_motif(
        em_counts,
        edm_output,
        kmer,
        include_headers,
        output_format=output_format,
        compress=compress,
    )
    total_bpm = write_breakpoint_motif(
        bpm_counts,
        bpm_output,
        kmer,
        include_headers,
        output_format=output_format,
        compress=compress,
    )
    mds = write_mds(
        em_counts,
        mds_output,
        sample_name,
        kmer,
        include_headers,
        output_format=output_format,
        compress=compress,
    )

    return total_em, total_bpm, mds


# =============================================================================
# 1-MER MOTIF ANALYSIS (Jagged Index / C-end Fraction)
# =============================================================================


def compute_1mer_from_kmer(em_counts: Dict[str, int]) -> Dict[str, int]:
    """
    Compute 1-mer (single base) counts from k-mer counts.

    Aggregates k-mer counts by their first base, which represents
    the fragment end base. This avoids needing Rust changes.

    Args:
        em_counts: Dictionary of k-mer -> count (e.g., 4-mers)

    Returns:
        Dictionary of 1-mer (A/C/G/T) -> count

    Example:
        >>> em_counts = {'ACGT': 100, 'ATTT': 50, 'CGAT': 75, 'GGGG': 25}
        >>> compute_1mer_from_kmer(em_counts)
        {'A': 150, 'C': 75, 'G': 25, 'T': 0}
    """
    counts_1mer: Dict[str, int] = {"A": 0, "C": 0, "G": 0, "T": 0}

    for kmer, count in em_counts.items():
        if len(kmer) >= 1:
            first_base = kmer[0].upper()
            if first_base in counts_1mer:
                counts_1mer[first_base] += count

    return counts_1mer


def compute_c_end_fraction(em_counts: Dict[str, int]) -> Dict[str, float]:
    """
    Compute C-end fraction and related metrics for jagged end analysis.

    The C-end fraction is elevated in healthy cfDNA due to apoptotic
    nuclease preferences. Lower C-fraction may indicate tumor-derived DNA
    with altered fragmentation patterns.

    Reference: Cristiano et al., Nature 2019 - DELFI approach

    Args:
        em_counts: Dictionary of k-mer -> count (4-mers from End Motif)

    Returns:
        Dictionary with:
        - 'a_fraction': A-end fraction
        - 'c_fraction': C-end fraction (key signal for jagged ends)
        - 'g_fraction': G-end fraction
        - 't_fraction': T-end fraction
        - 'entropy': Shannon entropy of 1-mer distribution
        - 'c_bias': C-fraction relative to expected 0.25

    Note:
        Healthy cfDNA typically has C-fraction of 0.28-0.32.
        Tumor-derived DNA may show reduced C-fraction.
    """
    counts_1mer = compute_1mer_from_kmer(em_counts)

    total = sum(counts_1mer.values())
    if total == 0:
        return {
            "a_fraction": 0.0,
            "c_fraction": 0.0,
            "g_fraction": 0.0,
            "t_fraction": 0.0,
            "entropy": 0.0,
            "c_bias": 0.0,
        }

    fractions = {
        "a_fraction": counts_1mer["A"] / total,
        "c_fraction": counts_1mer["C"] / total,
        "g_fraction": counts_1mer["G"] / total,
        "t_fraction": counts_1mer["T"] / total,
    }

    # Shannon entropy of 1-mer distribution
    freqs = np.array([counts_1mer[b] for b in "ACGT"]) / total
    entropy = -np.sum(freqs * np.log2(freqs + 1e-12))
    fractions["entropy"] = entropy

    # C-bias relative to expected 0.25
    fractions["c_bias"] = fractions["c_fraction"] - 0.25

    return fractions


def write_end_motif_1mer(
    em_counts: Dict[str, int],
    output_path: Path,
    sample_name: Optional[str] = None,
    include_header: bool = True,
    output_format: str = "tsv",
    compress: bool = False,
) -> Dict[str, float]:
    """
    Write 1-mer end motif frequencies and C-end metrics to TSV/Parquet file.

    Creates {sample}.EndMotif1mer.tsv (or .parquet) with single base
    frequencies and derived jagged end metrics.

    Args:
        em_counts: Dictionary of k-mer -> count (4-mers)
        output_path: Base path to write output (extension added by write_table)
        sample_name: Optional sample name
        include_header: Whether to include header line
        output_format: "tsv", "parquet", or "both"
        compress: Gzip TSV output when True

    Returns:
        Dictionary of C-end fraction and related metrics

    Raises:
        OSError: Under ``compress``, the '#' metric lines could not be
            appended to the .tsv.gz. It names the file: a partial second gzip
            member may leave the table unreadable. For a plain .tsv the same
            failure is logged as a WARNING naming the file, and the table,
            whose '#' lines are comments, still reads.

    Output columns:
        base, count, fraction
    Note:
        Summary metrics (c_fraction, entropy, c_bias) are appended as
        comment rows in TSV; they are NOT included in the Parquet output
        since Parquet is strongly typed. Access via the returned dict instead.
    """
    counts_1mer = compute_1mer_from_kmer(em_counts)
    metrics = compute_c_end_fraction(em_counts)

    total = sum(counts_1mer.values())
    logger.info(f"Writing 1-mer End Motif: {output_path} ({total:,} fragments)")

    rows = []
    for nucl in "ACGT":
        count = counts_1mer[nucl]
        frac = count / total if total > 0 else 0.0
        rows.append(
            {"base": nucl, "count": count, "fraction": round(frac, MOTIF_DECIMALS)}
        )

    df = pd.DataFrame(rows)
    # output_path is already the base (no extension); callers pass e.g. 'sample.EndMotif1mer'.
    # Do NOT call .with_suffix('') — that would strip the last dot-segment as an extension.
    base = Path(output_path)
    write_table(df, base, output_format=output_format, compress=compress)

    # For TSV: append comment-style summary metrics as extra rows
    # (For Parquet: callers read metrics from the returned dict instead)
    if output_format in ("tsv", "both"):
        ext = ".tsv.gz" if compress else ".tsv"
        tsv_path = base.parent / (base.name + ext)
        # The footer MUST be appended through the same codec the table was
        # written with. Appending plain text to a gzip file produces a gzip
        # member followed by raw bytes, which gzip.decompress() and pandas
        # both reject with BadGzipFile("Not a gzipped file (b'# ')") -- the
        # whole table becomes unreadable, not just the footer.
        opener = (
            (lambda pth: gzip.open(pth, "at", encoding="utf-8"))
            if compress
            else (lambda pth: open(pth, "a"))
        )
        try:
            with opener(tsv_path) as f:
                f.write(f"# c_fraction\t{metrics['c_fraction']:.6f}\n")
                f.write(f"# entropy\t{metrics['entropy']:.6f}\n")
                f.write(f"# c_bias\t{metrics['c_bias']:.6f}\n")
                if sample_name:
                    f.write(f"# sample\t{sample_name}\n")
        except OSError as e:
            what = (
                f"{tsv_path.name}: the table was written, but its '#' metric "
                f"lines could not be appended after it ({e})"
            )
            if compress:
                # Under --compress the footer is a second gzip member, and one
                # cut short (a full disk) leaves a file that read_table refuses:
                # only '#' lines may follow the table's member. How much reached
                # the disk cannot be told from here, so the write stops.
                raise type(e)(what) from e
            # A plain .tsv with a partial footer still reads: '#' lines are
            # comments to every reader, and callers take the metrics from the
            # dict returned below, not from the file.
            logger.warning(what)

    logger.debug(
        f"  C-end fraction: {metrics['c_fraction']:.4f} (bias: {metrics['c_bias']:+.4f})"
    )

    return metrics

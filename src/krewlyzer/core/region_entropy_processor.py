"""
Region Entropy Processor for krewlyzer.

Post-processes region entropy output from Rust:
- Applies PON Z-score normalization
- Loads/saves TSV output

Used for TFBS (transcription factor binding site) and ATAC (cancer peak) size entropy.
"""

import pandas as pd
from pathlib import Path
from typing import Optional, Dict, Tuple
import logging

from .output_utils import (
    read_exact_table,
    write_table,
    cleanup_intermediate_tsv,
)

logger = logging.getLogger("krewlyzer.core.region_entropy_processor")


class RegionEntropyBaseline:
    """
    Baseline for TFBS or ATAC size entropy.

    Stores per-label mean and std of entropy values computed from PON cohort.
    Used to convert raw entropy to Z-score for normalized comparison.
    """

    def __init__(self, data: Dict[str, Tuple[float, float]]):
        """
        Initialize baseline with pre-computed statistics.

        Args:
            data: Dict[label, (mean_entropy, std_entropy)]
        """
        self.data = data

    def get_zscore(self, label: str, value: float) -> float:
        """
        Compute Z-score for a given label and entropy value.

        Args:
            label: Region label (e.g., TF name or cancer type)
            value: Raw entropy value

        Returns:
            Z-score: (value - mean) / std
        """
        if label not in self.data:
            return 0.0
        mean, std = self.data[label]
        if std <= 1e-6:
            return 0.0
        return (value - mean) / std

    @classmethod
    def from_samples(cls, sample_data: list) -> "RegionEntropyBaseline":
        """
        Build baseline from multiple samples.

        Args:
            sample_data: List of dicts, each containing label -> entropy value

        Returns:
            RegionEntropyBaseline with mean/std per label
        """
        import numpy as np

        # Collect all values per label
        label_values: Dict[str, list] = {}
        for sample in sample_data:
            for label, entropy in sample.items():
                if label not in label_values:
                    label_values[label] = []
                label_values[label].append(entropy)

        # Compute mean/std per label
        data = {}
        for label, values in label_values.items():
            if len(values) >= 2:
                mean = float(np.mean(values))
                std = float(np.std(values, ddof=1))
                data[label] = (mean, std)
            elif len(values) == 1:
                # One donor measures a centre but not a spread, so the spread
                # is NaN rather than 0.0.
                #
                # This is the fifth site of the `sample_std_or_nan` defect and
                # the only one outside `pon/build.py`, which is why the earlier
                # sweep missed it. Zero is the worst possible answer: the Rust
                # consumer treats a sigma at or below 1e-9 as "cannot divide"
                # and emits a z-score of 0.0, so a single-donor baseline made
                # every sample look exactly average at that label.
                data[label] = (float(values[0]), float("nan"))

        logger.info(f"Built RegionEntropyBaseline with {len(data)} labels")
        return cls(data)


def load_entropy_tsv(path: Path) -> pd.DataFrame:
    """
    Load exactly this region entropy file (TSV, TSV.gz, or Parquet).

    Columns: label, count, mean_size, entropy

    Exact, never a sibling: every caller names the file it means -- the raw table Rust just wrote,
    the TSV a PON build wrote, or one `--from-outputs` resolved -- and a Parquet-first read would
    take an earlier run's `.parquet` beside it instead.

    Args:
        path: Path to TSV or Parquet file

    Returns:
        DataFrame with entropy data
    """
    df = read_exact_table(path)
    assert df is not None, f"read_exact_table returned None for existing file: {path}"
    return df


def process_region_entropy(
    raw_path: Path,
    output_path: Path,
    pon_parquet_path: Optional[Path] = None,
    baseline_table: str = "tfbs_baseline",
    output_format: str = "tsv",
    compress: bool = False,
) -> int:
    """
    Apply PON normalization to region entropy output using Rust implementation.

    Adds 'z_score' column: (raw_entropy - pon_mean) / pon_std

    Args:
        raw_path: Path to raw entropy TSV from Rust
        output_path: Path to write normalized output
        pon_parquet_path: Path to PON Parquet file
        baseline_table: "tfbs_baseline" or "atac_baseline"

    Returns:
        Number of labels with z-scores computed

    Raises:
        FileNotFoundError: no raw table at ``raw_path``. Returning 0 left its stage recorded as
            run beside no table.
    """
    from krewlyzer import _core

    # Rust writes the raw table as plain TSV under exactly this name, whatever the run's format.
    if not raw_path.exists():
        raise FileNotFoundError(f"{raw_path.name} was not written")

    if pon_parquet_path is None:
        # No PON, so there is no z-score. NaN, not 0.0: a zero here is
        # indistinguishable from "sits exactly at the healthy baseline", which
        # is a measurement, and a reader has no way to tell the two apart.
        df = load_entropy_tsv(raw_path)
        df["z_score"] = float("nan")
        write_table(
            df,
            output_path,
            output_format=output_format,
            compress=compress,
            float_format="%.4f",
        )
        logger.warning(
            f"No PON supplied: {output_path.name} written with z_score = NaN for "
            f"all {len(df)} labels. The column is absent, not average -- supply "
            "--pon-model for a comparative reading."
        )
        return 0

    # Whether Rust wrote its output is asked below by looking for the file, so a file of that
    # name must not be here already: an earlier run's, found there, was taken for Rust's and its
    # entropy and z-scores shipped as this run's. Only this run's own output name is removed.
    output_path.unlink(missing_ok=True)
    n_matched = _core.region_entropy.apply_pon_zscore(
        str(raw_path), str(pon_parquet_path), str(output_path), baseline_table
    )

    # The Rust backend returns early WITHOUT writing an output file when the
    # PON contains no matching baseline table (e.g. a PON built before
    # TFBS/ATAC baselines existed). Degrade to the no-PON behaviour instead of
    # asserting on a file that was never created.
    #
    # `.exists()` and not resolve_table_path(): the question here is "did Rust
    # write its plain TSV *just now*", which is exactly one filename -- and the
    # file was removed before the call, so it can only be this run's. Resolving
    # would accept a `.parquet` left by a previous run into the same directory
    # -- a re-run, or a Nextflow retry -- and then read that stale file below
    # as though it were this run's z-scored result.
    if not output_path.exists():
        logger.warning(
            f"PON has no '{baseline_table}' baseline; writing {output_path.name} "
            f"with z_score = NaN. Rebuild the PON with build-pon to get z-scores."
        )
        df = load_entropy_tsv(raw_path)
        df["z_score"] = float("nan")
        write_table(
            df,
            output_path,
            output_format=output_format,
            compress=compress,
            float_format="%.4f",
        )
        return 0

    # Rust apply_pon_zscore writes plain TSV; re-write through write_table()
    # to honour --output-format and --compress flags (parquet, gzip).
    #
    # read_exact_table: a Parquet-first read would prefer a stale `.parquet`
    # sibling over the TSV holding this run's z-scores -- the same way the
    # FSD write-back discarded its own log-ratios (c92ed86).
    scored = read_exact_table(output_path)
    if scored is None:  # pragma: no cover -- guarded by the exists() check above
        raise RuntimeError(f"Rust wrote no entropy output at {output_path}")
    df = scored
    write_table(
        df,
        output_path,
        output_format=output_format,
        compress=compress,
        float_format="%.4f",
    )
    # Clean up intermediate Rust TSV if write_table() produced a different format
    cleanup_intermediate_tsv(output_path, output_format, compress)

    logger.info(
        f"Region entropy z-scores: {n_matched} labels matched ({output_path.name})"
    )
    return n_matched


def extract_entropy_data(df: pd.DataFrame) -> Dict[str, float]:
    """
    Extract entropy values from DataFrame for PON baseline building.

    Args:
        df: DataFrame with columns: label, entropy

    Returns:
        Dict[label, entropy] for this sample
    """
    return {row["label"]: row["entropy"] for _, row in df.iterrows()}

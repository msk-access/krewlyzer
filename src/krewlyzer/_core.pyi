# Type stubs for the Rust extension module (krewlyzer._core)
# This file tells mypy about the types in the native PyO3/Rust extension.
# Mirrors the public API exported in rust/src/lib.rs.
#
# Submodule namespaces correspond to sub-PyModules registered in lib.rs:
#   gc, mfsd, fsd, ocf, wps, region_entropy, region_mds, pon_builder,
#   extract_motif, uxm
#
# Keep in sync with Rust signatures in rust/src/*.rs when updating.
#
# NOTE: Path arguments are typed as `str` (not `pathlib.Path`) because PyO3's
# PathBuf extraction only guarantees `str` from Python's perspective when
# called via `str(path)` at all call sites.  Accept `str | None` for optional
# path args to match actual usage throughout the Python codebase.

from os import PathLike
from typing import Any, Sequence, final

# ---------------------------------------------------------------------------
# Top-level functions
# ---------------------------------------------------------------------------

class _RegionFile:
    """What one read of a file of regions gave. A run reads the file once, at its start, and every
    step uses the object, whatever becomes of the file.

    Reading raises `ValueError` naming the file (not its directory) and, for a malformed line, the
    line: fewer than 3 tab-separated fields, a coordinate that is not a non-negative integer or is
    larger than 2147483647, or an end not past its start.
    """

    def __init__(self, path: str | PathLike[str], data: bytes) -> None:
        """The object of a file whose content is `data`: how a worker process gets a copy."""
        ...

    @property
    def path(self) -> str: ...
    @property
    def sha256(self) -> str: ...
    @property
    def n_intervals(self) -> int: ...

@final
class Targets(_RegionFile):
    """The targets of a panel. A file with no interval is refused.

    `sha256` is that of the sorted intervals, not of the file's bytes: the same targets gzipped,
    `chr`-named or in another order give one digest.
    """

    @staticmethod
    def read(path: str | PathLike[str]) -> Targets: ...

@final
class Blacklist(_RegionFile):
    """The regions a run leaves out; it may hold none. `sha256` is that of the file's bytes."""

    @staticmethod
    def read(path: str | PathLike[str]) -> Blacklist: ...

@final
class GcFit:
    """The GC model of one population of a run's fragments, or why it has none."""

    @property
    def reason(self) -> str | None:
        """Why there is no model; None when there is one, and then ``sha256`` and the shares are set."""
        ...

    @property
    def sha256(self) -> str | None:
        """The model's compatibility hash: that of what it was fitted against and how, not of the
        sample. Samples are comparable only when theirs are equal."""
        ...

    @property
    def fit_fragments(self) -> int:
        """The fragments it was fitted on, or that there were to fit one on."""
        ...

    @property
    def unweighted_fragments(self) -> int:
        """The population's fragments the model has no weight for; 0 without a model."""
        ...

    @property
    def capped_share(self) -> float | None:
        """The share of the fitted fragments' weight that is held at the cap."""
        ...

    @property
    def clamped_share(self) -> float | None:
        """The share of the fitted fragments' weight taken from the nearest GC with a fit."""
        ...

    @property
    def widened_share(self) -> float | None:
        """The share of the fitted fragments at lengths that borrowed from more neighbours."""
        ...

    def write(self, path: str | PathLike[str]) -> None:
        """Write the model as Parquet. An ``OSError`` when it cannot be written, or there is none."""
        ...

def configure_threads(num_threads: int = 0) -> None:
    """Configure the global Rayon thread pool used by all Rust compute kernels.

    Args:
        num_threads: Number of threads (0 = auto-detect CPU count).
    """
    ...

def build_info() -> dict[str, str]:
    """What the extension was built from, recorded by ``rust/build.rs``.

    Keys: ``rust_sources_sha256`` (`krewlyzer.identity.rust_sources_sha256` of the crate it was
    built from); ``commit`` and ``dirty``, ``KREWLYZER_BUILD_COMMIT`` and
    ``KREWLYZER_BUILD_DIRTY`` as the build was given them, or empty. A build given a commit must
    give ``dirty`` as ``true`` or ``false``.
    """
    ...

def check_bam(path: str) -> None:
    """Refuse a BAM htslib cannot read, before a command writes anything.

    The check every BAM open in the Rust core makes (``rust/src/inputs.rs``): the file
    exists and is not empty, htslib can read it, its index and its header, and it ends
    with the end-of-file marker a BAM cut short lacks.

    Raises:
        OSError: naming the file and the reason.
    """
    ...

def run_unified_pipeline(
    bed_path: str,
    correction_input_path: str | None,
    correction_ontarget_path: str | None,
    fsc_bins: str | None,
    fsc_output: str | None,
    wps_regions: str | None,
    wps_output: str | None,
    wps_panel_output: str | None,
    wps_background_regions: str | None,
    wps_background_output: str | None,
    wps_empty: bool,
    fsd_arms: str | None,
    fsd_output: str | None,
    ocf_regions: str | None,
    ocf_output: str | None,
    targets: Targets | None,
    output_format: str,
    compress: bool,
    silent: bool,
) -> list[str]:
    """Single-pass Rust engine: FSC, WPS, FSD and OCF over the fragment BED, each fragment
    weighted by its own population's GC table (the on-target one when the targets cover it, else
    the off-target one); a population without a table runs uncorrected. With targets, WPS is
    one population per file: ``wps_output`` the off-target fragments over the anchors with no
    target within reach, ``wps_panel_output`` the on-target ones over the rest, removed when no
    fragment reached them. Returns the name of
    every OCF intermediate written into ``ocf_output``: the main pair, then in panel mode the
    on-target pair, and none for a population no fragment reached or without OCF."""
    ...

def aggregate_by_gene(
    bed_path: str,
    gene_bed_path: str,
    output_path: str,
    gc_factors_path: str | None = None,
    aggregate_by: str = "gene",
    targets: Targets | None = None,
) -> int:
    """Aggregate fragment counts by gene region from FSC BED output. With
    ``targets`` (a panel run), only fragments that share a base with a target are
    counted, normalization included.

    Returns:
        Number of gene regions written.
    """
    ...

# ---------------------------------------------------------------------------
# krewlyzer._core.extract_motif
# ---------------------------------------------------------------------------

class extract_motif:
    CHUNK_BP: int  # bases of a contig one thread reads at a time

    @staticmethod
    def process_bam_parallel(
        bam_path: str,
        fasta_path: str,
        mapq: int,
        min_len: int,
        max_len: int,
        kmer: int,
        threads: int,
        output_bed_path: str | None,
        output_motif_prefix: str | None,
        blacklist: Blacklist | None,
        targets: Targets | None,
        skip_duplicates: bool,
        require_proper_pair: bool,
        silent: bool,
        gc_correct: bool = True,
        output_fragments_path: str | None = None,
        fragments_settings: dict[str, str] | None = None,
        gc_genome: str | None = None,
        gc_mask: Blacklist | None = None,
        gc_expected: str | PathLike[str] | None = None,
    ) -> tuple[
        int,  # fragment count
        dict[str, int],  # end_motifs (off-target)
        dict[str, int],  # bp_motifs (off-target)
        dict[tuple[int, int], int],  # gc_observations (off-target)
        dict[str, int],  # end_motifs_on (on-target)
        dict[str, int],  # bp_motifs_on (on-target)
        dict[tuple[int, int], int],  # gc_observations_ontarget (on-target)
        dict[str, int],  # fragment counts, by name: see below
        dict[
            tuple[int, int], int
        ],  # gc_expected_ontarget: what the on-target model is fitted against
        dict[str, GcFit],  # the GC models, by population
    ]:
        """Extract fragments and motifs from a BAM in parallel.

        Returns a 10-tuple of (fragment_count, end_motifs, bp_motifs, gc_obs, end_motifs_on,
        bp_motifs_on, gc_obs_on, fragment_counts, gc_expected_on, gc_fits). ``gc_expected_on`` counts the
        fragments the targets could yield (each bin's midpoint length, inside the contig, clear of
        the blacklist), keyed as ``gc_obs_on``; empty without targets, without the BED, or when
        ``gc_correct`` is false and no model is to be fitted against them. Target
        regions match with or without a leading `chr`.

        ``gc_genome`` is the assembly's name, which the GC models carry. With it, a model is fitted for
        each population on the BED's lines (without a BED it is a ``ValueError``): ``gc_fits`` has
        ``off_target`` and, with targets, ``on_target``. The off-target one leaves out the regions of
        ``gc_mask`` too, and takes its expected counts from ``gc_expected``, a file of
        `gc.write_expected_counts`, when they are those of this run's territory and reference;
        else it counts them.

        ``output_fragments_path`` is written as Parquet beside the BED, row for line, with the rest
        of what is known of each fragment; without a BED it is a ``ValueError``. Its file metadata
        holds ``fragments_settings`` and this pass's own settings.

        ``fragment_counts``: ``fragments_on_missing_contig`` and ``gc_fetch_failed``, the fragments
        without GC; ``ends_restored``, the fragments written whose Marianas reads were trimmed at
        both ends and which are placed as before; ``end_motifs_from_reference``, the end motifs of
        such reads, whose letters are the reference's, but for those with an N; and how each fragment's two reads joined. The
        first four add up to ``fragment_count``: ``pairs_agree`` (the reads' outermost bases are the fragment written),
        ``pairs_disagree``, ``mate_absent`` and ``mate_rejected`` (no read 2 joined it, or the
        filters refuse it). ``first_absent`` and ``first_rejected`` say the same of read 1, for the
        fragments that are not written because a row comes from read 1.
        """
        ...

# ---------------------------------------------------------------------------
# krewlyzer._core.gc
# ---------------------------------------------------------------------------

class gc:
    @staticmethod
    def compute_and_write_gc_factors(
        observations: dict[tuple[int, int], int],
        expected: str | dict[tuple[int, int], int],
        output_path: str,
        output_format: str = "tsv",
        compress: bool = False,
    ) -> int:
        """Compute LOESS GC correction factors and write TSV/Parquet output.

        ``expected`` is what the model is fitted against: a GC reference file (the genome's, for
        the off-target model) or counts keyed as ``observations`` are (the targets', for the
        on-target one).

        Every format the call asks for is written, or none: when one fails (``"both"``), the
        tables it had already written are removed before the error is raised.

        Returns:
            Number of correction factor bins written (0, and no file, when nothing could be fitted).
        """
        ...

    @staticmethod
    def validate_gc_reference(gc_ref_path: str) -> int:
        """Load a GC reference exactly as the fit does and return its number of entries.

        Raises RuntimeError ("Failed to load GC reference: ...") when the fit could not read it.
        """
        ...

    @staticmethod
    def validate_factor_table(path: str) -> int:
        """Load a GC factor table exactly as consumers do (.parquet, .tsv.gz or .tsv; columns by
        name; strict) and return its row count. Raises ValueError when it cannot be loaded.
        """
        ...

    @staticmethod
    def generate_valid_regions(
        reference_path: str,
        exclude_regions_path: str,
        output_path: str,
        bin_size: int = 100000,
    ) -> int:
        """Generate valid region BED from reference FASTA.

        Args:
            reference_path: Path to indexed reference FASTA.
            exclude_regions_path: Path to exclude-regions BED (blacklist).
            output_path: Output path for the valid-regions BED.gz.
            bin_size: Bin size in bp (default: 100 000).

        Returns:
            Number of valid regions written.
        """
        ...

    @staticmethod
    def generate_ref_genome_gc(
        reference_path: str,
        valid_regions_path: str,
        output_path: str,
    ) -> int:
        """Generate reference genome GC content table (Parquet).

        Returns:
            Total fragment count processed.
        """
        ...

    @staticmethod
    def write_expected_counts(
        reference_path: str,
        genome: str,
        targets: Targets | None,
        excluded: Sequence[Blacklist],
        output_path: str,
    ) -> int:
        """Count the windows the off-target GC model is fitted on, by exact length and GC count, and
        save them as Parquet: those that touch no region of ``excluded`` and lie 20,000 bases or more
        from every target.

        Returns:
            How many windows there are, over every length.
        """
        ...

# ---------------------------------------------------------------------------
# krewlyzer._core.mfsd
# ---------------------------------------------------------------------------

class mfsd:
    @staticmethod
    def calculate_mfsd(
        bam_path: str,
        input_file: str,
        output_file: str,
        input_format: str,
        map_quality: int,
        min_frag_len: int,
        max_frag_len: int,
        output_distributions: bool,
        reference_path: str | None = None,
        correction_factors_path: str | None = None,
        correction_ontarget_path: str | None = None,
        targets: Targets | None = None,
        require_proper_pair: bool = False,
        duplex_mode: bool = False,
        silent: bool = False,
        min_baseq: int = 20,
        skip_duplicates: bool = True,
    ) -> None:
        """Compute mutant Fragment Size Distribution statistics from BAM + MAF/VCF.

        Each fragment's GC weight is its own population's factor at the fragment's GC, both from
        the fragment's span as extraction computes them: on-target (sharing a base with a target
        in ``targets``) from ``correction_ontarget_path``, any other from
        ``correction_factors_path``. A population without its table weighs 1.0, never the other's.
        """
        ...

    @staticmethod
    def count_variants(input_file: str, input_format: str) -> int:
        """How many variants mFSD would score in a VCF or MAF; raises on a file it cannot read."""
        ...

# ---------------------------------------------------------------------------
# krewlyzer._core.fsd
# ---------------------------------------------------------------------------

class fsd:
    @staticmethod
    def apply_pon_logratio(
        fsd_input_path: str,
        pon_parquet_path: str,
        output_path: str | None = None,
        baseline_table: str | None = None,
    ) -> int:
        """Apply PON log-ratio normalization to FSD TSV output.

        Returns:
            Number of arms processed.
        """
        ...

# ---------------------------------------------------------------------------
# krewlyzer._core.ocf
# ---------------------------------------------------------------------------

class ocf:
    @staticmethod
    def apply_pon_zscore(
        ocf_path: str,
        pon_parquet_path: str,
        output_path: str | None = None,
    ) -> int:
        """Apply PON z-score normalization to OCF TSV output.

        Returns:
            Number of tissue types processed.
        """
        ...

# ---------------------------------------------------------------------------
# krewlyzer._core.wps
# ---------------------------------------------------------------------------

class wps:
    @staticmethod
    def apply_pon_zscore(
        wps_parquet_path: str,
        pon_parquet_path: str,
        output_path: str,
        baseline_table: str = "wps_baseline",
        column: str = "wps_nuc",
    ) -> int:
        """Score a WPS Parquet table against the PON, writing an extended copy.

        Adds the per-position z vector `{column}_z` plus the derived shape
        columns; every input column is carried through untouched.

        `baseline_table` selects the vector baseline: "wps_baseline" for the
        main table, "wps_baseline_panel" for the panel one (the anchors near a target).

        `output_path` is required and is written only when the PON carries a
        matching baseline -- a return of 0 means nothing was written, so the
        caller keeps the raw table rather than a truncated one.

        Returns:
            Number of anchors scored.
        """
        ...

# ---------------------------------------------------------------------------
# krewlyzer._core.region_entropy
# ---------------------------------------------------------------------------

class region_entropy:
    @staticmethod
    def run_region_entropy(
        bed_path: str,
        region_path: str,
        output_path: str,
        gc_offtarget_path: str | None = None,
        gc_ontarget_path: str | None = None,
        targets: Targets | None = None,
        silent: bool = False,
    ) -> tuple[int, int]:
        """Compute per-label entropy from a fragment BED file, one population per table.

        WGS: every fragment in the main table. Panel (``targets``): off-target
        fragments at every site in the main table, on-target fragments at the sites a target
        overlaps in the ``.ontarget`` table. A table with no row is not written.

        Returns:
            (labels in the main table, labels in the .ontarget table); 0 for a table not written
        """
        ...

    @staticmethod
    def apply_pon_zscore(
        entropy_path: str,
        pon_parquet_path: str,
        output_path: str,
        baseline_table: str = "entropy_baseline",
    ) -> int:
        """Apply PON z-score normalization to region entropy output.

        Returns:
            Number of regions processed.
        """
        ...

# ---------------------------------------------------------------------------
# krewlyzer._core.region_mds
# ---------------------------------------------------------------------------

class region_mds:
    @staticmethod
    def run_region_mds(
        bam_path: str,
        fasta_path: str,
        gene_bed_path: str,
        output_exon_path: str,
        output_gene_path: str,
        e1_only: bool,
        mapq: int,
        min_len: int,
        max_len: int,
        silent: bool,
        targets: Targets | None = None,
    ) -> tuple[int, int]:
        """Compute per-region Motif Diversity Score. With ``targets`` (a panel
        run), only fragments that share a base with a target are counted.

        Returns:
            (n_exon_regions, n_gene_regions)
        """
        ...

# ---------------------------------------------------------------------------
# krewlyzer._core.pon_builder
# ---------------------------------------------------------------------------

class pon_builder:
    @staticmethod
    def compute_gc_bias_model(
        all_gc_data: list[Any],
    ) -> Any:
        """Compute GC bias model from cohort GC observation data.

        Returns:
            Dict with GC model parameters.

        Raises:
            ValueError: A sample without its gc, short, intermediate and long curves, or with no
                gc values.
        """
        ...

    @staticmethod
    def compute_fsd_baseline(
        fsd_paths: list[str],
    ) -> Any:
        """Compute FSD arm-length baseline from a cohort of FSD TSV files.

        Returns:
            Dict with per-arm mean/std baseline values.

        Raises:
            OSError: A file that cannot be opened or read, named.
            ValueError: A file that is empty or has no size-bin columns, named.
        """
        ...

    @staticmethod
    def compute_wps_baseline(
        wps_paths: list[str],
    ) -> Any:
        """Compute WPS region baseline from a cohort of WPS Parquet files.

        Returns:
            Dict with per-region mean/std baseline values.

        Raises:
            OSError: A file that cannot be opened or read, named.
            ValueError: A file without a text region_id (or group_id) column, named.
        """
        ...

    @staticmethod
    def compute_region_mds_baseline(
        mds_paths: list[str],
    ) -> Any:
        """Compute region MDS baseline from a cohort of MDS output files.

        Returns:
            Dict with per-gene mean/std baseline values.

        Raises:
            OSError: A file that cannot be opened or read, named.
            ValueError: A file that is empty or has no gene or mds_mean column, named.
        """
        ...

# ---------------------------------------------------------------------------
# krewlyzer._core.uxm
# ---------------------------------------------------------------------------

class uxm:
    @staticmethod
    def calculate_uxm(
        bam_path: str,
        marker_path: str,
        output_file: str,
        map_quality: int,
        min_cpg: int,
        methy_threshold: float,
        unmethy_threshold: float,
        silent: bool = False,
    ) -> None:
        """Write UXM's table (`region total U X M`) for a bisulfite BAM's marker regions.

        Raises `OSError` when the BAM or its index cannot be read and `ValueError` when the
        markers are malformed or no marker has a classified read; it then writes nothing.
        """
        ...

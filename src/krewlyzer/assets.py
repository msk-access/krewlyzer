"""
Asset Manager for Krewlyzer.

Provides discovery and resolution of bundled data assets (BED files, PON models,
GC references) based on genome build (hg19/hg38) and assay type (xs1, xs2).

Architecture:
    data/{Category}/{Genome}/{Filename}

Example:
    >>> assets = AssetManager("hg19")
    >>> path = assets.wps_anchors  # Returns bundled WPS anchors for hg19
"""

from pathlib import Path
from enum import Enum
from typing import Callable, Dict, List, Optional, Tuple
import logging
import os

from . import __version__

logger = logging.getLogger("krewlyzer.assets")


class Genome(str, Enum):
    HG19 = "hg19"
    GRCH37 = "GRCh37"
    HG38 = "hg38"
    GRCH38 = "GRCh38"


#: Each version has a clone of its own: updated in place, one can keep earlier files with no error,
#: as `git checkout` exits 0 when it could not replace a file.
_CLONE_DIR = f"~/.krewlyzer-data-{__version__}"
_CLONE_HINT = (
    f"Clone data with: git clone --depth 1 --branch {__version__} "
    f"https://github.com/msk-access/krewlyzer.git {_CLONE_DIR} && "
    f"cd {_CLONE_DIR} && git lfs pull && "
    'export KREWLYZER_DATA_DIR="$PWD/src/krewlyzer/data"'
)

#: Which data this code reads: the sha256 of the bundled files' sha256 list. `data/DIGEST` holds
#: the same, so a data folder says whose data it is. A test recomputes it and names the new value
#: after a data file changes.
DATA_DIGEST = "bdf7783a535b42ff2f352b0af8ead9d7e159001f971ad8924f3baa001ba38442"


class DataDirError(Exception):
    """`KREWLYZER_DATA_DIR` names something this version cannot read its data from. The CLI
    reports it, for every command that reads bundled data. Not a ValueError: the commands catch
    those from their own inputs, and would report this one each in its own way."""


def bundled_data_dir() -> Path:
    """The directory bundled data is read from.

    ``KREWLYZER_DATA_DIR`` wins; otherwise the copy inside the installed
    package. That order is the documented contract for pip installs -- the
    wheel excludes ``data/`` to stay under PyPI's 100 MB limit, so the env var
    is how those users point at a separate clone (README, "pip + Data Clone").

    It used to live only in ``AssetManager``, and the two other resolvers in
    the codebase each grew their own version without it: ``core/gene_bed.py``
    and ``build_gc_reference.py`` both went straight to a path relative to
    their own ``__file__``. Both now consult it for ``KREWLYZER_DATA_DIR``;
    with the variable unset, ``gene_bed`` still finds the package's copy
    through ``importlib.resources``. The result was a
    partial contract -- with the env var set, AssetManager assets resolved and
    bundled gene BEDs came back ``None``, silently, from a debug-level log.
    Nothing caught it because the tests that would have were skipped in CI for
    the very same reason: no data in the installed package.

    The package's own folder is returned whether or not it is there: a pip
    install has none (the wheel leaves ``data/`` out), and a command given
    every input explicitly needs nothing from it. A lookup that does need it
    says so: ``AssetManager.missing_data_reason`` is what the resolvers report.

    Raises:
        DataDirError: if KREWLYZER_DATA_DIR is set to something that is not a
            directory, or to one that does not hold this version's data. Set and
            wrong is a mistake worth reporting; unset is a supported default. The
            package's own folder is not compared: it comes with the code.
    """
    env_data_dir = os.environ.get("KREWLYZER_DATA_DIR")
    if not env_data_dir:
        return Path(__file__).parent / "data"

    base_path = Path(env_data_dir).expanduser()
    if not base_path.exists():
        raise DataDirError(
            f"KREWLYZER_DATA_DIR does not exist: {env_data_dir}\n{_CLONE_HINT}"
        )
    if not base_path.is_dir():
        raise DataDirError(
            f"KREWLYZER_DATA_DIR is not a directory: {env_data_dir}\n{_CLONE_HINT}"
        )
    # The clone is not upgraded with the package. Its earlier targets, PONs or regions would be
    # used under this version's name.
    try:
        digest = (base_path / "DIGEST").read_bytes()
    except FileNotFoundError:
        digest = b""
    except OSError as error:
        raise DataDirError(
            f"KREWLYZER_DATA_DIR: its DIGEST cannot be read ({type(error).__name__}): "
            f"{env_data_dir}"
        ) from error
    if digest.strip() != DATA_DIGEST.encode():
        raise DataDirError(
            f"KREWLYZER_DATA_DIR holds the data of another krewlyzer version: {env_data_dir}\n"
            f"This is krewlyzer {__version__}. A build from a commit needs the data of that commit. "
            "For a release, clone its data beside the earlier clone, and change KREWLYZER_DATA_DIR "
            "wherever you set it.\n"
            f"{_CLONE_HINT}"
        )
    logger.info(f"Using external data directory: {base_path}")
    return base_path


_LFS_POINTER_PREFIX = b"version https://git-lfs.github.com/spec/v1"


def is_lfs_pointer(path: Path) -> bool:
    """True for a Git LFS pointer: what a bundled file is in a clone that skipped
    ``git lfs pull``. It exists, so an existence check passes it, and it is not the data.
    """
    path = Path(path)
    if not path.is_file():
        return False
    with path.open("rb") as handle:
        return handle.read(len(_LFS_POINTER_PREFIX)) == _LFS_POINTER_PREFIX


def genome_build(genome: str) -> str:
    """The build a genome name means: ``hg19`` and ``GRCh37`` are one build, as are ``hg38`` and
    ``GRCh38``. Raises ValueError for anything else."""
    name = genome.lower()
    if name in ("hg19", "grch37"):
        return "GRCh37"
    if name in ("hg38", "grch38"):
        return "GRCh38"
    raise ValueError(
        f"Unsupported genome: {genome}. Must be hg19/GRCh37 or hg38/GRCh38."
    )


#: (genome, assay) with a list of the off-target repeats the assay's probes also capture.
GC_MASKED = (("GRCh37", "xs1"), ("GRCh37", "xs2"))


class AssetManager:
    """
    Manages access to bundled data assets for specific genomes.
    Resolves paths based on reorganization: data/{Category}/{Genome}/{Filename}
    """

    def __init__(self, genome: str):
        self.raw_genome = genome
        self.genome_dir = genome_build(genome)
        self.file_prefix = {"GRCh37": "hg19", "GRCh38": "hg38"}[self.genome_dir]

        # KREWLYZER_DATA_DIR first, then the bundled copy. One rule, shared
        # with the other resolvers -- see bundled_data_dir above.
        self.base_path = bundled_data_dir()

    def missing_data_reason(self) -> Optional[str]:
        """Why no bundled asset can be found here, if the data folder itself is absent.

        Not raised on construction: a command given every input explicitly needs
        nothing bundled. Said by whichever lookup does need it, so the error
        names the folder rather than only the one file it could not find.
        """
        if self.base_path.is_dir():
            return None
        return (
            f"there is no data folder at {self.base_path}: a pip install carries none "
            f"(the wheel leaves data/ out, for PyPI's 100 MB limit). Point "
            f"KREWLYZER_DATA_DIR at a data clone. {_CLONE_HINT}"
        )

    def _get_path(self, category_dir: str, filename: str) -> Path:
        path = self.base_path / category_dir / self.genome_dir / filename
        return path

    @property
    def arms(self) -> Path:
        """Chromosome arms BED"""
        return self._get_path("ChromosomeArms", f"{self.file_prefix}.arms.bed.gz")

    @property
    def valid_regions(self) -> Path:
        """Valid regions BED for GC correction (generated)"""
        return self._get_path("gc", f"valid_regions_{self.file_prefix}.bed.gz")

    @property
    def gc_reference(self) -> Path:
        """GC reference Parquet for GC correction"""
        return self._get_path("gc", f"ref_genome_GC_{self.file_prefix}.parquet")

    @property
    def not_unique(self) -> Path:
        """The places a 100-base read cannot be placed uniquely in (`scripts/build_not_unique.py`)"""
        return self._get_path("gc", f"{self.file_prefix}.not_unique.bed.gz")

    def gc_mask(self, assay: Optional[str]) -> Optional[Path]:
        """The off-target repeats the assay's probes also capture; None when no list was made for it"""
        if (self.genome_dir, assay) not in GC_MASKED:
            return None
        return self._get_path("gc", f"{assay}.gc_mask.bed.gz")

    def gc_expected(self, assay: str) -> Path:
        """Where the off-target model's expected counts for the assay (or ``wgs``) are saved, if they are"""
        return self._get_path("gc", f"{self.file_prefix}.{assay}.gc_expected.parquet")

    @property
    def bins_100kb(self) -> Path:
        """100kb fixed windows BED"""
        return self._get_path(
            "ChromosomeBins", f"{self.file_prefix}_window_100kb.bed.gz"
        )

    @property
    def exclude_regions(self) -> Path:
        """Blacklist/exclude regions BED"""
        return self._get_path(
            "exclude-regions", f"{self.file_prefix}-blacklist.v2.bed.gz"
        )

    @property
    def ocf_regions(self) -> Path:
        """Open Chromatin Regions BED (currently hg19/GRCh37 only)"""
        return self._get_path("OpenChromatinRegion", "7specificTissue.all.OC.bed.gz")

    @property
    def ocf_available(self) -> bool:
        """Check if OCF regions are available for this genome"""
        return self.ocf_regions.exists()

    @property
    def tfbs_regions(self) -> Path:
        """GTRD Top 5k TFBS metaclusters for size entropy analysis"""
        filename = f"Homo_sapiens_meta_clusters_{self.file_prefix}_midpoint_top5k_sorted.bed.gz"
        return self._get_path("TFBS", filename)

    @property
    def atac_regions(self) -> Path:
        """TCGA ATAC-seq cancer peak atlas for size entropy analysis"""
        filename = f"TCGA_ATAC_peak.{self.file_prefix}.bed.gz"
        return self._get_path("ATAC", filename)

    @property
    def wps_anchors(self) -> Path:
        """WPS anchors BED.GZ (merged TSS+CTCF) for dual-stream chromatin profiling"""
        return self._get_path("WpsAnchors", f"{self.file_prefix}.wps_anchors.bed.gz")

    @property
    def wps_background(self) -> Path:
        """WPS background BED.GZ (full-length Alu elements) for global stacking"""
        return self._get_path(
            "WpsBackground", f"{self.file_prefix}.alu_consensus.bed.gz"
        )

    @property
    def methylation_markers(self) -> Path:
        """Methylation markers BED for UXM analysis (Atlas U250 markers)"""
        return self._get_path("MethMark", f"Markers.U250.{self.file_prefix}.bed.gz")

    # =========================================================================
    # Assay-aware asset resolution (for MSK-ACCESS panels)
    # =========================================================================

    def get_gene_bed(self, assay: str) -> Path:
        """
        Get bundled gene BED file for a specific assay.

        Args:
            assay: Assay code (xs1, xs2, wgs)

        Returns:
            Path to gene BED file

        Raises:
            FileNotFoundError: If the asset doesn't exist
        """
        path = self._get_path("genes", f"{assay}.genes.bed.gz")
        if not path.exists():
            raise FileNotFoundError(f"Gene BED not found for assay '{assay}': {path}")
        return path

    @property
    def wgs_gene_bed(self) -> Path:
        """
        Get bundled WGS gene BED file (UCSC canonical exons).
        Falls back to wgs.genes.bed.gz in the genes directory.
        """
        return self._get_path("genes", "wgs.genes.bed.gz")

    @property
    def wgs_gene_bed_available(self) -> bool:
        """Check if WGS gene BED is available for this genome."""
        return self.wgs_gene_bed.exists()

    def get_gene_bed_for_mode(self, assay: Optional[str] = None) -> Optional[Path]:
        """
        Get gene BED file for the appropriate mode (panel or WGS).

        Args:
            assay: Optional assay code (xs1, xs2). If None, returns WGS gene BED.

        Returns:
            Path to gene BED file, or None if not available
        """
        if assay:
            try:
                return self.get_gene_bed(assay)
            except FileNotFoundError:
                logger.warning(f"Gene BED not found for assay '{assay}'")
                return None
        else:
            # WGS mode: use canonical exons
            if self.wgs_gene_bed_available:
                return self.wgs_gene_bed
            logger.warning(f"WGS gene BED not available for {self.genome_dir}")
            return None

    def get_target_bed(self, assay: str) -> Path:
        """
        Get bundled target regions BED for a specific assay.

        Args:
            assay: Assay code (xs1, xs2)

        Returns:
            Path to target BED file (supports .bed.gz and .bed)
        """
        # Try .bed.gz first, then .bed
        path_gz = self._get_path("targets", f"{assay}.targets.bed.gz")
        path = self._get_path("targets", f"{assay}.targets.bed")
        for candidate in (path_gz, path):
            if candidate.exists():
                if is_lfs_pointer(candidate):
                    raise FileNotFoundError(
                        f"{candidate} is a Git LFS pointer, not the targets: run "
                        f"`git lfs pull` in the data clone"
                    )
                return candidate

        reason = self.missing_data_reason()
        raise FileNotFoundError(
            f"Target BED not found for assay '{assay}': tried {path_gz} and {path}"
            + (f"; {reason}" if reason else "")
        )

    def get_pon(self, assay: str, variant: str = "all_unique") -> Path:
        """
        Get bundled PON model for a specific assay and variant.

        Searches in order:
        1. Subdirectory: pon/{genome}/{variant}/{assay}.{variant}.pon.parquet
        2. Flat variant: pon/{genome}/{assay}.{variant}.pon.parquet
        3. Legacy: pon/{genome}/{assay}.pon.parquet

        Args:
            assay: Assay code (xs1, xs2, wgs)
            variant: PON variant to use:
                - "all_unique": All unique molecules (default) - includes duplex, simplex, singletons
                - "duplex": Duplex consensus reads only - highest accuracy, lower coverage

        Returns:
            Path to PON parquet file

        Raises:
            FileNotFoundError: If no bundled PON exists for the assay/variant
        """
        # Priority 1: Subdirectory structure (new standard)
        # e.g., pon/GRCh37/all_unique/xs1.all_unique.pon.parquet
        subdir_path = (
            self.base_path
            / "pon"
            / self.genome_dir
            / variant
            / f"{assay}.{variant}.pon.parquet"
        )
        if subdir_path.exists():
            logger.debug(f"PON resolved from subdirectory: {subdir_path}")
            return subdir_path

        # Priority 2: Flat structure with variant suffix
        # e.g., pon/GRCh37/xs2.all_unique.pon.parquet
        flat_variant_path = self._get_path("pon", f"{assay}.{variant}.pon.parquet")
        if flat_variant_path.exists():
            logger.debug(f"PON resolved from flat path: {flat_variant_path}")
            return flat_variant_path

        # Priority 3: Legacy naming (no variant suffix)
        # e.g., pon/GRCh37/xs2.pon.parquet
        legacy_path = self._get_path("pon", f"{assay}.pon.parquet")
        if legacy_path.exists():
            logger.warning(f"Using legacy PON (no variant suffix): {legacy_path}")
            return legacy_path

        raise FileNotFoundError(
            f"PON not found for assay='{assay}', variant='{variant}'. "
            f"Searched: {subdir_path}, {flat_variant_path}, {legacy_path}"
        )

    def list_available_assays(self) -> list:
        """List all available assays based on bundled gene BED files."""
        genes_dir = self.base_path / "genes" / self.genome_dir
        if not genes_dir.exists():
            return []
        return [
            p.stem.replace(".genes.bed", "").replace(".genes", "")
            for p in genes_dir.glob("*.genes.bed.gz")
        ]

    def resolve(self, asset_name: str) -> Path:
        """
        Resolve an asset by name and validate it exists.

        Args:
            asset_name: Name of the asset (e.g., 'bins_100kb', 'gc_reference', 'valid_regions')

        Returns:
            Path to the asset

        Raises:
            FileNotFoundError: If the asset doesn't exist
            ValueError: If the asset name is unknown
        """
        asset_map = {
            "arms": self.arms,
            "valid_regions": self.valid_regions,
            "gc_reference": self.gc_reference,
            "bins_100kb": self.bins_100kb,
            "exclude_regions": self.exclude_regions,
            "ocf_regions": self.ocf_regions,
            "methylation_markers": self.methylation_markers,
            "wps_anchors": self.wps_anchors,
            "wps_background": self.wps_background,
            "tfbs_regions": self.tfbs_regions,
            "atac_regions": self.atac_regions,
        }

        if asset_name not in asset_map:
            raise ValueError(
                f"Unknown asset: {asset_name}. Available: {list(asset_map.keys())}"
            )

        path = asset_map[asset_name]
        if not path.exists():
            raise FileNotFoundError(f"Asset '{asset_name}' not found at: {path}")

        return path

    def check_exists(self, path: Path, description: str) -> bool:
        if not path.exists():
            logger.warning(f"Missing bundled asset for {description}: {path}")
            return False
        return True

    def validate(self, assay: Optional[str] = None) -> dict:
        """
        Validate bundled asset file formats.

        Validates that bundled data files match expected schemas.
        Use this to catch issues if someone modifies the data files.

        Args:
            assay: Optional assay code to also validate assay-specific assets

        Returns:
            Dict mapping asset name to validation result (True/False)

        Raises:
            ValueError: If any bundled file has invalid format (with details)
        """
        from krewlyzer import _core

        from .core.asset_validation import FileSchema, validate_file

        results: Dict[str, Optional[bool]] = {}

        # Define asset-to-schema mapping for bundled files
        genome_assets = [
            ("arms", self.arms, FileSchema.ARMS_BED),
            ("bins_100kb", self.bins_100kb, FileSchema.BED3),
            ("wps_anchors", self.wps_anchors, FileSchema.WPS_ANCHORS),
            ("wps_background", self.wps_background, FileSchema.WPS_ANCHORS),
            ("ocf_regions", self.ocf_regions, FileSchema.REGION_BED),
            ("tfbs_regions", self.tfbs_regions, FileSchema.REGION_BED),
            ("atac_regions", self.atac_regions, FileSchema.REGION_BED),
        ]

        logger.info(f"Validating bundled assets for genome: {self.genome_dir}")

        for name, path, schema in genome_assets:
            if path.exists():
                try:
                    validate_file(path, schema)
                    results[name] = True
                except ValueError as e:
                    logger.error(f"Bundled asset validation failed: {name}")
                    raise ValueError(f"Bundled asset '{name}' has invalid format: {e}")
            else:
                results[name] = None  # Not available

        # Validate assay-specific assets if requested. The getters refuse a file the assay
        # does not have; one it has that fails its check is an error, as the genome's are. It
        # was recorded as not available, so a malformed bundled targets file passed.
        if assay:
            assay_checks: List[Tuple[str, Path, Callable[[Path], object]]] = [
                (
                    f"gene_bed_{assay}",
                    self.get_gene_bed(assay),
                    lambda p: validate_file(p, FileSchema.GENE_BED),
                ),
                (
                    f"target_bed_{assay}",
                    self.get_target_bed(assay),
                    _core.Targets.read,
                ),
            ]

            for name, path, check in assay_checks:
                try:
                    check(path)
                except ValueError as e:
                    logger.error(f"Bundled asset validation failed: {name}")
                    raise ValueError(
                        f"Bundled asset '{name}' has invalid format: {e}"
                    ) from e
                results[name] = True

        passed = sum(1 for v in results.values() if v is True)
        skipped = sum(1 for v in results.values() if v is None)
        logger.info(f"Validation complete: {passed} passed, {skipped} not available")

        return results

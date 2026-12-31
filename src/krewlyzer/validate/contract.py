"""The output contract krewlyzer owes its consumers.

This is a *declaration*, not a reimplementation of the writers: it records what
a finished output directory must look like so that a downstream reader can rely
on it. The immediate consumer is ``kreview``, which reads **parquet only** and
resolves each sample as ``{results_dir}/{sample_id}/{sample_id}{suffix}``.

Two properties of that consumer shape this file:

1. ``.metadata.parquet`` is a completion marker. A sample without it is dropped
   from the cohort silently -- not warned about, not errored on.
2. Every reader entry point swallows exceptions and yields an empty feature
   dict, so a malformed table degrades to missing columns rather than a crash.

Both mean a defect travels all the way to a model fit without anyone seeing it.
The contract therefore has to be asserted here, upstream, or not at all.

A wrong value is a defect whoever reads it, so a table kreview does not read
gets column rules too (UXM, which ``features.json`` reads). What kreview reads
decides only how an absent table is reported (``TableRule.consumed``).

A column that never varies is a failure, not a pass. Four of the five
``WPS_background`` metrics were structurally constant across an entire
production cohort while passing every schema check that existed, which is the
reason ``vary`` is a required part of a column's declaration and
``Vary.NEVER`` costs you a written justification.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import Any, Dict, Optional, Tuple


class Vary(str, Enum):
    """How a column must change to be considered informative."""

    CROSS = "cross"  # must differ between samples
    WITHIN = "within"  # must differ between rows of one sample
    BOTH = "both"
    NEVER = "never"  # legitimately constant -- requires constant_reason


class Kind(str, Enum):
    """Loose type expectation. Deliberately coarse: pandas and pyarrow disagree
    about int64 vs float64 often enough that pinning exact dtypes produces
    false failures without catching real ones."""

    NUMERIC = "numeric"
    STRING = "string"
    LIST = "list"


@dataclass(frozen=True)
class ColumnRule:
    name: str
    kind: Kind = Kind.NUMERIC
    vary: Vary = Vary.CROSS
    required: bool = True
    constant_reason: Optional[str] = None
    #: Required only when the sample was actually scored against a PON.
    #:
    #: A `--skip-pon` run, a run with no PON, and a run whose PON the version
    #: guard refused are all legitimately unscored, so these columns cannot be
    #: required unconditionally -- and leaving them undeclared was the other
    #: extreme: PON scoring could vanish entirely and the gate would pass.
    #: `{sample}.metadata.pon_applied` is what tells the two apart.
    requires_pon: bool = False
    #: Why this column is expected to be mostly NaN. A column empty almost
    #: everywhere gives every sample the same all-NaN fingerprint, which the
    #: degeneracy gate would read as "identical in every sample". Declaring
    #: the emptiness -- in writing, like `constant_reason` -- makes the gate
    #: judge the column only on samples that have values, and report a SKIP
    #: quoting this reason, never a pass, when none do.
    sparse_reason: Optional[str] = None
    #: The emptiness `sparse_reason` gives is that no PON scored the sample. One whose record
    #: says a PON did (`pon_applied`) and is still empty is judged as any other column: its
    #: scoring is missing, not absent by design.
    sparse_only_unscored: bool = False
    #: Required only when `{sample}.metadata` records this stage (`COLUMN_STAGES`) as `ran`.
    #:
    #: For a column another stage adds to the table: `mds_z` is written only when the PON has
    #: an MDS baseline, which a BED-built PON does not, so `requires_pon` would be a false
    #: ERROR -- and leaving it undeclared let a failed z-score pass. A directory without the
    #: record (an older build) does not require it.
    requires_stage: Optional[str] = None

    def __post_init__(self) -> None:
        # The whole point of the gate. Silencing a degeneracy finding must cost
        # you a sentence explaining why the constant is correct, so that the
        # next person can judge whether it still is.
        if self.vary is Vary.NEVER and not self.constant_reason:
            raise ValueError(
                f"{self.name}: vary=NEVER requires constant_reason explaining "
                "why a constant value is correct for this column"
            )


@dataclass(frozen=True)
class Rows:
    """Row-count expectation."""

    exactly: Optional[int] = None
    at_least: Optional[int] = None

    def check(self, n: int) -> Optional[str]:
        if self.exactly is not None and n != self.exactly:
            return f"expected exactly {self.exactly} row(s), found {n}"
        if self.at_least is not None and n < self.at_least:
            return f"expected at least {self.at_least} row(s), found {n}"
        return None


@dataclass(frozen=True)
class TableRule:
    suffix: str
    columns: Tuple[ColumnRule, ...]
    rows: Rows = field(default_factory=lambda: Rows(at_least=1))
    checks: Tuple[str, ...] = ()  # names resolved in checks.py
    scan_rows: Optional[int] = None
    """Rows the domain checks need. ``None`` means all of them.

    Set it wherever reading the whole table is disproportionate: WPS carries
    200-float vectors over ~15k anchors and is ~120 MB per sample, but its only
    check inspects the first row, and fingerprinting for degeneracy needs a
    bounded slice rather than the lot. At cohort scale (>14k samples) the
    difference is hours of I/O.
    """
    consumed: bool = True
    """Whether a missing table is a fault. It sets the severity of `ABSENT`, `STAGE.FAILED` and a
    table left from another run (`STAGE.STALE_TABLE`, `STAGE.UNEXPECTED_TABLE`): ERROR if so, else
    WARN. It also decides whether `STAGE.UNAVAILABLE` is reported and whether a stage not run
    explains an absence. True for every table kreview reads, and for the two OCF `.sync` tables it
    does not, written with the summaries it reads. Its values are checked either way."""

    @property
    def family(self) -> str:
        return self.suffix.lstrip(".")


# --------------------------------------------------------------------------
# Shorthand constructors -- the contract below is long enough that spelling
# out ColumnRule(...) for every entry buries the interesting fields.
# --------------------------------------------------------------------------


def metric(name: str, vary: Vary = Vary.CROSS) -> ColumnRule:
    return ColumnRule(name, Kind.NUMERIC, vary)


def pon_metric(
    name: str, kind: Kind = Kind.NUMERIC, vary: Vary = Vary.CROSS
) -> ColumnRule:
    """A column that exists only when a PON was applied, and must exist then."""
    return ColumnRule(name, kind, vary, requires_pon=True)


def label(name: str, reason: str) -> ColumnRule:
    """A key/identifier column. Constant-ness is expected, so it needs a why."""
    return ColumnRule(name, Kind.STRING, Vary.NEVER, constant_reason=reason)


_ID = "identifier column; its values are the join key, not a measurement"
_TISSUE = "fixed tissue/label vocabulary from the bundled atlas"
_ASSET_ANNOTATION = (
    "copied from the gene BED asset rather than measured from the sample, "
    "so it is identical across every sample by construction"
)

_OCF_COLS: Tuple[ColumnRule, ...] = (
    label("tissue", _TISSUE),
    metric("OCF", Vary.BOTH),
    pon_metric("ocf_z", vary=Vary.BOTH),
)

#: Per-position orientation counts around each tissue's open-chromatin regions.
#: The summary table is a reduction of these.
_OCF_SYNC_COLS: Tuple[ColumnRule, ...] = (
    label("tissue", _TISSUE),
    ColumnRule(
        "position",
        Kind.NUMERIC,
        Vary.NEVER,
        constant_reason=(
            "the offset grid around the region centre, identical in every "
            "sample by construction"
        ),
    ),
    metric("left_count", Vary.BOTH),
    metric("left_norm", Vary.BOTH),
    metric("right_count", Vary.BOTH),
    metric("right_norm", Vary.BOTH),
)

_ENTROPY_COLS = (
    label("label", _TISSUE),
    metric("count"),
    metric("mean_size"),
    metric("entropy"),
    ColumnRule(
        "z_score",
        Kind.NUMERIC,
        Vary.CROSS,
        sparse_reason=(
            "NaN without a PON, and for a label its baseline lacks (`region_entropy_processor`): "
            "an unscored cohort has no value to compare"
        ),
        sparse_only_unscored=True,
    ),
)

_MOTIF_COLS = (
    label("Motif", "the 256 4-mers are a fixed alphabet"),
    metric("Frequency", Vary.BOTH),
)

# Six channels, matching the genome-bin bands exactly. `ultra_long_ratio` is
# the newest; before it, the gene path's `long` absorbed everything over 400bp
# and the remaining five summed to 1, which hid the fact that the gene bands
# had drifted away from the genome bands entirely.
_FSC_RATIOS = (
    metric("ultra_short_ratio", Vary.BOTH),
    metric("core_short_ratio", Vary.BOTH),
    metric("mono_nucl_ratio", Vary.BOTH),
    metric("di_nucl_ratio", Vary.BOTH),
    metric("long_ratio", Vary.BOTH),
    metric("ultra_long_ratio", Vary.BOTH),
)

_FSR_COLS = (
    label("region", _ID),
    metric("total_count", Vary.BOTH),
    metric("short_long_ratio", Vary.BOTH),
    metric("short_long_log2", Vary.BOTH),
    metric("short_frac", Vary.BOTH),
    metric("long_frac", Vary.BOTH),
)

# All four are per-position vectors over the anchor window, not scalars --
# consumers reduce them with list_avg/list_max.
_WPS_COLS = (
    label("region_type", "fixed anchor vocabulary (TSS, CTCF)"),
    ColumnRule("wps_nuc", Kind.LIST, Vary.BOTH),
    ColumnRule("wps_tf", Kind.LIST, Vary.BOTH),
    ColumnRule("prot_frac_nuc", Kind.LIST, Vary.BOTH),
    ColumnRule(
        "prot_frac_tf",
        Kind.LIST,
        Vary.BOTH,
        sparse_reason=(
            "NaN wherever no TF-length (35-80 bp) fragment reaches the bin, and on "
            "panel data almost none reach the WPS anchors: on an XS2 sample, "
            "~99.5% of bins are NaN"
        ),
    ),
)

#: What FSD PON scoring produces, by fixed name. The 67 per-bin `{bin}_logR`
#: columns are named from the bins themselves, so they stay with the
#: `fsd_only_size_bins` domain check rather than being enumerated here --
#: `pon_stability` is the one fixed name, and its presence is what says the
#: log-ratios were computed at all.
_FSD_PON_COLS: Tuple[ColumnRule, ...] = (
    # WITHIN, not BOTH. `pon_stability` is computed from the PON's sigma alone
    # -- no sample value enters it -- so every sample scored against one model
    # gets the same 41 numbers. Requiring cross-sample variation would fail any
    # cohort built the normal way. It must still vary *down the rows*: that is
    # the check that caught the old unnormalised formula writing 0.000000 for
    # every arm.
    pon_metric("pon_stability", vary=Vary.WITHIN),
)

#: What WPS PON scoring produces. Undeclared until 0.9.0, which meant the gate
#: could not tell a scored run from one where the scoring silently vanished --
#: and it did vanish, twice, in this release alone: once to a `.WPS.tsv` nobody
#: reads and once to `{sample}.parquet` after `with_suffix` ate the `.WPS`.
#: Both shipped a raw `.WPS.parquet` that passed every check.
_WPS_PON_COLS: Tuple[ColumnRule, ...] = (
    pon_metric("wps_nuc_z", Kind.LIST, Vary.BOTH),
    pon_metric("wps_log_amplitude"),
    pon_metric("wps_log_amplitude_z"),
    pon_metric("wps_shape_corr"),
    pon_metric("wps_shape_corr_z"),
    pon_metric("wps_phase_shift_bp"),
    # The boundary flag (invariant #3). Legitimately constant when no anchor in
    # the sample hit the +/-30 search edge, which is the healthy case.
    ColumnRule(
        "wps_phase_at_search_limit",
        # NUMERIC, as `nrl_at_band_limit` is: pandas reports a bool column as a
        # numeric dtype, and the contract's kinds are deliberately coarse.
        Kind.NUMERIC,
        Vary.NEVER,
        constant_reason=(
            "all-False is the healthy expectation -- it means no anchor's phase "
            "search ended on its own window edge"
        ),
        requires_pon=True,
    ),
)


def _of_each_read(name: str, **rule: Any) -> Tuple[ColumnRule, ColumnRule]:
    """A column of the left read and the same of the right one."""
    return ColumnRule(f"{name}_left", **rule), ColumnRule(f"{name}_right", **rule)


#: A row for each line of the fragment BED (`fragments.rs`), so tens of millions: read in part.
FRAGMENTS_TABLE = ".fragments.parquet"

#: The GC models an extraction fitted, one for each population of the BED's fragments. Parquet
#: whatever `--output-format` says: what a model was fitted against is in the file's metadata, which
#: a TSV has not.
GC_MODEL_TABLES = {
    "off_target": ".gc_model.parquet",
    "on_target": ".gc_model.ontarget.parquet",
}

_INWARD = "nearly every pair points inwards: left read forward, right read reverse"
_SOFT_CLIP = "0 from an aligner that aligns whole reads, as Bowtie 2 does by default"
_HARD_CLIP = "0 unless a tool hard-clipped primary reads, as fgbio's ClipBam does"
_FAMILY = "only Marianas read names and fgbio tags hold it"
_FGBIO = "only fgbio tags hold it"
_TAG = "an aligner may not write the tag"
_QUALITY = "a BAM may hold no base qualities (`*` in SAM)"

_FRAGMENTS_COLS: Tuple[ColumnRule, ...] = (
    label("chrom", "the first rows, which are what is checked, lie on one contig"),
    metric("start"),
    metric("end"),
    ColumnRule("joined", Kind.STRING),
    metric("outer_start_shift"),
    metric("outer_end_shift"),
    metric("r1_is_left"),
    ColumnRule(
        "proper_pair",
        vary=Vary.NEVER,
        constant_reason="Marianas BAMs never set it, and fgbio's do on nearly every pair",
    ),
    ColumnRule(
        "is_duplicate",
        vary=Vary.NEVER,
        constant_reason="duplicates are skipped unless a run asks for them",
    ),
    ColumnRule(
        "has_supplementary",
        vary=Vary.NEVER,
        constant_reason="an aligner may split no read",
    ),
    metric("left_span"),
    metric("right_span"),
    ColumnRule("left_reverse", vary=Vary.NEVER, constant_reason=_INWARD),
    ColumnRule("right_reverse", vary=Vary.NEVER, constant_reason=_INWARD),
    *_of_each_read("ins_bp"),
    *_of_each_read("del_bp"),
    *_of_each_read("mapq"),
    *_of_each_read("mean_bq", sparse_reason=_QUALITY),
    *_of_each_read("nm", sparse_reason=_TAG),
    *_of_each_read("as", sparse_reason=_TAG),
    *_of_each_read("soft_clip_end", vary=Vary.NEVER, constant_reason=_SOFT_CLIP),
    *_of_each_read("soft_clip_inner", vary=Vary.NEVER, constant_reason=_SOFT_CLIP),
    *_of_each_read("hard_clip_end", vary=Vary.NEVER, constant_reason=_HARD_CLIP),
    *_of_each_read("hard_clip_inner", vary=Vary.NEVER, constant_reason=_HARD_CLIP),
    *_of_each_read("read_kmer"),
    *_of_each_read("end_mismatch"),
    *_of_each_read("family_pos", sparse_reason=_FAMILY),
    *_of_each_read("family_neg", sparse_reason=_FAMILY),
    ColumnRule("consensus_depth_max", sparse_reason=_FGBIO),
    ColumnRule("consensus_depth_min", sparse_reason=_FGBIO),
    ColumnRule("consensus_error", sparse_reason=_FGBIO),
    metric("gc"),
    metric("gc_count"),
    ColumnRule(
        "target_overlap_bp",
        vary=Vary.NEVER,
        constant_reason="no target may lie where the first rows, which are what is checked, do",
    ),
    ColumnRule("target_distance", sparse_reason="a run without targets has none"),
)


#: The tables run-all's motif step and `motif` write, on- and off-target. A rerun of `motif`
#: replaces them, so they are its own (`output_provenance.refuse_tables_of_unrecorded_filters`),
#: and run-all reuses them only when all of this run's exist.
MOTIF_TABLES: Tuple[str, ...] = (
    ".EndMotif.parquet",
    ".EndMotif1mer.parquet",
    ".BreakPointMotif.parquet",
    ".MDS.parquet",
    ".EndMotif.ontarget.parquet",
    ".BreakPointMotif.ontarget.parquet",
    ".MDS.ontarget.parquet",
)


#: The stages whose tables a run may not write, and the tables each one writes. Four kinds:
#:
#: - The optional stages run-all carries on past. run-all keeps going when one of these fails,
#:   by design, so that one stage cannot cost a sample its other features.
#: - The genome-wide motif tables (`motif`), written only from a BAM or CRAM: motifs are counted
#:   while reading one, so a `build-pon` donor given as a fragment BED has none, and its record
#:   says why. run-all reads a BAM and stops if they cannot be written.
#: - The target-split tables (`*_ontarget`). A panel run writes one only when it counted some
#:   fragment on that side of the targets (for OCF, TFBS and ATAC, one at a region or site
#:   there), and removes an earlier run's copy when none did (#143), so each is this run's or
#:   absent; the record says which. OCF's, TFBS's and ATAC's main tables are written the same
#:   way: a run can count no fragment at any of their regions or sites.
#: - The fragments file (`fragment_export`), which extraction writes beside the BED when asked.
#:
#: What happened is recorded per sample as `{stage}_status` and `{stage}_error` in
#: `{sample}.metadata` (`output_provenance.record_stage_outcomes`), and the gate reads it: a
#: failed stage is reported with its reason instead of as absent tables, at ERROR when any of
#: these tables is consumed, else WARN, and a table present beside a stage that wrote none is
#: reported as left from another run. Every suffix here is in `CONTRACT` or `NOT_CONSUMED`
#: (asserted), so a failure can never look harmless for want of a declaration.
STAGE_TABLES: Dict[str, Tuple[str, ...]] = {
    "uxm": (".UXM.parquet",),
    "mfsd": (".mFSD.parquet",),
    "region_mds": (".MDS.gene.parquet", ".MDS.exon.parquet"),
    "gene_fsc": (
        ".FSC.gene.parquet",
        ".FSC.regions.parquet",
        ".FSC.regions.e1only.parquet",
    ),
    "panel_wps": (".WPS.panel.parquet",),
    "ocf": (".OCF.parquet", ".OCF.sync.parquet"),
    "tfbs": (".TFBS.parquet", ".TFBS.sync.parquet"),
    "atac": (".ATAC.parquet", ".ATAC.sync.parquet"),
    # The on-target counts are the core pass's, written only for these two stages and removed
    # with them when a panel run counts no on-target fragment (#143). FSR on target reads them;
    # run-all runs FSC and FSR together, so filing them under FSC changes no outcome.
    "fsc_ontarget": (".FSC.ontarget.parquet", ".fsc_counts.ontarget.parquet"),
    "fsr_ontarget": (".FSR.ontarget.parquet",),
    "fsd_ontarget": (".FSD.ontarget.parquet",),
    "ocf_ontarget": (".OCF.ontarget.parquet", ".OCF.ontarget.sync.parquet"),
    "tfbs_ontarget": (".TFBS.ontarget.parquet", ".TFBS.ontarget.sync.parquet"),
    "atac_ontarget": (".ATAC.ontarget.parquet", ".ATAC.ontarget.sync.parquet"),
    "motif": (
        ".EndMotif.parquet",
        ".EndMotif1mer.parquet",
        ".BreakPointMotif.parquet",
        ".MDS.parquet",
    ),
    "motif_ontarget": (
        ".EndMotif.ontarget.parquet",
        ".BreakPointMotif.ontarget.parquet",
        ".MDS.ontarget.parquet",
    ),
    "fragment_export": (FRAGMENTS_TABLE,),
}

#: Stages that add columns to a table another stage writes, rather than a table of their own:
#: the whole-sample MDS z-scores, and Region-MDS's PON z-scoring. Which columns, on which
#: table, is declared once, on the column (`ColumnRule.requires_stage`).
COLUMN_STAGES: Tuple[str, ...] = ("mds_z", "mds_z_ontarget", "region_mds_z")

STAGES: Tuple[str, ...] = (*STAGE_TABLES, *COLUMN_STAGES)

#: The stages extraction runs and records itself. In a record they are no sign that a later run
#: read the BED (`output_provenance.refuse_to_replace_a_later_record`).
EXTRACTION_STAGES: Tuple[str, ...] = ("fragment_export",)


def stage_of(table: str) -> Optional[str]:
    """The stage that writes the table ``{sample}{table}`` (``table`` as `STAGE_TABLES` names it,
    ``".FSD.ontarget.parquet"``), or None for a table of the core pass, which every run writes.

    A stage's tables are this run's only when its status says it ran. run-all removes an earlier
    run's copy of each stage its record says did not run, but keeps what a failed stage wrote
    before it failed, and a single tool or an earlier version can leave one beside any status. A reader that takes
    a stage's table by its presence alone reads that copy as this run's. The status is the
    record's ``{stage}_status`` column.
    """
    return _STAGE_OF_TABLE.get(table)


_STAGE_OF_TABLE: Dict[str, str] = {
    table: stage for stage, tables in STAGE_TABLES.items() for table in tables
}

# Counted, not reached: each feature counts only its own fragments (FSC and FSR in their
# bins, FSD within an arm and in [65, 400) bp), so fragments can reach a target and still
# count for none.
_NO_FRAGMENT_ON_TARGET = "no on-target fragment of this run was counted"

#: What ``unavailable`` means for each stage: the reason the run logs when it writes none of the
#: stage's tables, and the gate gives for each one that is absent. One string per stage, so the
#: log, the record and `validate-output` say the same thing.
STAGE_UNAVAILABLE: Dict[str, str] = {
    **{stage: "an input it needs was missing" for stage in STAGES},
    "fsc_ontarget": _NO_FRAGMENT_ON_TARGET,
    "fsr_ontarget": _NO_FRAGMENT_ON_TARGET,
    "fsd_ontarget": _NO_FRAGMENT_ON_TARGET,
    "panel_wps": (
        "no on-target fragment of this run covered a WPS anchor with a target within reach"
    ),
    # OCF counts a fragment only at an OCF region it starts or ends in, which ship for GRCh37
    # only: fragments can reach the targets and still leave OCF's on-target table empty.
    "ocf": (
        "its OCF regions file is missing, or no fragment of this run was counted at an OCF region"
    ),
    "ocf_ontarget": (
        "its OCF regions file is missing, or no on-target fragment of this run started or ended "
        "in an OCF region"
    ),
    "motif_ontarget": _NO_FRAGMENT_ON_TARGET,
    # A donor's record of it is why the PON build reads a BED donor's folder, which has no motif
    # tables, and leaves the donor out of the motif baselines with this reason; and how the PON
    # records its cohort as read from BEDs (`from_outputs.cohort_kind`).
    "motif": "the input is a fragment BED: motifs are counted while reading a BAM or CRAM",
    # TFBS and ATAC count a fragment only at a site, and an on-target one only at a site a
    # target overlaps; a missing sites file writes no table either.
    "tfbs": "its TFBS sites file is missing, or no fragment of this run was counted at a site",
    "tfbs_ontarget": (
        "its TFBS sites file is missing, or no on-target fragment of this run was at a site a "
        "target overlaps"
    ),
    "atac": "its ATAC peaks file is missing, or no fragment of this run was counted at a peak",
    "atac_ontarget": (
        "its ATAC peaks file is missing, or no on-target fragment of this run was at a peak a "
        "target overlaps"
    ),
}

#: ``ran``; ``not_requested`` (no input for it, e.g. no `--variants`); ``no_variants`` (a
#: variants file with no variant mFSD would score); ``unavailable`` (asked for, but an input or
#: asset it needs is missing); ``failed`` (it raised, recorded with the exception's class name
#: only).
STAGE_STATUSES: Tuple[str, ...] = (
    "ran",
    "not_requested",
    "no_variants",
    "unavailable",
    "failed",
)

_STAGE_STATUS_REASON = (
    "one pipeline configuration gives every sample the same outcome; a sample that differs "
    "is the finding, and the gate reports a failed stage itself"
)


CONTRACT: Tuple[TableRule, ...] = (
    # -- fragment size ------------------------------------------------------
    TableRule(
        ".FSD.parquet",
        (label("region", _ID), metric("total", Vary.BOTH), *_FSD_PON_COLS),
        checks=("fsd_only_size_bins",),
    ),
    TableRule(
        ".FSD.ontarget.parquet",
        (label("region", _ID), metric("total", Vary.BOTH), *_FSD_PON_COLS),
        checks=("fsd_only_size_bins",),
    ),
    TableRule(".FSR.parquet", _FSR_COLS, checks=("fsr_region_format",)),
    TableRule(".FSR.ontarget.parquet", _FSR_COLS),
    TableRule(
        ".FSC.parquet",
        (label("chrom", _ID), metric("total", Vary.BOTH)),
        checks=("chr_prefixed", "fsc_has_log2", "fsc_channels_sum_to_total"),
    ),
    TableRule(
        ".FSC.ontarget.parquet",
        (label("chrom", _ID), metric("total", Vary.BOTH)),
        checks=("chr_prefixed", "fsc_has_log2"),
    ),
    TableRule(
        ".FSC.gene.parquet",
        (label("gene", _ID), *_FSC_RATIOS, metric("normalized_depth", Vary.BOTH)),
        checks=("fsc_gene_ratios_sum_to_one",),
    ),
    TableRule(
        ".FSC.regions.parquet",
        (
            label("gene", _ID),
            # Copied from the gene BED asset, not measured from the sample, so
            # they are identical across a cohort by construction. Declared
            # NEVER rather than left undeclared: a reader needs to know these
            # are annotations, and the degeneracy check would otherwise flag
            # them every run.
            label("strand", _ASSET_ANNOTATION),
            # NUMERIC, not STRING: `gene_bed.py` parses these as `fields[8] ==
            # "1"`, a Python bool, and they land as int64 0/1. The contract said
            # `string` and had never been checked against a real table -- these
            # columns are new in 0.9.0, so nothing older disagrees. Declared the
            # way the other boolean flags are (`nrl_at_band_limit`,
            # `wps_phase_at_search_limit`), since pandas reports bool as numeric.
            ColumnRule(
                "is_e1", Kind.NUMERIC, Vary.NEVER, constant_reason=_ASSET_ANNOTATION
            ),
            ColumnRule(
                "is_alt_e1", Kind.NUMERIC, Vary.NEVER, constant_reason=_ASSET_ANNOTATION
            ),
            metric("total", Vary.BOTH),
            *_FSC_RATIOS,
        ),
        # Same six-channel partition as the gene rollup; the gene table is a
        # sum over these rows, so a partition break here propagates upward.
        checks=("fsc_gene_ratios_sum_to_one",),
    ),
    # -- motif --------------------------------------------------------------
    TableRule(
        ".EndMotif.parquet",
        _MOTIF_COLS,
        rows=Rows(exactly=256),
        checks=("acgt_4mers", "frequency_sums_to_one"),
    ),
    TableRule(
        ".EndMotif.ontarget.parquet",
        _MOTIF_COLS,
        rows=Rows(exactly=256),
        checks=("acgt_4mers", "frequency_sums_to_one"),
    ),
    TableRule(
        ".BreakPointMotif.parquet",
        _MOTIF_COLS,
        rows=Rows(exactly=256),
        checks=("acgt_4mers",),
    ),
    TableRule(
        ".BreakPointMotif.ontarget.parquet",
        _MOTIF_COLS,
        rows=Rows(exactly=256),
        checks=("acgt_4mers",),
    ),
    TableRule(
        ".EndMotif1mer.parquet",
        (label("base", "the four DNA bases"), metric("fraction", Vary.BOTH)),
        rows=Rows(exactly=4),
        checks=("acgt_bases", "fraction_sums_to_one"),
    ),
    TableRule(
        ".MDS.parquet",
        (metric("MDS"), ColumnRule("mds_z", requires_stage="mds_z")),
        rows=Rows(exactly=1),
    ),
    TableRule(
        ".MDS.ontarget.parquet",
        (metric("MDS"), ColumnRule("mds_z", requires_stage="mds_z_ontarget")),
        rows=Rows(exactly=1),
    ),
    TableRule(
        ".MDS.gene.parquet",
        (
            label("gene", _ID),
            metric("mds_mean", Vary.BOTH),
            metric("mds_e1", Vary.BOTH),
            metric("mds_std", Vary.BOTH),
            # Written only by a PON with a `region_mds` baseline. Required unconditionally
            # until `region_mds_z` was recorded, which made every run without one an ERROR.
            ColumnRule("mds_z", vary=Vary.BOTH, requires_stage="region_mds_z"),
            ColumnRule("mds_e1_z", vary=Vary.BOTH, requires_stage="region_mds_z"),
        ),
    ),
    TableRule(".MDS.exon.parquet", (label("gene", _ID), metric("mds", Vary.BOTH))),
    # -- regulatory ---------------------------------------------------------
    #
    # The genome-wide table and every `.sync` table were absent from this
    # contract, so four of the six tables that `--output-format parquet`
    # silently dropped were invisible to the gate; the two summaries below were
    # declared, and they are what reported the loss.
    #
    # `.sync` carries the per-position orientation profiles the summaries are
    # reduced from -- the large half of OCF, and the reason Parquet matters for
    # it at all (483 KB TSV against 56 KB Parquet).
    #
    # One population per table: the main one holds a panel's off-target fragments and every
    # fragment for WGS, `.ontarget` a panel's on-target ones. kreview reads the two summaries,
    # not either `.sync`; both `.sync` are `consumed` all the same (`TableRule.consumed`: a
    # missing one is a fault). Each table is written with its `.sync`, only when some fragment
    # of its population was counted at an OCF region (`ocf.rs`), and its stage says why when none
    # was (`STAGE_UNAVAILABLE`); a run without targets is reported missing the on-target pair
    # (#110).
    TableRule(".OCF.parquet", _OCF_COLS),
    TableRule(".OCF.sync.parquet", _OCF_SYNC_COLS),
    TableRule(".OCF.ontarget.sync.parquet", _OCF_SYNC_COLS),
    TableRule(".OCF.ontarget.parquet", _OCF_COLS),
    TableRule(".TFBS.parquet", _ENTROPY_COLS),
    TableRule(".TFBS.ontarget.parquet", _ENTROPY_COLS),
    TableRule(".ATAC.parquet", _ENTROPY_COLS),
    TableRule(".ATAC.ontarget.parquet", _ENTROPY_COLS),
    # -- nucleosome ---------------------------------------------------------
    TableRule(
        ".WPS.parquet",
        (*_WPS_COLS, *_WPS_PON_COLS),
        checks=("wps_arrays_nonempty",),
        scan_rows=256,
    ),
    TableRule(
        ".WPS.panel.parquet",
        (
            *_WPS_COLS,
            metric("local_depth", Vary.BOTH),
            *(
                ColumnRule(
                    name,
                    Kind.LIST,
                    Vary.NEVER,
                    constant_reason=(
                        "which bins an on-target fragment can reach follows from the targets and "
                        "WpsConfig alone: the same in every sample of a panel"
                    ),
                )
                for name in ("reachable_nuc", "reachable_tf")
            ),
            *_WPS_PON_COLS,
        ),
        checks=("wps_arrays_nonempty",),
        scan_rows=256,
    ),
    TableRule(
        ".WPS_background.parquet",
        (
            label("group_id", _ID),
            ColumnRule("stacked_wps_nuc", Kind.LIST, Vary.BOTH),
            # 0 in every sample until each stream was stacked over its own window, and undeclared.
            ColumnRule("stacked_wps_tf", Kind.LIST, Vary.BOTH),
            metric("nrl_bp"),
            metric("nrl_deviation_bp"),
            metric("periodicity_score"),
            metric("adjusted_score"),
            metric("fragment_ratio", Vary.BOTH),
            # Right-censoring indicator: True means nrl_bp is the edge of the
            # search band, not a peak. Not required, so a pre-0.9 directory
            # still validates; Vary.NEVER because a cohort where nothing is
            # censored is a perfectly good outcome and must not read as a dead
            # column.
            ColumnRule(
                "nrl_at_band_limit",
                Kind.NUMERIC,
                Vary.NEVER,
                required=False,
                constant_reason=(
                    "a boolean censoring flag; all-False across a cohort means "
                    "every NRL estimate resolved inside the band, which is the "
                    "desired outcome rather than a degenerate column"
                ),
            ),
        ),
        checks=("unique_group_id",),
    ),
    # -- methylation --------------------------------------------------------
    # Not read by kreview; `features.json` reads it. A marker no read covers has `total` 0 and
    # `NaN` shares. Its columns must differ between samples, not between markers: with a few
    # custom markers, every one covered, markers share a count or a share by biology. A broken
    # table breaks what UXM promises instead, which `uxm_shares_follow_total` checks per sample.
    TableRule(
        ".UXM.parquet",
        (
            label(
                "region",
                "the bundled marker set, identical in every sample by construction",
            ),
            metric("total"),
            metric("U"),
            metric("X"),
            metric("M"),
        ),
        checks=("uxm_shares_follow_total",),
        consumed=False,
    ),
    TableRule(FRAGMENTS_TABLE, _FRAGMENTS_COLS, scan_rows=100_000, consumed=False),
    # -- completion marker --------------------------------------------------
    TableRule(
        ".metadata.parquet",
        (
            ColumnRule("sample_id", Kind.STRING, Vary.CROSS),
            metric("total_fragments"),
            # Provenance. Required, because this is the completion marker the
            # consumer keys on, and a cohort you cannot identify is a cohort
            # you cannot bless. A directory missing these was produced by a
            # build older than 0.9.0 -- which is a finding, not a gap in the
            # gate: this release changed what several columns mean.
            ColumnRule(
                "krewlyzer_version",
                Kind.STRING,
                Vary.NEVER,
                constant_reason=(
                    "one build writes one cohort; a mixture is what the "
                    "cross-sample check is for"
                ),
            ),
            # The code that wrote the sample (`identity.IDENTITY_COLUMNS`). Not required: a folder
            # written before they were recorded lacks them, and validate-output judges what
            # downstream reads; build-pon is what requires them of its donors.
            ColumnRule(
                "krewlyzer_commit",
                Kind.STRING,
                Vary.NEVER,
                required=False,
                constant_reason="one commit writes one cohort, as one build does",
            ),
            ColumnRule(
                "krewlyzer_dirty",
                Kind.NUMERIC,
                Vary.NEVER,
                required=False,
                constant_reason=(
                    "whether the code had uncommitted changes; one build writes one cohort"
                ),
            ),
            ColumnRule(
                "pon_applied",
                Kind.NUMERIC,
                Vary.NEVER,
                constant_reason=(
                    "a cohort is normally scored or not scored as a whole; "
                    "it is the flag that says which"
                ),
            ),
            ColumnRule(
                "pon_model",
                Kind.STRING,
                Vary.NEVER,
                required=False,
                constant_reason="one PON per cohort, by name",
            ),
            ColumnRule(
                "pon_cohort_digest",
                Kind.STRING,
                Vary.NEVER,
                required=False,
                constant_reason="one PON per cohort, by cohort digest",
            ),
            ColumnRule(
                "pon_digest",
                Kind.STRING,
                Vary.NEVER,
                required=False,
                constant_reason="one PON per cohort, by the content of its baselines",
            ),
            ColumnRule(
                "fsc_e1_aggregation",
                Kind.NUMERIC,
                Vary.NEVER,
                required=False,
                constant_reason=(
                    "a run setting (run-all's --disable-e1-aggregation), recorded so a rerun "
                    "with another one is refused; one pipeline configuration gives every "
                    "sample the same value"
                ),
            ),
            ColumnRule(
                "table_formats",
                Kind.STRING,
                Vary.NEVER,
                required=False,
                constant_reason=(
                    "the extensions the folder's tables are written in (--output-format, "
                    "--compress), recorded so a rerun in another format is refused; one "
                    "pipeline configuration gives every sample the same value"
                ),
            ),
            ColumnRule(
                "pon_krewlyzer_version",
                Kind.STRING,
                Vary.NEVER,
                required=False,
                constant_reason="one PON per cohort, by the release it ships with",
            ),
            # Which GC factor table each population was corrected with, by kind
            # (parquet / tsv.gz / tsv / none:<reason>), never a filename.
            # Not required: directories from builds before the GC-lookup fix lack them,
            # and `build-pon --from-outputs` refuses those separately.
            *(
                ColumnRule(
                    f"gc_factors_{tag}",
                    Kind.STRING,
                    Vary.NEVER,
                    required=False,
                    constant_reason=(
                        "one pipeline configuration writes one kind of table for a "
                        "whole cohort; a cohort-wide `none:` is the finding to read"
                    ),
                )
                for tag in ("offtarget", "ontarget")
            ),
            *(
                ColumnRule(
                    f"gc_correction_applied_{tag}",
                    Kind.NUMERIC,
                    Vary.NEVER,
                    required=False,
                    constant_reason=(
                        "a cohort is corrected or not as a whole; all-False is the "
                        "finding this flag exists to surface"
                    ),
                )
                for tag in ("offtarget", "ontarget")
            ),
            # The GC model of each population: its hash or `none:<reason>`, and what the fit says of
            # itself. Not required: records from before extraction fitted them lack them.
            *(
                ColumnRule(
                    name,
                    Kind.STRING,
                    Vary.NEVER,
                    required=False,
                    constant_reason=(
                        "one reference, panel and version give every sample's model the same hash; "
                        "a cohort-wide `none:` is the finding to read"
                    ),
                )
                for name in ("gc_mask", "gc_model_offtarget", "gc_model_ontarget")
            ),
            *(
                ColumnRule(
                    f"gc_{name}_{tag}",
                    Kind.NUMERIC,
                    Vary.NEVER,
                    required=False,
                    constant_reason=(
                        "0 or empty in every sample of a cohort without on-target fragments, or "
                        "one run with --no-gc-correct"
                    ),
                )
                for name in (
                    "fit_fragments",
                    "unweighted_fragments",
                    "capped_share",
                    "clamped_share",
                    "widened_share",
                )
                for tag in ("offtarget", "ontarget")
            ),
            *(
                ColumnRule(
                    name,
                    Kind.NUMERIC,
                    Vary.NEVER,
                    required=False,
                    constant_reason=(
                        "often 0 in every sample: fragments on contigs the reference lacks "
                        "(decoys, alts) and failed GC fetches; a wrong reference is refused "
                        "before extraction, so a count here is reported, not a failure"
                    ),
                )
                for name in ("fragments_on_missing_contig", "gc_fetch_failed")
            ),
            # Not required: a record written before this release lacks them.
            ColumnRule(
                "ends_restored",
                Kind.NUMERIC,
                Vary.NEVER,
                required=False,
                constant_reason="0 in every sample of a caller other than Marianas",
            ),
            ColumnRule(
                "end_motif_source",
                Kind.STRING,
                Vary.NEVER,
                required=False,
                constant_reason="one caller makes a cohort's BAMs",
            ),
            # What each optional stage did (`STAGE_TABLES`, `COLUMN_STAGES`). Not required:
            # directories from builds before this release lack them, and a single tool run into
            # an empty directory records nothing.
            *(
                ColumnRule(
                    f"{stage}_{field}",
                    Kind.STRING,
                    Vary.NEVER,
                    required=False,
                    constant_reason=_STAGE_STATUS_REASON,
                )
                for stage in STAGES
                for field in ("status", "error")
            ),
        ),
        rows=Rows(exactly=1),
        checks=("ends_restored_all_or_none",),
    ),
)

COMPLETION_MARKER = ".metadata.parquet"

#: Which OCF table to read, best first.
#:
#: The tables OCF is read from, first present first: the main one (a panel's
#: off-target fragments, which capture does not bias; every fragment for WGS),
#: then a panel's on-target one. Reading only a panel's split tables once made
#: every WGS sample report OCF as absent -- with the main file sitting in the
#: directory -- which quietly dropped a verdict axis and moved the denominator
#: from four to three.
OCF_PREFERENCE = (".OCF.parquet", ".OCF.ontarget.parquet")


# Written by krewlyzer, not read by kreview, and with no column rules yet. Inventoried so that a
# missing one is visible; their values are not checked. A table with rules says on its rule
# whether kreview reads it (`TableRule.consumed`), so no suffix is in both.
NOT_CONSUMED: Tuple[str, ...] = (
    ".mFSD.parquet",
    ".FSC.regions.e1only.parquet",
    ".fsc_counts.parquet",
    ".fsc_counts.ontarget.parquet",
    ".correction_factors.parquet",
    *GC_MODEL_TABLES.values(),
    ".TFBS.sync.parquet",
    ".TFBS.ontarget.sync.parquet",
    ".ATAC.sync.parquet",
    ".ATAC.ontarget.sync.parquet",
)

#: What extraction itself writes beside the BED: the sample's record, its GC factor table and models,
#: and the fragments file.
EXTRACTION_TABLES: Tuple[str, ...] = (
    COMPLETION_MARKER,
    ".correction_factors.parquet",
    *GC_MODEL_TABLES.values(),
    FRAGMENTS_TABLE,
)


def feature_table_suffixes() -> Tuple[str, ...]:
    """Every table this contract declares that is made from the sample's fragments, by suffix.

    That is every declared table but extraction's own (`EXTRACTION_TABLES`) and UXM's: one of
    these beside a BED means something read that BED, or the BAM under the folder's filters
    (`extract` refuses to replace it). UXM reads the BAM at a fixed mapq of 20 whatever the record
    names, and never the BED, so a new BED leaves it no staler than it was.
    """
    declared = {t.suffix for t in CONTRACT}
    declared.update(NOT_CONSUMED, OCF_PREFERENCE)
    declared.update(s for tables in STAGE_TABLES.values() for s in tables)
    return tuple(sorted(declared - set(EXTRACTION_TABLES) - set(STAGE_TABLES["uxm"])))

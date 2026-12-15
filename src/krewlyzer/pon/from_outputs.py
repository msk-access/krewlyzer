"""Build a PON by aggregating ``run-all`` output directories.

``build-pon SAMPLE_LIST`` re-runs feature extraction itself, four samples at a
time on one node: 55-97 minutes per sample, roughly 15 hours for a 47-sample
cohort. Meanwhile ``run-all`` computes every one of those features already, and
a ``run-all`` output directory is a strict superset of what the PON builder
consumes -- verified against the 0.8.3 corpus, all 18 inputs present, 83 files
against the PON path's 31.

So the expensive half is redundant. This module is the cheap half on its own: a
pure aggregation over per-sample directories, reading only files. Nothing here
opens a BAM.

That buys three things the previous plan needed separate machinery for:

* **Re-aggregating after a fix costs minutes.** Every defect found in the
  0.9.0 models so far -- the fabricated ``wps_background``, the sigma floors,
  the band-limited NRLs -- was in aggregation, not extraction. Each one
  previously meant a 15-hour rebuild to re-check.
* **Any existing ``run-all`` output can seed a PON**, including the 0.8.3
  corpus already on the share.
* **Per-sample cluster parallelism** comes free, because generating the
  directories is now someone else's job -- an sbatch array, Nextflow, or the
  in-process path itself.

The in-process path stays. It is the only way to build a PON without a
cluster, and `scripts/build_pon.sh` still uses it.

Both routes read their donors here (`collect`): the in-process path from the
folders it writes, as this route from the folders it is given. So both take
``.EndMotif``'s ``Frequency`` as written, rounded to six decimals
(`MOTIF_DECIMALS`). At a typical k-mer frequency of 0.0039 and a cross-donor
sigma of 2.7e-4, one rounding step is 0.37% of sigma. Since Parquet is the
product and the product is what rounds, this is the precision that actually
exists.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field, fields
from pathlib import Path
from collections import Counter
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple, Type

import pandas as pd

from krewlyzer.core.gc_assets import FACTOR_KINDS, gc_populations_needed
from krewlyzer.core.output_provenance import (
    CONFIGURATION_FIELDS,
    comparable_setting,
    extraction_wrote_no_factor_table,
    other_code_reason,
    record_dtypes,
    record_file,
    recorded_outcomes,
)
from krewlyzer import identity
from krewlyzer.identity import CodeIdentity
from krewlyzer.core.output_utils import (
    LABEL_COLUMNS,
    REGENERATE_SAMPLE,
    NamesStoredAsNumbersError,
    arrow_type_is_text,
    number_column_reason,
    number_names,
    read_exact_table,
)
from krewlyzer.validate.checks import SIZE_BIN
from krewlyzer.validate.contract import stage_of

logger = logging.getLogger("build-pon")


def error_class(exc: BaseException) -> str:
    """The class of ``exc``, as a refusal or a failure names it in place of its message: an
    operating system's names the whole path, and sample folders are named for the patient. Named
    with its module unless it is a builtin, since some say nothing alone (zlib's is ``error``).
    """
    kind = type(exc)
    if kind.__module__ == "builtins":
        return kind.__qualname__
    return f"{kind.__module__}.{kind.__qualname__}"


def unreadable_reason(path: Path, exc: BaseException) -> str:
    """What a refusal says of the table at ``path`` that reading raised ``exc``.

    The file's name and the error's class (`error_class`), never the error's message. A refusal
    of names stored as numbers keeps its message: the file's name, the column and what to do.
    """
    if isinstance(exc, NamesStoredAsNumbersError):
        return str(exc)
    return f"{path.name}: cannot be read ({error_class(exc)})"


class PonBuildError(Exception):
    """The donors given cannot make this PON: a baseline came out empty or short of a block, or a
    donor has no GC factor table to correct its features with. An expected stop, not a bug: its
    message names files by their name only, never a path, so `build-pon` stops on it with that
    one line and exit 1, and no traceback (`--verbose` adds it).
    """


class TableError(Exception):
    """An error about one of a donor's tables, carried by its message alone, which names the file
    by its name only, never its path. `build-pon` stops on one, as on a `PonBuildError`, with that
    one line and exit 1.

    Pickle rebuilds an exception from its ``args``, which hold the message, not the constructor's
    arguments. Raised in a `build-pon --parallel-samples` worker, one the build could not rebuild
    broke the pool: every donor in flight failed as `BrokenProcessPool`, and none named the table.
    """

    def __reduce__(self):
        return (_with_message, (type(self), str(self)))


def _with_message(kind: Type[TableError], message: str) -> TableError:
    """A ``kind`` error holding ``message``, as it was raised (`TableError.__reduce__`)."""
    error = kind.__new__(kind)
    Exception.__init__(error, message)
    return error


class UnreadableTableError(TableError):
    """A donor's table exists and cannot be read. Its message is the refusal: `unreadable_reason`.

    Raised rather than returned as None, which every caller reads as an absent table, a fact about
    the donor (an optional table it never wrote, a record from before a field was recorded). A
    donor with such a table is refused whole, as one missing a table is: left out of one input and
    counted in the rest, it made the cohort digest, `n_samples` and the baselines disagree on which
    donors went in. The baseline builders, which the in-process build shares,
    raise it too, and stop the build.
    """

    def __init__(self, path: Path, exc: BaseException) -> None:
        super().__init__(unreadable_reason(path, exc))


class UnusableTableError(TableError):
    """A table the donor's run wrote (`_written`) is absent, has no rows, or lacks the columns its
    input is built from. Refuses the donor whole, as `UnreadableTableError` does and for the same
    reason: left out of that one input, it was still counted in the cohort digest and the rest.

    ``base`` is the table's path without its extension, or the file read itself; the message names
    the file read.
    """

    def __init__(self, base: Path, why: str) -> None:
        super().__init__(f"{(_table_path(base) or base).name}: {why}")


#: The record every run writes beside its tables, ``{stem}.metadata``: run-all and `extract` at
#: extraction, and the in-process build for each donor it keeps. Held without an extension: a
#: folder is taken by its Parquet (`sample_stem`), and a BED's record beside it is read in the
#: format it was extracted in (`record_file`). Not ``.MDS.gene``,
#: the last table run-all writes: Region-MDS is an optional stage, so a donor run without it was
#: refused as a run that never finished.
COMPLETION_MARKER = ".metadata"

#: Every table this route reads from a donor folder: what `collect` asks for, and the metadata
#: table the GC, blacklist and read-filter checks read. `names_reason` judges the Parquet of each
#: of these, where one exists, and no other table, since a table no baseline reads cannot spoil
#: one. A test holds the list equal to what `collect` asks for.
SCREENED_SUFFIXES = (
    # Rust reads these by path.
    ".FSD",
    ".FSD.ontarget",
    ".WPS",
    ".WPS.panel",
    ".WPS_background",
    ".MDS.gene",
    ".MDS.exon",
    # GC bias.
    ".fsc_counts",
    ".fsc_counts.ontarget",
    ".OCF",
    ".OCF.ontarget",
    ".OCF.offtarget",
    # Motifs, and the MDS score recomputed from them when its table is absent: the `motif`
    # stage's, which a BED donor's record says were unavailable.
    ".EndMotif",
    ".EndMotif.ontarget",
    ".BreakPointMotif",
    ".BreakPointMotif.ontarget",
    ".MDS",
    ".MDS.ontarget",
    ".TFBS",
    ".TFBS.ontarget",
    ".ATAC",
    ".ATAC.ontarget",
    ".FSC.gene",
    ".FSC.regions",
    ".metadata",
)

#: Tables a run may leave unwritten though their stage ran, so their absence refuses no donor:
#: `.MDS` and `.MDS.ontarget`, which `_motif_record` recomputes exactly from the motif table, and
#: the on-target TFBS and ATAC tables, which those stages write only for an assay with entropy
#: regions of its own. Every other table above is required of a donor whose run wrote it
#: (`_written`): a table of the core pass always, and a stage's table when the record says it ran.
OPTIONAL_SUFFIXES = (".MDS", ".MDS.ontarget", ".TFBS.ontarget", ".ATAC.ontarget")

#: The stages a donor given as a fragment BED cannot run: each reads alignment records. Its record
#: says each is ``unavailable``, which is the input it was given, not a failure, so its gaps there
#: are logged at DEBUG; each block counts the donors it left out (`baseline_donors`).
READ_FROM_ALIGNMENTS = ("motif", "motif_ontarget", "region_mds")

#: The stages that write a table this route reads. A donor's record must say what each did
#: (`{stage}_status`), or nothing tells this run's tables from an earlier run's.
_STAGES_READ = tuple(
    sorted(
        {
            stage
            for suffix in SCREENED_SUFFIXES
            if (stage := stage_of(f"{suffix}.parquet")) is not None
        }
    )
)


@dataclass
class CollectedInputs:
    """Everything the baseline builders read, and nothing else.

    One field per collector in ``build_pon``'s aggregation stage, named to
    match so the two routes can be compared by eye. Both routes fill this;
    only the filling differs.
    """

    # Per-sample tables passed to Rust by path
    fsd_paths: List[str] = field(default_factory=list)
    fsd_ontarget_paths: List[str] = field(default_factory=list)
    wps_paths: List[str] = field(default_factory=list)
    wps_panel_paths: List[str] = field(default_factory=list)
    wps_background_paths: List[str] = field(default_factory=list)
    mds_gene_paths: List[str] = field(default_factory=list)
    mds_exon_paths: List[str] = field(default_factory=list)

    # Per-sample frames and dicts aggregated in Python
    gc: List[dict] = field(default_factory=list)
    gc_ontarget: List[dict] = field(default_factory=list)
    fsd: List[pd.DataFrame] = field(default_factory=list)
    fsd_ontarget: List[pd.DataFrame] = field(default_factory=list)
    ocf: List[pd.DataFrame] = field(default_factory=list)
    ocf_ontarget: List[pd.DataFrame] = field(default_factory=list)
    ocf_offtarget: List[pd.DataFrame] = field(default_factory=list)
    mds: List[dict] = field(default_factory=list)
    mds_ontarget: List[dict] = field(default_factory=list)
    #: Breakpoint 4-mers, which are a different distribution from end 4-mers
    #: and need their own baseline -- see `core/motif_pon.py`.
    breakpoint_motif: List[dict] = field(default_factory=list)
    breakpoint_motif_ontarget: List[dict] = field(default_factory=list)
    tfbs: List[dict] = field(default_factory=list)
    tfbs_ontarget: List[dict] = field(default_factory=list)
    atac: List[dict] = field(default_factory=list)
    atac_ontarget: List[dict] = field(default_factory=list)
    fsc_gene: List[dict] = field(default_factory=list)
    fsc_region: List[dict] = field(default_factory=list)

    #: Sample stems, in name order (`collect`). Feeds the cohort digest, so it must
    #: hold what was actually aggregated rather than what was asked for.
    sample_ids: List[str] = field(default_factory=list)

    #: What each donor was read from, in the order of `sample_ids`: ``"bed"`` for a donor whose
    #: record says its motifs were unavailable, which only a fragment BED leaves them, and
    #: ``"bam"`` otherwise (`cohort_kind`).
    input_kinds: List[str] = field(default_factory=list)

    #: Per input above, one reason for each donor left out of it because its record says the stage
    #: that writes the input did not run: ``"gene_fsc failed (KeyError)"``. Reasons only, never
    #: donor names, so they can be counted into the PON.
    excluded: Dict[str, List[str]] = field(default_factory=dict)


#: The table, by suffix of the donor's stem, each input of `CollectedInputs` is read from in a
#: donor's folder. Whether the donor's run wrote it is asked of the stage that writes it
#: (`stage_of`); a table of the core pass has none, and every run writes it.
INPUT_TABLES: Dict[str, str] = {
    "fsd_paths": ".FSD",
    "fsd": ".FSD",
    "fsd_ontarget_paths": ".FSD.ontarget",
    "fsd_ontarget": ".FSD.ontarget",
    "wps_paths": ".WPS",
    "wps_panel_paths": ".WPS.panel",
    "wps_background_paths": ".WPS_background",
    "mds_gene_paths": ".MDS.gene",
    "mds_exon_paths": ".MDS.exon",
    "gc": ".fsc_counts",
    "gc_ontarget": ".fsc_counts.ontarget",
    "ocf": ".OCF",
    "ocf_ontarget": ".OCF.ontarget",
    "ocf_offtarget": ".OCF.offtarget",
    "mds": ".EndMotif",
    "mds_ontarget": ".EndMotif.ontarget",
    "breakpoint_motif": ".BreakPointMotif",
    "breakpoint_motif_ontarget": ".BreakPointMotif.ontarget",
    "tfbs": ".TFBS",
    "tfbs_ontarget": ".TFBS.ontarget",
    "atac": ".ATAC",
    "atac_ontarget": ".ATAC.ontarget",
    "fsc_gene": ".FSC.gene",
    "fsc_region": ".FSC.regions",
}

#: The input of `CollectedInputs` each block of a PON is built from, by the block's name in the
#: PON (`validate.pon_gate`). The donors a block was built from are the donors in that input.
BLOCK_INPUTS: Dict[str, str] = {
    "gc_bias": "gc",
    "fsd_baseline": "fsd_paths",
    "wps_baseline": "wps_paths",
    "wps_shape_baseline": "wps_paths",
    "wps_background": "wps_background_paths",
    "ocf_baseline": "ocf",
    "tfbs_baseline": "tfbs",
    "atac_baseline": "atac",
    "mds_baseline": "mds",
    "breakpoint_motif_baseline": "breakpoint_motif",
    "region_mds": "mds_gene_paths",
    "region_mds_exon": "mds_exon_paths",
    "gc_bias_ontarget": "gc_ontarget",
    "fsd_baseline_ontarget": "fsd_ontarget_paths",
    "wps_baseline_panel": "wps_panel_paths",
    "ocf_baseline_ontarget": "ocf_ontarget",
    "ocf_baseline_offtarget": "ocf_offtarget",
    "fsc_gene_baseline": "fsc_gene",
    "fsc_region_baseline": "fsc_region",
    "tfbs_baseline_ontarget": "tfbs_ontarget",
    "atac_baseline_ontarget": "atac_ontarget",
    "mds_baseline_ontarget": "mds_ontarget",
    "breakpoint_motif_baseline_ontarget": "breakpoint_motif_ontarget",
}


def unrecorded_stages(outcomes: Mapping[str, Tuple[str, str]]) -> List[str]:
    """The stages that write a table a PON is built from (`_STAGES_READ`) that the donor's record
    (``outcomes``, `stage_outcomes`) holds no status for: without one, nothing tells whether a
    table of that stage is this run's, or absent because the stage did not run."""
    return [stage for stage in _STAGES_READ if stage not in outcomes]


def stage_exclusions(outcomes: Mapping[str, Tuple[str, str]]) -> Dict[str, str]:
    """``{input: reason}`` for each input of `CollectedInputs` whose table's stage the donor's
    record (``outcomes``, `stage_outcomes`) says did not run: ``"gene_fsc failed (KeyError)"``.

    The reason is all that is kept of a donor left out, and never its name, so it can be counted
    into the PON (`baseline_donors`). A stage the record holds no status for gives no reason; this
    route refuses such a donor before asking (`incomplete_reason`).
    """
    reasons: Dict[str, str] = {}
    for name, suffix in INPUT_TABLES.items():
        stage = stage_of(f"{suffix}.parquet")
        if stage is not None and stage in outcomes and outcomes[stage][0] != "ran":
            status, error = outcomes[stage]
            failed = status == "failed" and error
            reasons[name] = f"{stage} {status}" + (f" ({error})" if failed else "")
    return reasons


def unwritten_reason(name: str) -> str:
    """Why a donor whose record says the stage ran gives no ``name`` input (a field of
    `CollectedInputs`): the stage wrote no table for it. An on-target entropy table is written
    only for an assay with regions of its own (`OPTIONAL_SUFFIXES`)."""
    suffix = INPUT_TABLES[name]
    return f"{stage_of(f'{suffix}.parquet')} wrote no {suffix[1:]} table"


def donors_text(tally: Mapping[str, Any], n_admitted: int) -> str:
    """One block's count (`baseline_donors`) in words: ``"3 of 4 donors; left out: gene_fsc
    failed (KeyError) (1)"``."""
    text = f"{tally['used']} of {n_admitted} donors"
    if tally["excluded"]:
        text += "; left out: " + ", ".join(
            f"{why} ({k})" for why, k in tally["excluded"].items()
        )
    return text


def baseline_donors(
    collected: CollectedInputs, n_admitted: int, blocks: Sequence[str]
) -> Dict[str, Dict[str, Any]]:
    """``{block: {"used": n, "excluded": {reason: count}}}``: for each of ``blocks``, how many of
    the ``n_admitted`` donors it was built from, and why it left out any of the rest.

    Every admitted donor is either in a block's input or left out of it with a reason
    (`CollectedInputs.excluded`). One that is neither was dropped without a word, the failure this
    exists to end, so the counts that do not add up raise `ValueError`, by block.
    """
    counts: Dict[str, Dict[str, Any]] = {}
    for block in blocks:
        name = BLOCK_INPUTS[block]
        used = len(getattr(collected, name))
        excluded = dict(Counter(collected.excluded.get(name, [])))
        if used + sum(excluded.values()) != n_admitted:
            raise ValueError(
                f"{block}: {used} donors used and {sum(excluded.values())} left out with a "
                f"reason ({excluded}), of {n_admitted}. A donor was dropped from its "
                f"{name} input without one."
            )
        counts[block] = {"used": used, "excluded": excluded}
    return counts


def discover_samples(directory: Path) -> List[Path]:
    """Per-sample subdirectories of ``directory``, sorted.

    A ``run-all`` cohort is one directory per sample; so is the
    ``--keep-sample-outputs`` cache the in-process path writes. Sorted, so they are
    listed in one order; `collect` reads them in the order of their donors' names.
    """
    if not directory.is_dir():
        raise NotADirectoryError(f"not a directory: {directory}")
    return sorted(p for p in directory.iterdir() if p.is_dir())


def sample_stem(sample_dir: Path) -> Optional[str]:
    """The ``{stem}`` that this directory's files are named for: by its Parquet record, the
    completion marker of a run whose tables this route reads (`_table_path`).

    Taken from the marker file rather than the directory name: the two agree
    for ``run-all`` output but need not in general, and the files are what the
    readers below will open.
    """
    marker = f"{COMPLETION_MARKER}.parquet"
    hits = sorted(sample_dir.glob(f"*{marker}"))
    return hits[0].name[: -len(marker)] if hits else None


def incomplete_reason(sample_dir: Path) -> Optional[str]:
    """Why this directory cannot be aggregated, or None when it can.

    Returns a reason rather than a bool so the refusal can name the file. A
    build that drops a sample silently is how a cohort ends up smaller than
    its own metadata claims -- the same class as the downstream reader that
    swallows exceptions and yields an empty feature dict.

    The record says which code made the donor, which must be this build's (`identity_reason`), and
    which tables it must hold: every table of the core pass, and each table of a stage it records
    as run (`_written`), unless optional (`OPTIONAL_SUFFIXES`). A record without a status for a
    stage this route reads was written before stage outcomes were recorded, and cannot say whether
    a table beside it is this run's or an earlier one's.
    """
    stem = sample_stem(sample_dir)
    if stem is None:
        if any(sample_dir.glob(f"*{COMPLETION_MARKER}.tsv*")):
            return (
                f"no {COMPLETION_MARKER}.parquet: its tables were written as TSV, which "
                "validate-output does not judge; rerun run-all with --output-format parquet"
            )
        return f"no {COMPLETION_MARKER} -- the run did not finish"
    # Names first: every check after it reads the metadata table, and a reader refuses a table
    # that stores names as numbers by raising.
    try:
        reason = names_reason(sample_dir, stem) or identity_reason(
            sample_dir / f"{stem}{COMPLETION_MARKER}", identity.code_identity()
        )
        if reason:
            return reason
        outcomes = stage_outcomes(sample_dir, stem)
        unrecorded = unrecorded_stages(outcomes)
        if unrecorded:
            named = ", ".join(f"{stage}_status" for stage in unrecorded)
            return f"records no {named}, so which of its tables this run wrote is unknown; rerun it"
        missing = [
            suffix
            for suffix in SCREENED_SUFFIXES
            if suffix not in (*OPTIONAL_SUFFIXES, COMPLETION_MARKER)
            and _written(suffix, outcomes)
            and _table_path(sample_dir / f"{stem}{suffix}") is None
        ]
        if missing:
            return f"missing {', '.join(missing)}"
        return gc_reason(sample_dir, stem) or blacklist_reason(
            recorded_blacklist(sample_dir / f"{stem}.metadata")
        )
    except UnreadableTableError as exc:
        return str(exc)


def names_reason(sample_dir: Path, stem: str) -> Optional[str]:
    """Why this folder's tables cannot enter a baseline because of how they store names, or None.

    An older krewlyzer wrote a numeric-looking name to Parquet as a number (`01017` as 1017).
    Every reader refuses such a table, and the build's readers turn a failed read into a warning
    and leave the table out: one old `.MDS.gene` dropped the whole region-MDS baseline, and the
    build still succeeded. So the Parquet of each table this route reads (`SCREENED_SUFFIXES`) is
    judged here, before any table is read; a table no baseline reads is not.

    The build reads a table's Parquet (`_table_path`), the only record of how its names were
    stored: a TSV reads back as text. For the same reason a Parquet whose schema or name columns
    cannot be read refuses the folder, by name: its names cannot be checked.

    Reads each schema, and only the name columns whose type is not text, so a Parquet damaged
    only in other columns passes here. `collect` reads every table it takes whole, and refuses the
    donor of one it cannot read (`UnreadableTableError`).
    """
    import pyarrow.parquet as pq

    for suffix in SCREENED_SUFFIXES:
        path = sample_dir / f"{stem}{suffix}.parquet"
        if not path.exists():
            continue
        try:
            suspect = [
                field.name
                for field in pq.read_schema(path)
                if field.name in LABEL_COLUMNS and not arrow_type_is_text(field.type)
            ]
            found = (
                number_names(pq.read_table(path, columns=suspect).to_pandas())
                if suspect
                else []
            )
        except Exception as exc:
            return unreadable_reason(path, exc)
        if found:
            return f"{path.name}: {number_column_reason(*found[0])} {REGENERATE_SAMPLE}"
    return None


def gc_reason(sample_dir: Path, stem: str) -> Optional[str]:
    """Why this donor's features cannot enter a baseline on GC grounds, or None.

    Builds before the GC-lookup fix wrote `.tsv.gz`/`.parquet` factor tables that three consumers
    never found, so their panel WPS, TFBS, ATAC and gene FSC are uncorrected and their metadata
    does not say so. A baseline from such donors would be compared with corrected samples.

    Asked of a `--from-outputs` folder, and of the record `{stem}.metadata` beside a BED donor in
    ``sample_dir``, whose features the build corrects with the table beside it (`build_pon`).

    Raises `UnreadableTableError` for a record that exists but cannot be read: that is not one
    written before the fix, and saying so would send its owner to re-run a sound extraction.
    """
    meta = _read_record(sample_dir / f"{stem}.metadata")
    if meta is None or meta.empty or "gc_factors_offtarget" not in meta.columns:
        return (
            "written before the GC-lookup fix (no gc_factors_offtarget in its metadata), so it "
            "does not say which GC factor tables its extraction wrote, and a run-all folder's "
            "panel WPS, TFBS, ATAC and gene FSC may not be GC-corrected; re-run run-all on it "
            "(a BED donor: re-extract it)"
        )
    # A panel donor needs both tables, since its on-target features (gene FSC, panel WPS) use the
    # on-target one.
    panel = "panel_mode" in meta.columns and bool(meta["panel_mode"].iloc[0])
    for population in gc_populations_needed(panel):
        column = f"gc_factors_{population.replace('_', '')}"
        kind = (
            str(meta[column].iloc[0]) if column in meta.columns else "none:not recorded"
        )
        if kind.startswith("none"):
            return f"not GC-corrected, {population.replace('_', '-')} ({kind})"
        # The in-process build reads only extraction's table (`resolve_gc_factors`). Builds before
        # the refit's removal recorded a feature step's refit as `recomputed`, or, over a folder a
        # tool had refitted into, as a table kind beside extraction's record of computing none.
        if kind not in {k for k, _ in FACTOR_KINDS} or (
            population == "off_target" and extraction_wrote_no_factor_table(meta)
        ):
            return (
                f"GC-corrected with a {population.replace('_', '-')} table not extraction's "
                f"({kind}); re-extract it"
            )
    return None


BLACKLIST_COLUMN = "filters_blacklist_sha256"


def recorded_blacklist(record: Path) -> Optional[str]:
    """The blacklist an extraction applied, by `blacklist_digest` ("" for none), as the record at
    ``record`` (a path without its extension) says; None when there is none or it does not say.
    Raises `UnreadableTableError` when the record exists and cannot be read: it may say.
    """
    meta = _read_record(record)
    if meta is None or meta.empty or BLACKLIST_COLUMN not in meta.columns:
        return None
    value = meta[BLACKLIST_COLUMN].iloc[0]
    return "" if pd.isna(value) else str(value)


def blacklist_reason(
    recorded: Optional[str], wanted: Optional[str] = None, wanted_name: str = ""
) -> Optional[str]:
    """Why a donor whose extraction recorded ``recorded`` cannot enter the baseline, or None.

    run-all scores every sample with a blacklist applied, and the in-process build extracts its
    donors with the same one. A donor with none applied, or whose record does not say, is a
    donor of another population, and so is one extracted with another blacklist than
    ``wanted``, the PON's, when the PON's is known (`-x`, or the in-process build's). Without
    it, whether the donors agree with each other is the cohort's question (`build_pon`).
    """
    if recorded is None:
        return (
            f"no record of its blacklist (no {BLACKLIST_COLUMN} in a metadata record beside "
            "it): written before the blacklist was recorded, or not by an extraction; "
            "re-extract it"
        )
    if recorded == "":
        return "no blacklist applied at extraction; re-extract it with one"
    if wanted is not None and recorded != wanted:
        return (
            f"extracted with another blacklist than {wanted_name} "
            f"(sha256 {recorded[:12]}...)"
        )
    return None


def identity_reason(record: Path, own: CodeIdentity) -> Optional[str]:
    """Why a donor whose record is at ``record`` (a path without its extension) was made by other
    code than ``own``, the build's (`other_code_reason`), or None. One cohort, one code (#99).
    Raises `UnreadableTableError` when the record exists and cannot be read.
    """
    meta = _read_record(record)
    held: Dict[Any, Any] = {} if meta is None or meta.empty else meta.iloc[0].to_dict()
    reason = other_code_reason(held, own)
    return None if reason is None else f"{reason}; rerun it with this build's code"


def recorded_configuration(record: Path) -> Dict[str, Any]:
    """The settings the donor's run was made with, by `CONFIGURATION_FIELDS` name, as the record at
    ``record`` (a path without its extension) holds them; one it does not hold is absent, and so
    is every one without a record. Raises `UnreadableTableError` when the record exists and cannot
    be read.
    """
    meta = _read_record(record)
    if meta is None or meta.empty:
        return {}
    return {f: meta[f].iloc[0] for f in CONFIGURATION_FIELDS if f in meta.columns}


def configuration_reason(
    recorded: Mapping[str, Any],
    expected: Mapping[str, Any],
    agreed: Sequence[str] = (),
) -> Optional[str]:
    """Why a donor whose run was made with the settings ``recorded`` (`recorded_configuration`)
    cannot enter the baseline, or None.

    ``expected`` are the PON's, by `CONFIGURATION_FIELDS` name: the genome, the target BED, the
    read filters the build extracts its BAM donors with (`filter_settings`) and, for a donor whose
    tables the build reads, the assay. Like the blacklist (`blacklist_reason`), they decide which
    fragments a donor holds or which tables it has, so a donor made with others is a donor of
    another population. The target BED is compared by content (`target_regions_sha256`), never by
    its path: Nextflow stages it anew in every task, and another panel's BED can share its name.
    Asked of every donor the build does not extract, a BED (by the record beside it) and a
    `--from-outputs` folder, so the donors also agree with each other.

    ``agreed`` are settings the build does not decide, which the record must hold so the build can
    compare them across its donors (run-all's `fsc_e1_aggregation`). A record that does not hold
    one of these settings was written before it was recorded and cannot show the donor is of this
    population: one from before the duplicate and proper-pair filters said 20/65/1000 whatever its
    run used (`filters_vouched`).

    Proper pairs are the one read filter build-pon takes as an option, and `run-all` and `extract`
    require them by default while build-pon does not: a donor that differs in nothing else is told
    which setting of the build takes it as it was read, the remedy of minutes rather than hours.
    """
    missing = [field for field in (*expected, *agreed) if field not in recorded]
    if missing:
        were = "it was" if len(missing) == 1 else "they were"
        return (
            f"records no {', '.join(missing)}: written before {were} recorded; rerun it"
        )
    differing = {
        field: (
            comparable_setting(field, recorded[field]),
            comparable_setting(field, value),
        )
        for field, value in expected.items()
        if comparable_setting(field, recorded[field])
        != comparable_setting(field, value)
    }
    if not differing:
        return None
    named = ", ".join(
        f"{field} {theirs or '(none)'} (the PON's {ours or '(none)'})"
        for field, (theirs, ours) in differing.items()
    )
    remedy = "rerun it with the PON's"
    if list(differing) == ["filters_require_proper_pair"]:
        side = (
            "with"
            if differing["filters_require_proper_pair"][0] == "true"
            else "without"
        )
        remedy = (
            f"build the PON {side} --require-proper-pair to take it as it was read, or "
            + remedy
        )
    return f"made with other settings than the PON's: {named}; {remedy}"


def _table_path(base: Path) -> Optional[Path]:
    """The file this route reads for ``base`` (a path without its extension): its `.parquet`, or
    None. Every table this module reads is found here.

    The Parquet, because it is the table `validate-output` judges and downstream reads. A TSV is
    never read: beside the Parquet, a stray or stale one put into a baseline other values than the
    ones the gate passed, and alone it is a table the gate never judged. The in-process build keeps
    its donors' tables as Parquet too (`--keep-sample-outputs`), so its rebuild reads them.
    """
    parquet = base.parent / f"{base.name}.parquet"
    return parquet if parquet.exists() else None


def _read(base: Path) -> Optional[pd.DataFrame]:
    """The table written for ``base`` (a path without its extension), or None when none was.

    Read from the file `_table_path` finds, and from exactly that file (`read_exact_table`). It is
    the file Rust is handed for the tables it reads by path, so a donor's table comes from one file
    whichever reader takes it, and it is the file a refusal names.

    Raises `UnreadableTableError` for a table that exists and cannot be read, which refuses its
    donor. None would read it as absent, which every caller takes as a fact about the donor.
    """
    return _read_exactly(_table_path(base))


def _read_record(base: Path) -> Optional[pd.DataFrame]:
    """The record ``base`` (``{stem}.metadata``), from the file `record_file` finds, as `_read`
    reads a table, with its text columns read as text (`record_dtypes`): a BED donor's record may
    be a TSV, where a digit-only commit or digest reads back as a number."""
    return _read_exactly(record_file(base), dtype=record_dtypes())


def _read_exactly(path: Optional[Path], **csv_kwargs: Any) -> Optional[pd.DataFrame]:
    """Exactly the file at ``path``, or None for none; `UnreadableTableError` if it cannot be read.
    ``csv_kwargs`` reach a TSV's reader only."""
    if path is None:
        return None
    try:
        return read_exact_table(path, **csv_kwargs)
    except Exception as exc:
        raise UnreadableTableError(path, exc) from exc


def stage_outcomes(sample_dir: Path, stem: str) -> Dict[str, Tuple[str, str]]:
    """What the donor's record says each stage did (`recorded_outcomes`). Raises
    `UnreadableTableError` for a record that cannot be read."""
    record = _read_record(sample_dir / f"{stem}{COMPLETION_MARKER}")
    return recorded_outcomes(record) if record is not None else {}


def _written(suffix: str, outcomes: Dict[str, Tuple[str, str]]) -> bool:
    """Whether the donor's run wrote ``{stem}{suffix}``: a table of the core pass, or of a stage
    its record says ran.

    A stage the record holds no status for is refused before this is asked (`incomplete_reason`).
    """
    stage = stage_of(f"{suffix}.parquet")
    return stage is None or outcomes[stage][0] == "ran"


def _usable(base: Path, frame: Optional[pd.DataFrame]) -> pd.DataFrame:
    """``frame``, read for ``base``, a table the donor's run wrote: absent or without rows, it
    refuses the donor (`UnusableTableError`)."""
    if frame is None or frame.empty:
        raise UnusableTableError(base, "absent" if frame is None else "has no rows")
    return frame


def _gc_record(frame: pd.DataFrame) -> Optional[dict]:
    """The GC-bias input, from the FSC counts: the one spelling both routes use (`SHAPES`), since
    a second spelling of the same grouping is how the two models would drift."""
    needed = ["ultra_short", "core_short", "mono_nucl", "di_nucl", "long", "mean_gc"]
    if not all(c in frame.columns for c in needed):
        return None
    return {
        "gc": frame["mean_gc"].values,
        "short": (frame["ultra_short"] + frame["core_short"]).values,
        "intermediate": frame["mono_nucl"].values,
        "long": (frame["di_nucl"] + frame["long"]).values,
    }


def _ocf_record(frame: pd.DataFrame) -> Optional[pd.DataFrame]:
    """OCF as ``region_id``/``ocf``, accepting the older ``tissue``/``OCF``."""
    if "tissue" in frame.columns and "OCF" in frame.columns:
        frame = frame.rename(columns={"tissue": "region_id", "OCF": "ocf"})
    if "region_id" in frame.columns and "ocf" in frame.columns:
        return frame[["region_id", "ocf"]]
    return None


def _motif_record(
    sample_dir: Path,
    stem: str,
    suffix: str = "",
    table: str = "EndMotif",
) -> dict:
    """K-mer frequencies and the MDS score, from the files.

    The in-process path writes these tables into each donor's folder
    (``write_motif_files``) for both routes to read here. A ``run-all``
    directory has them too.

    The MDS score is read when present and recomputed otherwise. Recomputing is
    exact, not an approximation: ``compute_mds`` normalises its input, so
    frequencies and counts give the same entropy. An MDS table that is present
    and cannot be read is not absent: it refuses the donor (`_read`), as an
    unreadable motif table does. So does a motif table without rows or without
    its ``Motif`` and ``Frequency`` columns (`UnusableTableError`).
    """
    from krewlyzer.core.motif_processor import compute_mds

    base = sample_dir / f"{stem}.{table}{suffix}"
    frame = _usable(base, _read(base))
    if not {"Motif", "Frequency"}.issubset(frame.columns):
        raise UnusableTableError(base, "has no Motif and Frequency columns")
    kmers = dict(zip(frame["Motif"], frame["Frequency"]))

    # MDS is defined on *end* motifs, so it is not computed for breakpoints:
    # a number there would be a different statistic wearing the same name.
    if table != "EndMotif":
        return {"kmers": kmers, "mds": None}

    score: Optional[float] = None
    mds_frame = _read(sample_dir / f"{stem}.MDS{suffix}")
    if mds_frame is not None and "MDS" in mds_frame.columns and len(mds_frame):
        score = float(mds_frame["MDS"].iloc[0])
    if score is None:
        score = float(compute_mds(kmers))
        held = "no" if mds_frame is None else "no score in its"
        logger.debug(f"  {stem}: {held} MDS{suffix} table, recomputed from EndMotif")

    return {"kmers": kmers, "mds": score}


#: Why an entropy table is refused that reads and gives no ``{label: entropy}`` (`_entropy_record`),
#: by either route.
NO_ENTROPY = "has no label and entropy to take"


def _entropy_record(base: Path) -> Optional[dict]:
    """``{label: entropy}``, via the same two functions ``run-all`` uses, or None when the table is
    absent: an on-target entropy table is written only for an assay with regions of its own
    (`OPTIONAL_SUFFIXES`).

    ``process_sample`` builds ``tfbs_data`` by reading the file it just wrote,
    so calling the same pair here is not a reimplementation -- it is the same
    code on the same input, and cannot drift from it. A table without rows, or
    without a label and an entropy to take, refuses the donor (`UnusableTableError`).
    """
    from krewlyzer.core.region_entropy_processor import (
        extract_entropy_data,
        load_entropy_tsv,
    )

    path = _table_path(base)
    if path is None:
        return None
    try:
        # `load_entropy_tsv` reads exactly this file, as `_read` does; going
        # through it rather than `_read` keeps this identical to what
        # `process_sample` does with the very same file.
        frame = load_entropy_tsv(path)
    except Exception as exc:
        raise UnreadableTableError(path, exc) from exc
    _usable(base, frame)
    try:
        record = extract_entropy_data(frame)
    except Exception as exc:
        # Read, but without the columns this baseline takes: not unreadable.
        raise UnusableTableError(base, f"{NO_ENTROPY} ({type(exc).__name__})") from exc
    if not record:
        raise UnusableTableError(base, NO_ENTROPY)
    return record


def _depth_record(frame: pd.DataFrame, key: str) -> Optional[Dict[str, float]]:
    """``{key: normalized_depth}`` for the FSC gene and region tables, or None for a table without
    the columns it is built from.

    ``key`` is ``"gene"`` for the gene table; the region table has no single
    id column, so its key is built from its coordinates.
    """
    needed = {
        "normalized_depth",
        *(("gene",) if key == "gene" else ("chrom", "start", "end")),
    }
    if not needed.issubset(frame.columns):
        return None
    if key == "gene":
        ids = frame["gene"]
    else:
        ids = (
            frame["chrom"].astype(str)
            + ":"
            + frame["start"].astype(str)
            + "-"
            + frame["end"].astype(str)
        )
    return dict(zip(ids, frame["normalized_depth"]))


#: How each input read from a table is built from the table's frame, where it is not the frame
#: itself (`collect`, by which both routes read their donors). Each gives None for a table without
#: the columns its input is built from (`lacks_columns`).
SHAPES: Dict[str, Callable[[pd.DataFrame], Any]] = {
    "gc": _gc_record,
    "gc_ontarget": _gc_record,
    "ocf": _ocf_record,
    "ocf_ontarget": _ocf_record,
    "ocf_offtarget": _ocf_record,
    "fsc_gene": lambda frame: _depth_record(frame, "gene"),
    "fsc_region": lambda frame: _depth_record(frame, "region"),
}


#: The columns the WPS-background block is built from (`build._compute_wps_background_baseline`):
#: the group, its repeat length and periodicity, and whether that length sits at the edge of the
#: band it was searched in.
WPS_BACKGROUND_COLUMNS = (
    "group_id",
    "nrl_bp",
    "periodicity_score",
    "nrl_at_band_limit",
)

#: The columns the Region-MDS exon baseline is built from (`build._compute_region_mds_exon_baseline`).
MDS_EXON_COLUMNS = ("gene", "name", "mds")


def _with(*columns: str) -> Callable[[pd.DataFrame], bool]:
    """Whether a frame has every one of ``columns``."""
    return lambda frame: all(c in frame.columns for c in columns)


def _size_bins(frame: pd.DataFrame) -> bool:
    """Whether a frame has a size-bin column (`SIZE_BIN`), what the FSD baselines take."""
    return any(SIZE_BIN.match(str(c)) for c in frame.columns)


def _wps_regions(frame: pd.DataFrame) -> bool:
    """Whether a frame has the region key the WPS baselines are built by."""
    return "region_id" in frame.columns or "group_id" in frame.columns


#: Whether each table handed on by path has what its baseline is built from: the Python builders'
#: columns (above) and the Rust readers' (`pon_builder.rs`: a size bin, a ``region_id`` or
#: ``group_id``, and ``gene`` with ``mds_mean``). Checked at collection, as `SHAPES` is for the
#: inputs shaped here, so a donor without them is refused by name. The builders refuse such a table
#: too, and there it stopped the whole build, --allow-failures or not.
BUILT_FROM: Dict[str, Callable[[pd.DataFrame], bool]] = {
    "fsd_paths": _size_bins,
    "fsd_ontarget_paths": _size_bins,
    "wps_paths": _wps_regions,
    "wps_panel_paths": _wps_regions,
    "wps_background_paths": _with(*WPS_BACKGROUND_COLUMNS),
    "mds_gene_paths": _with("gene", "mds_mean"),
    "mds_exon_paths": _with(*MDS_EXON_COLUMNS),
}


def lacks_columns(name: str) -> str:
    """Why a table is refused that its ``name`` input cannot be built from (`SHAPES`,
    `BUILT_FROM`)."""
    return f"lacks the columns the {name} input is built from"


def collect(sample_dirs: List[Path]) -> Tuple[CollectedInputs, List[Tuple[Path, str]]]:
    """Read every baseline input from a list of per-sample directories, in the order of their
    donors' names, as each folder's record names its donor (`sample_stem`), whatever the folder is
    called. Both routes read their donors here, `--from-outputs` the folders it is given and the
    in-process build those it made. The baselines sum over donors in the order they are read, so
    in that order one cohort gives one PON, whatever order it was listed in, its donors finished
    in, or its folders are named in.

    Returns the collected inputs and the directories that were refused, each
    with the reason. Callers decide whether a refusal is fatal; nothing is
    dropped without being reported.

    A table that exists and cannot be read refuses its donor whole, by the
    file's name and the error's class (`UnreadableTableError`), and the donor
    gives no input. Left out of that table's input alone, it was counted by
    the cohort digest (`sample_ids`) and the inputs whose tables did read, and
    `n_samples` (the GC records) and the baselines disagreed on who went in.
    So does a table its run wrote that has no rows, or lacks the columns its
    input takes (`UnusableTableError`). A stage its record says did not run
    leaves the donor out of that stage's inputs alone, with the reason
    (`CollectedInputs.excluded`).
    """
    collected = CollectedInputs()
    skipped: List[Tuple[Path, str]] = []

    for sample_dir in sorted(sample_dirs, key=lambda d: (sample_stem(d) or "", d.name)):
        reason = incomplete_reason(sample_dir)
        if reason:
            skipped.append((sample_dir, reason))
            continue

        stem = sample_stem(sample_dir)
        assert stem is not None  # incomplete_reason would have caught it
        try:
            donor = _donor_inputs(sample_dir, stem)
        except (UnreadableTableError, UnusableTableError) as exc:
            skipped.append((sample_dir, str(exc)))
            continue
        for name in (f.name for f in fields(CollectedInputs)):
            if name == "excluded":
                for input_name, reasons in donor.excluded.items():
                    collected.excluded.setdefault(input_name, []).extend(reasons)
            else:
                getattr(collected, name).extend(getattr(donor, name))

    return collected, skipped


def _donor_inputs(sample_dir: Path, stem: str) -> CollectedInputs:
    """One donor's inputs, each table read whole, each through what its record says of the stage
    that writes it.

    A stage the record says did not run gives no input, whatever its folder holds: beside a
    failed stage can be what it wrote before it failed, or an earlier run's table run-all did not
    remove (a single tool's, an earlier version's), and read by its presence either went into the
    baseline as this run's (#99). The donor is left out of that stage's inputs alone, with
    the reason (`CollectedInputs.excluded`). A table its run wrote refuses the donor when it cannot
    be read (`UnreadableTableError`), or has no rows or lacks the columns its input is built from
    (`UnusableTableError`), before any of the donor's inputs reach the cohort's.
    """
    outcomes = stage_outcomes(sample_dir, stem)
    left_out = stage_exclusions(outcomes)
    # A record whose motifs were unavailable is a fragment BED's: only a BED leaves them so.
    kind = "bed" if outcomes["motif"][0] == "unavailable" else "bam"
    donor = CollectedInputs(
        sample_ids=[stem],
        input_kinds=[kind],
    )

    def path(name: str) -> Path:
        """The donor's table the input ``name`` (a field of `CollectedInputs`) is read from."""
        return sample_dir / f"{stem}{INPUT_TABLES[name]}"

    def leave_out(reason: str, *inputs: str) -> None:
        for name in inputs:
            donor.excluded.setdefault(name, []).append(reason)

    def wrote(*inputs: str) -> bool:
        """Whether the donor's run wrote the one table ``inputs`` (fields of `CollectedInputs`)
        are built from. When not, the donor is left out of each, with what its record says of the
        stage, and a file there is another run's and is not read."""
        reason = left_out.get(inputs[0])
        if reason is None:
            return True
        leave_out(reason, *inputs)
        stage = stage_of(f"{INPUT_TABLES[inputs[0]]}.parquet")
        assert stage is not None  # a reason comes only from a stage's status
        left = _table_path(path(inputs[0]))
        message = f"  {stem}: left out of {', '.join(inputs)}: {reason}"
        status = outcomes[stage][0]
        if left is not None:
            logger.warning(f"{message}; {left.name} is another run's and was not read")
        elif status == "not_requested" or (
            kind == "bed" and status == "unavailable" and stage in READ_FROM_ALIGNMENTS
        ):
            # A configuration, not a failure: a WGS run asks for no on-target table, and a fragment
            # BED has no alignment records. Each block counts the donors it left out.
            logger.debug(message)
        else:
            logger.warning(message)
        return False

    # --- tables Rust reads by path -----------------------------------
    # Each path input, and the input its frame goes to for the FSD tables (the Python-side
    # aggregate).
    path_targets: Tuple[Tuple[str, Optional[str]], ...] = (
        ("fsd_paths", "fsd"),
        ("fsd_ontarget_paths", "fsd_ontarget"),
        ("wps_paths", None),
        ("wps_panel_paths", None),
        ("wps_background_paths", None),
        ("mds_gene_paths", None),
        ("mds_exon_paths", None),
    )
    # Paths handed on verbatim. WPS goes to a Rust parquet reader and FSD
    # to a Rust plain-TSV one; `_compute_fsd_baseline` hands it a plain TSV of
    # each `.FSD.parquet` (`_as_plain_tsv`).
    #
    # Each is read whole here first, so a donor with a table that cannot be read, or without the
    # columns its baseline is built from (`BUILT_FROM`), is refused before any of its inputs
    # reach the cohort's. The Rust readers
    # refuse such a table too, by name (#99); they once skipped it at INFO, and
    # the WPS one retried a damaged page without end.
    for path_input, frame_input in path_targets:
        inputs = (path_input, frame_input) if frame_input else (path_input,)
        if not wrote(*inputs):
            continue
        base = path(path_input)
        frame = _usable(base, _read(base))
        if not BUILT_FROM[path_input](frame):
            raise UnusableTableError(base, lacks_columns(path_input))
        getattr(donor, path_input).append(str(_table_path(base)))
        if frame_input:
            getattr(donor, frame_input).append(frame)

    # --- GC bias, OCF and FSC depths, shaped from their frames -----------
    for name, shape in SHAPES.items():
        if not wrote(name):
            continue
        base = path(name)
        record = shape(_usable(base, _read(base)))
        if record is None:
            raise UnusableTableError(base, lacks_columns(name))
        getattr(donor, name).append(record)

    # --- motifs -------------------------------------------------------
    motif_targets: Tuple[Tuple[str, str, str], ...] = (
        ("EndMotif", "", "mds"),
        ("EndMotif", ".ontarget", "mds_ontarget"),
        ("BreakPointMotif", "", "breakpoint_motif"),
        ("BreakPointMotif", ".ontarget", "breakpoint_motif_ontarget"),
    )
    for table, suffix, name in motif_targets:
        if wrote(name):
            getattr(donor, name).append(
                _motif_record(sample_dir, stem, suffix, table=table)
            )

    # --- region entropy -------------------------------------------------
    for name in ("tfbs", "tfbs_ontarget", "atac", "atac_ontarget"):
        if not wrote(name):
            continue
        entropy = _entropy_record(path(name))
        if entropy is not None:
            getattr(donor, name).append(entropy)
        else:
            # An on-target table, which its stage writes only for an assay with entropy regions
            # of its own (`OPTIONAL_SUFFIXES`): the assay's, not the donor's, so not a warning.
            reason = unwritten_reason(name)
            leave_out(reason, name)
            logger.debug(f"  {stem}: left out of {name}: {reason}")

    return donor


def cohort_kind(collected: CollectedInputs) -> str:
    """What the cohort was read from, as its donors' records say (`CollectedInputs.input_kinds`):
    ``"bam"``, ``"bed"``, or ``"mixed"``. Recorded in the PON, where the gate reads whether its
    BAM-only blocks were to be expected (`pon_gate.FROM_BAMS`)."""
    kinds = set(collected.input_kinds)
    assert kinds, "no donor was collected"
    return kinds.pop() if len(kinds) == 1 else "mixed"


def describe(collected: CollectedInputs) -> str:
    """A one-line-per-input summary, for the build log.

    Printed before aggregation so a cohort that is short of one input is
    visible up front rather than inferred afterwards from a missing block.
    """
    counts: List[Any] = [
        ("gc", len(collected.gc)),
        ("fsd", len(collected.fsd_paths)),
        ("wps", len(collected.wps_paths)),
        ("wps_background", len(collected.wps_background_paths)),
        ("ocf", len(collected.ocf)),
        ("mds", len(collected.mds)),
        ("mds_gene", len(collected.mds_gene_paths)),
        ("mds_exon", len(collected.mds_exon_paths)),
        ("tfbs", len(collected.tfbs)),
        ("atac", len(collected.atac)),
        ("fsc_gene", len(collected.fsc_gene)),
        ("fsc_region", len(collected.fsc_region)),
    ]
    n = len(collected.sample_ids)
    short = [f"{name} {got}/{n}" for name, got in counts if got != n]
    full = ", ".join(f"{name} {got}" for name, got in counts)
    line = f"collected from {n} samples: {full}"
    if short:
        line += f"\n  short of the cohort: {', '.join(short)}"
    for name, reasons in sorted(collected.excluded.items()):
        counted = ", ".join(
            f"{k} {reason}" for reason, k in Counter(reasons).most_common()
        )
        line += f"\n  left out of {name} by their records: {counted}"
    return line

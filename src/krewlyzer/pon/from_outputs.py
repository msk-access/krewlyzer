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

One difference is unavoidable and worth stating plainly. ``.EndMotif.tsv``
stores ``Frequency`` rounded to six decimals, while the in-process path passes
unrounded ``kmer_frequencies`` through memory. Any file-based route inherits
that rounding. At a typical k-mer frequency of 0.0039 and a cross-donor sigma
of 2.7e-4, one rounding step is 0.37% of sigma: the two routes agree on sigma
to within 0.08% and on z to within about 0.002. Pinned by
``test_the_two_routes_agree``. Since Parquet is the product and the product is
what rounds, this is the precision that actually exists.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field, fields
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Tuple

import pandas as pd

from krewlyzer.core.gc_assets import FACTOR_KINDS, gc_populations_needed
from krewlyzer.core.output_provenance import (
    FILTER_FIELDS,
    bed_as_extracted,
    comparable_setting,
    extraction_wrote_no_factor_table,
    filters_vouched,
)
from krewlyzer.core.output_utils import (
    LABEL_COLUMNS,
    REGENERATE_SAMPLE,
    TABLE_EXTENSIONS,
    NamesStoredAsNumbersError,
    arrow_type_is_text,
    number_column_reason,
    number_names,
    read_exact_table,
    resolve_table_path,
)

logger = logging.getLogger("build-pon")


def unreadable_reason(path: Path, exc: BaseException) -> str:
    """What a refusal says of the table at ``path`` that reading raised ``exc``.

    The file's name and the error's class, never the error's message: an operating system's names
    the whole path, and sample folders are named for the patient. The class is named with its
    module unless it is a builtin, since some say nothing alone (zlib's is ``error``). A refusal of
    names stored as numbers keeps its message: the file's name, the column and what to do.
    """
    if isinstance(exc, NamesStoredAsNumbersError):
        return str(exc)
    kind = type(exc)
    name = (
        kind.__qualname__
        if kind.__module__ == "builtins"
        else f"{kind.__module__}.{kind.__qualname__}"
    )
    return f"{path.name}: cannot be read ({name})"


class UnreadableTableError(Exception):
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


#: The record every run writes beside its tables, ``{stem}.metadata``: run-all and `extract` at
#: extraction, and the in-process build for each donor it keeps. Held without an extension and
#: found in any format (`_table_path`), since `--output-format` decides which. Not ``.MDS.gene``,
#: the last table run-all writes: Region-MDS is an optional stage, so a donor run without it was
#: refused as a run that never finished.
COMPLETION_MARKER = ".metadata"

#: Files an aggregation cannot proceed without, beyond the marker.
#:
#: Deliberately short. A sample missing an optional on-target table is a
#: panel-mode question, not a broken sample, and refusing it would make this
#: route unusable on WGS output.
REQUIRED_SUFFIXES = (
    ".fsc_counts",
    ".FSD",
    ".WPS",
    ".WPS_background",
    ".EndMotif",
)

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
    # Motifs, and the MDS score recomputed from them when its table is absent.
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

    #: Sample stems, in directory order. Feeds the cohort digest, so it must
    #: hold what was actually aggregated rather than what was asked for.
    sample_ids: List[str] = field(default_factory=list)


def discover_samples(directory: Path) -> List[Path]:
    """Per-sample subdirectories of ``directory``, sorted.

    A ``run-all`` cohort is one directory per sample; so is the
    ``--keep-sample-outputs`` cache the in-process path writes. Sorted so a
    rebuild aggregates in the same order and the cohort digest is stable.
    """
    if not directory.is_dir():
        raise NotADirectoryError(f"not a directory: {directory}")
    return sorted(p for p in directory.iterdir() if p.is_dir())


def sample_stem(sample_dir: Path) -> Optional[str]:
    """The ``{stem}`` that this directory's files are named for.

    Taken from the marker file rather than the directory name: the two agree
    for ``run-all`` output but need not in general, and the files are what the
    readers below will open.
    """
    for extension in TABLE_EXTENSIONS:
        hits = sorted(sample_dir.glob(f"*{COMPLETION_MARKER}{extension}"))
        if hits:
            return hits[0].name[: -len(f"{COMPLETION_MARKER}{extension}")]
    return None


def incomplete_reason(sample_dir: Path) -> Optional[str]:
    """Why this directory cannot be aggregated, or None when it can.

    Returns a reason rather than a bool so the refusal can name the file. A
    build that drops a sample silently is how a cohort ends up smaller than
    its own metadata claims -- the same class as the downstream reader that
    swallows exceptions and yields an empty feature dict.
    """
    stem = sample_stem(sample_dir)
    if stem is None:
        return f"no {COMPLETION_MARKER} -- the run did not finish"
    missing = [
        s for s in REQUIRED_SUFFIXES if _table_path(sample_dir / f"{stem}{s}") is None
    ]
    if missing:
        return f"missing {', '.join(missing)}"
    # Names first: the GC and blacklist checks read the metadata table, and a reader refuses a
    # table that stores names as numbers by raising.
    try:
        return (
            names_reason(sample_dir, stem)
            or gc_reason(sample_dir, stem)
            or blacklist_reason(recorded_blacklist(sample_dir / f"{stem}.metadata"))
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

    The build reads a table's Parquet where there is one (`_table_path`), and a TSV reads back
    as text, so the Parquet is the only record of how the names were stored. For the same reason
    a Parquet whose schema or name columns cannot be read refuses the folder, by name: its names
    cannot be checked.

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
    meta = _read(sample_dir / f"{stem}.metadata")
    if meta is None or meta.empty or "gc_factors_offtarget" not in meta.columns:
        return (
            "written before the GC-lookup fix (no gc_factors_offtarget in its metadata), so it "
            "does not say which GC factor tables its extraction wrote, and a run-all folder's "
            "panel WPS, TFBS, ATAC and gene FSC may not be GC-corrected; re-run run-all on it "
            "(a BED donor: re-extract it)"
        )
    # The same rule as the in-process build (`require_gc_for_pon`): a panel donor needs both
    # tables, since its on-target features (gene FSC, panel WPS) use the on-target one.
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


def record_beside_bed(bed: Path) -> Path:
    """The record `extract` and run-all write beside a fragment BED: `{name}.metadata`, without
    its extension, for `{name}.bed.gz`.

    Beside the BED where extraction wrote it, placed as the build places it to read its fragments
    and find its GC factor tables (`output_provenance.bed_as_extracted`): a link to another
    extraction's BED is that extraction's, whatever record is beside the link.
    """
    bed = bed_as_extracted(bed)
    name = bed.name.removesuffix(".gz").removesuffix(".bed")
    return bed.parent / f"{name}.metadata"


def recorded_blacklist(record: Path) -> Optional[str]:
    """The blacklist an extraction applied, by `blacklist_digest` ("" for none), as the record at
    ``record`` (a path without its extension) says; None when there is none or it does not say.
    Raises `UnreadableTableError` when the record exists and cannot be read: it may say.
    """
    meta = _read(record)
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


def recorded_filters(record: Path) -> Optional[Dict[str, Any]]:
    """The read filters an extraction applied (`FILTER_FIELDS`), as the record at ``record`` (a
    path without its extension) names them; None when there is none, or it does not name every
    one (`filters_vouched`): a record written before they were recorded truthfully said 20/65/1000
    whatever its run used. Raises `UnreadableTableError` when the record exists and cannot be read.
    """
    meta = _read(record)
    if meta is None or meta.empty or not filters_vouched(meta):
        return None
    return {f: meta[f].iloc[0] for f in FILTER_FIELDS}


def filters_reason(
    recorded: Optional[Mapping[str, Any]], wanted: Mapping[str, Any]
) -> Optional[str]:
    """Why a donor whose extraction recorded the read filters ``recorded`` cannot enter the
    baseline, or None.

    ``wanted`` are the PON's, by `FILTER_FIELDS` name (`filter_settings`): the filters the build
    extracts its BAM donors with. Like the blacklist (`blacklist_reason`), they decide which
    fragments a donor holds, so a donor read with others is a donor of another population, and one
    whose record does not name them cannot be shown to be of this one. Asked of every donor the
    build does not extract, a BED (by the record beside it) and a `--from-outputs` folder, so the
    donors also agree with each other.

    Proper pairs are the one read filter build-pon takes as an option, and `run-all` and `extract`
    require them by default while build-pon does not: a donor that differs in nothing else is told
    which setting of the build takes it as it was read, the remedy of minutes rather than hours.
    """
    if recorded is None:
        return (
            "no record of the read filters it was extracted with (no metadata record of it "
            "names every filters_* field): written before they were recorded, or not by an "
            "extraction; re-extract it"
        )
    differing = {
        field: (
            comparable_setting(field, recorded[field]),
            comparable_setting(field, value),
        )
        for field, value in wanted.items()
        if comparable_setting(field, recorded[field])
        != comparable_setting(field, value)
    }
    if not differing:
        return None
    named = ", ".join(
        f"{field} {theirs or '(none)'} (the PON's {ours or '(none)'})"
        for field, (theirs, ours) in differing.items()
    )
    remedy = "re-extract it with the PON's"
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
    return f"extracted with other read filters than the PON's: {named}; {remedy}"


def _table_path(base: Path) -> Optional[Path]:
    """The file this route reads for ``base`` (a path without its extension), or None: its
    `.parquet` when the folder holds one, and otherwise its `.tsv` or `.tsv.gz`
    (`resolve_table_path`). Every table this module reads is found here.

    The Parquet, because it is the table `validate-output` judges and downstream reads: a TSV
    beside it is never read, so a stray or stale one cannot put into a baseline other values than
    the ones the gate passed. A folder without one is read from its TSV: the in-process build keeps
    its donors' tables as TSV (`--keep-sample-outputs`), and run-all and `extract` write TSV unless
    asked for Parquet.
    """
    parquet = base.parent / f"{base.name}.parquet"
    return parquet if parquet.exists() else resolve_table_path(base)


def _read(base: Path) -> Optional[pd.DataFrame]:
    """The table written for ``base`` (a path without its extension), or None when none was.

    Read from the file `_table_path` finds, and from exactly that file (`read_exact_table`). It is
    the file Rust is handed for the tables it reads by path, so a donor's table comes from one file
    whichever reader takes it, and it is the file a refusal names. (`read_table` recovered a
    `.tsv.gz` that `read_exact_table`, which the baseline builders use, refuses.)

    Raises `UnreadableTableError` for a table that exists and cannot be read, which refuses its
    donor. None would read it as absent, which every caller takes as a fact about the donor.
    """
    path = _table_path(base)
    if path is None:
        return None
    try:
        return read_exact_table(path)
    except Exception as exc:
        raise UnreadableTableError(path, exc) from exc


def _gc_record(frame: pd.DataFrame) -> Optional[dict]:
    """The GC-bias input, in the same shape the in-process path builds.

    Kept identical to `build_pon`'s inline version deliberately -- the two
    routes must produce the same model, and a second spelling of the same
    grouping is how they would drift.
    """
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
) -> Optional[dict]:
    """K-mer frequencies and the MDS score, from the files rather than memory.

    This is the one input the in-process path never wrote: ``process_sample``
    does not call ``write_motif_outputs``, so a ``--keep-sample-outputs`` cache
    has no ``EndMotif`` table even though the counts reached the model through
    memory. A ``run-all`` directory has it.

    The MDS score is read when present and recomputed otherwise. Recomputing is
    exact, not an approximation: ``compute_mds`` normalises its input, so
    frequencies and counts give the same entropy. An MDS table that is present
    and cannot be read is not absent: it refuses the donor (`_read`), as an
    unreadable motif table does.
    """
    from krewlyzer.core.motif_processor import compute_mds

    frame = _read(sample_dir / f"{stem}.{table}{suffix}")
    if frame is None or not {"Motif", "Frequency"}.issubset(frame.columns):
        return None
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


def _entropy_record(base: Path) -> Optional[dict]:
    """``{label: entropy}``, via the same two functions ``run-all`` uses.

    ``process_sample`` builds ``tfbs_data`` by reading the file it just wrote,
    so calling the same pair here is not a reimplementation -- it is the same
    code on the same input, and cannot drift from it.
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
    try:
        return extract_entropy_data(frame)
    except Exception as exc:
        # Read, but without the columns this baseline takes: not unreadable.
        logger.warning(
            f"  {path.name} has no label and entropy to take ({type(exc).__name__})"
        )
        return None


def _depth_map(base: Path, key: str) -> Optional[Dict[str, float]]:
    """``{key: normalized_depth}`` for the FSC gene and region tables.

    ``key`` is ``"gene"`` for the gene table; the region table has no single
    id column, so its key is built from coordinates exactly as the in-process
    path builds it.
    """
    frame = _read(base)
    if frame is None or "normalized_depth" not in frame.columns:
        return None
    if key == "gene":
        if "gene" not in frame.columns:
            return None
        ids = frame["gene"]
    else:
        if not {"chrom", "start", "end"}.issubset(frame.columns):
            return None
        ids = (
            frame["chrom"].astype(str)
            + ":"
            + frame["start"].astype(str)
            + "-"
            + frame["end"].astype(str)
        )
    return dict(zip(ids, frame["normalized_depth"]))


def collect(sample_dirs: List[Path]) -> Tuple[CollectedInputs, List[Tuple[Path, str]]]:
    """Read every baseline input from a list of per-sample directories.

    Returns the collected inputs and the directories that were refused, each
    with the reason. Callers decide whether a refusal is fatal; nothing is
    dropped without being reported.

    A table that exists and cannot be read refuses its donor whole, by the
    file's name and the error's class (`UnreadableTableError`), and the donor
    gives no input. Left out of that table's input alone, it was counted by
    the cohort digest (`sample_ids`) and the inputs whose tables did read, and
    `n_samples` (the GC records) and the baselines disagreed on who went in.
    An empty table, or one without the columns an input takes, still leaves
    its donor out of that input alone.
    """
    collected = CollectedInputs()
    skipped: List[Tuple[Path, str]] = []

    for sample_dir in sample_dirs:
        reason = incomplete_reason(sample_dir)
        if reason:
            skipped.append((sample_dir, reason))
            continue

        stem = sample_stem(sample_dir)
        assert stem is not None  # incomplete_reason would have caught it
        try:
            donor = _donor_inputs(sample_dir, stem)
        except UnreadableTableError as exc:
            skipped.append((sample_dir, str(exc)))
            continue
        for name in (f.name for f in fields(CollectedInputs)):
            getattr(collected, name).extend(getattr(donor, name))

    return collected, skipped


def _donor_inputs(sample_dir: Path, stem: str) -> CollectedInputs:
    """One donor's inputs, each table read whole.

    Raises `UnreadableTableError` for a table that exists and cannot be read,
    before any of the donor's inputs reach the cohort's.
    """
    donor = CollectedInputs(sample_ids=[stem])

    def path(suffix: str) -> Path:
        return sample_dir / f"{stem}{suffix}"

    # --- tables Rust reads by path -----------------------------------
    path_targets: Tuple[Tuple[str, List[str]], ...] = (
        (".FSD", donor.fsd_paths),
        (".FSD.ontarget", donor.fsd_ontarget_paths),
        (".WPS", donor.wps_paths),
        (".WPS.panel", donor.wps_panel_paths),
        (".WPS_background", donor.wps_background_paths),
        (".MDS.gene", donor.mds_gene_paths),
        (".MDS.exon", donor.mds_exon_paths),
    )
    # Paths handed on verbatim. WPS goes to a Rust parquet reader and FSD
    # to a Rust plain-TSV one; `_compute_fsd_baseline` normalises whatever
    # arrives (`_as_plain_tsv`), the `.FSD.parquet` of a run-all folder or
    # the `.FSD.tsv` the in-process build keeps.
    #
    # Each is read whole here first, the FSD tables as the frames below. The
    # Rust WPS reader skips a file it cannot open with an INFO line, and
    # retries one damaged past its footer without end; the Python builders left
    # one out with a warning or less. A damaged table left its donor out of that
    # one baseline and in every other, or the build never finished.
    read_as_frames = {".FSD", ".FSD.ontarget"}
    for suffix, path_bucket in path_targets:
        resolved = _table_path(path(suffix))
        if resolved is None:
            continue
        if suffix not in read_as_frames:
            _read(path(suffix))
        path_bucket.append(str(resolved))

    # --- GC bias ------------------------------------------------------
    gc_targets: Tuple[Tuple[str, List[dict]], ...] = (
        (".fsc_counts", donor.gc),
        (".fsc_counts.ontarget", donor.gc_ontarget),
    )
    for suffix, gc_bucket in gc_targets:
        frame = _read(path(suffix))
        gc_record = _gc_record(frame) if frame is not None else None
        if gc_record is not None:
            gc_bucket.append(gc_record)

    # --- FSD frames (the Python-side aggregate) -----------------------
    fsd_targets: Tuple[Tuple[str, List[pd.DataFrame]], ...] = (
        (".FSD", donor.fsd),
        (".FSD.ontarget", donor.fsd_ontarget),
    )
    for suffix, frames in fsd_targets:
        frame = _read(path(suffix))
        if frame is not None:
            frames.append(frame)

    # --- OCF ----------------------------------------------------------
    ocf_targets: Tuple[Tuple[str, List[pd.DataFrame]], ...] = (
        (".OCF", donor.ocf),
        (".OCF.ontarget", donor.ocf_ontarget),
        (".OCF.offtarget", donor.ocf_offtarget),
    )
    for suffix, frames in ocf_targets:
        frame = _read(path(suffix))
        ocf_frame = _ocf_record(frame) if frame is not None else None
        if ocf_frame is not None:
            frames.append(ocf_frame)

    # --- motifs -------------------------------------------------------
    motif_targets: Tuple[Tuple[str, str, List[dict]], ...] = (
        ("EndMotif", "", donor.mds),
        ("EndMotif", ".ontarget", donor.mds_ontarget),
        ("BreakPointMotif", "", donor.breakpoint_motif),
        ("BreakPointMotif", ".ontarget", donor.breakpoint_motif_ontarget),
    )
    for table, suffix, motif_bucket in motif_targets:
        motif = _motif_record(sample_dir, stem, suffix, table=table)
        if motif is not None:
            motif_bucket.append(motif)

    # --- region entropy -------------------------------------------------
    entropy_targets: Tuple[Tuple[str, List[dict]], ...] = (
        (".TFBS", donor.tfbs),
        (".TFBS.ontarget", donor.tfbs_ontarget),
        (".ATAC", donor.atac),
        (".ATAC.ontarget", donor.atac_ontarget),
    )
    for suffix, entropy_bucket in entropy_targets:
        entropy = _entropy_record(path(suffix))
        if entropy:
            entropy_bucket.append(entropy)

    # --- FSC depth maps -------------------------------------------------
    gene_map = _depth_map(path(".FSC.gene"), "gene")
    if gene_map:
        donor.fsc_gene.append(gene_map)
    region_map = _depth_map(path(".FSC.regions"), "region")
    if region_map:
        donor.fsc_region.append(region_map)

    return donor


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
    return line

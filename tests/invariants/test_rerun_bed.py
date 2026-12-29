"""A rerun into a sample's folder never changes the fragment BED under tables made from the old one.

`{sample}.metadata.parquet` is downstream's completion marker (invariant #2): whatever sits beside
it is read as one sample. Two reruns broke that while every stage still said `ran`:

- **run-all reused a BED extracted with other filters.** `extract --mapq 30` then `run-all` (mapq
  20) exited 0: the BED existed, so run-all kept it and extract's record, then read the BAM again
  at mapq 20 for the motif tables. Two filter sets under one record. The filters are now part of
  the configuration a rerun is checked against, and a BED whose record cannot vouch for its
  filters (written before they were recorded truthfully, or missing) is extracted again.
- **`extract` inferred "nothing was made from this BED" from the record's columns.** A run-all
  killed before its final stamp, or a folder written before provenance existed, holds feature
  tables beside a record that looks like extraction's alone, and `extract` with new filters
  replaced the BED and the marker beside them. It now also refuses when any table the output
  contract declares exists for the sample.
- **run-all reused a BED made by other code** (#99). A rerun after a code change kept the earlier
  commit's BED, GC factors and motif tables, and the record then named the new commit, so
  build-pon admitted the donor as the new code's. A BED is now reused only when the record names
  this run's commit and neither run had uncommitted changes.
"""

from __future__ import annotations

import gzip
import logging
import shutil

import pandas as pd
import pyarrow.parquet as pq
import pytest
from typer.testing import CliRunner

from conftest import OWN_COMMIT, requires_data
from krewlyzer import identity
from krewlyzer.cli import app
from krewlyzer.core import sample_processor
from krewlyzer.core.output_provenance import feature_tables
from krewlyzer.validate.contract import MOTIF_TABLES, STAGE_TABLES

from .runall import SAMPLE, record, synth_run_all, write_arms, write_vcf
from .synth import BASELINE, make_sample

#: Every run here is `OWN_COMMIT`'s, clean, but where a test says otherwise: a rerun reuses a BED
#: only when the record names this run's code, and the process's own may be dirty or unnamed.
pytestmark = [
    pytest.mark.invariant,
    requires_data,
    pytest.mark.usefixtures("one_commit"),
]

#: Each filter: what `extract` is given (not the default), run-all's option at its default, the
#: record column, and a second run-all value.
FILTERS = {
    "mapq": (("--mapq", "30"), ("mapq", 20), "filters_mapq", 30),
    "minlen": (("--minlen", "80"), ("minlen", 65), "filters_min_length", 80),
    "maxlen": (("--maxlen", "600"), ("maxlen", 1000), "filters_max_length", 600),
    "skip_duplicates": (
        ("--no-skip-duplicates",),
        ("skip_duplicates", True),
        "filters_skip_duplicates",
        False,
    ),
    "require_proper_pair": (
        ("--no-require-proper-pair",),
        ("require_proper_pair", True),
        "filters_require_proper_pair",
        False,
    ),
}

FILTER_COLUMNS = [column for _, _, column, _ in FILTERS.values()]


@pytest.fixture(scope="module")
def sample(tmp_path_factory):
    return make_sample(tmp_path_factory.mktemp("rerun_bed_in"), BASELINE)


def _files(out):
    return {p.name: p.stat().st_mtime_ns for p in sorted(out.iterdir()) if p.is_file()}


def _cli(*args):
    return CliRunner().invoke(app, [str(a) for a in args])


def _extract_args(sample, out, blacklist, *extra):
    return (
        "extract",
        "-i",
        sample.bam,
        "-r",
        sample.reference,
        "-o",
        out,
        "-s",
        SAMPLE,
        "-x",
        blacklist,
        "--skip-target-regions",
        "-F",
        "parquet",
        *extra,
    )


def _extract(sample, out, *extra):
    """`extract` with the settings `synth_run_all` uses, so only what a test adds differs."""
    return _cli(*_extract_args(sample, out, sample.assets.blacklist, *extra))


def _motif_args(sample, out, blacklist, *extra):
    """`motif` with the settings `synth_run_all` uses, so only what a test adds differs."""
    return (
        "motif",
        "-i",
        sample.bam,
        "-r",
        sample.reference,
        "-o",
        out,
        "-s",
        SAMPLE,
        "-x",
        blacklist,
        "--skip-target-regions",
        "--skip-pon",
        "-F",
        "parquet",
        *extra,
    )


def _no_blacklist(directory):
    """A blacklist of nothing: another blacklist than the synthetic one, as `-x` may give."""
    path = directory / "nothing.bed"
    path.write_text("")
    return path


def _copied_blacklist(sample, directory):
    """The synthetic blacklist at another path: the same blacklist."""
    copied = directory / "elsewhere" / sample.assets.blacklist.name
    copied.parent.mkdir()
    shutil.copy(sample.assets.blacklist, copied)
    return copied


def _bed_fragments(out):
    with gzip.open(out / f"{SAMPLE}.bed.gz", "rt") as fh:
        return sum(1 for _ in fh)


def _as_an_old_record(out):
    """Rewrite the record as one from before the filters were recorded truthfully: no
    duplicate/proper-pair columns, and 65 whatever the run used."""
    path = out / f"{SAMPLE}.metadata.parquet"
    frame = pd.read_parquet(path).drop(
        columns=["filters_skip_duplicates", "filters_require_proper_pair"]
    )
    frame.assign(filters_min_length=65).to_parquet(path, index=False)


# ── 1. The filters are part of the configuration ──────────────────────────────────────────────


@pytest.mark.parametrize("name", list(FILTERS))
def test_run_all_refuses_a_bed_extracted_with_other_filters(sample, tmp_path, name):
    """The review's case, for each filter: run-all kept extract's BED and its record, and wrote
    motif tables from the BAM under its own filters."""
    extract_args, (field, default), column, _ = FILTERS[name]
    out = tmp_path / "out"
    result = _extract(sample, out, *extract_args)
    assert result.exit_code == 0, result.output
    before = _files(out)

    code = synth_run_all(sample, out, **{field: default})

    assert code == 1, f"run-all accepted a BED made with another {name}"
    assert _files(out) == before, "a refused run-all wrote into the folder"


def test_run_all_with_the_same_filters_reuses_the_bed(sample, tmp_path):
    """The refusal is for other filters: with the same ones, run-all keeps extract's BED."""
    out = tmp_path / "out"
    assert _extract(sample, out, "--minlen", "80").exit_code == 0
    bed = (out / f"{SAMPLE}.bed.gz").stat().st_mtime_ns

    assert synth_run_all(sample, out, minlen=80) is None

    assert (out / f"{SAMPLE}.bed.gz").stat().st_mtime_ns == bed, "BED re-extracted"
    assert int(record(out)["filters_min_length"]) == 80


@pytest.mark.parametrize(
    "holds, asks, extracted_again, export, status, says",
    [
        ("BED", True, True, "new", "ran", "has no fragments file"),
        ("BED and export", True, False, "kept", "ran", None),
        ("BED and export", False, False, "kept", "ran", None),
        (
            "BED and export, of other code",
            False,
            True,
            "gone",
            "not_requested",
            "removed",
        ),
        ("BED, export deleted", True, True, "new", "ran", "has no fragments file"),
        (
            "BED, export of another folder",
            True,
            True,
            "new",
            "ran",
            "no fragments file",
        ),
    ],
)
def test_run_all_and_an_earlier_export(
    sample,
    tmp_path,
    monkeypatch,
    caplog,
    holds,
    asks,
    extracted_again,
    export,
    status,
    says,
):
    """The fragments file is one set with the BED it was written beside. It stays as long as that
    BED does, asked for again or not; a new BED replaces or removes it; and it is made only by
    extracting, so a run that asks for one and finds none, or one that its record does not name,
    extracts again."""
    out = tmp_path / "out"
    path = out / f"{SAMPLE}.fragments.parquet"
    bed = out / f"{SAMPLE}.bed.gz"
    made = _extract(
        sample, out, *(["--fragment-export"] if "and export" in holds else [])
    )
    assert made.exit_code == 0, made.output
    if "deleted" in holds:
        assert _extract(sample, out, "--fragment-export").exit_code == 0
        path.unlink()
    elif "another folder" in holds:
        path.write_bytes(b"another folder's")
    elif "other code" in holds:
        monkeypatch.setattr(identity, "code_identity", lambda: _code("b" * 40, False))
    before = _files(out)

    with caplog.at_level(logging.INFO):
        assert synth_run_all(sample, out, fragment_export=asks) is None

    after = _files(out)
    assert (after[bed.name] != before[bed.name]) is extracted_again
    if export == "gone":
        assert path.name not in after
    else:
        assert (after[path.name] == before.get(path.name)) is (export == "kept")
        assert pq.read_metadata(path).num_rows == _bed_fragments(out)
    assert record(out)["fragment_export_status"] == status
    assert record(out)["fragment_export_error"] == ""
    said = [r for r in caplog.records if says and says in r.getMessage()]
    assert bool(said) is bool(says), caplog.text
    if export == "gone":
        assert any(
            path.name in r.getMessage() and r.levelno == logging.WARNING for r in said
        )


def test_run_all_stops_on_a_reused_bed_it_cannot_read_to_the_end(
    sample, tmp_path, caplog
):
    """This code's BED, cut short afterwards (an interrupted copy of the folder): run-all reused
    it, counted the fragments before the cut and wrote every table for part of the sample, exit 0.
    Without its last block, the end-of-file marker, every line it holds still decodes.
    """
    out = tmp_path / "out"
    assert synth_run_all(sample, out) is None
    bed = out / f"{SAMPLE}.bed.gz"
    bed.write_bytes(bed.read_bytes()[:-28])
    before = _files(out)

    code = synth_run_all(sample, out)

    assert code == 1, "run-all read a BED cut short"
    assert f"{bed.name} is cut short" in caplog.text
    assert _files(out) == before, "a run-all that stopped wrote into the folder"


def _code(commit, dirty):
    return identity.CodeIdentity(commit, dirty, "checkout")


@pytest.mark.parametrize(
    "first, then, reused",
    [
        (_code(OWN_COMMIT, False), _code(OWN_COMMIT, False), True),
        (_code(OWN_COMMIT, False), _code("b" * 40, False), False),
        # Two sets of uncommitted changes at one commit look alike: neither is vouched for.
        (_code(OWN_COMMIT, True), _code(OWN_COMMIT, True), False),
        (_code(OWN_COMMIT, False), _code(OWN_COMMIT, True), False),
    ],
    ids=["same-commit", "another-commit", "both-uncommitted", "now-uncommitted"],
)
def test_run_all_reuses_a_bed_only_when_this_runs_code_made_it(
    sample, tmp_path, monkeypatch, first, then, reused
):
    out = tmp_path / "out"
    monkeypatch.setattr(identity, "code_identity", lambda: first)
    assert _extract(sample, out, "--minlen", "80").exit_code == 0
    bed = (out / f"{SAMPLE}.bed.gz").stat().st_mtime_ns

    monkeypatch.setattr(identity, "code_identity", lambda: then)
    assert synth_run_all(sample, out, minlen=80) is None

    assert ((out / f"{SAMPLE}.bed.gz").stat().st_mtime_ns == bed) is reused
    assert record(out)["krewlyzer_commit"] == then.commit


@pytest.mark.parametrize(
    "then, uxm_kept",
    [(_code("b" * 40, False), False), (_code(OWN_COMMIT, False), True)],
    ids=["another-commit", "same-commit"],
)
def test_a_rerun_stopped_after_extraction_leaves_no_table_of_the_earlier_code(
    sample, tmp_path, monkeypatch, caplog, then, uxm_kept
):
    """run-all at one commit, then at another, killed once it has extracted (a time limit, a
    preempted node). The new record named the new commit beside every table of the old one,
    unchanged: downstream read them as the new code's, a single tool at the new commit was
    admitted beside them, and a later run-all reused the old motif tables once a tool had stamped
    the record. UXM's table reads the BAM, not the BED, so it goes only with the code: at the same
    commit, extracting again because the first run fitted no GC factor table, it is still this
    code's. The synthetic run computes no UXM, so its table is planted."""
    out = tmp_path / "out"
    monkeypatch.setattr(identity, "code_identity", lambda: _code(OWN_COMMIT, False))
    assert synth_run_all(sample, out, gc_correct=False) is None
    assert feature_tables(out, SAMPLE), "the first run wrote no table: void"
    uxm = out / f"{SAMPLE}{STAGE_TABLES['uxm'][0]}"
    pd.DataFrame({"region": ["EARLIER_RUN"], "U": [1]}).to_parquet(uxm)
    bed = (out / f"{SAMPLE}.bed.gz").stat().st_mtime_ns
    monkeypatch.setattr(identity, "code_identity", lambda: then)

    def killed(*args, **kwargs):
        raise KeyboardInterrupt

    monkeypatch.setattr(sample_processor, "write_motif_tables", killed)
    with caplog.at_level(logging.WARNING), pytest.raises(KeyboardInterrupt):
        synth_run_all(sample, out)

    assert (out / f"{SAMPLE}.bed.gz").stat().st_mtime_ns != bed, "not extracted again"
    assert record(out)["krewlyzer_commit"] == then.commit
    assert feature_tables(out, SAMPLE) == []
    assert uxm.exists() is uxm_kept
    warned = " ".join(
        r.getMessage() for r in caplog.records if r.levelno >= logging.WARNING
    )
    assert (uxm.name in warned) is not uxm_kept, "a removal no warning names"


@pytest.mark.parametrize(
    "step, nth, retry_writes",
    [
        ("remove_earlier_tables", 1, True),
        # The BED's tables are left with no record, which the retry refuses.
        ("remove_earlier_tables", 2, False),
        ("remove_factor_tables", 1, True),
    ],
    ids=["first-removal", "second-removal", "factor-tables"],
)
@pytest.mark.parametrize(
    "stopped",
    [_code("b" * 40, False), _code(OWN_COMMIT, False)],
    ids=["new-code", "same-code"],
)
def test_a_rerun_stopped_while_clearing_then_retried_keeps_no_uxm_table_of_the_earlier_code(
    sample, tmp_path, monkeypatch, stopped, step, nth, retry_writes
):
    """run-all extracting again, stopped as it clears the earlier extraction (at its first or
    second removal of the earlier tables, or at the GC factor tables, after both), then run again
    by another commit. The stopped run was
    the other commit's, or the first one's, which keeps the UXM table (extracting again because
    the first run fitted no GC factor table). Once the earlier record was gone, nothing said
    whose the UXM table was, and the retry kept it under its own record. A retry may also refuse
    a folder whose tables no record vouches for; it must not vouch for the earlier UXM table.
    """
    out = tmp_path / "out"
    monkeypatch.setattr(identity, "code_identity", lambda: _code(OWN_COMMIT, False))
    assert synth_run_all(sample, out, gc_correct=False) is None
    uxm = out / f"{SAMPLE}{STAGE_TABLES['uxm'][0]}"
    pd.DataFrame({"region": ["EARLIER_RUN"], "U": [1]}).to_parquet(uxm)
    monkeypatch.setattr(identity, "code_identity", lambda: stopped)
    real = getattr(sample_processor, step)
    calls = []

    def interrupted(*args, **kwargs):
        calls.append(None)
        if len(calls) == nth:
            raise KeyboardInterrupt
        return real(*args, **kwargs)

    monkeypatch.setattr(sample_processor, step, interrupted)
    with pytest.raises(KeyboardInterrupt):
        synth_run_all(sample, out)
    monkeypatch.setattr(sample_processor, step, real)
    monkeypatch.setattr(identity, "code_identity", lambda: _code("b" * 40, False))

    assert synth_run_all(sample, out) == (None if retry_writes else 1)
    if retry_writes:
        assert record(out)["krewlyzer_commit"] == "b" * 40
        assert not uxm.exists(), "the earlier code's UXM table under the retry's record"


@pytest.mark.parametrize(
    "fmt", [("tsv",), ("tsv", "--compress"), ("both",)], ids=["tsv", "tsv.gz", "both"]
)
def test_a_record_in_any_format_compares_its_filters(sample, tmp_path, fmt):
    """Every other test here writes Parquet. A TSV record reads its filters back as text ("False"
    is truthy), and a rerun is judged from what it reads."""
    output_format, compress = fmt[0], "--compress" in fmt
    out = tmp_path / "out"
    args = [
        output_format if a == "parquet" else a
        for a in _extract_args(sample, out, sample.assets.blacklist, *fmt[1:])
    ]
    assert _cli(*args).exit_code == 0
    bed = (out / f"{SAMPLE}.bed.gz").stat().st_mtime_ns

    runs = dict(output_format=output_format, compress=compress)
    assert synth_run_all(sample, out, **runs) is None
    assert (out / f"{SAMPLE}.bed.gz").stat().st_mtime_ns == bed, "BED re-extracted"
    before = _files(out)

    assert synth_run_all(sample, out, skip_duplicates=False, **runs) == 1
    assert _files(out) == before, "a refused run-all wrote into the folder"


@pytest.mark.parametrize("name", list(FILTERS))
def test_run_all_records_the_filters_it_used(sample, tmp_path, name):
    """Two run-alls that differ in one filter record two different values (invariant #1)."""
    _, (field, default), column, other = FILTERS[name]
    recorded = []
    for value in (default, other):
        out = tmp_path / str(value)
        assert synth_run_all(sample, out, **{field: value}) is None
        recorded.append(record(out)[column])
    assert [type(default)(v) for v in recorded] == [default, other]


def test_extract_records_the_duplicate_and_proper_pair_filters(sample, tmp_path):
    """The two filters the record held no column for (invariant #1)."""
    recorded = {}
    for name, extra in (
        ("default", ()),
        ("lenient", ("--no-skip-duplicates", "--no-require-proper-pair")),
    ):
        out = tmp_path / name
        assert _extract(sample, out, *extra).exit_code == 0
        row = record(out)
        recorded[name] = (
            bool(row["filters_skip_duplicates"]),
            bool(row["filters_require_proper_pair"]),
        )
    assert recorded == {"default": (True, True), "lenient": (False, False)}


def test_extract_records_which_blacklist_it_applied(sample, tmp_path):
    """The blacklist decides which fragments the BED holds, as the read filters do: two extracts
    with different blacklists record two different values, and the same file at another path the
    same one (invariant #1). By content, not name: two files can share a name, and the bundled one
    sits at another path in every install."""
    recorded = {}
    for name, blacklist in (
        ("synthetic", sample.assets.blacklist),
        ("copy", _copied_blacklist(sample, tmp_path)),
        ("nothing", _no_blacklist(tmp_path)),
    ):
        out = tmp_path / name
        assert _cli(*_extract_args(sample, out, blacklist)).exit_code == 0
        recorded[name] = record(out)["filters_blacklist_sha256"]
    assert recorded["synthetic"] == recorded["copy"]
    assert recorded["synthetic"] != recorded["nothing"]
    assert all(isinstance(v, str) and len(v) == 64 for v in recorded.values())


def test_run_all_refuses_a_bed_extracted_with_another_blacklist(sample, tmp_path):
    """The second review's case: `extract -x nothing.bed`, then run-all with the synthetic
    blacklist, kept a BED holding the fragments run-all would have dropped."""
    out = tmp_path / "out"
    assert _cli(*_extract_args(sample, out, _no_blacklist(tmp_path))).exit_code == 0
    before = _files(out)

    code = synth_run_all(sample, out)

    assert code == 1, "run-all accepted a BED made with another blacklist"
    assert _files(out) == before, "a refused run-all wrote into the folder"


def test_run_all_reuses_a_bed_extracted_with_the_same_blacklist_elsewhere(
    sample, tmp_path
):
    out = tmp_path / "out"
    blacklist = _copied_blacklist(sample, tmp_path)
    assert _cli(*_extract_args(sample, out, blacklist)).exit_code == 0
    bed = (out / f"{SAMPLE}.bed.gz").stat().st_mtime_ns

    assert synth_run_all(sample, out) is None

    assert (out / f"{SAMPLE}.bed.gz").stat().st_mtime_ns == bed, "BED re-extracted"


def test_extract_with_another_blacklist_than_its_record_is_refused(sample, tmp_path):
    out = tmp_path / "out"
    assert _extract(sample, out).exit_code == 0
    before = _files(out)

    result = _cli(*_extract_args(sample, out, _no_blacklist(tmp_path)))

    assert result.exit_code == 1, result.output
    assert "filters_blacklist_sha256" in result.output
    assert _files(out) == before


def test_motif_with_another_blacklist_is_refused(sample, tmp_path):
    """`motif` applies the blacklist itself, reading the BAM: with another one its tables would
    count fragments the sample's BED does not hold."""
    out = tmp_path / "out"
    assert synth_run_all(sample, out) is None
    before = _files(out)

    result = _cli(*_motif_args(sample, out, _no_blacklist(tmp_path)))

    assert result.exit_code != 0, result.output
    assert "filters_blacklist_sha256" in result.output
    assert _files(out) == before


@pytest.mark.parametrize(
    "option, tool",
    [
        ("-x", "extract"),
        ("-x", "motif"),
        ("-x", "run-all"),
        ("-T", "extract"),
        ("-T", "motif"),
    ],
)
def test_a_directory_as_a_region_file_is_refused_in_one_line(
    sample, tmp_path, option, tool
):
    """Read as a file to take its digest, a directory raised `IsADirectoryError` (fourth review;
    for the target BED, #143's review). Refused where the file is resolved, as a missing one is.
    """
    out, directory = tmp_path / "out", tmp_path / "regions"
    directory.mkdir()
    if tool == "run-all":
        assert synth_run_all(sample, out, exclude_regions=directory) == 1
        return
    build = _extract_args if tool == "extract" else _motif_args
    if option == "-x":
        args = list(build(sample, out, directory))
    else:
        args = list(build(sample, out, sample.assets.blacklist))
        at = args.index("--skip-target-regions")
        args[at : at + 1] = ["-T", directory]
    result = _cli(*args)

    assert isinstance(result.exception, SystemExit), result.exception
    assert result.exit_code != 0, _message(result)
    assert "is a directory" in _message(result), _message(result)


def test_dev_null_as_the_blacklist_excludes_nothing(sample, tmp_path):
    """`-x /dev/null` is the usual way to say "exclude nothing". It is no regular file, and the
    directory check refused it as "a directory" (sixth review); it is read as an empty file is.
    """
    import hashlib

    out = tmp_path / "out"
    result = _cli(*_extract_args(sample, out, "/dev/null"))

    assert result.exit_code == 0, _message(result)
    assert record(out)["filters_blacklist_sha256"] == hashlib.sha256(b"").hexdigest()


@pytest.mark.parametrize("name", list(FILTERS))
def test_extract_with_other_filters_than_its_record_is_refused(sample, tmp_path, name):
    """As for the genome: the folder's filters are the folder's, whichever tool wrote them."""
    extract_args, _, column, _ = FILTERS[name]
    out = tmp_path / "out"
    assert _extract(sample, out, *extract_args).exit_code == 0
    before = _files(out)

    result = _extract(sample, out)

    assert result.exit_code == 1, result.output
    assert column in result.output
    assert _files(out) == before


@pytest.mark.parametrize("name", list(FILTERS))
def test_motif_with_other_filters_is_refused(sample, tmp_path, name):
    """`motif` reads the BAM, not the BED: with other filters its tables would come from
    fragments the sample's BED does not hold. Each of the five it takes, as `extract` does.
    """
    extract_args, _, column, _ = FILTERS[name]
    out = tmp_path / "out"
    assert synth_run_all(sample, out) is None
    before = _files(out)

    result = _cli(*_motif_args(sample, out, sample.assets.blacklist, *extract_args))

    assert result.exit_code != 0, result.output
    assert column in result.output
    assert _files(out) == before


def _region_mds_args(sample, out, *extra):
    return (
        "region-mds",
        sample.bam,
        sample.reference,
        out,
        "-s",
        SAMPLE,
        "--skip-pon",
        "-F",
        "parquet",
        *extra,
    )


@pytest.mark.parametrize("name", ["mapq", "minlen", "maxlen"])
def test_region_mds_with_other_filters_is_refused(sample, tmp_path, name):
    """The three filters `region-mds` takes; it always drops duplicates and takes no pairing."""
    extract_args, _, column, _ = FILTERS[name]
    out = tmp_path / "out"
    assert synth_run_all(sample, out) is None
    before = _files(out)

    result = _cli(*_region_mds_args(sample, out, *extract_args))

    assert result.exit_code != 0, result.output
    assert column in result.output
    assert _files(out) == before


def _mfsd(sample, out, vcf, *extra):
    return _cli(
        "mfsd",
        "-i",
        sample.bam,
        "-V",
        vcf,
        "-g",
        sample.reference,
        "-o",
        out,
        "-s",
        SAMPLE,
        "--output-format",
        "parquet",
        *extra,
    )


@pytest.mark.parametrize(
    "option,column",
    [
        (("--mapq", "30"), "filters_mapq"),
        (("--minlen", "80"), "filters_min_length"),
        (("--maxlen", "600"), "filters_max_length"),
        (("--no-skip-duplicates",), "filters_skip_duplicates"),
        (("--no-require-proper-pair",), "filters_require_proper_pair"),
    ],
)
def test_mfsd_with_other_filters_is_refused(sample, tmp_path, option, column):
    """`mfsd` reads the BAM, as `motif` does, and run-all gives it the sample's five read filters
    (`--mfsd-bam` included)."""
    out = tmp_path / "out"
    assert synth_run_all(sample, out) is None
    vcf = write_vcf(tmp_path / "variants.vcf")
    before = _files(out)

    result = _mfsd(sample, out, vcf, *option)

    assert result.exit_code == 1, result.output
    assert column in result.output
    assert _files(out) == before


def _bam_of_pairs(path, reads):
    """R1 reads over chr1:1001, each flagged a proper pair or not."""
    import pysam

    header = {"HD": {"VN": "1.0"}, "SQ": [{"LN": 10000, "SN": "chr1"}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        for i, (base, length, proper) in enumerate(reads):
            read = pysam.AlignedSegment()
            read.query_name = f"read{i}"
            read.query_sequence = base * 5
            read.flag = 0x41 | (0x2 if proper else 0)  # paired, R1
            read.reference_id = 0
            read.reference_start = 1000
            read.mapping_quality = 60
            read.cigar = ((0, 5),)
            read.template_length = length
            bam.write(read)
    pysam.sort("-o", str(path), str(path))
    pysam.index(str(path))
    return path


@pytest.mark.parametrize("require_proper_pair", [True, False])
def test_run_all_gives_mfsd_its_proper_pair_filter(
    sample, tmp_path, require_proper_pair
):
    """run-all ran mFSD without the proper-pair filter whatever it was given, while the record
    said the filter applied. Through `--mfsd-bam`, a BAM with improper pairs at the variant:
    the filter decides whether they count, and the record says what mFSD applied."""
    mfsd_bam = _bam_of_pairs(
        tmp_path / "mfsd.bam",
        # (base at the variant, fragment length, proper pair)
        [("T", 150, True), ("A", 200, True), ("T", 150, False), ("A", 200, False)],
    )
    vcf = tmp_path / "variants.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t1001\t.\tA\tT\t.\t.\t.\n"
    )
    out = tmp_path / "out"

    assert (
        synth_run_all(
            sample,
            out,
            variants=vcf,
            mfsd_bam=mfsd_bam,
            require_proper_pair=require_proper_pair,
        )
        is None
    )

    row = pd.read_parquet(out / f"{SAMPLE}.mFSD.parquet").iloc[0]
    expected = (1, 1) if require_proper_pair else (2, 2)
    assert (int(row["ALT_Count"]), int(row["REF_Count"])) == expected
    assert bool(record(out)["filters_require_proper_pair"]) is require_proper_pair


def test_run_all_checks_the_mfsd_bam_against_its_filters(sample, tmp_path, capsys):
    """mFSD reads `--mfsd-bam` with the run's filters, so run-all samples it as it samples the
    main BAM: a consensus BAM (no proper-pair flag) under the filter would count no fragment.
    The refusal names the BAM and the flag, and suggests no rebuilt command line: one rebuilt
    from the main BAM dropped `--mfsd-bam` and `--variants`, so pasting it ran without mFSD.
    """
    mfsd_bam = _bam_of_pairs(
        tmp_path / "consensus.bam",
        [("T" if i % 2 else "A", 150 + i, False) for i in range(150)],
    )
    vcf = write_vcf(tmp_path / "variants.vcf")

    refused = tmp_path / "refused"
    capsys.readouterr()
    assert synth_run_all(sample, refused, variants=vcf, mfsd_bam=mfsd_bam) == 1
    assert not (refused / f"{SAMPLE}.metadata.parquet").exists()
    said = " ".join(capsys.readouterr().err.split())
    assert "consensus.bam" in said, said
    assert "--no-require-proper-pair" in said, said
    assert "krewlyzer run-all" not in said, said

    lenient = tmp_path / "lenient"
    assert (
        synth_run_all(
            sample,
            lenient,
            variants=vcf,
            mfsd_bam=mfsd_bam,
            require_proper_pair=False,
        )
        is None
    )
    assert (lenient / f"{SAMPLE}.mFSD.parquet").exists()


def test_mfsd_with_the_folders_filters_runs(sample, tmp_path):
    out = tmp_path / "out"
    assert synth_run_all(sample, out) is None
    vcf = write_vcf(tmp_path / "variants.vcf")

    result = _mfsd(sample, out, vcf)

    assert result.exit_code == 0, result.output
    assert (out / f"{SAMPLE}.mFSD.parquet").exists()


@pytest.mark.parametrize("state", ["record_before_filters_were_recorded", "no_record"])
def test_run_all_re_extracts_a_bed_its_record_cannot_vouch_for(sample, tmp_path, state):
    """A record from before the filters were recorded truthfully said 20/65/1000 whatever the run
    used, and has no `filters_skip_duplicates`: its values cannot be compared, so the guard lets
    the run through. The BED it describes is not trusted either: run-all extracts again under its
    own filters, rather than scoring a BED made with unknown ones. A BED with no record beside it
    (a run killed before writing one) is the same case."""
    fresh = tmp_path / "fresh"
    assert synth_run_all(sample, fresh) is None
    expected = _bed_fragments(fresh)

    out = tmp_path / "out"
    assert _extract(sample, out, "--minlen", "150").exit_code == 0
    assert _bed_fragments(out) < expected, "the two filters keep the same fragments"
    if state == "no_record":
        (out / f"{SAMPLE}.metadata.parquet").unlink()
    else:
        _as_an_old_record(out)

    assert synth_run_all(sample, out) is None

    assert (
        _bed_fragments(out) == expected
    ), "run-all scored a BED made with other filters"
    row = record(out)
    assert int(row["total_fragments"]) == expected
    assert all(c in row for c in FILTER_COLUMNS)


def test_an_old_record_is_not_refused_for_its_filters(sample, tmp_path):
    """Its 65 may not be what the run used, so a run with another value is let through (and
    re-extracts, above) rather than refused for a value nobody can trust."""
    out = tmp_path / "out"
    assert _extract(sample, out, "--minlen", "80").exit_code == 0
    _as_an_old_record(out)

    assert synth_run_all(sample, out, minlen=80) is None

    assert int(record(out)["filters_min_length"]) == 80


@pytest.mark.parametrize("bed", ["kept", "deleted"])
def test_run_all_does_not_re_extract_a_bed_tables_were_made_from(sample, tmp_path, bed):
    """A run-all folder from before the filters were recorded truthfully: its BED cannot be
    trusted, and cannot be replaced either, since every table beside it was made from it. A run
    killed after extracting would leave a new BED and a fresh record over the old tables. Refused,
    as `extract` is, before anything is written. The same when the BED was deleted to save space:
    the tables were still made from it, with filters nobody knows."""
    out = tmp_path / "out"
    assert synth_run_all(sample, out) is None
    _as_an_old_record(out)
    if bed == "deleted":
        (out / f"{SAMPLE}.bed.gz").unlink()
    before = _files(out)

    code = synth_run_all(sample, out)

    assert code == 1, "run-all replaced a BED its tables were made from"
    assert _files(out) == before


def test_run_all_re_extracts_a_deleted_bed_its_record_vouches_for(sample, tmp_path):
    """The refusal above is for a record that cannot say which filters made the tables. A current
    record can: the configuration guard has refused any other filters, so a deleted BED is
    extracted again with the same ones, beside the tables made from the first."""
    out = tmp_path / "out"
    assert synth_run_all(sample, out, minlen=80) is None
    expected = _bed_fragments(out)
    (out / f"{SAMPLE}.bed.gz").unlink()

    assert synth_run_all(sample, out, minlen=80) is None

    assert _bed_fragments(out) == expected
    assert int(record(out)["filters_min_length"]) == 80


def test_a_tool_reading_the_bam_warns_when_the_filters_cannot_be_compared(
    sample, tmp_path, caplog
):
    """`motif` cannot extract the BED again, as run-all does: over a record whose filters cannot
    be trusted, and nothing made from fragments beside it (the BED deleted), it is let through,
    and says so."""
    import logging

    out = tmp_path / "out"
    assert _extract(sample, out).exit_code == 0
    _as_an_old_record(out)
    (out / f"{SAMPLE}.bed.gz").unlink()
    with caplog.at_level(logging.WARNING):
        result = _cli(*_motif_args(sample, out, sample.assets.blacklist))
    assert result.exit_code == 0, result.output
    assert any(
        "filters" in r.getMessage() and r.levelno >= logging.WARNING
        for r in caplog.records
    ), "a filter check that could not be made went unsaid"


# ── 1b. Tables made with filters nobody recorded ─────────────────────────────────────────────
#
# Over a record that cannot say which filters made the sample's fragments, run-all refuses a
# folder holding tables (above); a tool reading the BAM refused nothing, and wrote its own beside
# them. One check now serves all four: `output_provenance.refuse_tables_of_unrecorded_filters`.


def _an_old_run_all_folder(sample, out):
    assert synth_run_all(sample, out) is None
    _as_an_old_record(out)
    return _files(out)


def _message(result):
    """The output as text, and on one line: Rich styles it under GITHUB_ACTIONS, and wraps it (in
    a box, for a usage error)."""
    from rich.text import Text

    return " ".join(Text.from_ansi(result.output).plain.replace("│", " ").split())


def _refused_for_unrecorded_filters(result, own):
    """Refused by the shared check, naming tables another step made and none of the tool's own."""
    message = _message(result)
    assert result.exit_code != 0, message
    assert "made with read filters its record does not name" in message, message
    assert f"among them {SAMPLE}." in message, message
    assert not any(f"{SAMPLE}{suffix}" in message for suffix in own), message


def test_motif_refuses_a_folder_of_tables_made_with_unrecorded_filters(
    sample, tmp_path
):
    """The second review's case: over an old record, `motif` warned and wrote motif tables from
    the BAM beside tables made from a BED nobody knows the filters of."""
    out = tmp_path / "out"
    before = _an_old_run_all_folder(sample, out)

    result = _cli(*_motif_args(sample, out, sample.assets.blacklist))

    _refused_for_unrecorded_filters(result, MOTIF_TABLES)
    assert _files(out) == before


def test_region_mds_refuses_a_folder_of_tables_made_with_unrecorded_filters(
    sample, tmp_path
):
    out = tmp_path / "out"
    before = _an_old_run_all_folder(sample, out)

    result = _cli(*_region_mds_args(sample, out))

    _refused_for_unrecorded_filters(result, STAGE_TABLES["region_mds"])
    assert _files(out) == before


def test_mfsd_refuses_a_folder_of_tables_made_with_unrecorded_filters(sample, tmp_path):
    out = tmp_path / "out"
    before = _an_old_run_all_folder(sample, out)
    vcf = write_vcf(tmp_path / "variants.vcf")

    result = _mfsd(sample, out, vcf)

    _refused_for_unrecorded_filters(result, STAGE_TABLES["mfsd"])
    assert _files(out) == before


def _bam_tool(tool, sample, out, tmp_path):
    """Run ``tool``, one of the three tools reading the BAM, into ``out``; and its own tables."""
    if tool == "motif":
        return _cli(*_motif_args(sample, out, sample.assets.blacklist)), MOTIF_TABLES
    if tool == "region-mds":
        return _cli(*_region_mds_args(sample, out)), STAGE_TABLES["region_mds"]
    vcf = write_vcf(tmp_path / "variants.vcf")
    return _mfsd(sample, out, vcf), STAGE_TABLES["mfsd"]


@pytest.mark.parametrize("tool", ["motif", "region-mds", "mfsd"])
def test_a_tool_reading_the_bam_refuses_an_old_folder_holding_its_bed(
    sample, tmp_path, tool
):
    """The third review's case: over an old `extract` record, `motif --minlen 150` only warned and
    ran, as none of its own tables were there yet; `fsd` then read the BED with nothing to check.
    Motif tables at minlen 150 beside an FSD from fragments nobody knows the filters of. The BED
    is made from fragments too, and these tools do not replace it."""
    out = tmp_path / "out"
    assert _extract(sample, out).exit_code == 0
    _as_an_old_record(out)
    before = _files(out)

    result, own = _bam_tool(tool, sample, out, tmp_path)

    _refused_for_unrecorded_filters(result, own)
    assert f"{SAMPLE}.bed.gz" in _message(result)
    assert _files(out) == before


def test_a_tools_own_earlier_tables_do_not_refuse_it(sample, tmp_path):
    """`motif` replaces its own tables, so those alone are no reason to refuse: an extract-and-
    motif folder whose record cannot vouch for its filters, and whose BED is gone, is still rerun
    by `motif`."""
    out = tmp_path / "out"
    assert _extract(sample, out).exit_code == 0
    assert _cli(*_motif_args(sample, out, sample.assets.blacklist)).exit_code == 0
    _as_an_old_record(out)
    (out / f"{SAMPLE}.bed.gz").unlink()

    result = _cli(*_motif_args(sample, out, sample.assets.blacklist))

    assert result.exit_code == 0, result.output


def test_a_tool_into_a_folder_without_a_record_is_not_refused(sample, tmp_path):
    """Without a record there is nothing to compare, and a single tool writes none
    (`record_stage_outcomes`), so it leaves no completion marker over the tables beside it: tools
    run by hand into one folder still run. run-all writes one, and refuses (above)."""
    out = tmp_path / "out"
    assert synth_run_all(sample, out) is None
    for record_file in out.glob(f"{SAMPLE}.metadata.*"):
        record_file.unlink()

    result = _cli(*_motif_args(sample, out, sample.assets.blacklist))

    assert result.exit_code == 0, result.output


def test_run_all_into_a_folder_of_tables_without_a_record_is_refused(sample, tmp_path):
    """run-all writes the completion marker: over tables nobody recorded the filters of, it would
    vouch for them as one sample's."""
    out = tmp_path / "out"
    assert synth_run_all(sample, out) is None
    for record_file in out.glob(f"{SAMPLE}.metadata.*"):
        record_file.unlink()
    before = _files(out)

    assert synth_run_all(sample, out) == 1
    assert _files(out) == before


# ── 1c. A BED read from another folder ───────────────────────────────────────────────────────
#
# The tools that read the BED are given it by path. `fsd -i A/S.bed.gz -o B` wrote B's FSD from
# A's fragments under B's record, whatever filters, or code, each record names (third review; #99).
# The five `run_features` tools share one check; `region-entropy` makes its own call.


def _fsd(sample, bed, out, targets=None):
    """`fsd` on ``bed``, writing into ``out``: with ``targets``, or without any."""
    arms = write_arms(sample.directory / "arms.validated.bed", sample)
    where = ("-T", targets) if targets else ("--skip-target-regions",)
    return _cli(
        "fsd",
        "-i",
        bed,
        "-o",
        out,
        "-s",
        SAMPLE,
        "-a",
        arms,
        *where,
        "--skip-pon",
        "-F",
        "parquet",
    )


def _region_entropy(sample, bed, out):
    return _cli(
        "region-entropy",
        "-i",
        bed,
        "-o",
        out,
        "-s",
        SAMPLE,
        "--skip-target-regions",
        "--skip-pon",
        "--output-format",
        "parquet",
    )


@pytest.mark.parametrize(
    "other, shown",
    [
        ("filters", "filters_min_length=65 in b/, 150 in a/"),
        ("commit", "code=eeeeeeeeeeee in b/, bbbbbbbbbbbb in a/"),
        ("unrecorded-code", "code=eeeeeeeeeeee in b/, unrecorded in a/"),
    ],
)
@pytest.mark.parametrize("tool", [_fsd, _region_entropy], ids=["fsd", "region-entropy"])
def test_a_bed_tool_refuses_a_bed_extracted_by_other_settings(
    sample, tmp_path, monkeypatch, one_commit, tool, other, shown
):
    """The review's case: `extract --minlen 150 -o a`, run-all into b, then a BED tool given a's
    BED into b, which would hold tables from two fragment sets under one record. So with a's BED
    made by another commit, or by code its record does not name: b's record would name this
    commit over another's tables, and build-pon would admit them as its own (#99)."""
    a, b = tmp_path / "a", tmp_path / "b"
    if other == "commit":
        made_by = identity.CodeIdentity("b" * 40, False, "checkout")
        monkeypatch.setattr(identity, "code_identity", lambda: made_by)
    assert (
        _extract(
            sample, a, *(("--minlen", "150") if other == "filters" else ())
        ).exit_code
        == 0
    )
    monkeypatch.setattr(identity, "code_identity", lambda: one_commit)
    if other == "unrecorded-code":
        a_record = a / f"{SAMPLE}.metadata.parquet"
        pd.read_parquet(a_record).drop(
            columns=list(identity.IDENTITY_COLUMNS)
        ).to_parquet(a_record, index=False)
    assert synth_run_all(sample, b) is None
    before = _files(b)

    result = tool(sample, a / f"{SAMPLE}.bed.gz", b)

    assert result.exit_code != 0, _message(result)
    assert shown in _message(result), _message(result)
    assert _files(b) == before


def test_a_bed_tool_reads_a_bed_extracted_elsewhere_with_the_folders_filters(
    sample, tmp_path
):
    """The refusal is for other filters: a BED from another folder with the same ones is read."""
    a, b = tmp_path / "a", tmp_path / "b"
    assert _extract(sample, a).exit_code == 0
    assert synth_run_all(sample, b) is None

    result = _fsd(sample, a / f"{SAMPLE}.bed.gz", b)

    assert result.exit_code == 0, result.output


@pytest.mark.parametrize(
    "unvouched",
    ["no_record_beside_the_bed", "old_record_beside_the_bed", "old_record_here"],
)
def test_a_bed_tool_refuses_a_bed_whose_filters_cannot_be_compared(
    sample, tmp_path, unvouched
):
    """A BED nobody recorded the filters of, or a folder whose record cannot say which filters
    its tables were made with: nothing could say whether both came from the same fragments.
    """
    a, b = tmp_path / "a", tmp_path / "b"
    assert _extract(sample, a).exit_code == 0
    assert synth_run_all(sample, b) is None
    if unvouched == "no_record_beside_the_bed":
        for record_file in a.glob(f"{SAMPLE}.metadata.*"):
            record_file.unlink()
    else:
        _as_an_old_record(a if unvouched == "old_record_beside_the_bed" else b)
    before = _files(b)

    result = _fsd(sample, a / f"{SAMPLE}.bed.gz", b)

    assert result.exit_code != 0, _message(result)
    assert "cannot be compared with the record in b/" in _message(result), _message(
        result
    )
    assert _files(b) == before


def test_a_bed_tool_reads_a_bed_from_elsewhere_into_a_folder_without_a_record(
    sample, tmp_path
):
    """As for every tool: without a record there is nothing to compare, and nothing there claims
    the folder's tables are one sample's. Tools run by hand, and Nextflow's, write so.
    """
    a, b = tmp_path / "a", tmp_path / "b"
    assert _extract(sample, a, "--minlen", "150").exit_code == 0

    result = _fsd(sample, a / f"{SAMPLE}.bed.gz", b)

    assert result.exit_code == 0, result.output


def _extract_as(sample, out, name, *extra):
    """`extract` as `_extract`, for the sample ``name``: another sample's BED and record."""
    args = list(_extract_args(sample, out, sample.assets.blacklist, *extra))
    args[args.index("-s") + 1] = name
    return _cli(*args)


@pytest.mark.parametrize("extra", [(), ("--minlen", "150")], ids=["same", "other"])
def test_a_bed_tool_refuses_another_samples_bed_in_the_folder(sample, tmp_path, extra):
    """The fourth review's case: in a folder two samples share, `fsd -i b/T.bed.gz -s S` read T's
    BED as the folder's own and rewrote S's FSD from T's fragments, under S's record. Another
    sample's fragments, whatever filters made them."""
    b = tmp_path / "b"
    assert synth_run_all(sample, b) is None
    assert _extract_as(sample, b, "T", *extra).exit_code == 0
    before = _files(b)

    result = _fsd(sample, b / "T.bed.gz", b)

    assert result.exit_code != 0, _message(result)
    assert f"T.bed.gz is not named {SAMPLE}.bed.gz" in _message(result), _message(
        result
    )
    assert _files(b) == before


def test_a_bed_tool_refuses_a_bed_extracted_for_another_genome(sample, tmp_path):
    """Another build is another fragment set as surely as another mapq is."""
    a, b = tmp_path / "a", tmp_path / "b"
    assert _extract(sample, a).exit_code == 0
    assert synth_run_all(sample, b) is None
    record_file = a / f"{SAMPLE}.metadata.parquet"
    pd.read_parquet(record_file).assign(genome="hg38").to_parquet(
        record_file, index=False
    )

    result = _fsd(sample, a / f"{SAMPLE}.bed.gz", b)

    assert result.exit_code != 0, _message(result)
    assert "genome=GRCh37 in b/, GRCh38 in a/" in _message(result), _message(result)


@pytest.mark.parametrize(
    "field, value, shown",
    [
        ("assay", "xs1", "assay=(none) in b/, xs1 in a/"),
        ("target_regions", "panel.bed", "target_regions=(none) in b/, panel.bed in a/"),
    ],
)
def test_a_bed_tool_refuses_a_bed_extracted_for_other_targets(
    sample, tmp_path, field, value, shown
):
    """The fifth review's case: a BED from another folder brings that folder's GC factor table,
    fitted on the off-target fragments its targets left, or on all of them."""
    a, b = tmp_path / "a", tmp_path / "b"
    assert _extract(sample, a).exit_code == 0
    assert synth_run_all(sample, b) is None
    record_file = a / f"{SAMPLE}.metadata.parquet"
    pd.read_parquet(record_file).assign(**{field: value}).to_parquet(
        record_file, index=False
    )

    result = _fsd(sample, a / f"{SAMPLE}.bed.gz", b)

    assert result.exit_code != 0, _message(result)
    assert shown in _message(result), _message(result)


def test_a_bed_tool_refuses_a_bed_beside_a_record_it_cannot_read(sample, tmp_path):
    """One line, not a traceback: a record nobody can read names no filters."""
    a, b = tmp_path / "a", tmp_path / "b"
    assert _extract(sample, a).exit_code == 0
    assert synth_run_all(sample, b) is None
    (a / f"{SAMPLE}.metadata.parquet").write_bytes(b"not a table")

    result = _fsd(sample, a / f"{SAMPLE}.bed.gz", b)

    assert isinstance(result.exception, SystemExit), result.exception
    assert result.exit_code == 1, _message(result)
    assert "cannot be read" in _message(result), _message(result)


def test_a_bed_tool_reads_its_own_bed_beside_an_old_record(sample, tmp_path):
    """The folder's own BED is the one its record describes, whatever the record holds: an old
    run-all folder's FSD is still rerun from its BED."""
    out = tmp_path / "out"
    assert synth_run_all(sample, out) is None
    _as_an_old_record(out)

    result = _fsd(sample, out / f"{SAMPLE}.bed.gz", out)

    assert result.exit_code == 0, result.output


def _link_bed(source, folder):
    """Links in `folder` to `source`'s BED and its index, as `ln -s` makes them."""
    folder.mkdir(exist_ok=True)
    for name in (f"{SAMPLE}.bed.gz", f"{SAMPLE}.bed.gz.tbi"):
        (folder / name).unlink(missing_ok=True)
        if (source / name).exists():
            (folder / name).symlink_to(source / name)


def test_a_bed_tool_reads_a_link_to_the_folders_own_bed(sample, tmp_path):
    """A link is judged by the file it points to: `fsd -i c/S.bed.gz -o b` over
    `c/S.bed.gz -> b/S.bed.gz` reads b's own BED, and was refused as "c/ holds no record of S"
    (sixth review)."""
    b, c = tmp_path / "b", tmp_path / "c"
    assert synth_run_all(sample, b) is None
    _link_bed(b, c)

    result = _fsd(sample, c / f"{SAMPLE}.bed.gz", b)

    assert result.exit_code == 0, _message(result)


def test_a_bed_tool_refuses_a_link_in_the_folder_to_a_bed_extracted_with_other_filters(
    sample, tmp_path
):
    """The same rule from the other side: named as the folder's own, `b/S.bed.gz -> a/S.bed.gz`
    holds a's fragments, and was read under b's record."""
    a, b = tmp_path / "a", tmp_path / "b"
    assert _extract(sample, a, "--minlen", "150").exit_code == 0
    assert synth_run_all(sample, b) is None
    _link_bed(a, b)
    before = _files(b)

    result = _fsd(sample, b / f"{SAMPLE}.bed.gz", b)

    assert result.exit_code != 0, _message(result)
    assert "filters_min_length=65 in b/, 150 in a/" in _message(result), _message(
        result
    )
    assert _files(b) == before


def _hold_bed(folder, held):
    """`folder`'s BED and index moved to `held` and linked back, as git-annex, DataLad and DVC
    hold a file: under another name, with no record of that name beside it."""
    for name in (f"{SAMPLE}.bed.gz", f"{SAMPLE}.bed.gz.tbi"):
        if (folder / name).exists():
            target = held.with_name(held.name + name.removeprefix(f"{SAMPLE}.bed.gz"))
            target.parent.mkdir(exist_ok=True)
            (folder / name).rename(target)
            (folder / name).symlink_to(target)


@pytest.mark.parametrize(
    "held",
    ["store/SHA256E-s1--0a1b.bed.gz", "b/S.v1.bed.gz"],
    ids=["annex", "versioned"],
)
def test_a_bed_tool_reads_its_own_bed_held_under_another_name(sample, tmp_path, held):
    """`b/S.bed.gz` a link to an annex object or a versioned file is the folder's own BED. Judged
    by the name it points to, it was refused as "not named S.bed.gz" (seventh review).
    """
    b = tmp_path / "b"
    assert synth_run_all(sample, b) is None
    _hold_bed(b, tmp_path / held)

    result = _fsd(sample, b / f"{SAMPLE}.bed.gz", b)

    assert result.exit_code == 0, _message(result)


def test_a_bed_tool_refuses_a_link_to_an_annexed_bed_extracted_with_other_filters(
    sample, tmp_path
):
    """`b/S.bed.gz -> a/S.bed.gz -> <annex object>`: the link is followed to a's BED, the last file
    extraction named, and a's record is compared, not the object's name."""
    a, b = tmp_path / "a", tmp_path / "b"
    assert _extract(sample, a, "--minlen", "150").exit_code == 0
    assert synth_run_all(sample, b) is None
    _hold_bed(a, tmp_path / "store" / "SHA256E-s1--0a1b.bed.gz")
    _link_bed(a, b)

    result = _fsd(sample, b / f"{SAMPLE}.bed.gz", b)

    assert result.exit_code != 0, _message(result)
    assert "filters_min_length=65 in b/, 150 in a/" in _message(result), _message(
        result
    )


def test_a_bed_tool_refuses_a_link_to_a_renamed_bed_in_another_extractions_folder(
    sample, tmp_path
):
    """`b/S.bed.gz -> a/S.v1.bed.gz`, a's record beside it: a renamed file in a folder extraction
    wrote is that folder's, not b's BED held under another name. Taken as b's, a's minlen-150
    fragments were read under b's record (review of the seventh fix)."""
    a, b = tmp_path / "a", tmp_path / "b"
    assert _extract(sample, a, "--minlen", "150").exit_code == 0
    assert synth_run_all(sample, b) is None
    for name in (f"{SAMPLE}.bed.gz", f"{SAMPLE}.bed.gz.tbi"):
        renamed = a / name.replace(SAMPLE, f"{SAMPLE}.v1", 1)
        (a / name).rename(renamed)
        (b / name).unlink()
        (b / name).symlink_to(renamed)
    before = _files(b)

    result = _fsd(sample, b / f"{SAMPLE}.bed.gz", b)

    assert result.exit_code != 0, _message(result)
    assert f"{SAMPLE}.v1.bed.gz is not named {SAMPLE}.bed.gz" in _message(
        result
    ), _message(result)
    assert _files(b) == before


@pytest.mark.parametrize(
    "middle",
    [f"b/{SAMPLE}.v1.bed.gz", f"beds/{SAMPLE}_cfDNA.bed.gz"],
    ids=["renamed-link-beside", "folder-of-renamed-links"],
)
def test_a_bed_tool_refuses_a_chain_through_a_renamed_link_to_another_extractions_bed(
    sample, tmp_path, middle
):
    """`b/S.bed.gz -> <renamed link> -> a/S.bed.gz`: the rule stopped at the renamed link, which
    no record claims, and took the chain as b's own BED, while the reader followed it to a's
    minlen-150 fragments and wrote them under b's record (ninth review)."""
    a, b = tmp_path / "a", tmp_path / "b"
    assert _extract(sample, a, "--minlen", "150").exit_code == 0
    assert synth_run_all(sample, b) is None
    for name in (f"{SAMPLE}.bed.gz", f"{SAMPLE}.bed.gz.tbi"):
        link = tmp_path / (middle + name.removeprefix(f"{SAMPLE}.bed.gz"))
        link.parent.mkdir(exist_ok=True)
        link.symlink_to(a / name)
        (b / name).unlink()
        (b / name).symlink_to(link)
    before = _files(b)

    result = _fsd(sample, b / f"{SAMPLE}.bed.gz", b)

    assert result.exit_code != 0, _message(result)
    assert "filters_min_length=65 in b/, 150 in a/" in _message(result), _message(
        result
    )
    assert _files(b) == before


# ── 1d. Links where extraction writes ────────────────────────────────────────────────────────
#
# Nextflow stages a task's inputs as links, and so can a person (`ln -s`). Written through, a link
# rewrites the file it points to: `extract -o b --minlen 150` over `b/S.bed.gz -> a/S.bed.gz`
# rewrote a's BED (395 fragments to 301) under a's record, which says 65, and nothing in b could
# see it (fifth review). Extraction refuses instead.


@pytest.mark.parametrize(
    "linked",
    [
        ".bed.gz",
        ".bed.gz.tbi",
        ".fragments.parquet",
        ".metadata.parquet",
        ".correction_factors.parquet",
    ],
)
@pytest.mark.parametrize("tool", ["extract", "run-all"])
def test_extraction_refuses_to_write_through_a_link(sample, tmp_path, tool, linked):
    a, b = tmp_path / "a", tmp_path / "b"
    assert synth_run_all(sample, a) is None
    target = a / f"{SAMPLE}{linked}"
    if not target.exists():  # no factor table fitted, no fragments file asked for
        target.write_bytes(b"a's table")
    b.mkdir()
    (b / f"{SAMPLE}{linked}").symlink_to(target)
    before = _files(a), target.read_bytes()

    if tool == "extract":
        result = _extract(sample, b, "--minlen", "150")
        assert result.exit_code != 0, _message(result)
        assert f"{SAMPLE}{linked}" in _message(result), _message(result)
        assert "link" in _message(result), _message(result)
    else:  # with a's own settings, so no other check refuses it first
        assert synth_run_all(sample, b) == 1

    assert (_files(a), target.read_bytes()) == before, "wrote through the link into a/"
    assert (b / f"{SAMPLE}{linked}").is_symlink(), "the link itself was removed"


# ── 2. extract refuses a folder with tables made from its BED ────────────────────────────────


def _feature_suffixes():
    from krewlyzer.validate.contract import feature_table_suffixes

    return sorted(feature_table_suffixes())


@pytest.fixture(scope="module")
def extracted(sample, tmp_path_factory):
    out = tmp_path_factory.mktemp("extracted") / "out"
    result = _extract(sample, out)
    assert result.exit_code == 0, result.output
    return out


@pytest.mark.parametrize("suffix", _feature_suffixes())
def test_extract_refuses_a_folder_holding_a_feature_table(
    sample, extracted, tmp_path, suffix
):
    """Extraction's own record and one table something read this BED to make. The record alone
    looks like a rerun of `extract`."""
    out = tmp_path / "out"
    shutil.copytree(extracted, out)
    (out / f"{SAMPLE}{suffix}").write_bytes(b"")
    before = _files(out)

    result = _extract(sample, out)

    assert result.exit_code == 1, result.output
    assert f"{SAMPLE}{suffix}" in result.output
    assert _files(out) == before


def test_extract_reruns_beside_a_uxm_table(sample, extracted, tmp_path):
    """UXM reads the BAM at a fixed mapq of 20 and never the BED (`uxm.py`), so a new BED cannot
    leave it stale: `uxm` then `extract` into one folder was refused for nothing."""
    out = tmp_path / "out"
    shutil.copytree(extracted, out)
    (out / f"{SAMPLE}.UXM.parquet").write_bytes(b"")

    result = _extract(sample, out)

    assert result.exit_code == 0, result.output


@pytest.mark.parametrize("extension", [".tsv", ".tsv.gz"])
def test_extract_refuses_a_feature_table_in_any_format(
    sample, extracted, tmp_path, extension
):
    out = tmp_path / "out"
    shutil.copytree(extracted, out)
    (out / f"{SAMPLE}.FSD{extension}").write_bytes(b"")

    result = _extract(sample, out)

    assert result.exit_code == 1, result.output
    assert f"{SAMPLE}.FSD{extension}" in result.output


def test_extract_refuses_a_run_all_folder_written_before_provenance(
    sample, extracted, tmp_path
):
    """A real run-all folder whose record holds extraction's columns only: a run-all killed
    between writing the record and stamping it, or a folder from before provenance existed.
    """
    out = tmp_path / "out"
    assert synth_run_all(sample, out) is None
    keep = set(pd.read_parquet(extracted / f"{SAMPLE}.metadata.parquet").columns)
    path = out / f"{SAMPLE}.metadata.parquet"
    frame = pd.read_parquet(path)
    frame[[c for c in frame.columns if c in keep]].to_parquet(path, index=False)
    before = _files(out)

    result = _extract(sample, out)

    assert result.exit_code == 1, result.output
    assert _files(out) == before


def test_feature_table_suffixes_are_the_tables_made_from_fragments():
    """Named, not re-derived: a copy of `feature_table_suffixes` would pass whatever it returned.
    Tables from the BED, the BAM and the optional stages are in; extraction's own are not.
    """
    from krewlyzer.validate.contract import feature_table_suffixes

    suffixes = set(feature_table_suffixes())
    for made in (
        ".FSD.parquet",
        ".WPS.parquet",
        ".OCF.parquet",
        ".EndMotif.parquet",
        ".mFSD.parquet",
        ".MDS.exon.parquet",
        ".TFBS.ontarget.parquet",
    ):
        assert made in suffixes, made
    assert not suffixes & {
        ".metadata.parquet",
        ".correction_factors.parquet",
        ".fragments.parquet",
    }
    # UXM reads the BAM at its own fixed mapq, never the BED: a new BED leaves it no staler.
    assert ".UXM.parquet" not in suffixes
    # The tables `motif` replaces are declared, so it is told apart from every other step.
    assert set(MOTIF_TABLES) <= suffixes


# ── The target BED is compared by its intervals (#143) ────────────────────────────────────────


def _targets_named_alike(sample, tmp_path):
    """The sample's targets as `A/targets.bed`, and another set under the same name in `B/`,
    which no fragment reaches."""
    a = tmp_path / "A" / "targets.bed"
    b = tmp_path / "B" / "targets.bed"
    a.parent.mkdir()
    b.parent.mkdir()
    shutil.copyfile(sample.assets.targets, a)
    contig = (
        sample.assets.targets.read_text().split("\t", 1)[0]
        if sample.assets.targets.read_text().strip()
        else "chr1"
    )
    b.write_text(f"{contig}\t1\t2\n")
    return a, b


def _with_targets(sample, out, targets):
    return synth_run_all(sample, out, skip_target_regions=False, target_regions=targets)


@pytest.mark.parametrize("route", ["rerun", "bed_from_another_folder"])
def test_another_target_bed_of_the_same_name_is_refused(
    sample, tmp_path, capsys, route
):
    """#143's way in: a rerun with another targets.bed kept the first run's on-target tables,
    since the record compared only the file name. A tool given a BED from another folder, split
    by another targets.bed of the same name, would make this folder's tables from it."""
    a, b = _targets_named_alike(sample, tmp_path)
    out = tmp_path / "out"
    if route == "rerun":
        assert _with_targets(sample, out, a) is None
        before = _files(out)
        capsys.readouterr()
        assert _with_targets(sample, out, b) == 1
        said = " ".join("".join(capsys.readouterr()).split())
    else:
        elsewhere = tmp_path / "elsewhere"
        assert _with_targets(sample, elsewhere, a) is None
        assert _with_targets(sample, out, b) is None
        before = _files(out)
        result = _fsd(sample, elsewhere / f"{SAMPLE}.bed.gz", out, b)
        assert result.exit_code == 1, _message(result)
        said = _message(result)

    assert "target_regions_sha256=" in said, said
    assert "fresh output folder" in said, said
    assert _files(out) == before, "a refused run wrote into the folder"


def test_the_same_target_bed_at_another_path_is_accepted(sample, tmp_path):
    """Nextflow stages every input at a new path: the same bytes elsewhere are the same BED."""
    a, _ = _targets_named_alike(sample, tmp_path)
    c = tmp_path / "C" / "targets.bed"
    c.parent.mkdir()
    shutil.copyfile(a, c)
    out = tmp_path / "out"
    assert _with_targets(sample, out, a) is None

    assert _with_targets(sample, out, c) is None


def _flip_chr(line: str) -> str:
    contig, rest = line.split("\t", 1)
    return f"{contig[3:] if contig.startswith('chr') else 'chr' + contig}\t{rest}"


@pytest.mark.parametrize(
    "variant, same",
    [
        ("other-intervals", False),
        ("gzipped", True),
        ("reordered", True),
        ("chr-prefix-flipped", True),
    ],
)
def test_target_digests_follow_the_intervals(sample, tmp_path, variant, same):
    """Invariant #1: the recorded digest varies with the intervals, and only with them. The
    pipeline stages a `.bed` and the package ships a `.bed.gz`; a byte digest called the same
    targets two panels. It is empty without targets."""
    from krewlyzer._core import Targets
    from krewlyzer.core.output_provenance import regions_digest

    a, b = _targets_named_alike(sample, tmp_path)
    lines = a.read_text().splitlines(keepends=True)
    v = tmp_path / "V" / ("targets.bed.gz" if variant == "gzipped" else "targets.bed")
    v.parent.mkdir()
    if variant == "other-intervals":
        shutil.copyfile(b, v)
    elif variant == "gzipped":
        v.write_bytes(gzip.compress(a.read_bytes()))
    elif variant == "reordered":
        v.write_text("".join(reversed(lines)))
    else:
        v.write_text("".join(_flip_chr(line) for line in lines))

    given = Targets.read(v)
    assert (given.sha256 == Targets.read(a).sha256) is same
    assert regions_digest(None) == ""
    out = tmp_path / "out"
    assert _with_targets(sample, out, v) is None
    assert record(out)["target_regions_sha256"] == given.sha256


#: The target-split stages, which a record from before #143's fix does not hold.
_SPLIT_STAGES = tuple(s for s in STAGE_TABLES if s.endswith("_ontarget"))


def _same_file(before, after) -> bool:
    return (before.st_ino, before.st_mtime_ns) == (after.st_ino, after.st_mtime_ns)


def _as_before_the_digest(out) -> None:
    """Rewrite ``out``'s record as a release before #143's fix wrote it."""
    path = out / f"{SAMPLE}.metadata.parquet"
    frame = pd.read_parquet(path)
    legacy = [
        c
        for c in frame.columns
        if c == "target_regions_sha256"
        or c.startswith(tuple(f"{s}_" for s in _SPLIT_STAGES))
    ]
    frame.drop(columns=legacy).to_parquet(path, index=False)


@pytest.mark.parametrize(
    "mode", ["panel", "panel-fsd", "panel-fsd-bed-from-another-folder", "wgs"]
)
def test_a_record_without_the_digest_is_extracted_again_only_with_targets(
    sample, tmp_path, caplog, mode
):
    """A record from before `target_regions_sha256` cannot show which target BED split the
    folder's BED: run-all extracts it again under this run's, where it reused it, and with it the
    earlier run's on-target tables (#143, through a folder written before this release). A tool
    reading the BED cannot extract: it runs, and says it cannot compare the target BED beyond its
    name, as for a record that does not name its filters -- whether the record is the folder's or
    the one beside a BED from another folder. Without targets there is nothing to show and the
    BED is reused -- judged as a TSV record reads back, where an empty field is NaN.
    """
    from krewlyzer._core import Targets

    out = tmp_path / "out"
    bed = out / f"{SAMPLE}.bed.gz"
    if mode == "wgs":
        assert synth_run_all(sample, out, output_format="tsv") is None
        path = out / f"{SAMPLE}.metadata.tsv"
        frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        frame.drop(columns=["target_regions_sha256"]).to_csv(
            path, sep="\t", index=False
        )
        before = bed.stat()

        assert synth_run_all(sample, out, output_format="tsv") is None

        assert _same_file(
            before, bed.stat()
        ), "extracted again with no target BED to show"
        return

    a, b = _targets_named_alike(sample, tmp_path)
    if mode == "panel-fsd-bed-from-another-folder":
        elsewhere = tmp_path / "elsewhere"
        assert _with_targets(sample, elsewhere, a) is None
        _as_before_the_digest(elsewhere)
        assert _with_targets(sample, out, b) is None
        with caplog.at_level(logging.WARNING):
            result = _fsd(sample, elsewhere / f"{SAMPLE}.bed.gz", out, b)
        assert result.exit_code == 0, _message(result)
        assert "by the target BED's name only" in caplog.text
        return

    assert _with_targets(sample, out, a) is None
    _as_before_the_digest(out)
    before = bed.stat()
    if mode == "panel-fsd":
        with caplog.at_level(logging.WARNING):
            result = _fsd(sample, bed, out, b)
        assert result.exit_code == 0, _message(result)
        assert "cannot be compared with it beyond its name" in caplog.text
        return

    with caplog.at_level(logging.INFO):
        assert _with_targets(sample, out, b) is None

    assert not _same_file(before, bed.stat()), "the BED split by A was reused under B"
    assert "predates the target BED's digest" in caplog.text
    row = record(out)
    assert row["target_regions_sha256"] == Targets.read(b).sha256
    assert row["motif_ontarget_status"] == "unavailable"
    left = [
        s for s in STAGE_TABLES["motif_ontarget"] if (out / f"{SAMPLE}{s}").exists()
    ]
    assert left == [], "the on-target motif tables split by A survived"

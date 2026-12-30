"""A failed `extract` rerun into an earlier run's folder replaces nothing.

The earlier run's files are one set: the BED, its index, its GC factor tables and the record
(`{sample}.metadata.*`, downstream's completion marker) that vouches for them. `extract_sample`
removed the tables before the engine read anything, so a rerun that then failed (a damaged BAM, a
refused region BED, a full disk) exited 1 and left the BED, index and record without their tables.
The record still said a table was written, so run-all reused the BED and corrected nothing, with
only a warning. A failure while the engine wrote truncated the BED itself, under its record.

Each failure test breaks the rerun at one point and compares every entry of the folder, hidden ones
included, by SHA-256. The rerun reads another BAM, so a file it replaced cannot match by chance.
"""

from __future__ import annotations

import dataclasses
import errno
import gzip
import hashlib
import os
import re
import shutil
from pathlib import Path
from types import SimpleNamespace

import pysam
import pytest
from typer.testing import CliRunner

from conftest import own_data_dir, requires_data
from krewlyzer import _core
from krewlyzer.cli import app
from krewlyzer.core import sample_processor
from krewlyzer.core.gc_assets import factor_table_path

from .runall import lfs_pointer, record, synth_run_all
from .synth import BASELINE, GC_FIT, make_sample

pytestmark = [pytest.mark.invariant, requires_data]

SAMPLE = "S"
#: What every successful extraction leaves, tables or none: a check that only compares digests
#: passes a file that was removed rather than replaced.
WHOLE_SET = (f"{SAMPLE}.bed.gz", f"{SAMPLE}.bed.gz.tbi", f"{SAMPLE}.metadata.parquet")
#: Another GC-fittable sample: its BED, index, tables and record all differ from GC_FIT's.
GC_FIT_OTHER = dataclasses.replace(GC_FIT, name="gc_fit_other", seed=12)


@pytest.fixture(scope="module")
def samples(tmp_path_factory):
    root = tmp_path_factory.mktemp("atomic_extract_in")
    return make_sample(root / "a", GC_FIT), make_sample(root / "b", GC_FIT_OTHER)


def _extract(bam_sample, out, assets, *extra, fmt="parquet"):
    """`extract` in panel mode, so the set holds both factor tables when they fit, and with the
    fragments file. The targets and blacklist are always the first sample's, so the configuration
    guard passes every rerun.
    """
    return CliRunner().invoke(
        app,
        [
            str(a)
            for a in (
                "extract",
                "-i",
                bam_sample.bam,
                "-r",
                bam_sample.reference,
                "-o",
                out,
                "-s",
                SAMPLE,
                "-x",
                assets.blacklist,
                "-T",
                assets.targets,
                "-F",
                fmt,
                "-t",
                1,
                "--fragment-export",
                *extra,
            )
        ],
    )


def _state(out: Path) -> dict:
    """Every entry of the folder, hidden ones included: a file by its SHA-256, a folder as one."""
    return {
        p.name: (
            "<folder>" if p.is_dir() else hashlib.sha256(p.read_bytes()).hexdigest()
        )
        for p in sorted(out.iterdir())
    }


def _earlier_run(samples, out, fmt="parquet") -> dict:
    """The first sample extracted into ``out``; returns its state, checked to be a whole set."""
    first, _ = samples
    result = _extract(first, out, first.assets, fmt=fmt)
    assert result.exit_code == 0, result.output
    state = _state(out)
    for name in (
        f"{SAMPLE}.bed.gz",
        f"{SAMPLE}.bed.gz.tbi",
        f"{SAMPLE}.correction_factors.parquet",
        f"{SAMPLE}.fragments.parquet",
        f"{SAMPLE}.metadata.parquet",
    ):
        assert name in state, f"the earlier run wrote no {name}: {sorted(state)}"
    return state


# ── How a rerun fails ───────────────────────────────────────────────────────────────────────
# Each takes pytest's monkeypatch, breaks the rerun at one point, and returns a list appended to
# when it does. A rerun a guard refuses also exits 1 and leaves the folder as it was: it must not
# pass for one that failed where the test says. The engine's eighth positional argument (index 7)
# is the path it writes the BED to.

FIT = sample_processor.write_gc_factor_table
WRITE_TABLE = sample_processor.write_table
GC_WRITER = _core.gc.compute_and_write_gc_factors


def _full_disk() -> OSError:
    return OSError(errno.ENOSPC, f"{os.strerror(errno.ENOSPC)} (simulated)")


def _engine_refuses_before_writing(monkeypatch) -> list:
    fired: list = []

    def refuse(*args, **kwargs):
        fired.append(True)
        raise OSError("simulated: the engine refused an input before writing")

    monkeypatch.setattr(_core.extract_motif, "process_bam_parallel", refuse)
    return fired


def _engine_fails_while_writing(monkeypatch) -> list:
    fired: list = []

    def cut_short(*args, **kwargs):
        Path(args[7]).write_bytes(gzip.compress(b"chr1\t100\t267\n" * 50)[:20])
        error = OSError("simulated: the engine failed while writing the BED")
        fired.append(error)
        raise error

    monkeypatch.setattr(_core.extract_motif, "process_bam_parallel", cut_short)
    return fired


def _engine_cannot_create_the_fragments_file(monkeypatch) -> list:
    """The engine itself fails: a folder stands where the fragments file goes."""
    fired: list = []
    real_pass = _core.extract_motif.process_bam_parallel

    def obstructed(*args, **kwargs):
        Path(kwargs["output_fragments_path"]).mkdir()
        try:
            return real_pass(*args, **kwargs)
        except OSError as error:
            assert f"{SAMPLE}.fragments.parquet" in str(error), error
            fired.append(error)
            raise

    monkeypatch.setattr(_core.extract_motif, "process_bam_parallel", obstructed)
    return fired


def _table_write_fails(population: str):
    """A full disk while the Rust writer writes ``population``'s factor table."""

    def inject(monkeypatch) -> list:
        fired: list = []
        table = factor_table_path(Path("."), SAMPLE, population).name

        def write(observations, gc_ref, output_path, **kwargs):
            if Path(output_path).name != table:
                return GC_WRITER(observations, gc_ref, output_path, **kwargs)
            fired.append(True)
            raise _full_disk()

        monkeypatch.setattr(_core.gc, "compute_and_write_gc_factors", write)
        return fired

    return inject


def _rust_cannot_create_a_table(monkeypatch) -> list:
    """The real Rust writer fails: a folder stands where the off-target Parquet table goes (the
    rerun's sample fits one; it fits no on-target bin, so Rust writes nothing there and a folder
    left in its place would fail a later step instead). It raises RuntimeError, not OSError: a
    handler letting only an OSError through would pass the full-disk points and still swallow
    this. Fired only once Rust has raised."""
    fired: list = []
    table = factor_table_path(Path("."), SAMPLE, "off_target").name

    def obstructed(observations, gc_ref, output_path, **kwargs):
        if Path(output_path).name != table:
            return GC_WRITER(observations, gc_ref, output_path, **kwargs)
        Path(f"{str(output_path).removesuffix('.tsv')}.parquet").mkdir()
        try:
            return GC_WRITER(observations, gc_ref, output_path, **kwargs)
        except RuntimeError as error:
            fired.append(error)
            raise

    monkeypatch.setattr(_core.gc, "compute_and_write_gc_factors", obstructed)
    return fired


def _index_write_fails(monkeypatch) -> list:
    """The real tabix indexer fails: a folder stands where the BED's index goes. pysam's error
    says only that building the index failed, with no errno, whatever the cause (a full disk
    too). Fired only once pysam has raised."""
    import pysam

    fired: list = []
    real_index = pysam.tabix_index

    def obstructed(path, *args, **kwargs):
        Path(f"{path}.tbi").mkdir()
        try:
            return real_index(path, *args, **kwargs)
        except OSError as error:
            fired.append(error)
            raise

    monkeypatch.setattr(pysam, "tabix_index", obstructed)
    return fired


def _interrupt_before_any_table(monkeypatch) -> list:
    """An interrupt (Ctrl-C) as the fit starts, before any table is written."""
    fired: list = []

    def interrupt(*args, **kwargs):
        fired.append(True)
        raise KeyboardInterrupt

    monkeypatch.setattr(sample_processor, "write_gc_factor_table", interrupt)
    return fired


def _interrupt_after_a_table(monkeypatch) -> list:
    fired: list = []

    def fit_then_interrupt(*args, **kwargs):
        FIT(*args, **kwargs)
        fired.append(True)
        raise KeyboardInterrupt

    monkeypatch.setattr(sample_processor, "write_gc_factor_table", fit_then_interrupt)
    return fired


def _record_write_fails(monkeypatch) -> list:
    """A full disk while the record is written: part of it is on disk when the write fails."""
    fired: list = []

    def write_part(frame, base, *args, **kwargs):
        if not Path(base).name.endswith(".metadata"):
            return WRITE_TABLE(frame, base, *args, **kwargs)
        Path(f"{base}.parquet").write_bytes(b"PAR1\x15\x04")
        fired.append(True)
        raise OSError("simulated: no space left to write the record")

    monkeypatch.setattr(sample_processor, "write_table", write_part)
    return fired


FAILURES = {
    "before the BED is written": _engine_refuses_before_writing,
    "while the BED is written": _engine_fails_while_writing,
    "when the fragments file cannot be created": _engine_cannot_create_the_fragments_file,
    "while the off-target table is written": _table_write_fails("off_target"),
    "while the on-target table is written": _table_write_fails("on_target"),
    "when Rust cannot create a table": _rust_cannot_create_a_table,
    "an interrupt after the BED, before any table": _interrupt_before_any_table,
    "an interrupt after a table, before the record": _interrupt_after_a_table,
    "while the record is written": _record_write_fails,
}


#: The CLI's exit code for an interrupt (128 + SIGINT), as for an error 1.
INTERRUPTED = 130


@pytest.mark.parametrize("point", FAILURES)
def test_a_failed_rerun_leaves_the_earlier_set_byte_identical(
    samples, tmp_path, monkeypatch, point
):
    first, second = samples
    out = tmp_path / "out"
    before = _earlier_run(samples, out)

    fired = FAILURES[point](monkeypatch)
    result = _extract(second, out, first.assets)

    assert fired, f"the rerun stopped before the failure: {result.output}"
    expected = INTERRUPTED if point.startswith("an interrupt") else 1
    assert result.exit_code == expected, result.output
    assert _state(out) == before


def test_a_rerun_that_succeeds_replaces_every_file(samples, tmp_path):
    first, second = samples
    out = tmp_path / "out"
    before = _earlier_run(samples, out)

    result = _extract(second, out, first.assets)

    assert result.exit_code == 0, result.output
    after = _state(out)
    assert sorted(after) == sorted(before), "the rerun left another set of files"
    kept = [name for name, digest in before.items() if after[name] == digest]
    assert kept == [], f"the rerun did not replace {kept}"


def test_a_staging_folder_a_stopped_run_left_is_named_by_the_next(
    samples, tmp_path, caplog
):
    """A run ended by a signal leaves its staging folder, a BED and all, and nothing reads it.
    Hidden, it would go unseen through every later run: the next extraction names it. It is not
    removed: an extraction still running into the folder may be writing it."""
    first, second = samples
    out = tmp_path / "out"
    _earlier_run(samples, out)
    left = out / f".{SAMPLE}.extracting.stopped"
    left.mkdir()
    (left / f"{SAMPLE}.bed.gz").write_bytes(b"part of a BED")
    other = out / f".{SAMPLE}2.extracting.stopped"
    other.mkdir()

    result = _extract(second, out, first.assets)

    assert result.exit_code == 0, result.output
    assert left.exists()
    warned = [r.getMessage() for r in caplog.records if r.levelname == "WARNING"]
    named = [m for m in warned if left.name in m]
    assert named and "can be deleted" in named[0], warned
    assert not any(other.name in m for m in warned), "named another sample's folder"


def test_a_rerun_that_fits_no_table_leaves_none_of_the_earlier_ones(
    samples, tmp_path_factory, tmp_path
):
    """400 fragments fit no GC factor: the earlier run's tables must not stay beside its BED."""
    first, _ = samples
    out = tmp_path / "out"
    before = _earlier_run(samples, out)
    small = make_sample(tmp_path_factory.mktemp("atomic_extract_small"), BASELINE)

    result = _extract(small, out, first.assets)

    assert result.exit_code == 0, result.output
    after = _state(out)
    tables = [name for name in after if ".correction_factors" in name]
    assert tables == [], f"the earlier run's tables outlived its BED: {tables}"
    assert after[f"{SAMPLE}.bed.gz"] != before[f"{SAMPLE}.bed.gz"]


def test_a_rerun_whose_bed_cannot_be_indexed_fails_and_keeps_the_earlier_set(
    samples, tmp_path, monkeypatch, caplog
):
    """An index that cannot be written (a full disk) was a warning: the rerun exited 0 with a BED
    and no index. It fails the rerun now, which replaces nothing, with pysam's error: that the
    index could not be built, though not why, which pysam does not say."""
    first, second = samples
    out = tmp_path / "out"
    before = _earlier_run(samples, out)

    fired = _index_write_fails(monkeypatch)
    result = _extract(second, out, first.assets)

    assert fired, f"the rerun stopped before indexing: {result.output}"
    assert result.exit_code == 1, result.output
    assert _state(out) == before
    failure = _errors(caplog)
    assert any("index" in m and f"{SAMPLE}.bed.gz" in m for m in failure), failure


def test_a_table_rust_cannot_write_fails_the_rerun_with_the_os_reason(
    samples, tmp_path, monkeypatch, caplog
):
    """The message Rust raises is all the error says: it must carry the OS's reason, not only
    the writer's own context ("Creating Parquet file: ...")."""
    first, second = samples
    out = tmp_path / "out"
    _earlier_run(samples, out)

    fired = _rust_cannot_create_a_table(monkeypatch)
    result = _extract(second, out, first.assets)

    assert fired, f"the rerun stopped before the fit: {result.output}"
    assert result.exit_code == 1, result.output
    failure = _errors(caplog)
    assert any("correction_factors" in m and "os error" in m for m in failure), failure


#: What a data folder's GC reference is, and what each raises: missing, or only its LFS pointer
#: (a clone that skipped the LFS fetch), it is not there; a file the fit cannot read (a download
#: cut short) is there and cannot be used, and so is one with no entries, which the fit read and
#: then blamed the sample for ("no off-target GC factor could be fitted"), exiting 0 uncorrected.
#: One without read permission failed in the LFS pointer check, with the OS's error alone.
GC_REFERENCE_ERRORS = {
    "missing": FileNotFoundError,
    "an LFS pointer": FileNotFoundError,
    "a file the fit cannot read": RuntimeError,
    "a file with no entries": RuntimeError,
    "a file without read permission": RuntimeError,
}
GC_REFERENCES = pytest.mark.parametrize("reference", GC_REFERENCE_ERRORS)


def _no_usable_gc_reference(tmp_path, monkeypatch, reference: str) -> None:
    from krewlyzer.assets import AssetManager

    data = own_data_dir(tmp_path / "data")
    monkeypatch.setenv("KREWLYZER_DATA_DIR", str(data))
    if reference == "missing":
        return
    gc_reference = AssetManager("hg19").gc_reference  # every route's default genome
    gc_reference.parent.mkdir(parents=True)
    if reference == "an LFS pointer":
        lfs_pointer(gc_reference)
    elif reference == "a file with no entries":
        import pyarrow as pa
        import pyarrow.parquet as pq

        columns = ("length_bin_min", "length_bin_max", "gc_percent", "expected_count")
        types = (pa.uint32(), pa.uint32(), pa.uint8(), pa.uint64())
        schema = pa.schema(
            [pa.field(c, t, nullable=False) for c, t in zip(columns, types)]
        )
        pq.write_table(schema.empty_table(), gc_reference)
    else:
        # Parquet's leading magic, then no footer a reader can find.
        gc_reference.write_bytes(b"PAR1" + bytes(1000))
    if reference == "a file without read permission":
        gc_reference.chmod(0)
        if os.access(gc_reference, os.R_OK):
            pytest.skip("this user reads a file without read permission (root)")


def _extraction_passes(monkeypatch) -> list:
    """Every extraction pass the engine makes over a BAM, which it still makes."""
    reads: list = []
    real_pass = _core.extract_motif.process_bam_parallel

    def read(*args, **kwargs):
        reads.append(True)
        return real_pass(*args, **kwargs)

    monkeypatch.setattr(_core.extract_motif, "process_bam_parallel", read)
    return reads


def _says_why_the_gc_reference_is_unusable(messages: list, reference: str) -> bool:
    """Names the GC reference and the ways past it; for an LFS pointer, the fetch too."""
    said = " ".join(messages)
    named = re.search("gc.reference", said, re.I) is not None
    ways_out = "KREWLYZER_DATA_DIR" in said and "--no-gc-correct" in said
    if reference == "an LFS pointer":
        return named and ways_out and "git lfs pull" in said
    return named and ways_out


@GC_REFERENCES
def test_a_rerun_without_a_usable_gc_reference_fails_and_keeps_the_earlier_set(
    samples, tmp_path, monkeypatch, caplog, reference
):
    """With `--gc-correct` (the default), a data folder without a GC reference the fit can read
    (none, its LFS pointer, a file cut short, one with no entries, one it may not open) is a
    configuration error, as a missing blacklist
    is, and is found as the blacklist is: before the extraction pass over the BAM. It was a
    warning, and the rerun exited 0, wrote no table and removed the earlier ones; then an error
    found where the factors are fitted, after the whole pass. `--no-gc-correct` extracts
    without one."""
    first, second = samples
    out = tmp_path / "out"
    before = _earlier_run(samples, out)
    _no_usable_gc_reference(tmp_path, monkeypatch, reference)
    passes = _extraction_passes(monkeypatch)

    result = _extract(second, out, first.assets)

    assert result.exit_code == 1, result.output
    assert passes == [], "the extraction pass ran before the GC reference was refused"
    failure = _errors(caplog)
    assert _says_why_the_gc_reference_is_unusable(failure, reference), failure
    assert _state(out) == before


@GC_REFERENCES
def test_run_all_and_the_pon_build_refuse_an_unusable_gc_reference_before_the_pass(
    samples, tmp_path, monkeypatch, caplog, reference
):
    """The other two routes that extract, through the same writer: a parallel `build-pon` made
    every donor's extraction pass, and run-all each sample's, before failing on the GC
    reference."""
    first, second = samples
    run_all_out, pon_out = tmp_path / "run_all", tmp_path / "pon"
    run_all_before = _extracted_without_gc(first, run_all_out)
    pon_before = _earlier_run(samples, pon_out)
    _no_usable_gc_reference(tmp_path, monkeypatch, reference)
    passes = _extraction_passes(monkeypatch)

    assert synth_run_all(first, run_all_out) == 1
    run_all_failure = _errors(caplog)
    with pytest.raises(GC_REFERENCE_ERRORS[reference]) as raised:
        _pon_build_extracts(second, pon_out, first.assets)

    assert passes == [], "an extraction pass ran before the GC reference was refused"
    said = _says_why_the_gc_reference_is_unusable
    assert said(run_all_failure, reference), run_all_failure
    assert said([str(raised.value)], reference), raised.value
    assert _state(run_all_out) == run_all_before
    assert _state(pon_out) == pon_before


@pytest.mark.parametrize(
    "reads, room, code, says",
    [
        ("bam", 0.99, 1, "a quota is not seen"),
        ("bam", 1, None, None),
        ("cram", 0, None, "its index holds no read counts"),
    ],
    ids=["too-little", "just-enough", "a-cram"],
)
def test_an_export_that_cannot_fit_is_refused_before_the_pass(
    samples, tmp_path, monkeypatch, caplog, reads, room, code, says
):
    """The fragments file of a deep sample is several times its BED, and a disk it fills stops the
    run at its end, after the whole pass. The room it needs is told from the reads the BAM's
    index counts; a CRAM's index counts none, so its run goes on, and says so."""
    first, _ = samples
    out = tmp_path / "out"
    before = _extracted_without_gc(first, out)
    with pysam.AlignmentFile(str(first.bam)) as bam:
        need = bam.mapped / 2 * sample_processor.FRAGMENT_EXPORT_BYTES
        source = first.bam
        if reads == "cram":
            source = tmp_path / "reads.cram"
            with pysam.AlignmentFile(
                str(source), "wc", template=bam, reference_filename=str(first.reference)
            ) as cram:
                for read in bam:
                    cram.write(read)
            pysam.index(str(source))
    free = int(need * room)
    monkeypatch.setattr(
        shutil, "disk_usage", lambda path: SimpleNamespace(free=free, total=0, used=0)
    )
    passes = _extraction_passes(monkeypatch)

    assert synth_run_all(first, out, bam_input=source, fragment_export=True) == code

    said = " ".join(r.getMessage() for r in caplog.records if r.levelname != "INFO")
    if code:
        assert passes == [], "the pass ran before the export was refused"
        assert _state(out) == before
        assert f"{need / 1e6:,.1f} MB" in said and f"{free / 1e6:,.1f} MB" in said, said
    else:
        assert f"{SAMPLE}.fragments.parquet" in _state(out)
    assert says is None or says in said, said


def _refuse_moving(monkeypatch, refused: str, stop: type = OSError) -> None:
    """Make `os.replace` raise ``stop`` for the one file named ``refused`` as it moves in."""
    real_replace = os.replace

    def refuse_one(src, dst, *args, **kwargs):
        if Path(dst).name == refused:
            raise stop(f"simulated: {refused} could not be moved in")
        return real_replace(src, dst, *args, **kwargs)

    monkeypatch.setattr(os, "replace", refuse_one)


def _errors(caplog) -> list:
    return [r.getMessage() for r in caplog.records if r.levelname == "ERROR"]


@pytest.mark.parametrize("stop", [OSError, KeyboardInterrupt])
@pytest.mark.parametrize("refused", [f"{SAMPLE}.bed.gz", f"{SAMPLE}.metadata.parquet"])
def test_a_rerun_interrupted_while_moving_its_files_in_leaves_no_record(
    samples, tmp_path, monkeypatch, caplog, refused, stop
):
    """The one point a rerun can fail with part of the folder replaced: moving its files in. The
    record moves last and the earlier one goes first, so nothing then vouches for the mixture,
    whichever move fails. The error says so, and what works: a fresh folder (a run-all folder
    holds feature tables, so `extract` or run-all into it is then refused). An interrupt (Ctrl-C)
    there leaves the same mixture, and says so too."""
    first, second = samples
    out = tmp_path / "out"
    _earlier_run(samples, out)

    _refuse_moving(monkeypatch, refused, stop)
    result = _extract(second, out, first.assets)

    assert result.exit_code == (INTERRUPTED if stop is KeyboardInterrupt else 1)
    after = _state(out)
    records = [name for name in after if ".metadata" in name]
    assert records == [], f"a record vouches for a part-replaced folder: {records}"
    assert [name for name in after if name.startswith(".")] == []
    failure = _errors(caplog)
    assert any(
        "holds no record" in m and "fresh output folder" in m for m in failure
    ), failure


def test_a_failed_move_into_a_fresh_folder_names_no_earlier_record(
    samples, tmp_path, monkeypatch, caplog
):
    """A folder no extraction wrote (the PON build's per-donor one, always) held no record, so
    the error must not say an earlier one was removed."""
    first, _ = samples
    out = tmp_path / "out"

    _refuse_moving(monkeypatch, f"{SAMPLE}.bed.gz")
    result = _extract(first, out, first.assets)

    assert result.exit_code == 1, result.output
    failure = _errors(caplog)
    assert any("holds no record" in m for m in failure), failure
    assert not any("earlier extraction" in m for m in failure), failure


def test_a_move_failing_between_two_record_copies_says_which_is_in(
    samples, tmp_path, monkeypatch, caplog
):
    """`--output-format both` writes the record twice. Records move last, so a copy in the folder
    means every other file of the new run is in: the error must name the copy, not say none.
    """
    first, second = samples
    out = tmp_path / "out"
    before = _earlier_run(samples, out, fmt="both")
    assert f"{SAMPLE}.metadata.tsv" in before

    _refuse_moving(monkeypatch, f"{SAMPLE}.metadata.tsv")
    result = _extract(second, out, first.assets, fmt="both")

    assert result.exit_code == 1, result.output
    after = _state(out)
    assert sorted(n for n in after if ".metadata" in n) == [
        f"{SAMPLE}.metadata.parquet"
    ]
    replaced = [n for n in after if n in before and after[n] != before[n]]
    assert sorted(replaced) == sorted(
        n for n in after if not n.startswith(".")
    ), "a record copy is in, but not every file of its run"
    failure = _errors(caplog)
    assert any(f"only as {SAMPLE}.metadata.parquet" in m for m in failure), failure


def test_a_rerun_that_cannot_remove_the_earlier_record_says_what_is_left(
    samples, tmp_path, monkeypatch, caplog
):
    """The earlier record goes before anything moves, a copy at a time. If one cannot be removed,
    nothing of the new run is in, but a copy may be gone: the error names the copies left, so a
    record left only as TSV (which downstream does not read) is not taken for a whole one.
    """
    first, second = samples
    out = tmp_path / "out"
    before = _earlier_run(samples, out, fmt="both")
    real_unlink = Path.unlink
    fired: list = []

    def refuse(self, *args, **kwargs):
        if self == out / f"{SAMPLE}.metadata.parquet":
            fired.append(True)
            raise OSError("simulated: the earlier record could not be removed")
        return real_unlink(self, *args, **kwargs)

    monkeypatch.setattr(Path, "unlink", refuse)
    result = _extract(second, out, first.assets, fmt="both")

    assert fired, result.output
    assert result.exit_code == 1, result.output
    after = _state(out)
    assert all(after[n] == before[n] for n in after), "a file of the new run is in"
    left = sorted(n for n in after if ".metadata" in n)
    failure = _errors(caplog)
    assert any(
        "nothing of this run was moved in" in m and f"left as {', '.join(left)}" in m
        for m in failure
    ), failure


def _pon_build_extracts(sample, out, assets, *, panel=True):
    from krewlyzer.core.sample_processor import SampleParams, process_sample

    return process_sample(
        sample.bam,
        out,
        SAMPLE,
        reference=sample.reference,
        params=SampleParams(
            blacklist=_core.Blacklist.read(assets.blacklist), threads=1
        ),
        targets=_core.Targets.read(assets.targets) if panel else None,
        pon_mode=True,
        output_format="parquet",
        compress=False,
    )


def _caused_by(error: BaseException, cause: BaseException) -> bool:
    """``error`` is ``cause``, or raised from it (the engine's error is wrapped)."""
    while error is not None:
        if error is cause:
            return True
        error = error.__cause__
    return False


#: Where a re-extraction by run-all or the PON build is made to fail. The table and the index fail
#: in the real writers, so each caller sees the error type it would (RuntimeError from Rust,
#: OSError from pysam). Each point returns the errors it raised.
CALLER_FAILURES = {
    "while the BED is written": _engine_fails_while_writing,
    "while a table is written": _rust_cannot_create_a_table,
    "while the BED is indexed": _index_write_fails,
}


@pytest.mark.parametrize("point", CALLER_FAILURES)
def test_a_failed_extraction_by_the_pon_build_leaves_the_earlier_set(
    samples, tmp_path, monkeypatch, point
):
    """The PON build extracts each donor into its folder by the same writer (`process_sample`).
    A donor whose table or index cannot be written fails there with the cause, before its
    features; `build-pon` then stops, or drops the donor with `--allow-failures`. A table that
    could not be written stopped the donor only at the GC gate, which names no cause."""
    first, second = samples
    out = tmp_path / "out"
    before = _earlier_run(samples, out)

    fired = CALLER_FAILURES[point](monkeypatch)
    with pytest.raises((RuntimeError, OSError)) as raised:
        _pon_build_extracts(second, out, first.assets)

    assert fired, "the donor's extraction stopped before the failure it was given"
    assert _caused_by(raised.value, fired[-1]), f"the donor failed on {raised.value!r}"
    assert _state(out) == before


def test_a_re_extraction_by_the_pon_build_replaces_every_file(samples, tmp_path):
    """Whole-genome: a panel PON build refuses a donor without an on-target table after its
    extraction, and the second sample fits none."""
    first, second = samples
    out = tmp_path / "out"
    before = _earlier_run(samples, out)

    _pon_build_extracts(second, out, first.assets, panel=False)

    after = _state(out)
    # The second sample fits no table, so the earlier tables go rather than being replaced.
    assert [name for name in WHOLE_SET if name not in after] == []
    kept = [name for name, digest in before.items() if after.get(name) == digest]
    assert kept == [], f"the PON build's extraction did not replace {kept}"
    assert [name for name in after if name.startswith(".")] == []


def _extracted_without_gc(sample, out) -> dict:
    """`extract --no-gc-correct` into ``out``: run-all extracts such a BED again."""
    result = CliRunner().invoke(
        app,
        [
            str(a)
            for a in (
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
                sample.assets.blacklist,
                "--skip-target-regions",
                "-F",
                "parquet",
                "--no-gc-correct",
            )
        ],
    )
    assert result.exit_code == 0, result.output
    state = _state(out)
    assert f"{SAMPLE}.bed.gz" in state and f"{SAMPLE}.metadata.parquet" in state
    return state


@pytest.mark.parametrize("point", CALLER_FAILURES)
def test_a_failed_re_extraction_by_run_all_leaves_the_earlier_set(
    samples, tmp_path, monkeypatch, point
):
    """run-all extracts again over a BED extracted without GC correction: the same writer."""
    first, _ = samples
    out = tmp_path / "out"
    before = _extracted_without_gc(first, out)

    fired = CALLER_FAILURES[point](monkeypatch)
    code = synth_run_all(first, out)

    assert fired, "run-all stopped before it extracted"
    assert code == 1
    assert _state(out) == before


def test_a_re_extraction_by_run_all_replaces_every_file(samples, tmp_path):
    first, second = samples
    out = tmp_path / "out"
    before = _extracted_without_gc(first, out)

    code = synth_run_all(second, out, exclude_regions=first.assets.blacklist)

    assert code is None
    after = _state(out)
    assert [name for name in WHOLE_SET if name not in after] == []
    kept = [name for name, digest in before.items() if after.get(name) == digest]
    assert kept == [], f"run-all's extraction did not replace {kept}"
    assert [name for name in after if name.startswith(".")] == []


def test_a_staged_record_keeps_the_settings_extraction_does_not_decide(
    samples, tmp_path, monkeypatch
):
    """The record is written in the staging folder, but the settings extraction does not decide
    (run-all's E1 aggregation) come from the sample folder's own record. Read from the empty
    staging folder, a run-all re-extracting a deleted BED and stopped before its feature pass
    stamped its own left a record without E1, and a rerun with the other setting passed.
    """
    from krewlyzer.core import unified_processor

    first, _ = samples
    out = tmp_path / "out"
    assert synth_run_all(first, out, assay="xs1", disable_e1_aggregation=True) is None
    assert record(out)["fsc_e1_aggregation"] is not None
    assert not record(out)["fsc_e1_aggregation"]
    (out / "S.bed.gz").unlink()

    def stop(*args, **kwargs):
        raise RuntimeError("simulated: stopped before the feature pass")

    monkeypatch.setattr(unified_processor, "run_features", stop)
    assert synth_run_all(first, out, assay="xs1", disable_e1_aggregation=True) == 1

    assert (out / "S.bed.gz").exists(), "run-all did not extract the BED again"
    kept = record(out)
    assert (
        "fsc_e1_aggregation" in kept
    ), "the re-extracted record lost the folder's E1 setting"
    assert not kept["fsc_e1_aggregation"]


def test_an_interrupt_while_fitting_leaves_the_earlier_set(
    samples, tmp_path, monkeypatch
):
    """An interrupt is not an `Exception`: the staging removes its folder whatever stops it."""
    first, second = samples
    out = tmp_path / "out"
    before = _earlier_run(samples, out)

    def interrupt(*args, **kwargs):
        raise KeyboardInterrupt

    monkeypatch.setattr(sample_processor, "write_gc_factor_table", interrupt)
    with pytest.raises(KeyboardInterrupt):
        sample_processor.extract_to_folder(
            second.bam,
            second.reference,
            out,
            SAMPLE,
            threads=1,
            targets=_core.Targets.read(first.assets.targets),
            blacklist=_core.Blacklist.read(first.assets.blacklist),
            output_format="parquet",
            compress=False,
        )

    assert _state(out) == before

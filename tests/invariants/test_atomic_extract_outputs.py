"""A failed `extract` rerun into an earlier run's folder replaces nothing.

The earlier run's files are one set: the BED, its index, its GC models and the record
(`{sample}.metadata.*`, downstream's completion marker) that vouches for them. `extract_sample`
removed them before the engine read anything, so a rerun that then failed (a damaged BAM, a
refused region BED, a full disk) exited 1 and left the BED, index and record without what they
correct with. The record still said they were written, so run-all reused the BED and corrected
nothing, with only a warning. A failure while the engine wrote truncated the BED itself, under its record.

Each failure test breaks the rerun at one point and compares every entry of the folder, hidden ones
included, by SHA-256. The rerun reads another BAM, so a file it replaced cannot match by chance.
"""

from __future__ import annotations

import dataclasses
import gzip
import hashlib
import os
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
from krewlyzer.core.gc_assets import POPULATIONS, gc_model_path

from .pon_donor import chr1_targets, gc_models
from .runall import lfs_pointer, record, synth_run_all
from .synth import BASELINE, GC_FIT, make_sample

pytestmark = [pytest.mark.invariant, requires_data]

SAMPLE = "S"
#: What every successful extraction leaves, models or none: a check that only compares digests
#: passes a file that was removed rather than replaced.
WHOLE_SET = (f"{SAMPLE}.bed.gz", f"{SAMPLE}.bed.gz.tbi", f"{SAMPLE}.metadata.parquet")
#: Another GC-fittable sample: its BED, index, models and record all differ from GC_FIT's.
GC_FIT_OTHER = dataclasses.replace(GC_FIT, name="gc_fit_other", seed=12)


@pytest.fixture(scope="module")
def samples(tmp_path_factory):
    root = tmp_path_factory.mktemp("atomic_extract_in")
    return make_sample(root / "a", GC_FIT), make_sample(root / "b", GC_FIT_OTHER)


def _extract(bam_sample, out, first, *extra, fmt="parquet"):
    """`extract` in panel mode, so the set holds both GC models when they fit, and with the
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
                first.assets.blacklist,
                "-T",
                chr1_targets(first),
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
    """The first sample extracted into ``out``; returns its state, checked to be a whole set. It is
    extracted once for each format, and copied."""
    first, _ = samples
    extracted = first.directory / f"extracted_{fmt}"
    if not extracted.exists():
        result = _extract(first, extracted, first, fmt=fmt)
        assert result.exit_code == 0, result.output
    shutil.copytree(extracted, out)
    state = _state(out)
    for name in (
        f"{SAMPLE}.bed.gz",
        f"{SAMPLE}.bed.gz.tbi",
        *(gc_model_path(out, SAMPLE, population).name for population in POPULATIONS),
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

WRITE_MODELS = sample_processor.write_gc_models
WRITE_TABLE = sample_processor.write_table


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


def _model_cannot_be_written(population: str):
    """The writer itself fails: a folder stands where ``population``'s GC model goes."""

    def inject(monkeypatch) -> list:
        fired: list = []

        def obstructed(fits, directory, sample):
            gc_model_path(directory, sample, population).mkdir()
            try:
                return WRITE_MODELS(fits, directory, sample)
            except OSError as error:
                fired.append(error)
                raise

        monkeypatch.setattr(sample_processor, "write_gc_models", obstructed)
        return fired

    return inject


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


def _interrupt_before_any_model(monkeypatch) -> list:
    """An interrupt (Ctrl-C) after the pass, before any GC model is written."""
    fired: list = []

    def interrupt(*args, **kwargs):
        fired.append(True)
        raise KeyboardInterrupt

    monkeypatch.setattr(sample_processor, "write_gc_models", interrupt)
    return fired


def _interrupt_after_the_models(monkeypatch) -> list:
    fired: list = []

    def write_then_interrupt(*args, **kwargs):
        fired.append(WRITE_MODELS(*args, **kwargs))
        raise KeyboardInterrupt

    monkeypatch.setattr(sample_processor, "write_gc_models", write_then_interrupt)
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
    "when the off-target model cannot be written": _model_cannot_be_written(
        "off_target"
    ),
    "when the on-target model cannot be written": _model_cannot_be_written("on_target"),
    "an interrupt after the BED, before any model": _interrupt_before_any_model,
    "an interrupt after the models, before the record": _interrupt_after_the_models,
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
    result = _extract(second, out, first)

    assert fired, f"the rerun stopped before the failure: {result.output}"
    expected = INTERRUPTED if point.startswith("an interrupt") else 1
    assert result.exit_code == expected, result.output
    assert _state(out) == before


def test_a_rerun_that_succeeds_replaces_every_file(samples, tmp_path):
    first, second = samples
    out = tmp_path / "out"
    before = _earlier_run(samples, out)

    result = _extract(second, out, first)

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

    result = _extract(second, out, first)

    assert result.exit_code == 0, result.output
    assert left.exists()
    warned = [r.getMessage() for r in caplog.records if r.levelname == "WARNING"]
    named = [m for m in warned if left.name in m]
    assert named and "can be deleted" in named[0], warned
    assert not any(other.name in m for m in warned), "named another sample's folder"


def test_a_rerun_that_fits_no_model_leaves_none_of_the_earlier_ones(
    samples, tmp_path_factory, tmp_path
):
    """400 fragments fit no GC model: the earlier run's must not stay beside its BED."""
    first, _ = samples
    out = tmp_path / "out"
    before = _earlier_run(samples, out)
    small = make_sample(tmp_path_factory.mktemp("atomic_extract_small"), BASELINE)

    result = _extract(small, out, first)

    assert result.exit_code == 0, result.output
    after = _state(out)
    assert gc_models(out) == [], "the earlier run's models outlived its BED"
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
    result = _extract(second, out, first)

    assert fired, f"the rerun stopped before indexing: {result.output}"
    assert result.exit_code == 1, result.output
    assert _state(out) == before
    failure = _errors(caplog)
    assert any("index" in m and f"{SAMPLE}.bed.gz" in m for m in failure), failure


def test_a_model_rust_cannot_write_fails_the_rerun_with_the_os_reason(
    samples, tmp_path, monkeypatch, caplog
):
    """The message Rust raises is all the error says: it must carry the OS's reason, not only
    the writer's own context."""
    first, second = samples
    out = tmp_path / "out"
    _earlier_run(samples, out)

    fired = _model_cannot_be_written("off_target")(monkeypatch)
    result = _extract(second, out, first)

    assert fired, f"the rerun stopped before the models: {result.output}"
    assert result.exit_code == 1, result.output
    failure = _errors(caplog)
    assert any("gc_model" in m and "os error" in m for m in failure), failure


#: What a data folder's list of the places the GC model leaves out can be: missing, or only its LFS
#: pointer (a clone that skipped the LFS fetch), it is not there; cut short, or without read
#: permission, it is there and cannot be used.
GC_LISTS = pytest.mark.parametrize(
    "state", ["missing", "an LFS pointer", "cut short", "without read permission"]
)


def _no_usable_gc_list(tmp_path, monkeypatch, state: str) -> None:
    from krewlyzer.assets import AssetManager

    data = own_data_dir(tmp_path / "data")
    monkeypatch.setenv("KREWLYZER_DATA_DIR", str(data))
    if state == "missing":
        return
    assets = AssetManager("hg19")  # every route's default genome
    for path in (assets.not_unique, assets.gc_mask("xs1")):
        path.parent.mkdir(parents=True, exist_ok=True)
        if state == "an LFS pointer":
            lfs_pointer(path)
            continue
        whole = gzip.compress(b"chr1\t100\t267\n" * 50)
        path.write_bytes(whole[:20] if state == "cut short" else whole)
        if state == "without read permission":
            path.chmod(0)
            if os.access(path, os.R_OK):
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


def _says_why_the_gc_list_is_unusable(messages: list, state: str) -> bool:
    """Names the list and the ways past it; for an LFS pointer, the fetch too."""
    said = " ".join(messages)
    named = "not_unique.bed.gz" in said or "gc_mask.bed.gz" in said
    ways_out = "KREWLYZER_DATA_DIR" in said and "--no-gc-correct" in said
    return named and ways_out and (state != "an LFS pointer" or "git lfs pull" in said)


@pytest.mark.parametrize("route", ["extract", "run-all", "build-pon"])
@GC_LISTS
def test_a_rerun_without_a_usable_gc_list_fails_and_keeps_the_earlier_set(
    samples, tmp_path, monkeypatch, caplog, state, route
):
    """With `--gc-correct` (the default), a data folder without a usable list of what the GC model
    leaves out is a configuration error, as a missing blacklist is, and every route that extracts
    finds it as the blacklist is found: before the extraction pass over the BAM. A parallel
    `build-pon` made every donor's pass before failing."""
    first, _ = samples
    out = tmp_path / "out"
    before = _whole_genome(first, out, "--no-gc-correct")
    _no_usable_gc_list(tmp_path, monkeypatch, state)
    passes = _extraction_passes(monkeypatch)

    if route == "extract":
        with pytest.raises(AssertionError):
            _whole_genome(first, out)
        failure = _errors(caplog)
    elif route == "run-all":
        assert synth_run_all(first, out) == 1
        failure = _errors(caplog)
    else:
        with pytest.raises(ValueError) as raised:
            _pon_build_extracts(first, out, first, panel=False)
        failure = [str(raised.value)]

    assert passes == [], "the extraction pass ran before the list was refused"
    assert _says_why_the_gc_list_is_unusable(failure, state), failure
    assert _state(out) == before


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
    before = _whole_genome(first, out, "--no-gc-correct")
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
    result = _extract(second, out, first)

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
    result = _extract(first, out, first)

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
    result = _extract(second, out, first, fmt="both")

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
    result = _extract(second, out, first, fmt="both")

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


def _pon_build_extracts(sample, out, first, *, panel=True):
    from krewlyzer.core.sample_processor import SampleParams, process_sample

    return process_sample(
        sample.bam,
        out,
        SAMPLE,
        reference=sample.reference,
        params=SampleParams(
            blacklist=_core.Blacklist.read(first.assets.blacklist), threads=1
        ),
        targets=_core.Targets.read(chr1_targets(first)) if panel else None,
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
    "when a model cannot be written": _model_cannot_be_written("off_target"),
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
        _pon_build_extracts(second, out, first)

    assert fired, "the donor's extraction stopped before the failure it was given"
    assert _caused_by(raised.value, fired[-1]), f"the donor failed on {raised.value!r}"
    assert _state(out) == before


def test_a_re_extraction_by_the_pon_build_replaces_every_file(samples, tmp_path):
    """Whole-genome: a panel PON build refuses a donor without an on-target table after its
    extraction, and the second sample fits none."""
    first, second = samples
    out = tmp_path / "out"
    before = _earlier_run(samples, out)

    _pon_build_extracts(second, out, first, panel=False)

    after = _state(out)
    # The second sample fits no table, so the earlier tables go rather than being replaced.
    assert [name for name in WHOLE_SET if name not in after] == []
    kept = [name for name, digest in before.items() if after.get(name) == digest]
    assert kept == [], f"the PON build's extraction did not replace {kept}"
    assert [name for name in after if name.startswith(".")] == []


def _whole_genome(sample, out, *extra) -> dict:
    """`extract` into ``out``, without targets; with `--no-gc-correct`, run-all extracts the BED again.
    Returns the folder's state."""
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
                *extra,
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
    before = _whole_genome(first, out, "--no-gc-correct")

    fired = CALLER_FAILURES[point](monkeypatch)
    code = synth_run_all(first, out)

    assert fired, "run-all stopped before it extracted"
    assert code == 1
    assert _state(out) == before


def test_a_re_extraction_by_run_all_replaces_every_file(samples, tmp_path):
    first, second = samples
    out = tmp_path / "out"
    before = _whole_genome(first, out, "--no-gc-correct")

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

    monkeypatch.setattr(sample_processor, "write_gc_models", interrupt)
    with pytest.raises(KeyboardInterrupt):
        sample_processor.extract_to_folder(
            second.bam,
            second.reference,
            out,
            SAMPLE,
            threads=1,
            targets=_core.Targets.read(chr1_targets(first)),
            blacklist=_core.Blacklist.read(first.assets.blacklist),
            output_format="parquet",
            compress=False,
        )

    assert _state(out) == before

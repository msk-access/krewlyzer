"""What `extract` writes into `{sample}.metadata.*` is what the run did, and it never replaces a
record another stage wrote into.

`{sample}.metadata.parquet` is downstream's completion marker (invariant #2). `extract` writes it
from scratch. Run into a folder run-all had finished, it dropped about thirty columns --
`krewlyzer_version`, `pon_applied`, every `{stage}_status` -- and the sample still looked
complete to a reader of the marker alone. It also recorded filters it had not used (always
20/65/1000) and `gc_correction_computed=True` for a run that fitted no factor and wrote no table.
Every one of those values was present and plausible, so each is pinned here by giving two
different runs and asserting two different records (invariant #1).
"""

from __future__ import annotations

import logging
from dataclasses import replace

import pandas as pd
import pyarrow.parquet as pq
import pysam
import pytest
from typer.testing import CliRunner

from conftest import own_data_dir, requires_data
from krewlyzer import __version__
from krewlyzer.cli import app

from .runall import SAMPLE, record, synth_run_all, write_vcf
from .synth import BASELINE, make_sample, write_bam
from .truth import MARIANAS_TRIM

pytestmark = [pytest.mark.invariant, requires_data]

#: What the names of Marianas's reads start with.
MARIANAS = "Marianas:ACG+TTA:1:101:2:1:1:168:1:2:"


@pytest.fixture(scope="module")
def sample(tmp_path_factory):
    return make_sample(tmp_path_factory.mktemp("extract_record_in"), BASELINE)


def _files(out):
    return {p.name: p.stat().st_mtime_ns for p in sorted(out.iterdir()) if p.is_file()}


def _cli(*args):
    return CliRunner().invoke(app, [str(a) for a in args])


def _extract(sample, out, *extra):
    """`extract` with the settings `synth_run_all` uses, so only what a test adds differs."""
    return _cli(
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


def _hand_fragment_7_to(caller, bam, path):
    """The BAM, but for one fragment: its reads have the caller's name, and its read 1 MAPQ 0."""
    with (
        pysam.AlignmentFile(str(bam)) as reads,
        pysam.AlignmentFile(str(path), "wb", template=reads) as out,
    ):
        for read in reads:
            if read.query_name in ("frag7", f"{MARIANAS}7"):
                read.query_name = f"{caller}7"
                read.mapping_quality = 0 if read.is_read1 else 60
            out.write(read)
    pysam.index(str(path))
    return path


def _all_n(sample, path):
    """The sample's reference with every base an N."""
    path.write_text("".join(f">{c.name}\n{'N' * c.length}\n" for c in sample.contigs))
    pysam.faidx(str(path))
    return path


# ── 1. A record another stage wrote into is not replaced ─────────────────────────────────────


def test_extract_into_a_run_all_folder_is_refused(sample, tmp_path):
    """The same settings as run-all, so only the record collision can stop it."""
    out = tmp_path / "out"
    assert synth_run_all(sample, out) is None
    kept = record(out)
    assert "krewlyzer_version" in kept and "pon_applied" in kept
    before = _files(out)

    result = _extract(sample, out)

    assert result.exit_code == 1, result.output
    assert "Traceback" not in result.output
    assert _files(out) == before, "a refused extract wrote into the folder"
    pd.testing.assert_series_equal(pd.Series(record(out)), pd.Series(kept))


def test_extract_into_a_folder_a_single_tool_recorded_into_is_refused(sample, tmp_path):
    """`fsr` read this BED and recorded its stage; a new BED would leave its table stale, and the
    rewrite would erase what it recorded."""
    out = tmp_path / "out"
    assert _extract(sample, out).exit_code == 0
    fsr = _cli(
        "fsr",
        "-i",
        out / f"{SAMPLE}.bed.gz",
        "-o",
        out,
        "-s",
        SAMPLE,
        "-b",
        sample.assets.bins,
        "--skip-pon",
        "--skip-target-regions",
        "-F",
        "parquet",
    )
    assert fsr.exit_code == 0, fsr.output
    assert "pon_applied" in record(out)
    before = _files(out)

    result = _extract(sample, out)

    assert result.exit_code == 1, result.output
    assert _files(out) == before


def test_extract_into_a_folder_with_only_a_stage_status_is_refused(sample, tmp_path):
    """`mfsd` records `mfsd_status` and no provenance column, so only the status half of the
    check sees it: a refusal reading `pon_applied` alone let this extract through."""
    out = tmp_path / "out"
    assert _extract(sample, out).exit_code == 0
    mfsd = _cli(
        "mfsd",
        "-i",
        sample.bam,
        "-V",
        write_vcf(tmp_path / "v.vcf"),
        "-g",
        sample.reference,
        "-o",
        out,
        "--sample-name",
        SAMPLE,
        "--output-format",
        "parquet",
    )
    assert mfsd.exit_code == 0, mfsd.output
    kept = record(out)
    assert "mfsd_status" in kept and "pon_applied" not in kept
    before = _files(out)

    result = _extract(sample, out)

    assert result.exit_code == 1, result.output
    assert _files(out) == before


def test_extract_rerun_over_its_own_record_is_allowed(sample, tmp_path):
    """The refusal is for a record something else wrote into, not for a rerun of extract."""
    out = tmp_path / "out"
    assert _extract(sample, out).exit_code == 0
    first = record(out)["timestamp"]
    result = _extract(sample, out)
    assert result.exit_code == 0, result.output
    assert record(out)["timestamp"] != first, "the rerun did not rewrite its record"


# ── 2. The record says what the run did ───────────────────────────────────────────────────────


def test_recorded_filters_are_the_ones_the_run_used(sample, tmp_path):
    runs = {
        (20, 65, 1000): tmp_path / "default",
        (30, 80, 600): tmp_path / "strict",
    }
    recorded = {}
    for (mapq, minlen, maxlen), out in runs.items():
        result = _extract(
            sample, out, "--mapq", mapq, "--minlen", minlen, "--maxlen", maxlen
        )
        assert result.exit_code == 0, result.output
        row = record(out)
        recorded[(mapq, minlen, maxlen)] = (
            int(row["filters_mapq"]),
            int(row["filters_min_length"]),
            int(row["filters_max_length"]),
        )
    for given, written in recorded.items():
        assert written == given
    assert len(set(recorded.values())) == 2, "two runs, one record"


@pytest.mark.parametrize(
    "name, trim, stray, all_n, source",
    [
        (MARIANAS, MARIANAS_TRIM, None, False, "reference"),
        ("frag", 0, None, False, "reads"),
        (MARIANAS, MARIANAS_TRIM, "frag", False, "mixed"),
        ("frag", 0, MARIANAS, False, "mixed"),
        (MARIANAS, MARIANAS_TRIM, None, True, "none"),
        (MARIANAS, MARIANAS_TRIM, "frag", True, "reads"),
    ],
)
def test_the_record_says_whose_ends_were_restored(
    sample, tmp_path, name, trim, stray, all_n, source
):
    """Marianas trims the ends off its reads. Extraction puts them back and takes their motifs from
    the reference, which a reader of the motif tables must be able to see: also when the only reads
    of another caller are read 2s, which give a motif, whose read 1 is refused, so that no fragment
    is written for them. A motif with an N is in no table, so where the reference is all N the
    tables hold the reads' motifs, or none."""
    bam = write_bam(
        tmp_path / "in.bam",
        sample.fragments,
        sample.contigs,
        sample.reference,
        read_len=sample.profile.read_len,
        name=name,
        trim=trim,
    )
    if stray:
        bam = _hand_fragment_7_to(stray, bam, tmp_path / "two_callers.bam")
    reference = _all_n(sample, tmp_path / "n.fa") if all_n else sample.reference
    result = _extract(replace(sample, bam=bam, reference=reference), tmp_path / "out")
    assert result.exit_code == 0, result.output
    row = record(tmp_path / "out")
    assert row["total_fragments"] > 0
    assert row["ends_restored"] == (row["total_fragments"] if trim else 0)
    assert row["end_motif_source"] == source


@pytest.mark.parametrize("fmt", ["tsv", "parquet"])
def test_extract_and_run_all_write_the_same_export(sample, tmp_path, fmt):
    """One writer behind both commands, and always Parquet. The file repeats the run's settings,
    so it can be read without the record beside it."""
    settings = {"fragment_export": True, "output_format": fmt, "assay": "wgs"}
    assert synth_run_all(sample, tmp_path / "run-all", **settings) is None
    result = _extract(
        sample, tmp_path / "extract", "--fragment-export", "-F", fmt, "--assay", "wgs"
    )
    assert result.exit_code == 0, result.output

    ours, theirs = (
        tmp_path / tool / f"{SAMPLE}.fragments.parquet"
        for tool in ("extract", "run-all")
    )
    assert ours.read_bytes() == theirs.read_bytes()
    says = pq.read_metadata(ours).metadata
    assert says[b"krewlyzer_version"].decode() == __version__
    assert (says[b"genome"], says[b"assay"]) == (b"hg19", b"wgs")


@pytest.mark.parametrize("commit, dirty", [("a" * 40, False), ("b" * 40, True)])
def test_the_record_names_the_code_that_ran(tmp_path, monkeypatch, commit, dirty):
    """A folder extracted from a BED holds extraction's record alone, and build-pon reads which
    code made the donor there."""
    from krewlyzer import identity
    from krewlyzer.core.sample_processor import write_extraction_outputs

    monkeypatch.setattr(
        identity,
        "code_identity",
        lambda: identity.CodeIdentity(commit, dirty, "checkout"),
    )
    write_extraction_outputs(
        _extraction(tmp_path, {(40, 50): 1}), tmp_path, output_format="parquet"
    )
    row = record(tmp_path)
    assert (row["krewlyzer_commit"], bool(row["krewlyzer_dirty"])) == (commit, dirty)


def _extraction(directory, gc_observations):
    """An `ExtractionResult` as `extract_sample` returns one, over a one-fragment BED."""
    from krewlyzer.core.sample_processor import ExtractionResult

    raw = directory / f"{SAMPLE}.bed"
    raw.write_text("chr1\t1000\t1167\t0.5\t73\n")
    bed_gz = directory / f"{SAMPLE}.bed.gz"
    pysam.tabix_compress(str(raw), str(bed_gz), force=True)
    raw.unlink()
    return ExtractionResult(
        sample_id=SAMPLE,
        input_path=directory / "in.bam",
        fragment_count=1,
        bed_path=bed_gz,
        gc_observations=gc_observations,
        mapq=20,
        minlen=65,
        maxlen=1000,
        skip_duplicates=True,
        require_proper_pair=True,
        blacklist=None,
    )


def test_gc_correction_computed_says_whether_a_table_was_written(tmp_path):
    """Rust returns 0 and writes nothing when no length bin has enough points to fit; the record
    said True regardless, and nothing reading the marker could tell."""
    from krewlyzer.core.gc_assets import factor_table_base
    from krewlyzer.core.sample_processor import write_extraction_outputs

    observations = {
        # Every (length bin, GC%) well populated: every bin the reference covers can be fitted.
        "dense": {(b, gc): 10_000 for b in range(188) for gc in range(101)},
        # One cell: no bin reaches the ten points a fit needs.
        "sparse": {(40, 50): 1},
    }
    computed = {}
    for name, obs in observations.items():
        out = tmp_path / name
        out.mkdir()
        write_extraction_outputs(
            _extraction(out, obs), out, genome="hg19", output_format="parquet"
        )
        row = pd.read_parquet(out / f"{SAMPLE}.metadata.parquet").iloc[0]
        table = factor_table_base(out, SAMPLE, "off_target").name
        written = any(p.name.startswith(table) for p in out.iterdir())
        assert bool(row["gc_correction_computed"]) == written, name
        computed[name] = bool(row["gc_correction_computed"])
    assert computed == {"dense": True, "sparse": False}


def test_extract_names_no_factor_table_it_did_not_write(sample, tmp_path, caplog):
    """The synthetic sample is too small to fit any GC factor, so no table is written."""
    out = tmp_path / "out"
    with caplog.at_level(logging.INFO):
        result = _extract(sample, out)
    assert result.exit_code == 0, result.output
    assert not any("correction_factors" in p.name for p in out.iterdir())
    claims = [
        r.getMessage() for r in caplog.records if "Correction factors" in r.getMessage()
    ]
    assert claims == [], f"logged a factor table that does not exist: {claims}"
    assert bool(record(out)["gc_correction_computed"]) is False


# ── 3. --chromosomes is not silently ignored ─────────────────────────────────────────────────


def test_extract_refuses_chromosomes_rather_than_ignoring_it(sample, tmp_path):
    """It was parsed and thrown away: `--chromosomes chr1` produced a whole-genome BED, and a
    sample marked complete. Refused as an unknown option, before anything is written."""
    out = tmp_path / "out"
    result = _extract(sample, out, "--chromosomes", "chr1")
    assert result.exit_code == 2, f"not refused as a usage error: {result.output}"
    assert "No such option" in result.output
    assert not (out / f"{SAMPLE}.bed.gz").exists()


def test_a_failed_gc_computation_fails_and_writes_no_record(tmp_path, monkeypatch):
    """A factor computation that raises (a data folder without the genome's GC reference, one
    Rust cannot read) was logged at debug only, then warned about, and the record said
    `gc_correction_computed=False`: either way the run looked like one that had fitted nothing,
    and every feature ran uncorrected. It raises now, before the record is written: no record
    marks the sample complete."""
    from krewlyzer.core.sample_processor import write_extraction_outputs

    data = own_data_dir(tmp_path / "data")
    monkeypatch.setenv("KREWLYZER_DATA_DIR", str(data))
    out = tmp_path / "out"
    out.mkdir()
    dense = {(b, gc): 10_000 for b in range(188) for gc in range(101)}
    with pytest.raises(FileNotFoundError, match="gc_reference"):
        write_extraction_outputs(
            _extraction(out, dense),
            out,
            genome="hg19",
            output_format="parquet",
        )
    assert list(out.glob(f"{SAMPLE}.metadata.*")) == []

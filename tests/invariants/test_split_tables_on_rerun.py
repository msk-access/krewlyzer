"""A run whose fragments reach no target leaves no earlier run's on-target table (#143).

A panel run writes an on-target table (and OCF an off-target one) only when some fragment fell on
that side of the targets. Nothing removed an earlier run's copy, so a rerun into the folder whose
fragments reached no target shipped the earlier run's FSC, FSR, FSD, OCF and motif on-target tables
as its own, under exit status 0, and `validate-output` passed them. Each table here is planted as
an earlier run's, in every format, beside a run whose one target interval no fragment reaches: after
the run each is this run's or absent, and the record, the log and `validate-output` say which.
"""

from __future__ import annotations

import json
import logging
from pathlib import Path

import pandas as pd
import pytest
from typer.testing import CliRunner

from krewlyzer.cli import app
from krewlyzer.core.output_utils import TABLE_EXTENSIONS

from .runall import SAMPLE, synth_run_all, write_arms
from .synth import BASELINE, make_sample

pytestmark = pytest.mark.invariant

EARLIER = "EARLIER_RUN"
NO_TARGET = "no fragment of this run reached a target"

#: The split tables `run_features` writes, by the stage that records them.
FEATURE_SPLITS = {
    "fsc_ontarget": ("FSC.ontarget",),
    "fsr_ontarget": ("FSR.ontarget",),
    "fsd_ontarget": ("FSD.ontarget",),
    "ocf_ontarget": ("OCF.ontarget", "OCF.ontarget.sync"),
}
#: Planted beside them: the counts FSC and FSR are made from.
PLANTED = (
    "fsc_counts.ontarget",
    *(s for stems in FEATURE_SPLITS.values() for s in stems),
)


@pytest.fixture(scope="module")
def sample(tmp_path_factory):
    return make_sample(tmp_path_factory.mktemp("split_in"), BASELINE)


@pytest.fixture(scope="module")
def far_targets(sample):
    """One target interval, at a contig's first base, that no synthetic fragment reaches."""
    path = sample.directory / "far_targets.bed"
    path.write_text(f"{sample.contigs[0].name}\t1\t2\n")
    return path


def _cli(*args):
    return CliRunner().invoke(app, [str(a) for a in args])


def _run_all(sample, out, targets, fmt="parquet"):
    code = synth_run_all(
        sample,
        out,
        output_format=fmt,
        skip_target_regions=False,
        target_regions=targets,
    )
    assert code is None, f"run-all exited {code}"


def _plant(out: Path, stem: str) -> None:
    """An earlier run's table at ``stem``, in every extension a run may leave."""
    frame = pd.DataFrame({"region": [EARLIER], "value": [1.0]})
    base = out / f"{SAMPLE}.{stem}"
    frame.to_parquet(f"{base}.parquet", index=False)
    frame.to_csv(f"{base}.tsv", sep="\t", index=False)
    frame.to_csv(f"{base}.tsv.gz", sep="\t", index=False, compression="gzip")


def _left(out: Path, stems) -> list:
    return sorted(
        f"{SAMPLE}.{stem}{ext}"
        for stem in stems
        for ext in TABLE_EXTENSIONS
        if (out / f"{SAMPLE}.{stem}{ext}").exists()
    )


def _statuses(out: Path) -> dict:
    """``{stage: status}`` from the record, in whichever format the run wrote it."""
    parquet = out / f"{SAMPLE}.metadata.parquet"
    if parquet.exists():
        row = pd.read_parquet(parquet).iloc[0]
    else:
        row = pd.read_csv(out / f"{SAMPLE}.metadata.tsv", sep="\t", dtype=str).iloc[0]
    return {
        col[: -len("_status")]: row[col]
        for col in row.index
        if col.endswith("_status") and isinstance(row[col], str) and row[col]
    }


def _tools(sample, out, targets, fmt):
    """`fsc`, `fsr`, `fsd` and `ocf` on run-all's BED, as Nextflow's tool-level mode runs them."""
    bed = out / f"{SAMPLE}.bed.gz"
    common = ("-o", out, "-s", SAMPLE, "-T", targets, "--skip-pon", "-F", fmt)
    arms = write_arms(sample.directory / "arms.validated.bed", sample)
    for tool, extra in (
        ("fsc", ("-b", sample.assets.bins)),
        ("fsr", ("-b", sample.assets.bins)),
        ("fsd", ("-a", arms)),
        ("ocf", ("-r", sample.assets.regions)),
    ):
        result = _cli(tool, "-i", bed, *common, *extra)
        assert result.exit_code == 0, f"{tool}: {result.output}"


@pytest.mark.parametrize("fmt", ["tsv", "both", "parquet"])
@pytest.mark.parametrize("route", ["runall", "tools"])
def test_no_fragment_on_target_leaves_no_earlier_split_table(
    sample, far_targets, tmp_path, caplog, route, fmt
):
    out = tmp_path / "out"
    _run_all(sample, out, far_targets, fmt)
    for stem in PLANTED:
        _plant(out, stem)

    with caplog.at_level(logging.WARNING):
        if route == "runall":
            _run_all(sample, out, far_targets, fmt)
        else:
            _tools(sample, out, far_targets, fmt)

    assert _left(out, PLANTED) == []
    statuses = _statuses(out)
    assert {stage: statuses.get(stage) for stage in FEATURE_SPLITS} == {
        stage: "unavailable" for stage in FEATURE_SPLITS
    }
    assert statuses.get("ocf_offtarget") == "ran"
    ext = ".tsv" if fmt == "tsv" else ".parquet"
    for stem in ("OCF.offtarget", "OCF.offtarget.sync"):
        assert (out / f"{SAMPLE}.{stem}{ext}").exists(), stem
    assert f"not written for {SAMPLE}: {NO_TARGET}" in caplog.text


def test_split_tables_are_written_when_fragments_reach_a_target(sample, tmp_path):
    """The positive control: the same run with the sample's own targets writes each table, and
    the record says `ran` where the run with an unreachable target said `unavailable`.
    """
    out = tmp_path / "out"
    _run_all(sample, out, sample.assets.targets)
    for stem in PLANTED:
        _plant(out, stem)
    _run_all(sample, out, sample.assets.targets)

    for stem in ("fsc_counts.ontarget", "FSC.ontarget", "FSR.ontarget", "FSD.ontarget"):
        table = pd.read_parquet(out / f"{SAMPLE}.{stem}.parquet")
        assert EARLIER not in table.astype(str).to_numpy(), stem
    statuses = _statuses(out)
    for stage in ("fsc_ontarget", "fsr_ontarget", "fsd_ontarget", "ocf_offtarget"):
        assert statuses.get(stage) == "ran", stage
    # The synthetic OCF regions lie off target, so no fragment reaches both: OCF on-target is
    # the one split the sample's own targets leave empty.
    assert statuses.get("ocf_ontarget") == "unavailable"


def test_wgs_records_the_split_stages_as_not_requested(sample, tmp_path):
    out = tmp_path / "out"
    assert synth_run_all(sample, out) is None
    statuses = _statuses(out)
    for stage in (*FEATURE_SPLITS, "ocf_offtarget"):
        assert statuses.get(stage) == "not_requested", stage


def test_a_single_tool_drops_only_its_own_split_tables(sample, far_targets, tmp_path):
    out = tmp_path / "out"
    _run_all(sample, out, far_targets)
    _plant(out, "FSC.ontarget")
    _plant(out, "FSD.ontarget")
    fsc_before = (out / f"{SAMPLE}.FSC.ontarget.parquet").read_bytes()
    before = _statuses(out)
    arms = write_arms(sample.directory / "arms.validated.bed", sample)

    result = _cli(
        "fsd",
        "-i",
        out / f"{SAMPLE}.bed.gz",
        "-o",
        out,
        "-s",
        SAMPLE,
        "-a",
        arms,
        "-T",
        far_targets,
        "--skip-pon",
        "-F",
        "parquet",
    )

    assert result.exit_code == 0, result.output
    assert _left(out, ["FSD.ontarget"]) == []
    assert (out / f"{SAMPLE}.FSC.ontarget.parquet").read_bytes() == fsc_before
    after = _statuses(out)
    assert after["fsd_ontarget"] == "unavailable"
    assert after.get("fsc_ontarget") == before.get("fsc_ontarget")


def test_a_split_table_that_cannot_be_removed_fails_the_run(
    sample, far_targets, tmp_path, caplog
):
    """A table that cannot be removed would be read as this run's: the run stops, naming it."""
    out = tmp_path / "out"
    _run_all(sample, out, far_targets)
    (out / f"{SAMPLE}.FSD.ontarget.parquet").mkdir()
    arms = write_arms(sample.directory / "arms.validated.bed", sample)

    with caplog.at_level(logging.ERROR):
        result = _cli(
            "fsd",
            "-i",
            out / f"{SAMPLE}.bed.gz",
            "-o",
            out,
            "-s",
            SAMPLE,
            "-a",
            arms,
            "-T",
            far_targets,
            "--skip-pon",
            "-F",
            "parquet",
        )

    assert result.exit_code != 0
    assert f"{SAMPLE}.FSD.ontarget.parquet" in caplog.text


def test_fsd_leaves_another_runs_fsc_counts_alone(sample, far_targets, tmp_path):
    """#110 L014: `fsd` rewrote whatever on-target FSC counts lay in the folder, in its own
    format, though it computes no FSC: another run's table under this run's hand."""
    out = tmp_path / "out"
    _run_all(sample, out, sample.assets.targets, "tsv")
    counts = out / f"{SAMPLE}.fsc_counts.ontarget.tsv"
    before = (counts.read_bytes(), counts.stat().st_mtime_ns)
    arms = write_arms(sample.directory / "arms.validated.bed", sample)

    result = _cli(
        "fsd",
        "-i",
        out / f"{SAMPLE}.bed.gz",
        "-o",
        out,
        "-s",
        SAMPLE,
        "-a",
        arms,
        "-T",
        sample.assets.targets,
        "--skip-pon",
        "-F",
        "tsv",
    )

    assert result.exit_code == 0, result.output
    assert (counts.read_bytes(), counts.stat().st_mtime_ns) == before


def test_validate_output_explains_the_absent_split_tables(
    sample, far_targets, tmp_path
):
    out = tmp_path / "out"
    _run_all(sample, out, far_targets)
    for stem in PLANTED:
        _plant(out, stem)
    _run_all(sample, out, far_targets)
    report = tmp_path / "report.json"

    _cli("validate-output", out, "--json-report", report)

    findings = json.loads(report.read_text())["findings"]
    assert not [f for f in findings if f["id"] == "STAGE.UNEXPECTED_TABLE"]
    absent = [f for f in findings if f["id"] == "FSC.ontarget.ABSENT"]
    assert absent and NO_TARGET in absent[0]["message"]


# ── The motif writer (Task 4) ───────────────────────────────────────────────────────────────

MOTIF_SPLITS = ("EndMotif.ontarget", "BreakPointMotif.ontarget", "MDS.ontarget")


def _motif(sample, out, targets):
    return _cli(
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
        sample.assets.blacklist,
        "-T",
        targets,
        "--skip-pon",
        "-F",
        "parquet",
    )


@pytest.mark.parametrize("route", ["runall", "motif"])
def test_no_fragment_on_target_leaves_no_earlier_motif_table(
    sample, far_targets, tmp_path, caplog, route
):
    """run-all's motif cache included: the planted tables complete the set it reuses, and a
    record that says the motif step wrote none must not let it reuse them."""
    out = tmp_path / "out"
    _run_all(sample, out, far_targets)
    for stem in MOTIF_SPLITS:
        _plant(out, stem)

    with caplog.at_level(logging.WARNING):
        if route == "runall":
            _run_all(sample, out, far_targets)
        else:
            result = _motif(sample, out, far_targets)
            assert result.exit_code == 0, result.output

    assert _left(out, MOTIF_SPLITS) == []
    assert _statuses(out).get("motif_ontarget") == "unavailable"
    assert f"not written for {SAMPLE}: {NO_TARGET}" in caplog.text


def test_motif_tables_are_written_when_fragments_reach_a_target(sample, tmp_path):
    out = tmp_path / "out"
    _run_all(sample, out, sample.assets.targets)
    for stem in MOTIF_SPLITS:
        table = pd.read_parquet(out / f"{SAMPLE}.{stem}.parquet")
        assert len(table) and EARLIER not in table.astype(str).to_numpy(), stem
    assert _statuses(out).get("motif_ontarget") == "ran"


def test_runall_twice_with_no_fragment_on_target(sample, far_targets, tmp_path):
    """Review Focus 5: with no on-target motif table to find, the second run-all still ends
    with none, the record says why, and it exits 0."""
    out = tmp_path / "out"
    _run_all(sample, out, far_targets)
    _run_all(sample, out, far_targets)
    assert _left(out, MOTIF_SPLITS) == []
    assert _statuses(out).get("motif_ontarget") == "unavailable"


def test_wgs_records_motif_ontarget_as_not_requested(sample, tmp_path):
    out = tmp_path / "out"
    assert synth_run_all(sample, out) is None
    assert _statuses(out).get("motif_ontarget") == "not_requested"

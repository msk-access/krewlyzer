"""A run whose fragments reach no target leaves no earlier run's on-target table (#143).

A panel run writes an on-target table (and OCF an off-target one) only when it counted some
fragment on that side of the targets. Nothing removed an earlier run's copy, so a rerun into the folder whose
fragments reached no target shipped the earlier run's FSC, FSR, FSD, OCF and motif on-target tables
as its own, under exit status 0, and `validate-output` passed them. Each table here is planted as
an earlier run's, in every format, beside a run whose one target interval no fragment reaches: after
the run each is this run's or absent, and the record, the log and `validate-output` say which.
"""

from __future__ import annotations

import json
import logging
import re
from pathlib import Path

import pandas as pd
import pytest

from conftest import OWN_COMMIT, clean_commit
from typer.testing import CliRunner

from krewlyzer import _core, identity
from krewlyzer.assets import AssetManager
from krewlyzer.cli import app
from krewlyzer.core.output_utils import TABLE_EXTENSIONS

from .runall import SAMPLE, synth_run_all, write_arms
from .synth import BASELINE, make_sample

pytestmark = pytest.mark.invariant

EARLIER = "EARLIER_RUN"
NO_TARGET = "no on-target fragment of this run was counted"
#: OCF counts a fragment only at an OCF region it starts or ends in, so its split needs more than a
#: target: fragments can reach targets and still leave OCF's on-target table empty.
NO_OCF_ON_TARGET = (
    "its OCF regions file is missing, or no on-target fragment of this run started or ended "
    "in an OCF region"
)
#: TFBS and ATAC count a fragment only at a site, and an on-target one only at a site a target
#: overlaps: here the sites are the OCF regions (`sites_are_the_ocf_regions`), so their tables
#: are written or not as OCF's are.
NO_ENTROPY_ON_TARGET = {
    "tfbs_ontarget": (
        "its TFBS sites file is missing, or no on-target fragment of this run was at a site a "
        "target overlaps"
    ),
    "atac_ontarget": (
        "its ATAC peaks file is missing, or no on-target fragment of this run was at a peak a "
        "target overlaps"
    ),
}
#: Panel WPS holds the anchors with a target within reach, so it needs one there too.
NO_PANEL_ANCHOR = (
    "no on-target fragment of this run covered a WPS anchor with a target within reach"
)
#: The stages of the main tables, which a panel run writes for the fragments off its targets, and
#: why each wrote none: OCF counts a fragment only at an OCF region, TFBS and ATAC only at a site.
NO_MAIN = {
    "ocf": (
        "its OCF regions file is missing, or no fragment of this run was counted at an OCF region"
    ),
    "tfbs": "its TFBS sites file is missing, or no fragment of this run was counted at a site",
    "atac": "its ATAC peaks file is missing, or no fragment of this run was counted at a peak",
}
#: Their tables.
MAIN_TABLES = ("OCF", "OCF.sync", "TFBS", "TFBS.sync", "ATAC", "ATAC.sync")

#: The split tables `run_features` writes, by the stage that records them.
FEATURE_SPLITS = {
    "fsc_ontarget": ("FSC.ontarget",),
    "fsr_ontarget": ("FSR.ontarget",),
    "fsd_ontarget": ("FSD.ontarget",),
    "ocf_ontarget": ("OCF.ontarget", "OCF.ontarget.sync"),
    "tfbs_ontarget": ("TFBS.ontarget", "TFBS.ontarget.sync"),
    "atac_ontarget": ("ATAC.ontarget", "ATAC.ontarget.sync"),
    "panel_wps": ("WPS.panel",),
}
#: Planted beside them: the counts FSC and FSR are made from.
PLANTED = (
    "fsc_counts.ontarget",
    *(s for stems in FEATURE_SPLITS.values() for s in stems),
)


@pytest.fixture(scope="module")
def sample(tmp_path_factory):
    return make_sample(tmp_path_factory.mktemp("split_in"), BASELINE)


@pytest.fixture(autouse=True)
def sites_are_the_ocf_regions(sample, monkeypatch):
    """TFBS and ATAC read the sample's OCF regions as their sites: a target overlaps them or not
    as it does OCF's, and a run reads 18 sites rather than the bundled four million."""
    regions = property(lambda self: sample.assets.regions)
    monkeypatch.setattr(AssetManager, "tfbs_regions", regions)
    monkeypatch.setattr(AssetManager, "atac_regions", regions)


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
        no_tfbs=False,
        no_atac=False,
    )
    assert code is None, f"run-all exited {code}"


def _plant(out: Path, stem: str) -> None:
    """An earlier run's table at ``stem``, in every extension a run may leave."""
    frame = pd.DataFrame({"region": [EARLIER], "value": [1.0]})
    base = out / f"{SAMPLE}.{stem}"
    frame.to_parquet(f"{base}.parquet", index=False)
    frame.to_csv(f"{base}.tsv", sep="\t", index=False)
    frame.to_csv(f"{base}.tsv.gz", sep="\t", index=False, compression="gzip")


def _named(name: str, text: str) -> bool:
    """Whether ``text`` names the file ``name`` whole: `S.x.tsv` is also the start of `S.x.tsv.gz`."""
    return re.search(r"(?<![\w.])" + re.escape(name) + r"(?![\w.])", text) is not None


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
    """`fsc`, `fsr`, `fsd`, `ocf`, `wps` and `region-entropy` on the folder's BED, as Nextflow's
    tool-level mode runs them: with ``targets``, or without any."""
    bed = out / f"{SAMPLE}.bed.gz"
    where = ("-T", targets) if targets else ("--skip-target-regions",)
    common = ("-o", out, "-s", SAMPLE, *where, "--skip-pon", "-F", fmt)
    arms = write_arms(sample.directory / "arms.validated.bed", sample)
    for tool, extra in (
        ("fsc", ("-b", sample.assets.bins)),
        ("fsr", ("-b", sample.assets.bins)),
        ("fsd", ("-a", arms)),
        ("ocf", ("-r", sample.assets.regions)),
        ("wps", ("--wps-anchors", sample.assets.anchors, "-B", sample.assets.alu)),
        ("region-entropy", ()),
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
    assert {s: statuses.get(s) for s in NO_MAIN} == dict.fromkeys(NO_MAIN, "ran")
    ext = ".tsv" if fmt == "tsv" else ".parquet"
    for stem in MAIN_TABLES:
        assert (out / f"{SAMPLE}.{stem}{ext}").exists(), stem
    for reason in (NO_TARGET, *NO_ENTROPY_ON_TARGET.values(), NO_PANEL_ANCHOR):
        assert f"not written for {SAMPLE}: {reason}" in caplog.text, reason
    # Each removal reaches the WARNING a user reads, whichever writer made it: Rust removes the
    # copy in this run's format before Python removes the rest.
    warned = " ".join(
        r.getMessage() for r in caplog.records if r.levelno >= logging.WARNING
    )
    for stem in PLANTED:
        for ext in TABLE_EXTENSIONS:
            assert _named(
                f"{SAMPLE}.{stem}{ext}", warned
            ), f"{stem}{ext} removed unannounced"


def _targets_at_the_features(sample, directory: Path) -> Path:
    """The sample's targets, plus the first OCF region of each contig and the 500 bases from its
    first WPS anchor: on-target fragments at some of each feature's regions, and off-target ones
    at the others."""
    first = {}
    for bed, length in ((sample.assets.regions, None), (sample.assets.anchors, 500)):
        for line in bed.read_text().splitlines():
            chrom, start, end = line.split("\t")[:3]
            end = int(start) + length if length else end
            first.setdefault((bed, chrom), f"{chrom}\t{start}\t{end}\n")
    path = directory / "targets_at_the_features.bed"
    path.write_text(sample.assets.targets.read_text() + "".join(first.values()))
    return path


def _whole_contigs(sample, directory: Path) -> Path:
    """Targets covering every contig: no fragment falls off them."""
    path = directory / "whole_contigs.bed"
    path.write_text("".join(f"{c.name}\t0\t{c.length}\n" for c in sample.contigs))
    return path


def _all_but_an_anchor(sample, directory: Path) -> Path:
    """Targets covering every contig but the 3 kb round its second anchor, which no OCF region is
    in: the few off-target fragments reach that anchor and no OCF region."""
    seen, gaps = set(), {}
    for line in sample.assets.anchors.read_text().splitlines():
        chrom, start = line.split("\t")[:2]
        if chrom in seen:
            gaps.setdefault(chrom, int(start))
        seen.add(chrom)
    path = directory / "all_but_an_anchor.bed"
    path.write_text(
        "".join(
            f"{c.name}\t0\t{gaps[c.name] - 1500}\n"
            f"{c.name}\t{gaps[c.name] + 1500}\t{c.length}\n"
            for c in sample.contigs
        )
    )
    return path


@clean_commit
@pytest.mark.parametrize("targets", ["own", "at_the_features", "all_but_an_anchor"])
def test_split_tables_are_written_when_fragments_reach_their_side(
    sample, tmp_path, caplog, targets
):
    """The positive control: with targets fragments reach, each split table is written and its
    stage `ran` where the unreachable target left it `unavailable`. OCF also needs an on-target
    fragment over an OCF region: the sample's own targets miss every one, so OCF on-target is
    the split they leave empty, and the run says so in OCF's terms, not as "no fragment reached a
    target"; panel WPS likewise, whose anchors no target is near. With the first OCF region and
    anchor of each contig among the targets, both are written too. With targets covering all but an
    anchor's window, no off-target fragment is at an OCF region, so OCF's main table, of the off-target fragments, is the one left empty: the
    record and the log say why, no empty table is written, and run-all removes an earlier run's
    copy (Review Focus 3). TFBS and ATAC, whose sites are the OCF regions here, split as OCF
    does. The motif tables are not planted: run-all reuses whatever completes its cached
    set, by design, and keeps them, unchanged since before the run, as the tables of a stage that
    ran.
    """
    bed = {
        "own": lambda: sample.assets.targets,
        "at_the_features": lambda: _targets_at_the_features(sample, tmp_path),
        "all_but_an_anchor": lambda: _all_but_an_anchor(sample, tmp_path),
    }[targets]()
    out = tmp_path / "out"
    _run_all(sample, out, bed)
    for stem in (*PLANTED, *MAIN_TABLES):
        _plant(out, stem)
    with caplog.at_level(logging.WARNING):
        _run_all(sample, out, bed)

    written = [
        "fsc_counts.ontarget",
        "FSC.ontarget",
        "FSR.ontarget",
        "FSD.ontarget",
        *MOTIF_SPLITS,
    ]
    if targets != "own":
        written += ["OCF.ontarget", "OCF.ontarget.sync", "WPS.panel"]
        written += [s for st in NO_ENTROPY_ON_TARGET for s in FEATURE_SPLITS[st]]
    if targets != "all_but_an_anchor":
        written += MAIN_TABLES
    for stem in written:
        # This run's format only: a planted copy in another one stays beside it (#110).
        table = pd.read_parquet(out / f"{SAMPLE}.{stem}.parquet")
        assert len(table) and EARLIER not in table.astype(str).to_numpy(), stem
    statuses = _statuses(out)
    for stage in ("fsc_ontarget", "fsr_ontarget", "fsd_ontarget", "motif_ontarget"):
        assert statuses.get(stage) == "ran", stage
    # (on-target, main) for OCF, and for TFBS and ATAC, whose sites are OCF's regions here.
    sides, reasons = {
        "own": (
            ("unavailable", "ran"),
            (NO_OCF_ON_TARGET, *NO_ENTROPY_ON_TARGET.values(), NO_PANEL_ANCHOR),
        ),
        "at_the_features": (("ran", "ran"), ()),
        "all_but_an_anchor": (("ran", "unavailable"), tuple(NO_MAIN.values())),
    }[targets]
    for main in NO_MAIN:
        assert (statuses.get(f"{main}_ontarget"), statuses.get(main)) == sides, main
    assert statuses.get("panel_wps") == sides[0]
    assert NO_TARGET not in caplog.text, "a reason that is false for this run"
    if not reasons:
        assert "not written" not in caplog.text, caplog.text
    for reason in reasons:
        assert f"not written for {SAMPLE}: {reason}" in caplog.text, reason
    if targets == "all_but_an_anchor":
        assert _left(out, MAIN_TABLES) == []


@pytest.mark.parametrize("route", ["runall", "wps"])
def test_anchors_all_near_a_target_stop_the_run(sample, tmp_path, caplog, route):
    """A panel's own anchors, once the documented `--wps-anchors` for MSK-ACCESS, all go to the
    panel table: the main one was written with no row, at exit 0 and with no warning, so a cohort
    lost its genome-wide WPS unseen. The file is refused by name, with the way out."""
    out, targets = tmp_path / "out", _whole_contigs(sample, tmp_path)
    anchors = sample.assets.anchors
    if route == "runall":
        code = synth_run_all(
            sample, out, skip_target_regions=False, target_regions=targets
        )
    else:
        bed = tmp_path / "in"
        assert synth_run_all(sample, bed) is None
        code = _cli(
            *("wps", "-i", bed / f"{SAMPLE}.bed.gz", "-o", out, "-s", SAMPLE),
            *("-T", targets, "--wps-anchors", anchors, "--skip-pon"),
        ).exit_code
    assert code == 1
    said = " ".join(caplog.text.split())
    n = len(anchors.read_text().splitlines())
    assert f"{anchors.name}: all {n} WPS anchors have a target within reach" in said
    assert "leave --wps-anchors out" in said
    assert not list(out.glob("*.WPS*.parquet"))


def test_a_main_wps_table_with_no_row_is_a_warning(sample, tmp_path, caplog):
    """No fragment covered an anchor: the table was `✓`, and with a PON the advice was to rebuild
    it. Here the one anchor is past every fragment."""
    out, anchors = tmp_path / "out", tmp_path / "far.bed"
    anchors.write_text(f"{sample.contigs[0].name}\t9000000\t9000001\tCTCF|far\t0\t+\n")
    with caplog.at_level(logging.WARNING):
        assert synth_run_all(sample, out, wps_anchors=anchors) is None
    assert (
        f"{SAMPLE}.WPS.parquet has no row: no fragment covered an anchor" in caplog.text
    )


#: What a run without targets asks nothing of: the target splits, and the on-target MDS z-score.
WGS_UNASKED = (
    *FEATURE_SPLITS,
    "motif_ontarget",
    "mds_z_ontarget",
)


@pytest.mark.parametrize("route", ["runall", "tools"])
def test_wgs_records_the_split_stages_as_not_requested_by_runall_only(
    sample, tmp_path, route
):
    """run-all, owning the record, says which stages were not requested, on every run, cached
    motif tables or not; a single tool records only what it was asked to do."""
    out = tmp_path / "out"
    if route == "tools":
        extracted = _cli(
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
        )
        assert extracted.exit_code == 0, extracted.output
        _tools(sample, out, None, "parquet")
        result = _motif(sample, out)
        assert result.exit_code == 0, result.output
        recorded = _statuses(out)
        assert {s: recorded[s] for s in WGS_UNASKED if s in recorded} == {}

    assert synth_run_all(sample, out) is None

    statuses = _statuses(out)
    assert {s: statuses.get(s) for s in WGS_UNASKED} == {
        s: "not_requested" for s in WGS_UNASKED
    }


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


@pytest.mark.parametrize(
    "blocked",
    [".parquet", ".tsv.gz"],
    ids=["format-written-rust-removes", "other-format-python-removes"],
)
@pytest.mark.parametrize("route", ["runall", "runall-another-commit", "fsd"])
def test_a_split_table_that_cannot_be_removed_fails_the_run(
    sample, far_targets, tmp_path, caplog, monkeypatch, route, blocked
):
    """A table that cannot be removed would be read as this run's: the run stops with exit
    status 1 and names it in the log, whichever writer met it -- not as a traceback the tool's
    handler never saw -- and names the copies it removed before it, which no other line would.
    run-all at another commit meets it extracting again, which removes the earlier run's tables
    first; at the same one it reuses the BED and meets it when it writes no on-target table.
    """
    out = tmp_path / "out"
    first = identity.CodeIdentity(OWN_COMMIT, False, "checkout")
    monkeypatch.setattr(identity, "code_identity", lambda: first)
    _run_all(sample, out, far_targets)
    if route == "runall-another-commit":
        then = identity.CodeIdentity("b" * 40, False, "checkout")
        monkeypatch.setattr(identity, "code_identity", lambda: then)
    (out / f"{SAMPLE}.FSD.ontarget{blocked}").mkdir()
    removed_first = (
        out / f"{SAMPLE}.FSD.ontarget.tsv"
    )  # Python tries .tsv before .tsv.gz
    if blocked == ".tsv.gz":
        removed_first.write_text(f"region\tvalue\n{EARLIER}\t1\n")
    arms = write_arms(sample.directory / "arms.validated.bed", sample)

    with caplog.at_level(logging.ERROR):
        if route.startswith("runall"):
            code = synth_run_all(
                sample,
                out,
                output_format="parquet",
                skip_target_regions=False,
                target_regions=far_targets,
            )
        else:
            code = _cli(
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
            ).exit_code

    assert code == 1
    errors = " ".join(
        r.getMessage() for r in caplog.records if r.levelno >= logging.ERROR
    )
    assert _named(f"{SAMPLE}.FSD.ontarget{blocked}", errors), errors
    if route == "runall-another-commit":
        assert "made from the BED this extraction replaces" in errors, errors
    if blocked == ".tsv.gz":
        assert not removed_first.exists()
        assert _named(
            removed_first.name, errors
        ), "a copy removed before it went unreported"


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


def _motif(sample, out, targets=None):
    """`motif` with ``targets``, or in WGS without."""
    where = ("-T", targets) if targets else ("--skip-target-regions",)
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
        *where,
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


@clean_commit
def test_runall_twice_with_no_fragment_on_target(sample, far_targets, tmp_path, caplog):
    """Review Focus 5: with no on-target motif table to find, the second run-all reuses the
    motif tables the first wrote, since its record says the step wrote no on-target one and none
    is there; it still ends with none, the record says why, and it exits 0. The first run, into a
    fresh folder, has nothing to remove and still says why it wrote none."""
    out = tmp_path / "out"
    with caplog.at_level(logging.WARNING):
        _run_all(sample, out, far_targets)
    said_why = {
        stem
        for r in caplog.records
        if r.levelno == logging.WARNING
        and f" not written for {SAMPLE}: " in r.getMessage()
        for stem in r.getMessage().split(" not written for ")[0].split(", ")
    }
    assert {*PLANTED, *MOTIF_SPLITS} <= said_why, said_why
    assert (
        "table(s) left in the folder" not in caplog.text
    ), "removed from a fresh folder"
    end_motif = out / f"{SAMPLE}.EndMotif.parquet"
    written = end_motif.stat().st_mtime_ns
    _run_all(sample, out, far_targets)
    assert end_motif.stat().st_mtime_ns == written, "the motif step ran again"
    assert _left(out, MOTIF_SPLITS) == []
    assert _statuses(out).get("motif_ontarget") == "unavailable"


def test_ocf_tables_the_pass_reports_but_did_not_leave_are_recorded_failed(
    sample, tmp_path, caplog, monkeypatch
):
    """OCF's pass reporting tables it did not leave for the mover is a failure, not a population
    no fragment reached: both OCF stages are recorded `failed`, not `unavailable` with OCF's
    reasons, each loss is logged as an ERROR, and an earlier run's copies are removed. Only a
    change to the pass's intermediate names or format can cause it, so the fault is injected
    where the pass returns."""
    targets = _targets_at_the_features(sample, tmp_path)
    out = tmp_path / "out"
    _run_all(sample, out, targets)
    tables = ("OCF.ontarget", "OCF.ontarget.sync", "OCF", "OCF.sync")
    for stem in tables:
        _plant(out, stem)

    real = _core.run_unified_pipeline

    def write_no_ocf(*args, **kwargs):
        result = real(*args, **kwargs)
        for arg in args:
            if isinstance(arg, str) and arg.endswith("_ocf_tmp"):
                for intermediate in Path(arg).iterdir():
                    intermediate.unlink()
        return result

    monkeypatch.setattr(_core, "run_unified_pipeline", write_no_ocf)
    with caplog.at_level(logging.WARNING):
        _run_all(sample, out, targets)

    record = pd.read_parquet(out / f"{SAMPLE}.metadata.parquet").iloc[0]
    for stage in ("ocf_ontarget", "ocf"):
        assert (record[f"{stage}_status"], record[f"{stage}_error"]) == (
            "failed",
            "FileNotFoundError",
        ), stage
    errors = "\n".join(
        r.getMessage() for r in caplog.records if r.levelno >= logging.ERROR
    )
    for stems in ("OCF.ontarget, OCF.ontarget.sync", "OCF, OCF.sync"):
        assert (
            f"{stems} missing for {SAMPLE}" in errors
        ), "a lost table is an error, not silence"
    assert _left(out, tables) == []
    for reason in (NO_OCF_ON_TARGET, NO_MAIN["ocf"]):
        assert reason not in caplog.text, "a reason that is false"

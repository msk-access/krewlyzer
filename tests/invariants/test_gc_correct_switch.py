"""`--gc-correct/--no-gc-correct` decides every corrected table, in both modes (invariant #1, #6).

`--gc_correct false` reached only `fsc`, `fsr`, `ocf` and `wps` in tool-level mode, so one sample's
tables mixed the two; run-all's CLI had no such option, so run-all mode ignored the parameter. A
switch that changes nothing is a constant (invariant #1): here each mode runs with it on and off,
and every table GC correction weights must change, and nothing else.

On `GC_FIT`, which is large enough for extract to fit a model. On BASELINE nothing is fitted, the
corrected tables are uncorrected either way, and this test would pass for nothing.
"""

from __future__ import annotations

import fnmatch
import json
import logging
import shutil
from pathlib import Path
from typing import Dict, Optional

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

import nextflow_modules as nf
from conftest import clean_commit, requires_data
from krewlyzer.core.gc_assets import POPULATIONS, gc_model_path
from krewlyzer.pon.provenance import MIN_PON_VERSION, format_version

from .pon_donor import gc_models
from .runall import (
    SAMPLE,
    SPARSE,
    outcomes,
    panel_layout,
    record,
    synth_run_all,
    write_arms,
    write_vcf,
)
from .synth import GC_FIT, gc_models_cell, make_sample
from .tool_level import mode_options, run_bed_tools, run_extract, run_tools

pytestmark = [
    pytest.mark.invariant,
    pytest.mark.slow,
    requires_data,
    pytest.mark.usefixtures("no_repeats"),
]

#: The tables GC correction weights that the BED tools write: every fragment count behind them is
#: a sum of weights. The panel-only ones (gene FSC, panel WPS, on-target TFBS/ATAC) take the
#: on-target model.
CORRECTED_FROM_BED = (
    "*.FSC.parquet",
    "*.FSC.ontarget.parquet",
    "*.fsc_counts.parquet",
    "*.fsc_counts.ontarget.parquet",
    "*.FSC.gene.parquet",
    "*.FSC.regions.parquet",
    "*.FSC.regions.e1only.parquet",
    "*.FSR.parquet",
    "*.FSR.ontarget.parquet",
    "*.FSD.parquet",
    "*.FSD.ontarget.parquet",
    "*.WPS.parquet",
    "*.WPS.panel.parquet",
    "*.OCF.parquet",
    "*.OCF.sync.parquet",
    "*.OCF.ontarget.parquet",
    "*.OCF.ontarget.sync.parquet",
    "*.TFBS.parquet",
    "*.TFBS.sync.parquet",
    "*.TFBS.ontarget.parquet",
    "*.TFBS.ontarget.sync.parquet",
    "*.ATAC.parquet",
    "*.ATAC.sync.parquet",
    "*.ATAC.ontarget.parquet",
    "*.ATAC.ontarget.sync.parquet",
)

#: And mFSD's, which reads the BAM: its weighted counts and GC-corrected VAF move; the raw counts,
#: sizes and tests are unweighted.
CORRECTED = CORRECTED_FROM_BED + ("*.mFSD.parquet",)

#: Tables nothing corrects: they must not move with the switch.
UNCORRECTED = (
    "*.EndMotif*.parquet",
    "*.BreakPointMotif*.parquet",
    "*.MDS.parquet",
    "*.MDS.ontarget.parquet",
    "*.MDS.exon.parquet",
    "*.MDS.gene.parquet",
    "*.UXM.parquet",
    # `WpsBackgroundConsumer::new` takes no GC model: the Alu background is stacked from raw
    # fragments while the foreground WPS is weighted. If that changes, move it to CORRECTED.
    "*.WPS_background.parquet",
)

#: Corrected tables with no rows on the synthetic sample, by layout, with the reason: equal on
#: and off because both are empty. Checked to be empty, so an entry goes stale when it is not.
NO_ROWS = {
    (
        "wgs",
        "*.FSC.parquet",
    ): "6 bins of 100 kb, and a WGS row is WGS_CONTINUE_N (50) bins",
    ("wgs", "*.FSR.parquet"): "as FSC",
}

#: Corrected tables only a panel writes: from its targets, gene BED, anchors or regions.
PANEL_ONLY = tuple(
    g
    for g in CORRECTED
    if any(
        k in g for k in (".ontarget.", ".offtarget.", ".gene.", ".regions.", ".panel.")
    )
)

#: Corrected tables a mode or a layout does not write, with the reason. Checked to be absent, so an
#: entry goes stale when it is written.
NOT_WRITTEN = {
    "wgs": dict.fromkeys(
        PANEL_ONLY, "a panel table, and the WGS layout has no targets"
    ),
}

MODES = ("run-all", "tool-level")
LAYOUTS = ("panel", "wgs")


def _tables(folder_of: Dict[str, Path]) -> Dict[str, pd.DataFrame]:
    return {
        name: pd.read_parquet(folder / name).reset_index(drop=True)
        for name, folder in folder_of.items()
        if name.endswith(".parquet")
        and ".metadata." not in name
        and ".gc_model." not in name  # written only with it on: the first test
    }


def _run_all(s, out: Path, layout: str = "wgs", **options) -> None:
    with panel_layout(s, layout) as (s, layout_options):
        code = synth_run_all(s, out, **layout_options, **options)
    assert code in (None, 0), f"run-all exited {code}"


def _run(
    mode: str, layout: str, gc_correct: bool, root: Path, s, vcf
) -> Dict[str, Path]:
    """``{file name: the folder holding it}``: what the mode publishes."""
    if mode == "run-all":
        out = root / "runall"
        _run_all(
            s,
            out,
            layout,
            no_tfbs=False,
            no_atac=False,
            variants=vcf,
            bisulfite_bam=s.bisulfite_bam,  # as tool-level's `uxm` task reads it
            gc_correct=gc_correct,
        )
        return {f.name: out for f in out.iterdir() if f.is_file()}
    with panel_layout(s, layout) as (s, _):
        folders = run_tools(
            s,
            root,
            ["--output-format", "parquet"],
            layout == "panel",
            vcf,
            gc_correct=gc_correct,
        )
    return _published(folders)


def _published(folders: Dict[str, Path]) -> Dict[str, Path]:
    """``{file name: the folder holding it}``: what each module's task publishes."""
    published: Dict[str, Path] = {}
    for module, folder in folders.items():
        declared = nf.outputs(module)
        for f in folder.iterdir():
            if not f.is_symlink() and any(o.matches(f.name) for o in declared):
                published[f.name] = folder
    return published


@pytest.fixture(scope="module")
def sample(tmp_path_factory):
    root = tmp_path_factory.mktemp("gc_switch_in")
    return make_sample(root / "in", GC_FIT), write_vcf(root / "v.vcf")


@pytest.fixture(
    scope="module", params=[(m, where) for m in MODES for where in LAYOUTS], ids=str
)
def on_and_off(request, sample, tmp_path_factory):
    """(with it on, with it off, mode, layout)."""
    mode, layout = request.param
    s, vcf = sample
    root = tmp_path_factory.mktemp(f"{mode}-{layout}")
    return (
        _run(mode, layout, True, root / "on", s, vcf),
        _run(mode, layout, False, root / "off", s, vcf),
        mode,
        layout,
    )


def test_gc_correct_writes_models_and_no_gc_correct_none(on_and_off):
    on, off = on_and_off[:2]
    assert any(".gc_model." in n for n in on), "nothing was fitted: the test is void"
    assert not [n for n in off if ".gc_model." in n]


def test_every_table_is_classified(on_and_off):
    """A table in none of the lists is never compared: a stage that ignored the switch there would
    pass. Gene FSC, panel WPS and on-target TFBS/ATAC were in none until #124's review.
    """
    globs = CORRECTED + UNCORRECTED
    tables = _tables(on_and_off[0])
    assert not [n for n in tables if not any(fnmatch.fnmatchcase(n, g) for g in globs)]


def test_every_corrected_table_is_written(on_and_off):
    """A corrected table that is not written is compared with nothing. An empty one is caught by
    the next test; this one catches the table that is not there."""
    on = on_and_off[0]
    mode, layout = on_and_off[2:]
    absent = {**NOT_WRITTEN.get(mode, {}), **NOT_WRITTEN.get(layout, {})}
    missing = [g for g in CORRECTED if g not in absent and not fnmatch.filter(on, g)]
    stale = [g for g in absent if fnmatch.filter(on, g)]
    assert not missing, f"not written: {missing}"
    assert not stale, f"written, so off NOT_WRITTEN: {stale}"


def test_the_switch_moves_every_corrected_table(on_and_off):
    on, off = map(_tables, on_and_off[:2])
    layout = on_and_off[3]
    assert set(on) == set(off), "the switch changed which tables are written"
    no_rows = [g for (where, g) in NO_ROWS if where == layout]
    corrected = [n for n in on if any(fnmatch.fnmatchcase(n, g) for g in CORRECTED)]
    empty = [n for n in corrected if any(fnmatch.fnmatchcase(n, g) for g in no_rows)]
    assert all(on[n].empty for n in empty), f"carry rows now, off NO_ROWS: {empty}"
    corrected = [n for n in corrected if n not in empty]
    assert corrected, "no corrected table was written"
    same = []
    for name in corrected:
        try:
            pd.testing.assert_frame_equal(on[name], off[name], check_dtype=False)
            same.append(name)
        except AssertionError:
            pass
    assert not same, f"unchanged by --no-gc-correct: {same}"


def test_the_switch_moves_nothing_else(on_and_off):
    on, off = map(_tables, on_and_off[:2])
    for name in on:
        if any(fnmatch.fnmatchcase(name, g) for g in UNCORRECTED):
            pd.testing.assert_frame_equal(on[name], off[name], check_dtype=False)


#: Name parts of the tables of on-target fragments, chosen by their regions (panel genes, anchors
#: within reach of a target, sites a target overlaps): every other table, each main one included,
#: is off-target.
ON_TARGET_TABLES = (".ontarget.", ".gene.", ".regions.", ".panel.")

#: The corrected tables tool-level mode writes from the BED. mFSD's, from the BAM, is
#: `test_mfsd_weights_each_fragment_by_its_populations_model_at_its_gc`.
BY_MODEL = CORRECTED_FROM_BED


def _model(name: str) -> str:
    """The population whose model corrects the fragments of the table ``name``."""
    on_target = any(k in name for k in ON_TARGET_TABLES)
    return "on_target" if on_target else "off_target"


def _perturb(folder: Path, population: str) -> None:
    """Multiply the weights of each length of ``population``'s model by the length's own number
    between 0.5 and 2. One number for all would not do: every proportion, ratio and entropy cancels
    it. One for each weight would not either: a model whose capped weights are not its length's
    largest or smallest is refused. The model's hash is of what it was fitted against and how, so
    the record beside it still names it."""
    path = gc_model_path(folder, SAMPLE, population)
    table = pq.read_table(path)
    column = table.schema.get_field_index("weight")
    of_length = np.random.default_rng(0).uniform(0.5, 2.0, 1_001)
    weights = table["weight"].to_numpy() * of_length[table["length"].to_numpy()]
    changed = table.set_column(column, table.schema.field(column), pa.array(weights))
    # The model's own keys are in the footer, which the table's schema does not carry
    footer = pq.read_metadata(path).metadata
    footer = {k: v for k, v in footer.items() if k != b"ARROW:schema"}
    pq.write_table(changed.replace_schema_metadata(footer), path)


@pytest.fixture(scope="module")
def by_model(sample, tmp_path_factory):
    """``{"fitted" | population: {table name: table}}``: the panel layout's BED tools over one
    extraction, and over copies of it with that population's model perturbed."""
    s, _ = sample
    root = tmp_path_factory.mktemp("by_model")
    fmt = ["--output-format", "parquet"]
    runs = ("fitted",) + POPULATIONS
    with panel_layout(s, "panel") as (s, _):
        extracted = run_extract(s, root / "fitted" / "extract", fmt, panel=True)
        fitted = gc_models(extracted)
        assert len(fitted) == 2, f"both populations' models, not {fitted}: void"
        for population in POPULATIONS:
            shutil.copytree(extracted, root / population / "extract")
            _perturb(root / population / "extract", population)
        return {
            run: _tables(
                _published(
                    run_bed_tools(s, root / run / "extract", root / run, fmt, True)
                )
            )
            for run in runs
        }


@pytest.mark.parametrize("table", BY_MODEL, ids=lambda g: g[2 : -len(".parquet")])
def test_each_table_reads_only_its_population_model(by_model, table):
    """Each fragment is corrected with its own population's GC model: an on-target one with the
    on-target model, any other with the off-target one. So perturbing one model moves exactly
    the tables whose fragments it corrects. The single pass corrected every fragment with the
    off-target model, and the panel WPS every fragment with the on-target one."""
    (name,) = fnmatch.filter(by_model["fitted"], table)
    fitted = by_model["fitted"][name]
    assert not fitted.empty, f"{name} holds no rows: void"
    moved = {p for p in POPULATIONS if not _same(fitted, by_model[p][name])}
    assert moved == {_model(name)}, f"{name} moved with {sorted(moved)}"


@pytest.fixture(scope="module")
def without_on_target_model(sample, tmp_path_factory):
    """``{gc_correct: {table name: table}}``: the sparse panel's BED tools, with GC correction on
    (extraction fits the off-target model only) and off."""
    s, _ = sample
    root = tmp_path_factory.mktemp("without_on_target_model")
    fmt = ["--output-format", "parquet"]
    runs = {}
    with panel_layout(s, SPARSE) as (s, _):
        for gc_correct in (True, False):
            run = root / ("on" if gc_correct else "off")
            extracted = run_extract(s, run / "extract", fmt, True, gc_correct)
            if gc_correct:
                assert gc_models(extracted) == ["off_target"]
            runs[gc_correct] = _tables(
                _published(run_bed_tools(s, extracted, run, fmt, True, gc_correct))
            )
    return runs


@pytest.mark.parametrize("table", BY_MODEL, ids=lambda g: g[2 : -len(".parquet")])
def test_a_panel_without_an_on_target_model_leaves_on_target_tables_uncorrected(
    without_on_target_model, table
):
    """No model stands in for another. With no on-target model, a table whose fragments only the
    on-target model would correct is the table GC correction off writes, and a table with
    off-target fragments is still corrected. The panel TFBS and ATAC sites were once corrected
    with the off-target model instead."""
    on, off = (without_on_target_model[gc] for gc in (True, False))
    (name,) = fnmatch.filter(on, table)
    assert not on[name].empty, f"{name} holds no rows: void"
    if _model(name) == "on_target":
        assert _same(
            on[name], off[name]
        ), f"{name} was corrected with no model of its own"
    else:
        assert not _same(on[name], off[name]), f"{name} was not corrected"


@pytest.mark.parametrize("gc_correct", [True, False], ids=["gc-on", "gc-off"])
@pytest.mark.parametrize("layout", LAYOUTS)
def test_tool_level_equals_run_all(sample, tmp_path, layout, gc_correct):
    """Invariant #6 under both settings, on a sample that fits both GC models: each population's
    table corrects its own fragments on both routes. `test_tool_level_matches_runall.py` holds it
    on BASELINE, which fits no GC model, so there it holds whatever the routes correct with.
    A table one route writes and the other does not differs too: comparing only the tables both
    wrote passed while `region-entropy` wrote no sync table and run-all did.
    """
    s, vcf = sample
    runall = _tables(_run("run-all", layout, gc_correct, tmp_path / "r", s, vcf))
    tools = _tables(_run("tool-level", layout, gc_correct, tmp_path / "t", s, vcf))
    only = {
        "run-all": sorted(set(runall) - set(tools)),
        "tool-level": sorted(set(tools) - set(runall)),
    }
    assert only == {"run-all": [], "tool-level": []}, f"one route only: {only}"
    differ = []
    for name, frame in sorted(tools.items()):
        try:
            pd.testing.assert_frame_equal(
                frame, runall[name], check_dtype=False, rtol=1e-9
            )
        except AssertionError:
            differ.append(name)
    assert not differ, f"tool-level differs from run-all: {differ}"


def test_the_record_says_whether_gc_correction_ran(sample, tmp_path):
    s, vcf = sample
    for gc_correct in (True, False):
        out = tmp_path / str(gc_correct)
        assert synth_run_all(s, out, gc_correct=gc_correct) in (None, 0)
        row = record(out)
        assert bool(row["gc_correction_applied_offtarget"]) is gc_correct
        named = str(row["gc_model_offtarget"])
        assert named.startswith("none:gc correction disabled") is not gc_correct, named


def _same(a: pd.DataFrame, b: pd.DataFrame) -> bool:
    """Equal to float error: for the check that the switch changed a table, a table it moved by
    less has not been corrected or uncorrected by it."""
    try:
        pd.testing.assert_frame_equal(a, b, check_dtype=False)
    except AssertionError:
        return False
    return True


def _corrected_tables(out: Path) -> Dict[str, pd.DataFrame]:
    """A run-all folder's corrected tables that hold rows."""
    tables = _tables({f.name: out for f in out.iterdir() if f.is_file()})
    return {
        n: t
        for n, t in tables.items()
        if not t.empty and any(fnmatch.fnmatchcase(n, g) for g in CORRECTED)
    }


#: Every stage a rerun can reach with GC models beside the BED, region entropy included.
ALL_STAGES = dict(no_tfbs=False, no_atac=False)


@clean_commit
@pytest.mark.parametrize("layout", LAYOUTS)
def test_run_all_switched_off_over_its_own_folder_corrects_nothing(
    sample, tmp_path, monkeypatch, layout
):
    """The rerun that reaches `run_features` with GC models beside the BED: run-all corrected the
    folder, and run-all `--no-gc-correct` reuses that BED, whose models a fresh extraction would
    have cleared. Only the setting handed to `run_features` keeps them unused, by every stage and
    by mFSD, which takes the feature pass's choice. The one test in which a stage that found its
    model beside the BED for itself would correct: in a fresh folder there is none. The record
    still names the model beside the BED, and says the features were not corrected.
    """
    import krewlyzer.mfsd

    s, vcf = sample
    given = []
    monkeypatch.setattr(
        krewlyzer.mfsd,
        "mfsd_stage",
        lambda **kwargs: given.append(
            (kwargs["gc_model"], kwargs["gc_model_ontarget"])
        ),
    )
    out, fresh = tmp_path / "out", tmp_path / "fresh"
    _run_all(s, out, layout, variants=vcf, gc_correct=True, **ALL_STAGES)
    before = _corrected_tables(out)
    assert before, "no corrected table was written"
    assert gc_models(out), "the corrected run fitted no model"
    _run_all(s, out, layout, variants=vcf, gc_correct=False, **ALL_STAGES)
    assert gc_models(out), "the BED was not reused: void"
    assert given[0][0] is not None, "mFSD was given no model with GC correction on"
    assert given[1] == (
        None,
        None,
    ), f"mFSD corrected with {given[1]} under --no-gc-correct"
    row = record(out)
    assert not str(row["gc_model_offtarget"]).startswith("none")
    assert not row["gc_correction_applied_offtarget"]
    after = _corrected_tables(out)
    still = [n for n in before if n in after and _same(before[n], after[n])]
    assert not still, f"still corrected after the switch: {still}"
    _run_all(s, fresh, layout, variants=vcf, gc_correct=False, **ALL_STAGES)
    _assert_as(out, fresh, layout, corrected=False)


@clean_commit
@pytest.mark.parametrize("layout", LAYOUTS)
def test_run_all_switched_on_over_its_own_folder_corrects(
    sample, tmp_path, caplog, layout
):
    """The other way: run-all `--no-gc-correct`, then run-all into the same folder. The BED it
    reuses was extracted without a GC model, so reusing it ran uncorrected (with a warning)
    a run that asked for correction. It must equal a corrected run into a fresh folder.
    """
    s, _ = sample
    out, fresh = tmp_path / "out", tmp_path / "fresh"
    _run_all(s, out, layout, gc_correct=False, **ALL_STAGES)
    assert not gc_models(out)
    extracted = _bed_written(out)
    with caplog.at_level(logging.INFO):
        _run_all(s, out, layout, gc_correct=True, **ALL_STAGES)
    assert _bed_written(out) != extracted, "the BED without a GC model was reused"
    assert "has no GC model to correct with; extracting it again" in caplog.text
    _run_all(s, fresh, layout, gc_correct=True, **ALL_STAGES)
    _assert_as(out, fresh, layout, corrected=True)


@clean_commit
@pytest.mark.parametrize("layout", LAYOUTS)
def test_run_all_on_off_on_reuses_a_bed_that_has_its_models(
    sample, tmp_path, caplog, layout
):
    """run-all, run-all `--no-gc-correct`, run-all, into one folder. The second run leaves the
    models the first fitted beside the BED (and the record names them still), so the third reuses the BED and corrects with them. Extracting it again cost a whole BAM pass,
    hours for a genome, and was logged as a BED "extracted without GC correction"."""

    s, _ = sample
    out, fresh = tmp_path / "out", tmp_path / "fresh"
    _run_all(s, out, layout, gc_correct=True, **ALL_STAGES)
    _run_all(s, out, layout, gc_correct=False, **ALL_STAGES)
    assert gc_models(out), "the switch-off left no model: void"
    extracted = _bed_written(out)
    with caplog.at_level(logging.INFO):
        _run_all(s, out, layout, gc_correct=True, **ALL_STAGES)
    assert (
        _bed_written(out) == extracted
    ), "a BED with its GC models was extracted again"
    assert "extracting it again" not in caplog.text
    _run_all(s, fresh, layout, gc_correct=True, **ALL_STAGES)
    _assert_as(out, fresh, layout, corrected=True)


def _bed_written(out: Path) -> int:
    """When the BED was last written: a fresh extraction rewrites it."""
    return (out / f"{SAMPLE}.bed.gz").stat().st_mtime_ns


def _assert_as(out: Path, fresh: Path, layout: str, *, corrected: bool) -> None:
    """``out`` is corrected or not as asked, both sides on a panel, and holds the corrected
    tables a run into a fresh folder writes, exactly: the two extract one BAM. They differed in the
    15th digit once the global thread pool was wider than one, as each chunk's sums were grouped
    by work stealing; `engine::tests` holds the engine to the same bits on any number of threads.
    """
    row = record(out)
    sides = ("offtarget", "ontarget") if layout == "panel" else ("offtarget",)
    for side in sides:
        applied = bool(row[f"gc_correction_applied_{side}"])
        assert applied is corrected, (side, row[f"gc_model_{side}"])
    rerun, expected = _corrected_tables(out), _corrected_tables(fresh)
    assert expected and set(rerun) == set(expected)
    differ = []
    for name in expected:
        try:
            pd.testing.assert_frame_equal(
                expected[name], rerun[name], check_dtype=False, check_exact=True
            )
        except AssertionError:
            differ.append(name)
    assert not differ, f"the rerun is not the fresh run, exactly: {differ}"


#: ``gc_models`` of a PON whose donors were corrected as no sample here is.
OTHER_MODELS = json.dumps(
    {
        population: dict.fromkeys(
            ("sha256", "reference_sha256", "territory_sha256"), "0" * 64
        )
        for population in POPULATIONS
    }
)


def _pon(path: Path, targets: Optional[Path] = None, donor: Optional[Path] = None):
    """A PON that loads: every PON is built from GC-corrected donors (`from_outputs.gc_reason`).
    With ``targets``, a panel PON built on them. Its donors were corrected with the models in the
    folder ``donor``; without one, with models no sample here has."""
    from krewlyzer._core import Targets

    row = {
        "table": "metadata",
        "schema_version": "1.0",
        "assay": "xs1",
        "n_samples": 21.0,
        "krewlyzer_version": format_version(MIN_PON_VERSION),
        "gc_models": gc_models_cell(donor, SAMPLE) if donor else OTHER_MODELS,
    }
    if targets is not None:
        row.update(
            panel_mode=True,
            target_regions_file=targets.name,
            target_regions_sha256=Targets.read(targets).sha256,
        )
    pd.DataFrame([row]).to_parquet(path)
    return path


@pytest.mark.parametrize("route", ["run-all", "wps"])
def test_a_panel_wps_score_that_fails_fails_its_stage_alone(
    sample, tmp_path, caplog, route
):
    """Panel WPS is an optional stage: when its scoring fails, run-all records it `failed` and
    goes on, so the stages after it still run, and `wps`, asked for it, exits 1 naming it.
    """
    from typer.testing import CliRunner

    from krewlyzer.cli import app
    from krewlyzer.core import wps_pon

    scored = wps_pon.apply_wps_pon

    def fails_for_the_panel(*args, baseline_table="wps_baseline", **kwargs):
        if baseline_table == "wps_baseline_panel":
            raise OSError("no space left")
        return scored(*args, baseline_table=baseline_table, **kwargs)

    s, _ = sample
    out = tmp_path / "out"
    with panel_layout(s, "panel") as (s, panel), pytest.MonkeyPatch.context() as mp:
        mp.setattr(wps_pon, "apply_wps_pon", fails_for_the_panel)
        fmt = ["--output-format", "parquet"]
        extracted = run_extract(s, tmp_path / "extracted", fmt, panel=True)
        pon = _pon(
            tmp_path / "p.pon.parquet", targets=s.assets.targets, donor=extracted
        )
        if route == "run-all":
            code = synth_run_all(s, out, pon_model=pon, skip_pon=False, **panel)
            assert code is None, caplog.text
        else:
            args = ["wps", "-i", extracted / f"{SAMPLE}.bed.gz", "-o", extracted]
            args += ["-s", SAMPLE, "--wps-anchors", s.assets.anchors, "-P", pon]
            args += [*mode_options(s, True), *fmt]
            result = CliRunner().invoke(app, [str(a) for a in args])
            assert result.exit_code == 1, caplog.text
            assert "panel_wps failed (OSError)" in caplog.text, caplog.text
            return
    recorded = outcomes(out)
    assert recorded["panel_wps"] == ("failed", "OSError")
    assert recorded["ocf"][0] == recorded["gene_fsc"][0] == "ran", recorded


def _mds_pon(path: Path) -> Path:
    """`_pon` with what `motif` and `region-mds` z-score against: the sample's MDS baseline,
    and a region-MDS baseline for each synthetic gene (`GENE0` on chr1, `GENE1` on chr2).
    """
    _pon(path)
    rows = pd.read_parquet(path).to_dict("records")
    rows.append({"table": "mds_baseline", "mds_mean": 0.9, "mds_std": 0.05})
    rows += [
        {
            "table": "region_mds",
            "gene": f"GENE{i}",
            "mds_mean": 0.9,
            "mds_std": 0.05,
            "mds_e1_mean": 0.9,
            "mds_e1_std": 0.05,
            "n_samples": 21,
        }
        for i in range(2)
    ]
    pd.DataFrame(rows).to_parquet(path)
    return path


def test_run_all_refuses_to_score_uncorrected_features_against_a_pon(sample, tmp_path):
    """Uncorrected FSC, FSD, WPS... z-scored against corrected baselines read as signal under
    `pon_applied=True`. Run-all ignored `--gc_correct false` before, so it never got here.
    """
    s, _ = sample
    out = tmp_path / "out"
    pon = _pon(tmp_path / "p.pon.parquet")
    code = synth_run_all(s, out, gc_correct=False, pon_model=pon, skip_pon=False)
    assert code == 1
    assert not out.exists() or not any(
        out.iterdir()
    ), "a refused run wrote into the folder"
    # Passing with --skip-pon, which writes them unscored (`-P` and `--skip-pon` exclude each
    # other on the CLI, so the auto-PON is the case it serves).
    from krewlyzer.core.pon_integration import refuse_uncorrected_scoring
    from krewlyzer.pon.model import PonModel

    loaded = PonModel.load(pon)
    refuse_uncorrected_scoring(loaded, gc_correct=False, skip_pon=True)
    refuse_uncorrected_scoring(loaded, gc_correct=True, skip_pon=False)
    refuse_uncorrected_scoring(None, gc_correct=False, skip_pon=False)


@pytest.mark.parametrize("command", ["fsd", "region-entropy"])
def test_a_tool_refuses_to_score_uncorrected_features_against_a_pon(
    sample, tmp_path, command
):
    from .tool_level import run_tools

    s, vcf = sample
    extracted = run_tools(
        s, tmp_path, ["--output-format", "parquet"], False, vcf, False
    )
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    out = tmp_path / "scored"
    args = [command, "-i", extracted["extract"] / f"{SAMPLE}.bed.gz", "-o", out]
    args += ["-s", SAMPLE, "--skip-target-regions", "--output-format", "parquet"]
    args += ["--no-gc-correct", "-P", _pon(tmp_path / "p.pon.parquet")]
    result = CliRunner().invoke(app, [str(a) for a in args])
    assert result.exit_code == 1, result.output
    assert "--skip-pon" in result.output and "Traceback" not in result.output


#: A table each route writes with its fragments corrected, once rerun with `--skip-pon`.
WRITES = {"run-all": "FSD.ontarget", "fsd": "FSD.ontarget", "region-entropy": "TFBS"}


@pytest.mark.parametrize("route", sorted(WRITES))
def test_a_missing_population_model_refuses_scoring(sample, tmp_path, capsys, route):
    """No model stands in for another, so a population without one runs uncorrected; z-scored
    against a PON's baselines, fitted to GC-corrected donors, its tables would read the sample's
    GC bias as signal under `pon_applied=True`. The sparse panel's extraction fits no on-target
    model. With a PON the run is refused before any table is scored, naming the model and the way
    out; with `--skip-pon` it writes its tables unscored (run-all into the folder it refused), and
    the record says why there is no model. run-all, `run_features` (`fsd`) and
    `region-entropy` each check."""
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    s, _ = sample
    refused = tmp_path / "refused"
    with panel_layout(s, SPARSE) as (s, panel):
        pon = _pon(tmp_path / "p.pon.parquet", targets=s.assets.targets)
        if route == "run-all":
            code = synth_run_all(s, refused, pon_model=pon, skip_pon=False, **panel)
            said = capsys.readouterr().err  # run-all's console is stderr
        else:
            fmt = ["--output-format", "parquet"]
            extracted = run_extract(s, tmp_path / "extract", fmt, panel=True)
            args = [route, "-i", extracted / f"{SAMPLE}.bed.gz", "-s", SAMPLE, *fmt]
            args += mode_options(s, True)
            if route == "fsd":
                args += ["-a", write_arms(s.directory / "arms.validated.bed", s)]
            result = CliRunner().invoke(
                app, [str(a) for a in args + ["-o", refused, "-P", pon]]
            )
            code, said = result.exit_code, result.output
        said = " ".join(said.split())
        assert code == 1, said[-2000:]
        assert "on-target GC model" in said and "--skip-pon" in said, said[-2000:]
        assert "Traceback" not in said
        scored = [
            f.name
            for f in refused.glob("*.parquet")
            if not f.name.endswith(".metadata.parquet") and ".gc_model." not in f.name
        ]
        assert not scored, f"a refused run wrote {scored}"

        if route == "run-all":
            assert synth_run_all(s, refused, **panel) is None
            unscored = extracted = refused
        else:
            unscored = tmp_path / "unscored"
            again = CliRunner().invoke(
                app, [str(a) for a in args + ["-o", unscored, "--skip-pon"]]
            )
            assert again.exit_code == 0, again.output[-2000:]
    assert (unscored / f"{SAMPLE}.{WRITES[route]}.parquet").exists()
    assert str(record(extracted)["gc_model_ontarget"]).startswith("none:")


def test_motif_and_region_mds_score_against_a_pon_after_an_uncorrected_extract(
    sample, tmp_path
):
    """What the GC guide says of the two tools that take no GC option: nothing they write is
    GC-weighted, so over a folder `extract --no-gc-correct` wrote they still z-score against a PON.
    run-all with `--no-gc-correct` and a PON scores nothing: it is refused before any work.

    The PON is synthetic, with the two baselines these tools read. The bundled one is an LFS
    asset CI does not have, so the test failed there; and it holds no baseline for the synthetic
    genes, so every gene z-score was NaN.
    """
    from .tool_level import run

    s, _ = sample
    out = tmp_path / "out"
    pon = _mds_pon(tmp_path / "mds.pon.parquet")
    common = ["-s", SAMPLE, "-F", "parquet"]
    run(
        "extract",
        *("-i", s.bam, "-r", s.reference, "-o", out, "-x", s.assets.blacklist),
        *common,
        "--skip-target-regions",
        "--no-gc-correct",
    )
    assert record(out)["gc_model_offtarget"] == "none:gc correction disabled"
    run(
        "motif",
        *("-i", s.bam, "-r", s.reference, "-o", out, "-x", s.assets.blacklist),
        *common,
        "--skip-target-regions",
        "-P",
        pon,
    )
    assert pd.read_parquet(out / f"{SAMPLE}.MDS.parquet")["mds_z"].notna().all()
    run("region-mds", s.bam, s.reference, out, *common, "-P", pon, "-g", s.assets.genes)
    genes = pd.read_parquet(out / f"{SAMPLE}.MDS.gene.parquet")
    assert len(genes) == 2 and genes["mds_z"].notna().all(), genes
    assert record(out)["region_mds_z_status"] == "ran"

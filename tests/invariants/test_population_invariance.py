"""One population per table: adding one side's fragments leaves the other side's tables as they were.

A panel's main tables read its off-target fragments and its `.ontarget` tables, with the tables
of its gene and exon regions, its on-target ones. A table that read both would move when either
side gained fragments, so that it measured the panel's capture as much as the sample. Three runs of
one panel sample: as it is, with fragments added on target, and with fragments added off target.
Each population's tables must be the same across the run that changed only the other side, and
must change in the run that changed their own.

The same, not byte-identical: floats are compared to `RTOL`. The engine folds fragments in pieces
of a fixed count, in input order (`engine.rs`, `PIECE_LEN`), so fragments added ahead of a table's
own move where its pieces start and regroup its float sums: the same values to the last bits
(1e-14 relative, measured). One fragment more or fewer moves a table's counts by 1e-4 or more.

The panel's targets are the whole of chr1 (`panel_layout`), so a fragment on chr1 is on target and
one on chr2 off target. GC correction is on: each population's model is fitted from its own
fragments, so a table corrected with the other side's model fails here too.
"""

from __future__ import annotations

import dataclasses
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd
import pytest
from conftest import requires_data

from krewlyzer.validate.contract import (
    CONTRACT,
    EXTRACTION_TABLES,
    STAGE_TABLES,
    Vary,
    feature_table_suffixes,
)

from .runall import SAMPLE, panel_layout, synth_run_all, write_vcf
from .synth import GC_FIT, Contig, FragmentSpec, make_fragments, make_sample, write_bam

pytestmark = [
    pytest.mark.invariant,
    pytest.mark.rust,
    pytest.mark.slow,
    requires_data,  # extraction fits its GC models against the bundled GC reference
]

#: The tables a panel's off-target fragments make: its main tables.
OFF_TARGET = (
    ".FSD.parquet",
    ".FSR.parquet",
    ".FSC.parquet",
    ".fsc_counts.parquet",
    ".correction_factors.parquet",
    ".gc_model.parquet",
    ".EndMotif.parquet",
    ".EndMotif1mer.parquet",
    ".BreakPointMotif.parquet",
    ".MDS.parquet",
    ".OCF.parquet",
    ".OCF.sync.parquet",
    ".TFBS.parquet",
    ".TFBS.sync.parquet",
    ".ATAC.parquet",
    ".ATAC.sync.parquet",
    ".WPS.parquet",
    ".WPS_background.parquet",
)

#: The tables its on-target fragments make: the `.ontarget` tables, and those of the panel's own
#: gene and exon regions (gene FSC, region MDS) and its anchors within reach of a target.
ON_TARGET = (
    ".FSD.ontarget.parquet",
    ".FSR.ontarget.parquet",
    ".FSC.ontarget.parquet",
    ".fsc_counts.ontarget.parquet",
    ".correction_factors.ontarget.parquet",
    ".gc_model.ontarget.parquet",
    ".EndMotif.ontarget.parquet",
    ".BreakPointMotif.ontarget.parquet",
    ".MDS.ontarget.parquet",
    ".OCF.ontarget.parquet",
    ".OCF.ontarget.sync.parquet",
    ".TFBS.ontarget.parquet",
    ".TFBS.ontarget.sync.parquet",
    ".ATAC.ontarget.parquet",
    ".ATAC.ontarget.sync.parquet",
    ".FSC.gene.parquet",
    ".FSC.regions.parquet",
    ".FSC.regions.e1only.parquet",
    ".MDS.gene.parquet",
    ".MDS.exon.parquet",
    ".WPS.panel.parquet",
)

#: Tables that are no one population's, and why.
NOT_SPLIT = {
    ".metadata.parquet": "the sample's record: it counts the fragments of each population",
    ".mFSD.parquet": (
        "a variant's fragments, on whichever side of the targets: each is corrected with its "
        "own population's model"
    ),
    ".UXM.parquet": "the bisulfite BAM's fragments, not the sample's",
    ".fragments.parquet": "a row for each fragment of both, which says its overlap with a target",
}

#: OCF's, TFBS's, ATAC's and WPS's tables, for the anti-degeneracy check of their metrics. The Alu
#: background's are checked on periodic profiles (`wps.rs`, `background_periodicity_tests`).
REGION_SUMMARIES = (
    ".OCF.parquet",
    ".OCF.ontarget.parquet",
    ".TFBS.parquet",
    ".TFBS.ontarget.parquet",
    ".ATAC.parquet",
    ".ATAC.ontarget.parquet",
    ".WPS.parquet",
    ".WPS.panel.parquet",
)

#: Enough fragments for a GC model on either side of the targets: the off-target one leaves out the
#: repeats XS1's probes also capture, 40% of chr2 here.
DENSE = dataclasses.replace(GC_FIT, name="dense", n_fragments=400_000)

#: Fragments added to one side of the targets: enough to move every table there.
ADDED = 6_000

#: How far a float may differ between two runs and still be the same value (see the module
#: docstring): the last bits, far below what one fragment moves.
RTOL = ATOL = 1e-12


def _added(contig: Contig, seed: int) -> List[FragmentSpec]:
    # Some of TF length: the sample has none, so no TF column could move.
    lengths = ((167, 5, 0.8), (70, 3, 0.2))
    profile = dataclasses.replace(
        GC_FIT, name="added", n_fragments=ADDED, seed=seed, length_mixture=lengths
    )
    return make_fragments(profile, [contig])


@pytest.fixture(scope="module")
def runs(tmp_path_factory) -> Dict[str, Path]:
    """``{"base" | "on" | "off": the run's output folder}``: the sample, and the sample with
    fragments added on target (chr1) or off target (chr2), each through a panel run-all with every
    stage."""
    s = make_sample(tmp_path_factory.mktemp("population_in"), DENSE)
    vcf = write_vcf(s.directory / "v.vcf")
    on_target, off_target = s.contigs  # the panel's targets are the whole of chr1
    added = {"base": [], "on": _added(on_target, 31), "off": _added(off_target, 32)}
    root = tmp_path_factory.mktemp("population_out")
    folders = {}
    for name, fragments in added.items():
        bam = (
            write_bam(
                s.directory / f"{name}.bam",
                s.fragments + fragments,
                s.contigs,
                s.reference,
                read_len=s.profile.read_len,
            )
            if fragments
            else s.bam
        )
        with panel_layout(dataclasses.replace(s, bam=bam), "panel") as (sample, panel):
            code = synth_run_all(
                sample,
                root / name,
                **panel,
                no_tfbs=False,
                no_atac=False,
                variants=vcf,
                bisulfite_bam=s.bisulfite_bam,
            )
        assert code is None, f"{name}: run-all exited {code}"
        folders[name] = root / name
    return folders


def _table(folder: Path, suffix: str) -> Path:
    path = folder / f"{SAMPLE}{suffix}"
    assert path.exists(), f"{path.name} not written in {folder.name}: the test is void"
    return path


def _same_column(x: pd.Series, y: pd.Series) -> bool:
    """Equal, floats to `RTOL`, and so are the floats of a list cell (a WPS profile)."""
    if pd.api.types.is_float_dtype(x) and pd.api.types.is_float_dtype(y):
        return bool(np.allclose(x, y, rtol=RTOL, atol=ATOL, equal_nan=True))
    if x.map(np.ndim).gt(0).any():
        return all(
            np.shape(u) == np.shape(v)
            and np.allclose(
                np.asarray(u, dtype=float),
                np.asarray(v, dtype=float),
                rtol=RTOL,
                atol=ATOL,
                equal_nan=True,
            )
            for u, v in zip(x, y)
        )
    return x.equals(y)


def _differences(a: Path, b: Path) -> List[str]:
    """The columns two tables differ in: none when they are the same."""
    x, y = pd.read_parquet(a), pd.read_parquet(b)
    if list(x.columns) != list(y.columns) or len(x) != len(y):
        return [f"{list(x.columns)} {x.shape} -> {list(y.columns)} {y.shape}"]
    return [c for c in x.columns if not _same_column(x[c], y[c])]


def _unchanged_by_the_other_side(runs, suffix: str, other: str, own: str) -> None:
    base = _table(runs["base"], suffix)
    changed = _differences(base, _table(runs[other], suffix))
    assert (
        not changed
    ), f"{base.name} changed when fragments were added {other} target: {changed}"
    # And it reads the data: its own side's fragments move it. Without this, a table that never
    # changes would pass.
    assert _differences(
        base, _table(runs[own], suffix)
    ), f"{base.name} did not change when fragments were added {own} target"


@pytest.mark.parametrize("table", OFF_TARGET)
def test_adding_on_target_fragments_leaves_off_target_tables_unchanged(runs, table):
    _unchanged_by_the_other_side(runs, table, other="on", own="off")


@pytest.mark.parametrize("table", ON_TARGET)
def test_adding_off_target_fragments_leaves_on_target_tables_unchanged(runs, table):
    _unchanged_by_the_other_side(runs, table, other="off", own="on")


def test_every_table_is_classified(runs):
    """Every table the contract declares or a panel run writes is in exactly one list above, so a
    new table cannot go unchecked."""
    lists = [*OFF_TARGET, *ON_TARGET, *NOT_SPLIT]
    assert len(lists) == len(set(lists)), "a table is in two lists"
    declared = {
        *feature_table_suffixes(),
        *EXTRACTION_TABLES,
        *(t for tables in STAGE_TABLES.values() for t in tables),
    }
    written = {
        f.name.removeprefix(SAMPLE)
        for folder in runs.values()
        for f in folder.iterdir()
        if f.name.endswith(".parquet")
    }
    assert not (declared | written) - set(lists), sorted(
        (declared | written) - set(lists)
    )


@pytest.mark.parametrize("table", REGION_SUMMARIES)
def test_region_summaries_move_with_their_own_population(runs, table):
    """Anti-degeneracy (invariant 1) for OCF, TFBS, ATAC and WPS, main and on target: every metric
    the contract expects to vary differs once the table's own population gains fragments.
    """
    own = "on" if table in ON_TARGET else "off"
    before = pd.read_parquet(_table(runs["base"], table))
    after = pd.read_parquet(_table(runs[own], table))
    rule = next(r for r in CONTRACT if r.suffix == table)
    # As the gate judges them: a PON column is not written unscored, and a column declared mostly
    # empty is judged where it has values (TFBS's and ATAC's `z_score` has none without a PON).
    metrics = [
        c.name
        for c in rule.columns
        if c.vary is not Vary.NEVER
        and not c.requires_pon
        and c.name in before
        and not (
            c.sparse_reason
            and before[c.name].isna().all()
            and after[c.name].isna().all()
        )
    ]
    assert metrics, f"{table}: no metric column to compare: the test is void"
    unmoved = [c for c in metrics if _same_column(before[c], after[c])]
    assert not unmoved, f"{table}: {unmoved} identical across two different samples"

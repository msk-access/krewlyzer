"""``build-pon --from-outputs`` aggregates a directory nobody has to re-extract.

The in-process builder re-runs feature extraction itself, 55-97 minutes per
sample and roughly 15 hours for a 47-sample cohort, to produce inputs
``run-all`` already writes. Every defect found in the 0.9.0 models so far has
been in aggregation rather than extraction, so each one cost a full rebuild to
re-check. This route costs minutes.

The fixture writes ``.parquet`` and ``.tsv.gz`` and *no* plain ``.tsv``, because
that is what a real ``run-all`` directory looks like. An earlier version of the
collector hard-coded ``.tsv`` and found nothing in the one layout it exists to
read; the two Rust readers that parse plain TSV silently returned nothing for
the same reason.
"""

from __future__ import annotations

import dataclasses
import gzip
import hashlib
import logging
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from conftest import OWN_COMMIT
from damaged_tables import damage
from krewlyzer import identity
from krewlyzer.identity import CodeIdentity
from krewlyzer.pon import build, from_outputs
from krewlyzer.validate.contract import STAGE_TABLES, STAGES
from krewlyzer.validate.pon_gate import expected_blocks

# Enough samples to clear MIN_SAMPLES_PER_KEY with one to spare.
N_SAMPLES = 4

#: Every donor here is made by `OWN_COMMIT`, clean, and every build here runs as it.
pytestmark = pytest.mark.usefixtures("one_commit")


GENES = ("TP53", "EGFR", "KRAS")
KMERS = ["".join(p) for p in __import__("itertools").product("ACTG", repeat=4)]
# The blacklist every donor of the corpus was extracted with, as its record names it.
BLACKLIST = b"17\t7000100\t7000200\n"
BLACKLIST_SHA = hashlib.sha256(BLACKLIST).hexdigest()
# The target BED `_build` passes, and every donor of the corpus was run with.
TARGETS = b"17\t7000000\t7010000\tTP53\n"
TARGETS_SHA = hashlib.sha256(TARGETS).hexdigest()
# The read filters every donor of the corpus was extracted with, as its record names them: the ones
# build-pon extracts its own donors with, without `--require-proper-pair`.
READ_FILTERS = {
    "filters_mapq": 20,
    "filters_min_length": 65,
    "filters_max_length": 1000,
    "filters_skip_duplicates": True,
    "filters_require_proper_pair": False,
}


def _write_pair(frame: pd.DataFrame, base: Path) -> None:
    """As ``run-all`` writes: parquet plus gzipped TSV, never a bare ``.tsv``."""
    frame.to_parquet(Path(f"{base}.parquet"))
    with gzip.open(Path(f"{base}.tsv.gz"), "wt") as handle:
        frame.to_csv(handle, sep="\t", index=False)


#: The stages a run without targets records `not_requested`, and writes no table for.
WGS_NOT_REQUESTED = (
    "fsc_ontarget",
    "fsr_ontarget",
    "fsd_ontarget",
    "ocf_ontarget",
    "ocf_offtarget",
    "motif_ontarget",
    "mds_z_ontarget",
    "gene_fsc",
    "panel_wps",
)


def _sample_dir(
    root: Path, index: int, *, band_limited: bool = False, wgs: bool = False
) -> Path:
    """One run-all-shaped sample directory whose values vary with ``index``: a panel run's, or
    with ``wgs`` a run's without targets, which writes none of its stages' tables
    (`WGS_NOT_REQUESTED`) and records them not requested.

    Each entry is drawn independently rather than shifted by a per-sample
    constant. A constant offset gives every gene and exon the *identical*
    sigma, which `validate-pon` correctly reports as `PON.BLOCK_DEGENERATE` --
    the signature of a fabricated baseline. The first version of this fixture
    did exactly that and the gate caught it, which is the gate working.
    """
    rng = np.random.default_rng(index)
    stem = f"DONOR{index}-T"
    directory = root / stem
    directory.mkdir(parents=True)
    base = directory / stem

    def spread(centre: float, scale: float, n: int) -> np.ndarray:
        """Values whose cross-sample spread differs per entry."""
        return centre + rng.normal(0.0, scale, n) * np.linspace(0.5, 2.0, n)

    bins = [f"{s}-{s + 4}" for s in range(65, 105, 5)]
    _write_pair(
        pd.DataFrame(
            {
                "mean_gc": [0.38, 0.42, 0.46, 0.50],
                "ultra_short": rng.integers(50, 90, 4),
                "core_short": rng.integers(200, 400, 4),
                "mono_nucl": rng.integers(800, 1200, 4),
                "di_nucl": rng.integers(100, 200, 4),
                "long": rng.integers(30, 70, 4),
            }
        ),
        Path(f"{base}.fsc_counts"),
    )
    _write_pair(
        pd.DataFrame(
            [
                {"arm": arm, **{b: float(rng.integers(10, 500)) for b in bins}}
                for arm in ("1p", "1q", "2p")
            ]
        ),
        Path(f"{base}.FSD"),
    )

    # WPS goes to a Rust *parquet* reader, so it is parquet-only in run-all too.
    #
    # The list type must be float32. Written as float64 the reader finds no
    # usable column, skips every anchor, and reports "backed by fewer than 3
    # samples" -- which reads as a cohort that is too small rather than a
    # schema that does not match. Met while writing this fixture.
    import pyarrow as pa
    import pyarrow.parquet as pq

    pq.write_table(
        pa.Table.from_pandas(
            pd.DataFrame(
                {
                    "region_id": [f"TSS|{g}|1" for g in GENES],
                    # Per anchor as well as per sample. One shared waveform
                    # gives every anchor the identical amplitude and shape
                    # correlation, which the gate reports as
                    # PON.BLOCK_DEGENERATE on wps_shape_baseline -- correctly.
                    "wps_nuc": [
                        list(
                            (1.0 + 0.3 * g + 0.05 * index)
                            * np.sin(np.arange(200) / (10.0 + g) + index + g)
                        )
                        for g in range(len(GENES))
                    ],
                    "wps_tf": [
                        list(
                            (0.8 + 0.2 * g)
                            * np.sin(np.arange(200) / (5.0 + g) + index * 0.7)
                        )
                        for g in range(len(GENES))
                    ],
                }
            ),
            schema=pa.schema(
                [
                    ("region_id", pa.string()),
                    ("wps_nuc", pa.list_(pa.float32())),
                    ("wps_tf", pa.list_(pa.float32())),
                ]
            ),
        ),
        Path(f"{base}.WPS.parquet"),
    )

    pd.DataFrame(
        {
            "group_id": ["Global_All", "Family_AluY", "Chr8_All"],
            "nrl_bp": [181.0 + index * 1.7, 170.0 + index * 0.9, 250.0],
            "periodicity_score": list(spread(0.45, 0.02, 3)),
            # Chr8_All sits at the search-band edge for every sample, which is
            # what the real xs2 cohort does for four of its groups.
            "nrl_at_band_limit": [False, False, True if band_limited else False],
        }
    ).to_parquet(Path(f"{base}.WPS_background.parquet"))

    counts = rng.integers(500, 1500, len(KMERS)).astype(float)
    freq = counts / counts.sum()
    _write_pair(
        pd.DataFrame({"Motif": KMERS, "Frequency": np.round(freq, 6)}),
        Path(f"{base}.EndMotif"),
    )
    # Breakpoint motifs: a *different* distribution from end motifs, which is
    # the whole reason they need their own baseline. Drawn independently so a
    # model built from this fixture would fail if the two were conflated.
    bp_counts = rng.integers(500, 1500, len(KMERS)).astype(float)
    _write_pair(
        pd.DataFrame(
            {"Motif": KMERS, "Frequency": np.round(bp_counts / bp_counts.sum(), 6)}
        ),
        Path(f"{base}.BreakPointMotif"),
    )

    entropy = -float(np.sum(freq * np.log2(freq + 1e-12))) / np.log2(len(KMERS))
    _write_pair(
        pd.DataFrame([{"Sample": stem, "MDS": round(entropy, 6)}]), Path(f"{base}.MDS")
    )

    _write_pair(
        pd.DataFrame(
            [
                {"gene": g, "mds_mean": m, "mds_e1": e}
                for g, m, e in zip(
                    GENES,
                    spread(0.84, 0.01, len(GENES)),
                    spread(0.80, 0.01, len(GENES)),
                )
            ]
        ),
        Path(f"{base}.MDS.gene"),
    )
    _write_pair(
        pd.DataFrame(
            [
                {"gene": g, "name": f"{g}_exon{e}", "mds": v}
                for (g, e), v in zip(
                    [(g, e) for g in GENES for e in (1, 2)],
                    spread(0.83, 0.01, len(GENES) * 2),
                )
            ]
        ),
        Path(f"{base}.MDS.exon"),
    )
    _write_pair(
        pd.DataFrame(
            {"region_id": ["Lymph", "Liver"], "ocf": list(spread(10.0, 1.5, 2))}
        ),
        Path(f"{base}.OCF"),
    )
    for feature in ("TFBS", "ATAC"):
        _write_pair(
            pd.DataFrame(
                {"label": ["CTCF", "AR"], "entropy": list(spread(0.68, 0.03, 2))}
            ),
            Path(f"{base}.{feature}"),
        )
    _write_pair(
        pd.DataFrame(
            [
                {"gene": g, "normalized_depth": d}
                for g, d in zip(GENES, spread(1.0, 0.05, len(GENES)))
            ]
        ),
        Path(f"{base}.FSC.gene"),
    )
    # On-target counterparts.
    #
    # An assay like xs1 resolves bundled target regions, so a run-all directory
    # for it is panel mode and carries every one of these. Omitting them left
    # the built model short of nine on-target blocks -- which the gate's
    # packing-list check reported, correctly, as an incomplete PON.
    _write_pair(
        pd.DataFrame(
            {
                "mean_gc": [0.38, 0.42, 0.46, 0.50],
                "ultra_short": rng.integers(40, 80, 4),
                "core_short": rng.integers(150, 350, 4),
                "mono_nucl": rng.integers(600, 1000, 4),
                "di_nucl": rng.integers(80, 180, 4),
                "long": rng.integers(20, 60, 4),
            }
        ),
        Path(f"{base}.fsc_counts.ontarget"),
    )
    _write_pair(
        pd.DataFrame(
            [
                {"arm": arm, **{b: float(rng.integers(10, 400)) for b in bins}}
                for arm in ("1p", "1q", "2p")
            ]
        ),
        Path(f"{base}.FSD.ontarget"),
    )
    pq.write_table(
        pa.Table.from_pandas(
            pd.DataFrame(
                {
                    "region_id": [f"PANEL|{g}|1" for g in GENES],
                    "wps_nuc": [
                        list(
                            (1.1 + 0.25 * g + 0.04 * index)
                            * np.sin(np.arange(200) / (11.0 + g) + index + g)
                        )
                        for g in range(len(GENES))
                    ],
                    "wps_tf": [
                        list(
                            (0.7 + 0.15 * g)
                            * np.sin(np.arange(200) / (4.0 + g) + index * 0.6)
                        )
                        for g in range(len(GENES))
                    ],
                }
            ),
            schema=pa.schema(
                [
                    ("region_id", pa.string()),
                    ("wps_nuc", pa.list_(pa.float32())),
                    ("wps_tf", pa.list_(pa.float32())),
                ]
            ),
        ),
        Path(f"{base}.WPS.panel.parquet"),
    )
    for suffix, centre in ((".OCF.ontarget", 11.0), (".OCF.offtarget", 9.0)):
        _write_pair(
            pd.DataFrame(
                {
                    "region_id": ["Lymph", "Liver"],
                    "ocf": list(spread(centre, 1.5, 2)),
                }
            ),
            Path(f"{base}{suffix}"),
        )
    for feature in ("TFBS", "ATAC"):
        _write_pair(
            pd.DataFrame(
                {"label": ["CTCF", "AR"], "entropy": list(spread(0.66, 0.03, 2))}
            ),
            Path(f"{base}.{feature}.ontarget"),
        )
    on_counts = rng.integers(400, 1200, len(KMERS)).astype(float)
    on_freq = on_counts / on_counts.sum()
    _write_pair(
        pd.DataFrame({"Motif": KMERS, "Frequency": np.round(on_freq, 6)}),
        Path(f"{base}.EndMotif.ontarget"),
    )
    on_bp_counts = rng.integers(400, 1200, len(KMERS)).astype(float)
    _write_pair(
        pd.DataFrame(
            {
                "Motif": KMERS,
                "Frequency": np.round(on_bp_counts / on_bp_counts.sum(), 6),
            }
        ),
        Path(f"{base}.BreakPointMotif.ontarget"),
    )

    on_entropy = -float(np.sum(on_freq * np.log2(on_freq + 1e-12))) / np.log2(
        len(KMERS)
    )
    _write_pair(
        pd.DataFrame([{"Sample": stem, "MDS": round(on_entropy, 6)}]),
        Path(f"{base}.MDS.ontarget"),
    )

    _write_pair(
        pd.DataFrame(
            [
                {
                    "chrom": "17",
                    "start": 7_000_000 + e * 1000,
                    "end": 7_000_500 + e * 1000,
                    "normalized_depth": d,
                }
                for e, d in enumerate(spread(1.0, 0.05, 3))
            ]
        ),
        Path(f"{base}.FSC.regions"),
    )
    if wgs:
        for stage in WGS_NOT_REQUESTED:
            for suffix in STAGE_TABLES.get(stage) or ():
                for written in directory.glob(
                    f"{stem}{suffix.removesuffix('.parquet')}.*"
                ):
                    written.unlink()
    # What a run after the GC-lookup fix records: both populations corrected, by kind; the
    # blacklist and read filters extraction applied, the blacklist by its content; the genome,
    # assay and target BED `_build` gives the build, and run-all's E1 setting; and every stage
    # as run-all records each on every run: run, or not requested without targets.
    pd.DataFrame(
        [
            {
                "sample_id": stem,
                "panel_mode": not wgs,
                "genome": "hg19",
                "assay": "xs1",
                "target_regions": "" if wgs else "targets.bed",
                "target_regions_sha256": "" if wgs else TARGETS_SHA,
                "fsc_e1_aggregation": False,
                **{
                    f"{stage}_status": (
                        "not_requested" if wgs and stage in WGS_NOT_REQUESTED else "ran"
                    )
                    for stage in STAGES
                },
                **{f"{stage}_error": "" for stage in STAGES},
                "gc_factors_offtarget": "parquet",
                "gc_factors_ontarget": "parquet",
                "gc_correction_applied_offtarget": True,
                "gc_correction_applied_ontarget": True,
                **READ_FILTERS,
                "filters_blacklist_sha256": BLACKLIST_SHA,
                # The code that made it: the build's own (`OWN_COMMIT`, clean), as `identity_reason` requires.
                "krewlyzer_commit": OWN_COMMIT,
                "krewlyzer_dirty": False,
            }
        ]
    ).to_parquet(directory / f"{stem}.metadata.parquet")
    return directory


@pytest.fixture
def corpus(tmp_path):
    root = tmp_path / "runall"
    for i in range(N_SAMPLES):
        _sample_dir(root, i, band_limited=True)
    return root


def test_every_sample_is_complete_and_collected(corpus):
    dirs = from_outputs.discover_samples(corpus)
    assert len(dirs) == N_SAMPLES
    assert all(from_outputs.incomplete_reason(d) is None for d in dirs)

    collected, skipped = from_outputs.collect(dirs)
    assert not skipped
    assert len(collected.sample_ids) == N_SAMPLES
    # Every input, for every sample. A short one means a suffix went stale.
    for name in (
        "gc",
        "fsd",
        "ocf",
        "mds",
        "tfbs",
        "atac",
        "fsc_gene",
        "fsc_region",
        "fsd_paths",
        "wps_paths",
        "wps_background_paths",
        "mds_gene_paths",
        "mds_exon_paths",
    ):
        assert len(getattr(collected, name)) == N_SAMPLES, f"{name} is short"


def test_no_bare_tsv_exists_in_the_fixture(corpus):
    """The premise. If this fails the fixture stopped resembling run-all."""
    assert not list(corpus.glob("*/*.tsv")), "fixture has plain TSV; run-all does not"
    assert list(corpus.glob("*/*.tsv.gz")) and list(corpus.glob("*/*.parquet"))


def test_a_half_written_directory_is_refused_by_name(corpus):
    """Silently aggregating it makes the cohort smaller than its metadata."""
    victim = sorted(corpus.iterdir())[0]
    for leftover in victim.glob("*.EndMotif.*"):
        leftover.unlink()

    reason = from_outputs.incomplete_reason(victim)
    assert reason is not None and "EndMotif" in reason

    collected, skipped = from_outputs.collect(from_outputs.discover_samples(corpus))
    assert len(skipped) == 1 and skipped[0][0] == victim
    assert len(collected.sample_ids) == N_SAMPLES - 1


def test_a_directory_from_before_the_gc_lookup_fix_is_refused(corpus):
    """0.9.x run-all left panel WPS, TFBS, ATAC and gene FSC uncorrected in Parquet/compressed
    output, and its metadata does not say which tables were used. Aggregating such a donor into a
    baseline that corrected samples are scored against reintroduces the mismatch."""
    victim = sorted(corpus.iterdir())[2]
    _set_record(victim, drop=["gc_factors_offtarget", "gc_factors_ontarget"])
    reason = from_outputs.incomplete_reason(victim) or ""
    assert "GC-lookup fix" in reason


def test_an_uncorrected_donor_is_refused(corpus):
    victim = sorted(corpus.iterdir())[3]
    meta = next(victim.glob("*.metadata.parquet"))
    frame = pd.read_parquet(meta)
    frame["gc_factors_offtarget"] = (
        "none:not found beside the BED or in the output directory"
    )
    frame["gc_correction_applied_offtarget"] = False
    frame.to_parquet(meta)
    assert "not GC-corrected" in (from_outputs.incomplete_reason(victim) or "")


def test_a_run_that_never_finished_is_refused(corpus):
    """Every run writes the record, in any format; a folder without one was never finished."""
    victim = sorted(corpus.iterdir())[1]
    for leftover in victim.glob("*.metadata.*"):
        leftover.unlink()
    assert "did not finish" in (from_outputs.incomplete_reason(victim) or "")


def test_a_donor_without_region_mds_tables_is_not_refused_as_unfinished(corpus):
    """Region-MDS is optional, and its `.MDS.gene` was the completion marker: a donor run without
    it was refused as a run that never finished. Its record says it was not requested.
    """
    donors = from_outputs.discover_samples(corpus)
    for suffix in (".MDS.gene", ".MDS.exon"):
        _spoil(donors[0], suffix, "absent")
    _set_stage(donors[0], "region_mds", "not_requested")
    collected, skipped = from_outputs.collect(donors)
    assert not skipped, skipped
    assert len(collected.mds_gene_paths) == N_SAMPLES - 1
    assert collected.excluded["mds_gene_paths"] == ["region_mds not_requested"]


def test_the_motif_record_comes_back_off_disk(corpus):
    """The one input the in-process path keeps only in memory."""
    collected, _ = from_outputs.collect(from_outputs.discover_samples(corpus))
    record = collected.mds[0]
    assert len(record["kmers"]) == 256
    assert 0.0 < record["mds"] < 1.0
    assert sum(record["kmers"].values()) == pytest.approx(1.0, abs=1e-3)


def test_the_mds_score_is_recomputed_when_its_table_is_absent(corpus):
    """``compute_mds`` normalises, so frequencies and counts give one answer.

    Exact, not an approximation -- which is why a missing MDS table is worth
    recovering from rather than refusing.
    """
    victim = sorted(corpus.iterdir())[0]
    stem = from_outputs.sample_stem(victim)
    written = from_outputs._motif_record(victim, stem)
    for leftover in victim.glob(f"{stem}.MDS.parquet"):
        leftover.unlink()
    for leftover in victim.glob(f"{stem}.MDS.tsv.gz"):
        leftover.unlink()
    recomputed = from_outputs._motif_record(victim, stem)

    assert recomputed is not None
    assert recomputed["mds"] == pytest.approx(written["mds"], abs=1e-5)


# ---------------------------------------------------------------------------
# the whole command
# ---------------------------------------------------------------------------


def _build(corpus: Path, output: Path, *extra: str, panel: bool = True):
    """Panel mode, on an explicit target BED; without ``panel``, `--skip-target-regions`.

    Without one, panel mode depends on whether the assay's bundled targets
    happen to be present -- which they are locally and are not in CI, where
    the payload is LFS-backed. The same test then meant two different things
    in two places, and the difference only surfaced as a CI-only failure.

    The BED is written beside the corpus and contains one region. The panel
    baselines are aggregated from the fixture's on-target tables, so nothing
    reads its coordinates; it exists to pin the mode.
    """
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    targets = corpus.parent / "targets.bed"
    if not targets.exists():
        targets.write_bytes(TARGETS)

    return CliRunner().invoke(
        app,
        [
            "build-pon",
            "--from-outputs",
            str(corpus),
            "--assay",
            "xs1",
            "-r",
            "/dev/null",
            "-o",
            str(output),
            *(
                ["--target-regions", str(targets)]
                if panel
                else ["--skip-target-regions"]
            ),
            "--cohort-label",
            "synthetic",
            *extra,
        ],
    )


def _built(corpus: Path, tmp_path: Path, *extra: str, panel: bool = True):
    """The model `_build` writes, which must have exited 0."""
    from krewlyzer.pon.model import PonModel

    output = tmp_path / "built.pon.parquet"
    result = _build(corpus, output, *extra, panel=panel)
    assert result.exit_code == 0, result.output
    return PonModel.load(output)


def test_a_model_is_built_and_passes_its_own_gate(corpus, tmp_path):
    """End to end, and then through `validate-pon`.

    A build that produces a model the gate rejects has not succeeded, whatever
    its exit code said.
    """
    from krewlyzer.validate.pon_gate import check_pon, exit_code

    from krewlyzer.pon.model import PonModel

    output = tmp_path / "synthetic.pon.parquet"
    result = _build(corpus, output)
    assert result.exit_code == 0, result.output
    # The target BED it is for, by content: what a sample scored against it must have been run with.
    assert PonModel.load(output).target_regions_sha256 == TARGETS_SHA

    findings = check_pon(output)
    assert exit_code(findings) == 0, [f"{f.id} {f.table}.{f.column}" for f in findings]


def test_gene_names_that_look_like_numbers_are_kept_as_written(tmp_path, monkeypatch):
    """Gene keys are text in every baseline, whatever they look like.

    The aggregation loop read FSC.gene with pandas' inference, so `01017` came back as the
    integer 1017. The region-MDS reader kept it as text from Parquet, which left one column of
    the PON holding both kinds, and saving the model failed:
    ``Could not convert '7157' with type str: tried to convert to int64``.
    """
    genes = ("01017", "1018", "7157")
    monkeypatch.setitem(globals(), "GENES", genes)
    corpus = tmp_path / "runall"
    for i in range(N_SAMPLES):
        _sample_dir(corpus, i, band_limited=True)

    output = tmp_path / "numeric.pon.parquet"
    result = _build(corpus, output)
    assert result.exit_code == 0, (result.output, result.exception)

    pon = pd.read_parquet(output)
    for table in ("fsc_gene_baseline", "region_mds", "region_mds_exon"):
        keys = pon.loc[pon["table"] == table, "gene"]
        assert sorted(keys.unique()) == sorted(genes), table


def _corpus_with_a_numeric_gene(tmp_path, monkeypatch, suffix):
    """Donor 0's ``{suffix}`` Parquet as an older krewlyzer left gene 01017: the integer 1017."""
    monkeypatch.setitem(globals(), "GENES", ("01017", "1018", "7157"))
    corpus = tmp_path / "runall"
    for i in range(N_SAMPLES):
        _sample_dir(corpus, i, band_limited=True)
    old = corpus / "DONOR0-T" / f"DONOR0-T{suffix}.parquet"
    frame = pd.read_parquet(old)
    frame["gene"] = frame["gene"].astype("int64")
    frame.to_parquet(old)
    return corpus


@pytest.mark.parametrize("suffix", [".MDS.gene", ".MDS.exon", ".FSC.gene"])
def test_a_donor_with_names_stored_as_numbers_stops_the_build(
    tmp_path, monkeypatch, caplog, suffix
):
    """The build refuses the folder before it reads any table, names the file, and writes nothing.

    Without the screen, one such table dropped the whole region-MDS baseline, and the build
    still exited 0.
    """
    corpus = _corpus_with_a_numeric_gene(tmp_path, monkeypatch, suffix)
    output = tmp_path / "numeric.pon.parquet"
    with caplog.at_level(logging.WARNING):
        result = _build(corpus, output)
    assert result.exit_code != 0
    assert f"{suffix}.parquet: name column 'gene' is stored as numbers" in caplog.text
    assert "DONOR0" in caplog.text
    assert not output.exists()


def test_with_allow_failures_a_donor_with_names_stored_as_numbers_is_left_out(
    tmp_path, monkeypatch, caplog
):
    """The existing opt-out, and the positive control: the rest of the corpus builds."""
    corpus = _corpus_with_a_numeric_gene(tmp_path, monkeypatch, ".FSC.gene")
    output = tmp_path / "numeric.pon.parquet"
    with caplog.at_level(logging.WARNING):
        result = _build(corpus, output, "--allow-failures")
    assert result.exit_code == 0, (result.output, result.exception)
    assert output.exists()
    assert (
        "skipping DONOR0-T: DONOR0-T.FSC.gene.parquet: name column 'gene'"
        in caplog.text
    )


def _zero_bytes(corpus: Path, suffix: str) -> None:
    """Donor 0's ``{suffix}`` Parquet as a full disk or a killed rerun leaves it: zero bytes."""
    (corpus / "DONOR0-T" / f"DONOR0-T{suffix}.parquet").write_bytes(b"")


def test_an_unreadable_parquet_of_a_table_the_build_reads_stops_the_build_by_name(
    corpus, tmp_path, caplog
):
    """The screen read every Parquet's schema and caught nothing: one zero-byte file stopped the
    build with ``ArrowInvalid`` and no file named, and --allow-failures could not skip it.
    """
    _zero_bytes(corpus, ".FSC.gene")
    output = tmp_path / "a.pon.parquet"
    with caplog.at_level(logging.WARNING):
        result = _build(corpus, output)
    assert result.exit_code != 0
    assert "DONOR0-T.FSC.gene.parquet: cannot be read" in caplog.text
    assert not output.exists()


def test_with_allow_failures_an_unreadable_table_is_left_out_by_name(
    corpus, tmp_path, caplog
):
    _zero_bytes(corpus, ".FSC.gene")
    output = tmp_path / "a.pon.parquet"
    with caplog.at_level(logging.WARNING):
        result = _build(corpus, output, "--allow-failures")
    assert result.exit_code == 0, (result.output, result.exception)
    assert output.exists()
    assert "skipping DONOR0-T: DONOR0-T.FSC.gene.parquet: cannot be read" in caplog.text


def test_an_unreadable_table_the_build_never_reads_is_not_judged(corpus, tmp_path):
    """UXM enters no baseline, so a broken one is no reason to refuse its donor."""
    _zero_bytes(corpus, ".UXM")
    output = tmp_path / "a.pon.parquet"
    result = _build(corpus, output)
    assert result.exit_code == 0, (result.output, result.exception)
    assert output.exists()


def test_an_old_table_the_build_never_reads_does_not_refuse_its_donor(corpus, tmp_path):
    """An older krewlyzer stored mFSD's ``Chrom`` as numbers on bare autosome names. mFSD enters
    no baseline, and re-running run-all on a donor for it costs hours."""
    pd.DataFrame({"Chrom": [1, 2], "Pos": [100, 200]}).to_parquet(
        corpus / "DONOR0-T" / "DONOR0-T.mFSD.parquet"
    )
    output = tmp_path / "a.pon.parquet"
    result = _build(corpus, output)
    assert result.exit_code == 0, (result.output, result.exception)
    assert output.exists()


def test_the_screen_judges_exactly_the_tables_the_build_reads(corpus, monkeypatch):
    """Every table `collect` asks for, by either reader, and no other.

    A table read but not screened reaches the readers that turn a failed read into a warning and
    drop it; a table screened but never read refuses donors for nothing. Equality, not inclusion,
    so neither can creep in.
    """
    asked = []

    def spy(lookup):
        def asking(base):
            asked.append(Path(base).name)
            return lookup(base)

        return asking

    # Tables by `_table_path`, the record by `record_file`.
    for name in ("_table_path", "record_file"):
        monkeypatch.setattr(from_outputs, name, spy(getattr(from_outputs, name)))

    donor = from_outputs.discover_samples(corpus)[0]
    stem = from_outputs.sample_stem(donor)
    collected, skipped = from_outputs.collect([donor])
    assert not skipped and collected.sample_ids == [stem]

    suffixes = set()
    for name in asked:
        assert name.startswith(stem), name
        suffix = name[len(stem) :]
        for extension in (".tsv.gz", ".tsv", ".parquet"):
            suffix = suffix.removesuffix(extension)
        suffixes.add(suffix)
    assert suffixes == set(from_outputs.SCREENED_SUFFIXES)


# ---------------------------------------------------------------------------
# a table that exists but cannot be read refuses its donor, whole
# ---------------------------------------------------------------------------
#
# Each reader here turned a failed read into a warning, or less, and left that one table out while
# the donor still counted everywhere else: in the cohort digest, and in every baseline whose table
# did read. One damaged `.fsc_counts` left its donor in the digest and out of the GC model, whose
# length is the model's `n_samples`.


#: Binary bytes after a gzip member: a second member's header, then nothing a decoder takes. Unlike
#: the plain-text footer an old krewlyzer appended, no reader recovers the table from these.
def _read_by_the_build(directory: Path, suffix: str) -> Path:
    """The file `--from-outputs` reads for ``suffix``: its `.parquet`."""
    parquet = directory / f"{directory.name}{suffix}.parquet"
    assert parquet.exists(), f"{directory.name} has no {suffix}"
    return parquet


def _read_error(path: Path) -> str:
    """The class of the error that reading ``path`` whole raises."""
    from krewlyzer.core.output_utils import read_exact_table

    with pytest.raises(Exception) as raised:
        read_exact_table(path)
    return type(raised.value).__name__


@pytest.mark.parametrize("suffix", from_outputs.SCREENED_SUFFIXES)
def test_a_donor_with_an_unreadable_table_is_refused_whole(corpus, suffix):
    """Refused by the file's name and the error's class, and in no input at all.

    Every input collected from the rest equals what the cohort without that donor gives, so the
    digest (`sample_ids`), `n_samples` (the GC records) and every baseline agree on who went in.
    The Parquet the build reads is damaged past the schema the names screen reads.
    """
    donors = from_outputs.discover_samples(corpus)
    victim = donors[1]
    damaged = _read_by_the_build(victim, suffix)
    expected, _ = from_outputs.collect([d for d in donors if d != victim])
    damage(damaged)

    collected, skipped = from_outputs.collect(donors)

    assert [d for d, _ in skipped] == [victim], skipped
    reason = skipped[0][1]
    assert reason.startswith(f"{damaged.name}: cannot be read ("), reason
    assert f"{_read_error(damaged)})" in reason, reason
    assert str(corpus) not in reason, reason
    for name in (f.name for f in dataclasses.fields(from_outputs.CollectedInputs)):
        assert len(getattr(collected, name)) == len(getattr(expected, name)), name
    assert collected.sample_ids == expected.sample_ids
    assert collected.fsd_paths == expected.fsd_paths
    assert collected.wps_paths == expected.wps_paths


def test_a_damaged_record_is_named_not_called_absent(corpus):
    """A damaged record read as no record at all: the donor was refused as written before the
    GC-lookup fix, and its blacklist and read filters as never recorded."""
    victim = from_outputs.discover_samples(corpus)[0]
    stem = victim.name
    parquet = victim / f"{stem}.metadata.parquet"
    damage(parquet)

    reason = from_outputs.incomplete_reason(victim) or ""
    assert reason.startswith(f"{parquet.name}: cannot be read ("), reason
    assert "GC-lookup" not in reason, reason
    record = victim / f"{stem}.metadata"
    for read in (from_outputs.recorded_blacklist, from_outputs.recorded_configuration):
        with pytest.raises(
            from_outputs.UnreadableTableError, match=re.escape(parquet.name)
        ):
            read(record)


@pytest.mark.parametrize("stray", [".tsv", ".tsv.gz"])
@pytest.mark.parametrize("parquet", [True, False], ids=["beside-parquet", "tsv-only"])
def test_a_table_is_read_from_its_parquet_and_never_from_a_tsv(corpus, stray, parquet):
    """The Parquet is the table `validate-output` judges and downstream reads, so a TSV is never
    read: beside the Parquet, a stray or stale one put other values into the baseline than the
    gate passed, and in its place it is a table the gate never judged, so its donor is refused.
    """
    victim = from_outputs.discover_samples(corpus)[0]
    stem = victim.name
    table = victim / f"{stem}.FSC.gene.parquet"
    frame = pd.read_parquet(table)
    frame["normalized_depth"] = 9.0
    frame.to_csv(victim / f"{stem}.FSC.gene{stray}", sep="\t", index=False)
    if not parquet:
        table.unlink()

    collected, skipped = from_outputs.collect([victim])

    if parquet:
        assert not skipped, skipped
        assert set(collected.fsc_gene[0].values()) != {9.0}
    else:
        assert [d for d, _ in skipped] == [victim], skipped
        assert "missing .FSC.gene" in skipped[0][1], skipped


def test_a_donor_without_a_parquet_record_is_refused(corpus):
    """A run-all folder written as TSV holds tables `validate-output` never judged (it reads
    Parquet only), so it enters no PON: refused by name, saying how to write one that can.
    """
    donors = from_outputs.discover_samples(corpus)
    record = next(donors[0].glob("*.metadata.parquet"))
    pd.read_parquet(record).to_csv(record.with_suffix(".tsv"), sep="\t", index=False)
    record.unlink()

    _, skipped = from_outputs.collect(donors)

    assert [d for d, _ in skipped] == [donors[0]], skipped
    assert "--output-format parquet" in skipped[0][1], skipped


def test_two_folders_of_one_donor_stop_the_build(corpus, tmp_path, caplog):
    """A donor folder copied under a second folder name holds the same donor's record, and the
    rebuild built from it twice. It stops, naming the donor with its count, `--allow-failures` or
    not: it cannot tell which of the two is the donor."""
    first = from_outputs.discover_samples(corpus)[0]
    shutil.copytree(first, corpus / f"{first.name}-copy")
    output = tmp_path / "a.pon.parquet"
    with caplog.at_level(logging.WARNING):
        result = _build(corpus, output, "--allow-failures")
    assert result.exit_code == 1, (result.output, result.exception)
    errors = [r.getMessage() for r in caplog.records if r.levelno >= logging.ERROR]
    assert any(f"{first.name} (2)" in e for e in errors), errors
    assert not output.exists()


def _raised_in_a_worker(kind: str) -> None:
    """Raise one of the table errors, as a `build-pon --parallel-samples` worker does."""
    if kind == "unreadable":
        raise from_outputs.UnreadableTableError(Path("S.TFBS.parquet"), OSError("x"))
    raise from_outputs.UnusableTableError(Path("S.FSD"), "has no rows")


@pytest.mark.parametrize("kind", ["unreadable", "unusable"])
def test_a_table_error_reaches_the_build_from_a_worker_process(kind):
    """`build-pon --parallel-samples` runs each donor in a spawned worker. An error the build could
    not rebuild there broke the pool: every donor in flight failed as `BrokenProcessPool`, and no
    message named the table."""
    import multiprocessing
    from concurrent.futures import ProcessPoolExecutor

    spawn = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(max_workers=1, mp_context=spawn) as pool:
        future = pool.submit(_raised_in_a_worker, kind)
        with pytest.raises(Exception) as raised:
            future.result()

    want = {
        "unreadable": "S.TFBS.parquet: cannot be read (OSError)",
        "unusable": "S.FSD: has no rows",
    }
    assert type(raised.value).__name__ == f"{kind.capitalize()}TableError", raised.value
    assert str(raised.value) == want[kind]


def test_the_reason_names_the_file_and_not_the_folder_it_is_in(corpus):
    """Sample folders are named for the patient, and an operating system's error carries the
    whole path: the reason gives the file's name and the error's class, never its message.
    """
    victim = from_outputs.discover_samples(corpus)[0]
    damaged = _read_by_the_build(victim, ".OCF")
    damaged.chmod(0)
    try:
        if os.access(damaged, os.R_OK):
            pytest.skip("this user reads a file whatever its mode")
        _, skipped = from_outputs.collect([victim])
    finally:
        damaged.chmod(0o644)

    assert skipped, "a table that cannot be opened did not refuse its donor"
    reason = skipped[0][1]
    assert reason.startswith(
        f"{damaged.name}: cannot be read (PermissionError)"
    ), reason
    assert str(victim.parent) not in reason, reason


def test_an_unreadable_table_stops_the_build_by_name_and_writes_no_model(
    corpus, tmp_path, caplog
):
    """Held to the rule every other refusal is: the build stops unless --allow-failures."""
    victim = from_outputs.discover_samples(corpus)[0]
    damaged = _read_by_the_build(victim, ".FSD")
    damage(damaged)
    output = tmp_path / "a.pon.parquet"
    with caplog.at_level(logging.WARNING):
        result = _build(corpus, output)
    assert result.exit_code == 1, (result.output, result.exception)
    assert f"skipping {victim.name}: {damaged.name}: cannot be read (" in caplog.text
    assert not output.exists()


@pytest.mark.parametrize("suffix", [".fsc_counts", ".FSD", ".WPS", ".MDS.gene"])
def test_with_allow_failures_the_refused_donor_is_in_no_part_of_the_model(
    corpus, tmp_path, suffix
):
    """The model equals the one built from the cohort without that donor: digest, `n_samples` and
    every baseline. A damaged `.fsc_counts` left the donor in the digest and the other baselines
    and out of the GC model, whose length is `n_samples`; a damaged `.FSD` or `.MDS.gene` left it
    out of that one baseline, which named it only when no table read; the Rust WPS reader, handed
    a `.WPS` damaged past its footer, retried it without end.
    """
    victim = from_outputs.discover_samples(corpus)[1]
    without = tmp_path / "without"
    shutil.copytree(corpus, without)
    shutil.rmtree(without / victim.name)
    damage(_read_by_the_build(victim, suffix))

    refused = tmp_path / "refused.pon.parquet"
    clean = tmp_path / "clean.pon.parquet"
    result = _build(corpus, refused, "--allow-failures")
    assert result.exit_code == 0, (result.output, result.exception)
    result = _build(without, clean)
    assert result.exit_code == 0, (result.output, result.exception)

    pd.testing.assert_frame_equal(
        _rows_in_a_fixed_order(pd.read_parquet(refused)),
        _rows_in_a_fixed_order(pd.read_parquet(clean)),
    )


def _rows_in_a_fixed_order(frame: pd.DataFrame) -> pd.DataFrame:
    """A model's rows in an order of their own: the FSD arms come out in no fixed order.

    Ordered by each row's text, then compared on the values themselves, so a tie the text cannot
    break fails the comparison rather than passing it.
    """
    key = frame.astype(str).agg("\x1f".join, axis=1)
    return frame.loc[key.sort_values(kind="stable").index].reset_index(drop=True)


def _baseline_from(name: str, paths: list):
    from krewlyzer.pon import build as pon_build

    if name == "_compute_fsd_baseline":
        return pon_build._compute_fsd_baseline([], paths)
    return getattr(pon_build, name)(paths)


@pytest.mark.parametrize(
    "suffix, builder",
    [
        (".FSD", "_compute_fsd_baseline"),
        (".MDS.gene", "_compute_region_mds_baseline"),
        (".MDS.exon", "_compute_region_mds_exon_baseline"),
        (".WPS_background", "_compute_wps_background_baseline"),
    ],
)
def test_a_baseline_given_a_table_it_cannot_read_stops_rather_than_leaving_it_out(
    corpus, suffix, builder
):
    """`collect` refuses such a donor before any baseline is built; this is the line behind it.
    Each builder left one unreadable table out and fitted the rest -- FSD and MDS.gene unless every
    one failed, MDS.exon with a warning, WPS_background at DEBUG -- a baseline from fewer donors
    than the model's digest names."""
    paths = [
        str(_read_by_the_build(d, suffix))
        for d in from_outputs.discover_samples(corpus)
    ]
    damage(Path(paths[0]))
    with pytest.raises(
        from_outputs.UnreadableTableError,
        match=re.escape(f"{Path(paths[0]).name}: cannot be read ("),
    ):
        _baseline_from(builder, paths)


def _as_plain(table: Path, directory: Path) -> Path:
    """``table`` as the plain TSV the Rust readers of TSV take, as `_as_plain_tsv` hands it on."""
    from krewlyzer.core.output_utils import read_exact_table

    directory.mkdir(exist_ok=True)
    stem = table.name.removesuffix(".parquet").removesuffix(".tsv.gz")
    plain = directory / f"{stem}.tsv"
    read_exact_table(table).to_csv(plain, sep="\t", index=False)
    return plain


@pytest.mark.parametrize(
    "builder, suffix",
    [
        ("compute_fsd_baseline", ".FSD"),
        ("compute_wps_baseline", ".WPS"),
        ("compute_region_mds_baseline", ".MDS.gene"),
    ],
)
@pytest.mark.parametrize("harm", ["missing", "empty", "damaged"])
def test_a_rust_builder_refuses_a_table_it_cannot_read(
    corpus, tmp_path, builder, suffix, harm
):
    """The line behind the Python builders, and the only one for WPS, whose tables reach Rust
    unread. Each Rust reader skipped a table it could not open or parse, at INFO, and fitted the
    rest; WPS retried a damaged page without end. In a subprocess, so that loop fails the test
    rather than hanging the suite."""
    tables = [
        _read_by_the_build(d, suffix) for d in from_outputs.discover_samples(corpus)[:3]
    ]
    if builder != "compute_wps_baseline":
        tables = [_as_plain(t, tmp_path / "plain") for t in tables]
    bad = tables[0]
    if harm == "missing":
        bad.unlink()
    elif harm == "empty":
        bad.write_bytes(b"")
    else:
        damage(bad)
    code = (
        "from krewlyzer import _core; "
        f"_core.pon_builder.{builder}({[str(t) for t in tables]!r})"
    )
    run = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, timeout=60
    )
    assert run.returncode != 0, run.stderr
    assert f"{bad.name}: " in run.stderr.strip().splitlines()[-1], run.stderr


@pytest.mark.parametrize(
    "sample, missing",
    [
        ({"short": [1.0], "intermediate": [1.0], "long": [1.0]}, "gc"),
        ({"gc": [], "short": [], "intermediate": [], "long": []}, "gc"),
        ({"gc": ["text"], "short": [1.0], "intermediate": [1.0], "long": [1.0]}, "gc"),
        ({"gc": [0.4], "intermediate": [1.0], "long": [1.0]}, "short"),
    ],
)
def test_the_gc_model_refuses_a_sample_without_its_curves(sample, missing):
    """Skipped, such a sample was counted in the GC model it gave nothing to."""
    from krewlyzer import _core

    good = {"gc": [0.4, 0.5], "short": [1.0, 2.0], "intermediate": [1.0, 2.0]}
    good["long"] = [1.0, 2.0]
    with pytest.raises(ValueError, match=f"GC sample 2 of 2: .*'{missing}'"):
        _core.pon_builder.compute_gc_bias_model([good, sample])


def _header_only(path: Path) -> None:
    """Keep the table's columns and none of its rows."""
    pd.read_parquet(path).iloc[:0].to_parquet(path, index=False)


def _without(column: str):
    def harm(path: Path) -> None:
        pd.read_parquet(path).drop(columns=column).to_parquet(path, index=False)

    return harm


def _no_positive_mds(path: Path) -> None:
    frame = pd.read_parquet(path)
    frame["mds_mean"] = 0.0
    frame.to_parquet(path, index=False)


#: A donor's table harmed after `collect` read it, as its baseline's builder then meets it: the
#: table, whether every donor's is harmed or the first one's only, the harm, and the start of the
#: line the build stops on, by the harmed table's name.
HARMED_AFTER_COLLECT = {
    "an FSD it cannot read": (".FSD", False, damage, "{name}: cannot be read ("),
    "an MDS.gene it cannot read": (
        ".MDS.gene",
        False,
        damage,
        "{name}: cannot be read (",
    ),
    "an MDS.exon it cannot read": (
        ".MDS.exon",
        False,
        damage,
        "{name}: cannot be read (",
    ),
    "a WPS_background it cannot read": (
        ".WPS_background",
        False,
        damage,
        "{name}: cannot be read (",
    ),
    "an FSD without rows": (".FSD", False, _header_only, "{name}: has no rows"),
    "an MDS.gene without rows": (
        ".MDS.gene",
        False,
        _header_only,
        "{name}: has no rows",
    ),
    "an MDS.exon without its columns": (
        ".MDS.exon",
        False,
        _without("mds"),
        "{name}: is missing ['mds']",
    ),
    "a WPS_background without its groups": (
        ".WPS_background",
        False,
        _without("group_id"),
        "{name}: has no group_id column",
    ),
    "no WPS_background with an NRL": (
        ".WPS_background",
        True,
        _without("nrl_bp"),
        "WPS_background is missing ['nrl_bp']",
    ),
    "no MDS.gene with a positive MDS": (
        ".MDS.gene",
        True,
        _no_positive_mds,
        f"region-MDS baseline is empty after reading {N_SAMPLES} MDS.gene tables",
    ),
}


@pytest.mark.parametrize("harmed", HARMED_AFTER_COLLECT)
def test_a_table_its_baseline_cannot_use_stops_the_build_with_one_line(
    corpus, tmp_path, tmp_path_factory, monkeypatch, caplog, harmed
):
    """The line behind `collect`, through the calls `build_pon` makes to the builders, reached when
    a table changes after `collect` read it, as here, and in-process, where no screen reads a
    donor's tables before its baselines. The Region-MDS baselines' callers dropped their block
    with a warning on any failure, and later relabelled every error with its message; a table the
    build cannot use stopped it with a traceback, whose error could carry the table's path. It
    stops on one ERROR line that names the table by its name, and exits 1."""
    suffix, every_donor, harm, message = HARMED_AFTER_COLLECT[harmed]
    donors = from_outputs.discover_samples(corpus)
    harmed_tables = [
        _read_by_the_build(d, suffix) for d in (donors if every_donor else donors[:1])
    ]
    collect = from_outputs.collect

    def collect_then_harm(sample_dirs):
        collected = collect(sample_dirs)
        for table in harmed_tables:
            harm(table)
        return collected

    monkeypatch.setattr(from_outputs, "collect", collect_then_harm)
    output = tmp_path / "a.pon.parquet"
    with caplog.at_level(logging.INFO, logger="build-pon"):
        result = _build(corpus, output)

    errors = [r.getMessage() for r in caplog.records if r.levelno >= logging.ERROR]
    assert isinstance(result.exception, SystemExit), (result.output, result.exception)
    assert result.exit_code == 1
    expected = message.format(name=harmed_tables[0].name)
    assert any(e.startswith(expected) for e in errors), errors
    base = str(tmp_path_factory.getbasetemp())
    assert not [e for e in errors if base in e], errors
    assert not output.exists()


def test_a_build_that_fails_building_the_model_leaves_no_temporary_folder(
    corpus, tmp_path, monkeypatch, caplog
):
    """This route makes the build's `pon_build_*` folder too, and the model build both routes
    share was under no cleanup: a build that stopped there left the folder in `--temp-dir`. The
    in-process half is in tests/invariants/test_pon_build_temp_folder.py."""
    victim = from_outputs.discover_samples(corpus)[0]
    damaged = _read_by_the_build(victim, ".FSD")
    collect = from_outputs.collect

    def collect_then_damage(sample_dirs):
        collected = collect(sample_dirs)
        damage(damaged)
        return collected

    monkeypatch.setattr(from_outputs, "collect", collect_then_damage)
    temp = tmp_path / "temp"
    temp.mkdir()
    with caplog.at_level(logging.INFO, logger="build-pon"):
        result = _build(corpus, tmp_path / "a.pon.parquet", "--temp-dir", str(temp))

    assert isinstance(result.exception, SystemExit), (result.output, result.exception)
    made = re.search(r"Temporary output directory: (\S+)", caplog.text)
    assert made and Path(made.group(1)).parent == temp, caplog.text
    assert not list(temp.iterdir()), [p.name for p in temp.iterdir()]


class _Failed(Exception):
    """What a baseline's builder raises here."""


def _fail(*_args, **_kwargs):
    raise _Failed("this baseline could not be built")


@pytest.mark.parametrize(
    "builder, block",
    [
        ("_compute_region_mds_baseline", "region_mds"),
        ("_compute_region_mds_exon_baseline", "region_mds_exon"),
        ("_compute_fsc_gene_baseline", "fsc_gene_baseline"),
        ("_compute_fsc_region_baseline", "fsc_region_baseline"),
        ("_compute_wps_background_baseline", "wps_background"),
    ],
)
@pytest.mark.parametrize("failure", ["raises", "returns_none"])
def test_a_baseline_that_cannot_be_built_fails_the_build(
    corpus, tmp_path, monkeypatch, caplog, builder, block, failure
):
    """A baseline whose builder failed was dropped with a warning (Region-MDS, gene and region
    FSC) or as None (WPS background), and one that built nothing was not written: the build
    wrote a PON without it, exit 0, for `validate-pon` to refuse afterwards (#99). Now it stops
    the build, and no PON is written. Both routes build their baselines here."""
    monkeypatch.setattr(
        build, builder, _fail if failure == "raises" else lambda *a, **k: None
    )
    output = tmp_path / "pon.parquet"

    with caplog.at_level(logging.ERROR, logger="build-pon"):
        result = _build(corpus, output)

    assert result.exit_code == 1, result.output
    assert not output.exists()
    if failure == "raises":
        assert isinstance(result.exception, _Failed), result.exception
    else:
        assert isinstance(result.exception, SystemExit), result.exception
        assert [
            r.getMessage()
            for r in caplog.records
            if r.getMessage().startswith("the PON was not written: ")
            and f"no {block} block (input from {N_SAMPLES} of {N_SAMPLES} donors)"
            in r.getMessage()
        ], caplog.text


def test_a_wps_background_it_cannot_aggregate_stops_the_build(corpus, tmp_path):
    """Inside the WPS background builder, any failure but a refusal returned None, and the build
    went on without the block, exit 0. The cases above replace each builder whole, so this is the
    one that reaches inside it: a table that reads, with every column, and an NRL that is text.
    """
    victim = from_outputs.discover_samples(corpus)[0]
    table = victim / f"{victim.name}.WPS_background.parquet"
    frame = pd.read_parquet(table)
    frame["nrl_bp"] = "not a length"
    frame.to_parquet(table)
    output = tmp_path / "pon.parquet"

    result = _build(corpus, output)

    assert result.exit_code == 1, result.output
    assert not output.exists()
    assert isinstance(result.exception, TypeError), result.exception


def test_a_model_its_own_validation_rejects_is_not_written(
    corpus, tmp_path, monkeypatch, caplog
):
    from krewlyzer.pon.model import PonModel

    monkeypatch.setattr(PonModel, "validate", lambda self: ["fsd_baseline is empty"])
    output = tmp_path / "pon.parquet"

    with caplog.at_level(logging.ERROR, logger="build-pon"):
        result = _build(corpus, output)

    assert result.exit_code == 1, result.output
    assert not output.exists()
    assert isinstance(result.exception, SystemExit), result.exception
    assert "the PON was not written: fsd_baseline is empty." in caplog.text, caplog.text


def test_a_wgs_cohort_expects_no_on_target_block(tmp_path):
    """The pin on the other side: a cohort run without targets is built in WGS mode, and no
    on-target block is expected of it, or missing from it."""
    wgs = tmp_path / "wgs"
    for i in range(N_SAMPLES):
        _sample_dir(wgs, i, wgs=True)

    pon = _built(wgs, tmp_path, panel=False)

    assert pon.n_samples == N_SAMPLES and not pon.panel_mode
    assert pon.fsd_baseline_ontarget is None and pon.fsc_gene_baseline is None
    assert set(pon.baseline_donors) == set(expected_blocks(False, "outputs"))


def test_the_band_limited_group_survives_with_no_nrl(corpus, tmp_path):
    """Part A, reached through the whole command rather than the builder."""
    output = tmp_path / "synthetic.pon.parquet"
    assert _build(corpus, output).exit_code == 0

    table = pd.read_parquet(output)
    block = table[table["table"] == "wps_background"]
    row = block[block["group_id"] == "Chr8_All"]
    assert len(row) == 1, "the row was dropped rather than emptied"
    assert np.isnan(row.iloc[0]["nrl_mean"]), "the band edge was reported as a mean"
    assert row.iloc[0]["n_at_band_limit"] == N_SAMPLES
    # ...while the groups that measured one keep theirs.
    measured = block[block["group_id"] == "Global_All"].iloc[0]
    assert np.isfinite(measured["nrl_mean"]) and measured["nrl_mean"] < 250.0


def test_giving_both_inputs_is_refused(corpus, tmp_path):
    """Which cohort would the digest then describe?"""
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    listing = tmp_path / "samples.txt"
    listing.write_text("/nonexistent.bam\n")
    result = CliRunner().invoke(
        app,
        [
            "build-pon",
            str(listing),
            "--from-outputs",
            str(corpus),
            "--assay",
            "xs1",
            "-r",
            "/dev/null",
            "-o",
            str(tmp_path / "x.pon.parquet"),
        ],
    )
    assert result.exit_code == 2


def test_an_incomplete_cohort_stops_the_build_unless_allowed(corpus, tmp_path):
    """A dropped sample must be a decision, not a side effect."""
    victim = sorted(corpus.iterdir())[0]
    for leftover in victim.glob("*.EndMotif.*"):
        leftover.unlink()

    assert _build(corpus, tmp_path / "a.pon.parquet").exit_code == 1


def test_aggregation_needs_no_extraction_assets(corpus, tmp_path):
    """No BAM is opened, so no reference, bin file or anchor set is needed.

    This failed in CI while passing locally: the bin file is LFS-backed, the
    runner has no LFS payload, and `build-pon` refused before reaching the
    branch that would never have read it. An aggregation route that depends on
    a data package it does not touch is not much of an aggregation route.

    The targets are given explicitly: the ones the donors were run with, under
    another name. The corpus is a panel cohort (it has on-target tables), and
    its targets are an input of the PON, not an extraction asset. Left to
    `--assay xs1`, a runner without the data package got no targets and built a
    WGS-mode PON from a panel cohort, exit 0; that is now an error, which is the
    point.
    """
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    targets = tmp_path / "xs1.targets.bed"
    targets.write_bytes(TARGETS)
    output = tmp_path / "no-assets.pon.parquet"
    result = CliRunner().invoke(
        app,
        [
            "build-pon",
            "--from-outputs",
            str(corpus),
            "--assay",
            "xs1",
            "-T",
            str(targets),
            "-r",
            "/dev/null",
            "-o",
            str(output),
            "--bin-file",
            str(tmp_path / "definitely-not-here.bed.gz"),
        ],
    )
    assert result.exit_code == 0, result.output
    assert output.exists()


def _metadata(directory, **columns):
    directory.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([{"sample_id": "s", **columns}]).to_parquet(
        directory / "s.metadata.parquet"
    )
    return directory


def test_a_panel_donor_without_on_target_factors_is_refused_as_in_process(tmp_path):
    """The in-process PON build refuses a panel donor with no on-target table
    (`require_gc_for_pon`); `--from-outputs` checked only off-target, so that donor's
    uncorrected gene FSC entered the baseline. One rule for both paths (review of PR #89).
    """
    d = _metadata(
        tmp_path / "panel",
        panel_mode=True,
        gc_factors_offtarget="parquet",
        gc_factors_ontarget="none:no on-target table",
    )
    reason = from_outputs.gc_reason(d, "s")
    assert reason is not None and "on-target" in reason
    _metadata(
        d,
        panel_mode=True,
        gc_factors_offtarget="parquet",
        gc_factors_ontarget="parquet",
    )
    assert from_outputs.gc_reason(d, "s") is None


def test_a_whole_genome_donor_needs_only_off_target_factors(tmp_path):
    d = _metadata(tmp_path / "wgs", panel_mode=False, gc_factors_offtarget="parquet")
    assert from_outputs.gc_reason(d, "s") is None


@pytest.mark.parametrize(
    "columns",
    [
        # Builds before the refit's removal recorded a feature step's refit as `recomputed`.
        {"gc_factors_offtarget": "recomputed"},
        # Or, over a folder a single tool had refitted into, as extraction's table, beside a
        # record of extraction computing none.
        {"gc_factors_offtarget": "parquet", "gc_correction_computed": False},
    ],
    ids=["recomputed", "a-table-extraction-wrote-none-of"],
)
def test_a_donor_corrected_with_a_table_no_extraction_wrote_is_refused(
    tmp_path, columns
):
    """The in-process build reads only extraction's table; `--from-outputs` accepted a donor
    whose features were corrected with a refitted one. One rule for both paths."""
    d = _metadata(tmp_path / "wgs", panel_mode=False, **columns)
    reason = from_outputs.gc_reason(d, "s")
    assert reason is not None and "not extraction's" in reason


def test_a_donor_whose_extraction_wrote_its_table_is_accepted(tmp_path):
    """The contrast: extraction's record says it wrote the table the features used."""
    d = _metadata(
        tmp_path / "wgs",
        panel_mode=False,
        gc_factors_offtarget="parquet",
        gc_correction_computed=True,
    )
    assert from_outputs.gc_reason(d, "s") is None


# The blacklist: `run-all` scores every sample with one applied, and the in-process build extracts
# its donors with the same one (`resolve_exclude_regions`). `--from-outputs` read no record of it,
# so donors with none applied, or with different ones, made a PON that exited 0.


def _set_blacklist(directory: Path, value) -> None:
    meta = next(directory.glob("*.metadata.parquet"))
    frame = pd.read_parquet(meta)
    if value is None:
        frame = frame.drop(columns="filters_blacklist_sha256")
    else:
        frame["filters_blacklist_sha256"] = value
    frame.to_parquet(meta)


@pytest.mark.parametrize(
    "recorded, says",
    [("", "no blacklist applied"), (None, "no record of its blacklist")],
    ids=["none-applied", "not-recorded"],
)
def test_a_donor_with_no_blacklist_recorded_is_refused(corpus, recorded, says):
    """`""` is a run that applied none; no column is a run from before the blacklist was
    recorded, so which one it applied cannot be known. Either is a donor of another population
    than the samples run-all scores."""
    victim = sorted(corpus.iterdir())[0]
    _set_blacklist(victim, recorded)

    reason = from_outputs.incomplete_reason(victim)
    assert reason is not None and says in reason, reason
    assert from_outputs.incomplete_reason(sorted(corpus.iterdir())[1]) is None


@pytest.mark.parametrize(
    "field, value, says",
    [
        ("filters_blacklist_sha256", "0" * 64, "different blacklists"),
        ("fsc_e1_aggregation", True, "different fsc_e1_aggregation settings"),
    ],
)
def test_donors_that_disagree_on_a_setting_the_build_does_not_decide_stop_the_build(
    corpus, tmp_path, field, value, says
):
    """Which of two values the PON is for is not the build's to guess, so --allow-failures does
    not choose one. Without `-x` the build takes the blacklist from its donors; it never decides
    run-all's E1 setting, which the gene FSC tables it reads were made with."""
    victim = sorted(corpus.iterdir())[0]
    _set_record(victim, **{field: value})

    result = _build(corpus, tmp_path / "a.pon.parquet", "--allow-failures")

    assert result.exit_code == 1, result.output
    assert says in result.output, result.output
    assert not (tmp_path / "a.pon.parquet").exists()


def test_a_donor_refused_for_a_table_it_cannot_read_has_no_say_in_the_blacklist(
    corpus, tmp_path, caplog
):
    """It is refused with the incomplete donors, which the blacklists are not compared across. Its
    record was: one with another blacklist stopped the build as two blacklists, so
    --allow-failures could not build from the donors that agree, and without it the build named
    the blacklists rather than the table."""
    victim = sorted(corpus.iterdir())[0]
    _set_blacklist(victim, "0" * 64)
    damaged = _read_by_the_build(victim, ".FSD")
    damage(damaged)

    with caplog.at_level(logging.WARNING, logger="build-pon"):
        stopped = _build(corpus, tmp_path / "a.pon.parquet")
    assert stopped.exit_code == 1, stopped.output
    assert "different blacklists" not in stopped.output, stopped.output
    assert _refused(caplog) == [victim.name], caplog.text
    assert f"{damaged.name}: cannot be read (" in caplog.text, caplog.text

    built = _build(corpus, tmp_path / "b.pon.parquet", "--allow-failures")
    assert built.exit_code == 0, (built.output, built.exception)


def test_exclude_regions_names_the_blacklist_every_donor_must_carry(
    corpus, tmp_path, caplog
):
    """`-x` with `--from-outputs` was read by nothing. It now names the blacklist: a donor
    extracted with another is refused, and the same file builds."""
    other = tmp_path / "other.bed"
    other.write_text("1\t1\t2\n")
    with caplog.at_level(logging.WARNING, logger="build-pon"):
        refused = _build(corpus, tmp_path / "a.pon.parquet", "-x", str(other))
    assert refused.exit_code == 1, refused.output
    assert "extracted with another blacklist" in caplog.text, caplog.text

    same = tmp_path / "same.bed"
    same.write_bytes(BLACKLIST)
    built = _build(corpus, tmp_path / "b.pon.parquet", "-x", str(same))
    assert built.exit_code == 0, built.output


# The read filters: build-pon extracts its BAM donors with its own (the mapq, length range and
# duplicate filter it fixes, and `--require-proper-pair`), and holds a donor it did not extract to
# them by its record, as to the blacklist. `--from-outputs` compared none of them, so a donor
# folder run at `--mapq 30` entered a PON whose donors were read at 20, and the build exited 0.


def _set_record(directory: Path, drop=(), **columns) -> None:
    meta = next(directory.glob("*.metadata.parquet"))
    frame = pd.read_parquet(meta).drop(columns=list(drop))
    for column, value in columns.items():
        frame[column] = value
    frame.to_parquet(meta)


def _set_stage(directory: Path, stage: str, status: str, error_class: str = "") -> None:
    _set_record(directory, **{f"{stage}_status": status, f"{stage}_error": error_class})


def _drop_status_columns(directory: Path) -> None:
    """The record as a run before stage outcomes were recorded left it."""
    meta = next(directory.glob("*.metadata.parquet"))
    frame = pd.read_parquet(meta)
    _set_record(
        directory,
        drop=[c for c in frame.columns if c.endswith(("_status", "_error"))],
    )


def _spoil(directory: Path, suffix: str, kind: str) -> None:
    """The donor's ``suffix`` table as `kind` leaves it: ``absent`` (no file in any format),
    ``empty`` (no rows) or ``no_columns`` (none of the columns a baseline takes)."""
    stem = directory.name
    if kind == "absent":
        for table in directory.glob(f"{stem}{suffix}.*"):
            table.unlink()
        return
    parquet = directory / f"{stem}{suffix}.parquet"
    frame = pd.read_parquet(parquet)
    if kind == "empty":
        frame.iloc[0:0].to_parquet(parquet)
    else:
        pd.DataFrame({"unrelated": [1.0] * len(frame)}).to_parquet(parquet)


def _refused(caplog) -> list:
    """The donor folders the build logged as skipped."""
    return [
        r.getMessage().split("skipping ", 1)[1].split(":", 1)[0]
        for r in caplog.records
        if "skipping " in r.getMessage()
    ]


@pytest.mark.parametrize(
    "field, value, named",
    [
        ("filters_mapq", 30, "filters_mapq 30 (the PON's 20)"),
        ("genome", "hg38", "genome GRCh38 (the PON's GRCh37)"),
        ("assay", "xs2", "assay xs2 (the PON's xs1)"),
    ],
)
def test_a_donor_made_with_another_setting_than_the_builds_is_refused_by_name(
    corpus, tmp_path, caplog, field, value, named
):
    """Each decides which fragments a donor holds, or which tables it has: a donor run at another
    mapq, on another genome, or for another assay is a donor of another population. The refusal
    names the setting and both values."""
    victim = sorted(corpus.iterdir())[1]
    _set_record(victim, **{field: value})
    output = tmp_path / "a.pon.parquet"

    with caplog.at_level(logging.WARNING, logger="build-pon"):
        result = _build(corpus, output)

    assert result.exit_code == 1, result.output
    assert _refused(caplog) == [victim.name], caplog.text
    assert named in caplog.text, caplog.text
    assert not output.exists()


@pytest.mark.parametrize(
    "path, digest, admitted",
    [
        ("/work/1a/2b3c/panel_v2.bed", TARGETS_SHA, True),
        ("targets.bed", "0" * 64, False),
    ],
    ids=["same-content-elsewhere", "other-content-same-name"],
)
def test_a_donors_target_bed_is_compared_by_content_not_by_path(
    corpus, tmp_path, caplog, path, digest, admitted
):
    """Nextflow stages the BED at a new path in every task, so a donor's path says nothing; another
    panel's BED can share the build's file name. Its on-target tables are the targets' by content
    (`target_regions_sha256`)."""
    victim = sorted(corpus.iterdir())[1]
    _set_record(victim, target_regions=path, target_regions_sha256=digest)

    with caplog.at_level(logging.WARNING, logger="build-pon"):
        result = _build(corpus, tmp_path / "a.pon.parquet")

    assert (result.exit_code == 0) is admitted, result.output
    assert _refused(caplog) == ([] if admitted else [victim.name]), caplog.text


@pytest.mark.parametrize(
    "dropped",
    [
        ("filters_skip_duplicates", "filters_require_proper_pair"),
        ("target_regions_sha256",),
        ("fsc_e1_aggregation",),
    ],
    ids=["read-filters", "target-digest", "e1"],
)
def test_a_donor_whose_record_does_not_name_a_setting_is_refused(
    corpus, tmp_path, caplog, dropped
):
    """A record written before the setting was recorded cannot show the donor is of this
    population: one from before the duplicate and proper-pair filters were recorded said
    20/65/1000 whatever its run used (`output_provenance.filters_vouched`), and one from before
    the target BED's digest names the BED by its path alone."""
    victim = sorted(corpus.iterdir())[2]
    _set_record(victim, drop=dropped)

    with caplog.at_level(logging.WARNING, logger="build-pon"):
        result = _build(corpus, tmp_path / "a.pon.parquet")

    assert result.exit_code == 1, result.output
    assert _refused(caplog) == [victim.name], caplog.text
    assert f"records no {', '.join(dropped)}" in caplog.text, caplog.text


def test_with_allow_failures_the_refused_donor_is_left_out_and_not_counted(
    corpus, tmp_path, caplog
):
    """Counted in no baseline either: a refused donor is not one of the PON's, so no baseline
    counts it as used or as left out."""
    victim = sorted(corpus.iterdir())[0]
    _set_record(victim, filters_min_length=100)

    with caplog.at_level(logging.WARNING, logger="build-pon"):
        pon = _built(corpus, tmp_path, "--allow-failures")

    assert _refused(caplog) == [victim.name], caplog.text
    assert pon.n_samples == N_SAMPLES - 1
    assert pon.baseline_donors and all(
        counts == {"used": N_SAMPLES - 1, "excluded": {}}
        for counts in pon.baseline_donors.values()
    ), pon.baseline_donors


def test_require_proper_pair_names_the_setting_every_donor_must_carry(corpus, tmp_path):
    """Two settings of the build, two outcomes on the same donors: the build's own filters are the
    reference, not a constant. A cohort run-all read with proper pairs only (its default) is
    refused by a build without `--require-proper-pair`, and builds with it."""
    for donor in corpus.iterdir():
        _set_record(donor, filters_require_proper_pair=True)

    refused = _build(corpus, tmp_path / "a.pon.parquet")
    built = _build(corpus, tmp_path / "b.pon.parquet", "--require-proper-pair")

    assert refused.exit_code == 1, refused.output
    assert built.exit_code == 0, built.output


@pytest.mark.parametrize(
    "recorded, flag", [(True, ()), (False, ("--require-proper-pair",))]
)
def test_a_donor_differing_only_in_proper_pairs_is_told_the_build_setting_that_takes_it(
    corpus, tmp_path, caplog, recorded, flag
):
    """Re-extracting a cohort takes hours, and for one run-all read with its defaults it is the
    wrong way round: run-all scores samples with proper pairs only, as those donors were read. The
    build's own setting is the other remedy, so a donor that differs from the PON in proper pairs
    alone is told which setting takes it as it was read, either way round."""
    for donor in corpus.iterdir():
        _set_record(donor, filters_require_proper_pair=recorded)

    with caplog.at_level(logging.WARNING, logger="build-pon"):
        result = _build(corpus, tmp_path / "a.pon.parquet", *flag)

    assert result.exit_code == 1, result.output
    reasons = [r.getMessage() for r in caplog.records if "skipping " in r.getMessage()]
    assert len(reasons) == N_SAMPLES, caplog.text
    side = "with" if recorded else "without"
    assert all(
        f"build the PON {side} --require-proper-pair" in r for r in reasons
    ), reasons


def test_a_donor_differing_in_more_than_proper_pairs_is_told_to_rerun_and_none_reads_none():
    """No setting of the build takes a donor read at another mapq, so none is offered; a filter its
    record holds empty is named as none, as the configuration checks name it."""
    from krewlyzer.pon.from_outputs import configuration_reason

    wanted = {"filters_mapq": 20, "filters_require_proper_pair": False}
    reason = configuration_reason(
        {"filters_mapq": float("nan"), "filters_require_proper_pair": True}, wanted
    )

    assert reason is not None
    assert "filters_mapq (none) (the PON's 20)" in reason, reason
    assert "--require-proper-pair" not in reason and "rerun it" in reason, reason


def test_with_allow_failures_a_cohort_refused_whole_is_said_to_leave_no_donor(
    corpus, tmp_path, caplog
):
    """The folders were found, and refused: "No samples found" sent the reader looking for a wrong
    path."""
    for donor in corpus.iterdir():
        _set_record(donor, filters_mapq=30)

    with caplog.at_level(logging.WARNING, logger="build-pon"):
        result = _build(corpus, tmp_path / "a.pon.parquet", "--allow-failures")

    assert result.exit_code == 1, result.output
    assert len(_refused(caplog)) == N_SAMPLES, caplog.text
    assert "No donors left to build from" in caplog.text, caplog.text


# The command a kept cache (`--keep-sample-outputs`) is rebuilt with, judged by what its folders
# hold, as `--from-outputs` judges them: a donor given as a BED, or one whose motif tables were not
# written, is refused by that rebuild.

REBUILD = "krewlyzer build-pon --from-outputs CACHE"


def _hint(cache, caplog):
    from krewlyzer.pon.build import _log_rebuild_command

    with caplog.at_level(logging.INFO, logger="build-pon"):
        _log_rebuild_command(REBUILD, cache)
    offered = any(REBUILD in r.getMessage() for r in caplog.records)
    warnings = [r.getMessage() for r in caplog.records if r.levelno >= logging.WARNING]
    return offered, warnings


def test_the_rebuild_command_counts_and_names_the_donors_it_refuses(corpus, caplog):
    victim = sorted(corpus.iterdir())[0]
    for table in victim.glob("*.EndMotif.*"):
        table.unlink()

    offered, warnings = _hint(corpus, caplog)

    assert offered
    assert f"{N_SAMPLES - 1} of {N_SAMPLES}" in caplog.text
    assert any(victim.name in w and "EndMotif" in w for w in warnings), warnings


def test_a_complete_cache_is_offered_with_no_warning(corpus, caplog):
    offered, warnings = _hint(corpus, caplog)

    assert offered and f"{N_SAMPLES} of {N_SAMPLES}" in caplog.text
    assert not warnings, warnings


@pytest.mark.parametrize("contents", ["none", "a donor with no record or motif tables"])
def test_no_command_is_offered_when_no_donor_can_be_rebuilt(tmp_path, caplog, contents):
    """A BED cohort's cache (features, but no record and no motif tables), or an empty one."""
    cache = tmp_path / "kept"
    cache.mkdir()
    if contents != "none":
        donor = cache / "DONOR0-T"
        donor.mkdir()
        (donor / "DONOR0-T.FSD.tsv").write_text("arm\n1p\n")

    offered, warnings = _hint(cache, caplog)

    assert not offered
    assert warnings, "no word on why nothing can be rebuilt"


# A kept cache holds only this build's files: `--from-outputs` and the in-process aggregation read
# every folder and file in it as this build's, so the build refuses a directory an earlier run used.


def _build_keeping(tmp_path, keep):
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    listing = tmp_path / "samples.txt"
    listing.write_text("/nonexistent.bam\n")
    return CliRunner().invoke(
        app,
        [
            "build-pon",
            str(listing),
            "--assay",
            "xs1",
            "-r",
            "/dev/null",
            "-o",
            str(tmp_path / "x.pon.parquet"),
            "--keep-sample-outputs",
            str(keep),
        ],
    )


def _refusals(caplog, keep):
    return [
        r.getMessage()
        for r in caplog.records
        if r.levelno >= logging.ERROR and str(keep) in r.getMessage()
    ]


def test_a_kept_directory_an_earlier_run_used_is_refused(tmp_path, caplog):
    """An earlier build's donor folder would be rebuilt from as this build's, or its record read
    for a donor this build failed or read from a BED. Refused before any work, untouched.
    """
    keep = tmp_path / "kept"
    (keep / "DONOR0-T").mkdir(parents=True)
    with caplog.at_level(logging.ERROR, logger="build-pon"):
        result = _build_keeping(tmp_path, keep)

    assert result.exit_code == 1
    refusals = _refusals(caplog, keep)
    assert refusals and "--from-outputs" in refusals[0], caplog.text
    assert [p.name for p in keep.iterdir()] == ["DONOR0-T"]


@pytest.mark.parametrize("state", ["absent", "empty"])
def test_a_new_or_empty_kept_directory_is_not_refused(tmp_path, caplog, state):
    keep = tmp_path / "kept"
    if state == "empty":
        keep.mkdir()
    with caplog.at_level(logging.ERROR, logger="build-pon"):
        _build_keeping(tmp_path, keep)

    assert not _refusals(caplog, keep), caplog.text


# ---------------------------------------------------------------------------
# a donor enters a baseline only through a stage its record says ran
# ---------------------------------------------------------------------------
#
# A stage that fails leaves an earlier run's table where it was, and the route read every table by
# its presence: a failed stage's stale table went into the baseline as this run's (#99).


def test_a_failed_stage_leaves_its_donor_out_of_that_baseline_only(corpus):
    donors = from_outputs.discover_samples(corpus)
    _set_stage(
        donors[0], "gene_fsc", "failed", "KeyError"
    )  # its FSC.gene stays on disk
    collected, skipped = from_outputs.collect(donors)
    assert not skipped, skipped
    assert len(collected.fsc_gene) == len(collected.fsc_region) == N_SAMPLES - 1
    assert collected.excluded["fsc_gene"] == ["gene_fsc failed (KeyError)"]
    assert len(collected.gc) == len(collected.wps_paths) == N_SAMPLES


def test_the_pon_counts_each_baselines_donors_and_why_one_was_left_out(
    corpus, tmp_path
):
    """`n_samples` is the donors the PON was built from, and each baseline says how many of them
    it used and why it left any out: one stage that failed for one donor leaves that stage's
    baselines one donor short, and no other."""
    donors = from_outputs.discover_samples(corpus)
    _set_stage(donors[0], "gene_fsc", "failed", "KeyError")

    pon = _built(corpus, tmp_path)

    assert pon.n_samples == N_SAMPLES
    short = {"used": N_SAMPLES - 1, "excluded": {"gene_fsc failed (KeyError)": 1}}
    assert pon.baseline_donors["fsc_gene_baseline"] == short
    assert pon.baseline_donors["fsc_region_baseline"] == short
    others = {
        block: counts
        for block, counts in pon.baseline_donors.items()
        if block not in ("fsc_gene_baseline", "fsc_region_baseline")
    }
    assert others and all(
        counts == {"used": N_SAMPLES, "excluded": {}} for counts in others.values()
    ), others


def test_a_donor_neither_used_nor_left_out_with_a_reason_stops_the_count():
    """The count is the backstop for a drop still silent: an admitted donor that is neither in a
    baseline's input nor left out of it with a reason raises, by block, rather than leave the
    baseline a donor short and say nothing."""
    collected = from_outputs.CollectedInputs(gc=[{}], excluded={"gc": ["fsc failed"]})

    assert from_outputs.baseline_donors(collected, 2, ["gc_bias"]) == {
        "gc_bias": {"used": 1, "excluded": {"fsc failed": 1}}
    }
    with pytest.raises(ValueError, match="gc_bias: 1 donors used and 1 left out"):
        from_outputs.baseline_donors(collected, 3, ["gc_bias"])


def test_a_stale_table_beside_an_unavailable_stage_is_not_read(corpus):
    donors = from_outputs.discover_samples(corpus)
    _set_stage(donors[0], "fsd_ontarget", "unavailable")
    collected, _ = from_outputs.collect(donors)
    assert len(collected.fsd_ontarget) == len(collected.fsd_ontarget_paths) == 3
    assert collected.excluded["fsd_ontarget"] == ["fsd_ontarget unavailable"]


def test_a_donor_with_no_stage_record_is_refused(corpus):
    donors = from_outputs.discover_samples(corpus)
    _drop_status_columns(donors[0])
    _, skipped = from_outputs.collect(donors)
    assert [d for d, _ in skipped] == [donors[0]]
    assert "_status" in skipped[0][1]


@pytest.mark.parametrize(
    "suffix",
    [".FSC.gene", ".OCF", ".FSD", ".WPS", ".WPS_background", ".MDS.gene", ".MDS.exon"],
    ids=[
        "ran-stage",
        "core-pass",
        "fsd",
        "wps",
        "wps-background",
        "mds-gene",
        "mds-exon",
    ],
)
@pytest.mark.parametrize("damage", ["absent", "empty", "no_columns"])
def test_a_table_the_donor_should_have_that_is_unusable_refuses_it(
    corpus, suffix, damage
):
    """Left out of that one input, the donor still counted in the digest and every other input.
    A table handed on by path is refused here too, not when its baseline is built: there it
    stopped the whole build, --allow-failures or not."""
    donors = from_outputs.discover_samples(corpus)
    _spoil(donors[0], suffix, damage)
    _, skipped = from_outputs.collect(donors)
    assert [d for d, _ in skipped] == [donors[0]]
    assert suffix in skipped[0][1]


# ---------------------------------------------------------------------------
# One cohort, one code (#99)
# ---------------------------------------------------------------------------
#
# The version names a release, which a build between two releases, or one with uncommitted edits,
# shares with code that computes something else. A donor made by other code than the build's is
# refused by its record (`krewlyzer_commit`, `krewlyzer_dirty`).


@pytest.mark.parametrize(
    "commit, dirty, says",
    [
        ("0" * 40, False, "another commit"),
        ("", False, "not identified"),
        (None, False, "records no krewlyzer_commit"),
        (OWN_COMMIT, True, "uncommitted changes"),
        # Unknown is not clean: a null read as "false" admitted it.
        (OWN_COMMIT, None, "krewlyzer_dirty holds neither true nor false"),
    ],
    ids=["another-commit", "no-commit", "unrecorded", "uncommitted", "unknown-dirty"],
)
def test_a_donor_made_by_other_code_is_refused(
    corpus, tmp_path, caplog, commit, dirty, says
):
    victim = sorted(corpus.iterdir())[0]
    if commit is None:
        _set_record(victim, drop=("krewlyzer_commit",))
    else:
        _set_record(victim, krewlyzer_commit=commit, krewlyzer_dirty=dirty)

    with caplog.at_level(logging.WARNING):
        result = _build(corpus, tmp_path / "a.pon.parquet")

    assert result.exit_code == 1, result.output
    assert says in caplog.text, caplog.text
    assert victim.name in caplog.text
    assert not (tmp_path / "a.pon.parquet").exists()


@pytest.mark.parametrize("commit", [OWN_COMMIT, "a" * 40], ids=["one", "another"])
def test_the_pon_records_the_commit_that_built_it(
    corpus, tmp_path, monkeypatch, commit
):
    """Phase 2.8 of the release guide asks whether a release changes what a PON means: the diff
    from the commit that built it answers that. Two commits, two records (invariant #1); every
    donor here names both, as this test's build sees them.
    """
    me = CodeIdentity(commit, False, "checkout")
    monkeypatch.setattr(identity, "code_identity", lambda: me)
    for donor in corpus.iterdir():
        _set_record(donor, krewlyzer_commit=commit)

    pon = _built(corpus, tmp_path)

    assert pon.krewlyzer_commit == commit


@pytest.mark.parametrize("route", ["from-outputs", "sample-list"])
@pytest.mark.parametrize(
    "commit, dirty, source, says",
    [
        ("", False, "build", "use a release wheel or the Docker image"),
        ("", False, "checkout", "git cannot name this source tree's commit"),
        (OWN_COMMIT, True, "checkout", "uncommitted changes (commit eeeeeeeeeeee)"),
    ],
    ids=["installed-no-commit", "checkout-no-commit", "uncommitted"],
)
def test_build_pon_from_code_no_commit_vouches_for_stops_before_any_work(
    corpus, tmp_path, monkeypatch, caplog, route, commit, dirty, source, says
):
    """Its donors must be its own code's, and the PON names that code's commit. Code a commit
    does not vouch for makes neither, the donors it would extract from BAMs itself included: it
    is refused before any work, by either route, with what to do instead -- which depends on
    whether an installed package named no commit or git could not name a source tree's.
    """
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    me = CodeIdentity(commit, dirty, source)
    monkeypatch.setattr(identity, "code_identity", lambda: me)
    output, kept = tmp_path / "a.pon.parquet", tmp_path / "kept"
    samples = tmp_path / "samples.txt"
    samples.write_text("donor.bam\n")
    (corpus.parent / "targets.bed").write_bytes(TARGETS)  # as `_build` writes it
    before = sorted(tmp_path.iterdir())

    with caplog.at_level(logging.ERROR):
        if route == "from-outputs":
            result = _build(corpus, output)
        else:
            result = CliRunner().invoke(
                app,
                ["build-pon", str(samples), "--assay", "xs1", "-r", "/dev/null", "-o",
                 str(output), "--keep-sample-outputs", str(kept)],
            )  # fmt: skip

    assert result.exit_code == 1, result.output
    assert says in caplog.text, caplog.text
    assert sorted(tmp_path.iterdir()) == before, "a refused build wrote something"

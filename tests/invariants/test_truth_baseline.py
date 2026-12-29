"""The extractor against the simulated truth, with its deviations pinned.

The cases where extraction deviates are asserted with what it writes for them, so
a change that fixes a case fails here as one that breaks a case does, until
``KNOWN_DEVIATIONS`` says so in the same commit. Run as the pipeline runs it
(``require_proper_pair=False``). The fragment BED holds chrom, start, end and gc,
so those are what is scored; how each case's two reads joined is counted beside it.
The fragments file holds the rest of each case's record.
"""

from __future__ import annotations

import logging
from collections import Counter, defaultdict

import pyarrow.parquet as pq
import pytest

from krewlyzer import _core
from krewlyzer.validate.contract import CONTRACT, FRAGMENTS_TABLE, Vary
from krewlyzer.validate.gate import check_sample

from .pipeline import extract_bam_to_bedgz
from .truth import CASES, make_truth_sample, score_bed

pytestmark = [pytest.mark.invariant, pytest.mark.rust]

#: Cases where extraction deviates from the truth, and the gc of each row it
#: writes at the case's interval.
KNOWN_DEVIATIONS = {
    # gc is 0.0 where the insert has no A/C/G/T base to resolve it. Nothing tells
    # that 0.0 from a measured one.
    "all_n_insert": [0.0],
    "contig_absent_from_fasta": [0.0],
    # Lost: a fragment is written from its R1 alone. The same fault in R2
    # (mate_missing, mate_low_mapq) loses no fragment.
    "r1_missing": [],
    "r1_low_mapq": [],
}

#: The BED stores gc to 4 decimals; anything above this is an error.
GC_ROUNDING = 5e-5


@pytest.fixture(scope="module")
def sample(tmp_path_factory):
    return make_truth_sample(tmp_path_factory.mktemp("truth_baseline") / "sample")


@pytest.fixture(scope="module")
def scored(sample):
    bed = extract_bam_to_bedgz(
        sample.bam,
        sample.reference,
        sample.directory / "extract",
        require_proper_pair=False,
    )
    return score_bed(sample.truth, bed)


def _is_true(expected, emitted):
    """As many rows as the truth, each with its gc, or with none where it has none."""
    return len(emitted) == len(expected) and all(
        (
            got is None
            if want is None
            else got is not None and abs(got - want) <= GC_ROUNDING
        )
        for want, got in zip(expected, emitted)
    )


def _deviations(cases):
    return {case: r["emitted"] for case, r in cases.items() if not _is_true(**r)}


def test_no_fragment_appears_at_an_interval_the_truth_does_not_have(scored):
    assert scored[1] == 0


def test_the_deviations_are_exactly_the_recorded_ones(scored):
    assert _deviations(scored[0]) == KNOWN_DEVIATIONS, (
        "extraction against the simulated truth changed. If that is intended, update "
        "KNOWN_DEVIATIONS in the same commit."
    )


def test_how_each_cases_reads_joined_is_counted(sample):
    counts = _core.extract_motif.process_bam_parallel(
        str(sample.bam),
        str(sample.reference),
        max_len=1000,
        require_proper_pair=False,
        silent=True,
    )[7]
    expected = Counter(row["joined"] for row in sample.truth)
    assert set(expected) == {
        "pairs_agree",
        "pairs_disagree",
        "mate_absent",
        "mate_rejected",
        "first_absent",
        "first_rejected",
    }
    assert {how: counts[how] for how in expected} == expected


#: What the truth says of a case besides its row in the fragments file.
NOT_IN_THE_FILE = {
    "case",
    "qname",
    "trim",
    "past",
    "kmer_left_ref",
    "kmer_right_ref",
    "family_source",
    "reference_available",
}
#: Columns every case has alike. ``test_extraction_rules.py`` varies them.
ALIKE = {"left_reverse", "right_reverse", "proper_pair", "is_duplicate"}


def _as_exported(name, value):
    """A value of the truth as the fragments file holds it."""
    if value is None:
        return None
    if name.startswith("read_kmer"):
        return sum("ACGT".index(b) * 4**i for i, b in enumerate(reversed(value)))
    if name in ("gc", "consensus_error"):
        return pytest.approx(value, abs=GC_ROUNDING + 1e-7)
    return value


def _export(sample, path, **kwargs):
    """The fragments file of ``sample``, and its BED."""
    kwargs = {"output_bed_path": str(path.with_suffix(".bed.gz")), **kwargs}
    _core.extract_motif.process_bam_parallel(
        str(sample.bam),
        str(sample.reference),
        max_len=1000,
        require_proper_pair=False,
        silent=True,
        output_fragments_path=str(path),
        **kwargs,
    )


def _says(path):
    """What a fragments file says of itself."""
    metadata = pq.read_metadata(path).metadata
    return {k.decode(): v.decode() for k, v in metadata.items() if k != b"ARROW:schema"}


def test_the_export_holds_the_truth_of_every_fragment(sample):
    """Every column of every row, null where the truth has none. A fragment is written from its
    read 1, so the two cases that lack it have no row."""
    export = sample.directory / "truth.fragments.parquet"
    targets = _core.Targets.read(str(sample.targets))
    settings = {"genome": "made up"}
    with pytest.raises(ValueError, match="written with the BED"):
        _export(sample, export, output_bed_path=None)
    _export(sample, export, targets=targets, fragments_settings=settings)
    assert _says(export) == {
        "genome": "made up",
        "targets_name": sample.targets.name,
        "targets_sha256": targets.sha256,
        "blacklist_sha256": "",
        "mapq": "20",
        "min_len": "65",
        "max_len": "1000",
        "skip_duplicates": "true",
        "require_proper_pair": "false",
        "read_kmer_len": "8",
        # Its cases come from two consensus callers.
        "bases_trimmed": "mixed",
        "family_source": "mixed",
        "row_group_rows": "1000000",
        "sort_key": "contigs in the BAM's order; start; read 1's place in the BAM",
    }
    got = defaultdict(list)
    for row in pq.read_table(export).to_pylist():
        got[row["chrom"], row["start"], row["end"]].append(row)
    written = [t for t in sample.truth if not t["joined"].startswith("first_")]
    assert sum(map(len, got.values())) == len(written) == len(sample.truth) - 2
    for t in written:
        want = {k: _as_exported(k, v) for k, v in t.items() if k not in NOT_IN_THE_FILE}
        row = got[t["chrom"], t["start"], t["end"]].pop()
        assert row == want, t["case"]

    # The comparison says nothing of a column that no case varies.
    names = set(want)
    alike = {k for k in names if len({repr(t[k]) for t in written} - {"None"}) < 2}
    assert alike == ALIKE

    # The contract declares these columns, in the file's order, and finds no fault with them.
    rule = next(rule for rule in CONTRACT if rule.suffix == FRAGMENTS_TABLE)
    assert [c.name for c in rule.columns] == pq.read_schema(export).names
    findings, fingerprint = check_sample("truth", sample.directory)
    assert not [f for f in findings if f.table == FRAGMENTS_TABLE]
    seen = {key.partition("::")[2] for key in fingerprint.observations}
    assert {c.name for c in rule.columns if c.vary is not Vary.NEVER} <= seen


@pytest.mark.parametrize(
    "callers, source, trimmed",
    [
        ({"marianas"}, "marianas_name", "3"),
        ({"fgbio"}, "fgbio_tags", "0"),
        ({None}, "none", "0"),
        ({"marianas", "fgbio", None}, "mixed", "mixed"),
    ],
    ids=["marianas", "fgbio", "neither", "both"],
)
def test_the_export_says_who_counted_its_families(
    callers, source, trimmed, tmp_path, caplog
):
    """The two callers count a family differently, so a file that mixes them warns."""
    cases = [c for c in CASES if (c.family[0] if c.family else None) in callers]
    export = tmp_path / "truth.fragments.parquet"
    with caplog.at_level(logging.WARNING):
        _export(make_truth_sample(tmp_path, cases), export)
    says = _says(export)
    assert (says["family_source"], says["bases_trimmed"]) == (source, trimmed)
    warned = any("two consensus callers" in said for said in caplog.messages)
    assert warned == (source == "mixed")

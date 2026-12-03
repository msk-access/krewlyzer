import logging
import re

import pandas as pd
import pysam
import pytest
from krewlyzer.cli import app
from typer.testing import CliRunner


def create_mock_bam_uxm(path):
    header = {"HD": {"VN": "1.0"}, "SQ": [{"LN": 5000, "SN": "chr1"}]}

    with pysam.AlignmentFile(str(path), "wb", header=header) as outf:
        # Read 1: Methylated (M) - XM: ZZZ (all methylated)
        a = pysam.AlignedSegment()
        a.query_name = "read_M"
        a.query_sequence = "CGATA"
        a.flag = 0
        a.reference_id = 0
        a.reference_start = 1000
        a.mapping_quality = 60
        a.cigar = ((0, 5),)
        a.set_tag("XM", "ZZZ")  # 3 CpGs methylated
        outf.write(a)

        # Read 2: Unmethylated (U) - XM: zzz
        b = pysam.AlignedSegment()
        b.query_name = "read_U"
        b.query_sequence = "CGATA"
        b.flag = 0
        b.reference_id = 0
        b.reference_start = 1000
        b.mapping_quality = 60
        b.cigar = ((0, 5),)
        b.set_tag("XM", "zzz")  # 3 CpGs unmethylated
        outf.write(b)

    pysam.sort("-o", str(path), str(path))
    pysam.index(str(path))


def test_uxm_integration(tmp_path):
    # Single BAM file (not directory)
    bam_file = tmp_path / "sample.bam"
    create_mock_bam_uxm(bam_file)

    mark_file = tmp_path / "markers.bed"
    with open(mark_file, "w") as f:
        f.write("chr1\t1000\t1005\n")

    output_dir = tmp_path / "output"

    runner = CliRunner()
    # New CLI: uxm -i <bam> -o <output_dir> -s <sample_name> -m <markers>
    result = runner.invoke(
        app,
        [
            "uxm",
            "-i",
            str(bam_file),
            "-o",
            str(output_dir),
            "-s",
            "sample",
            "-m",
            str(mark_file),
        ],
    )

    assert result.exit_code == 0, f"CLI failed: {result.output}"

    # Check output
    output_file = output_dir / "sample.UXM.tsv"
    assert output_file.exists()


def create_mock_bam_uxm_mixed(path):
    """BAM with one M, one U and one genuinely MIXED fragment.

    The mixed read has 2/4 CpGs methylated (ratio 0.50), which must be
    classified X under the Loyfer thresholds (U <= 0.25, M >= 0.75).
    """
    header = {"HD": {"VN": "1.0"}, "SQ": [{"LN": 5000, "SN": "chr1"}]}

    with pysam.AlignmentFile(str(path), "wb", header=header) as outf:
        for name, xm in [("read_M", "ZZZZ"), ("read_U", "zzzz"), ("read_X", "ZZzz")]:
            a = pysam.AlignedSegment()
            a.query_name = name
            a.query_sequence = "CGATA"
            a.flag = 0
            a.reference_id = 0
            a.reference_start = 1000
            a.mapping_quality = 60
            a.cigar = ((0, 5),)
            a.set_tag("XM", xm)
            outf.write(a)

    pysam.sort("-o", str(path), str(path))
    pysam.index(str(path))


def test_uxm_mixed_fragments_are_classified_x(tmp_path):
    """Regression: the X (mixed-methylation) class must be reachable.

    Historically both thresholds were passed as 0.5, and because the backend
    tests `ratio >= methy_threshold` first, every fragment collapsed into
    M or U -- the published X column was identically zero for every sample.
    """
    bam_file = tmp_path / "sample.bam"
    create_mock_bam_uxm_mixed(bam_file)

    mark_file = tmp_path / "markers.bed"
    with open(mark_file, "w") as f:
        f.write("chr1\t1000\t1005\n")

    output_dir = tmp_path / "output"

    runner = CliRunner()
    result = runner.invoke(
        app,
        [
            "uxm",
            "-i",
            str(bam_file),
            "-o",
            str(output_dir),
            "-s",
            "sample",
            "-m",
            str(mark_file),
        ],
    )
    assert result.exit_code == 0, f"CLI failed: {result.output}"

    output_file = output_dir / "sample.UXM.tsv"
    assert output_file.exists()

    rows = [ln.strip().split("\t") for ln in output_file.read_text().splitlines()]
    header, data = rows[0], rows[1]
    record = dict(zip(header, data))

    u, x, m = float(record["U"]), float(record["X"]), float(record["M"])

    # One fragment in each class -> each fraction is 1/3.
    assert x > 0.0, f"X class is unreachable (U={u}, X={x}, M={m})"
    assert u > 0.0 and m > 0.0, f"expected all three classes populated: {record}"
    # Output is rounded to 6 dp, so allow a little slack on the sum.
    assert abs(u + x + m - 1.0) < 1e-5, f"fractions must sum to 1: {record}"


# ---------------------------------------------------------------------------
# UXM fails instead of writing a table that counts nothing.
#
# It used to open the BAM once per marker and, when that failed (no index), write the marker's
# row as `0 0 0` plus the error as a fifth field, then exit 0. A contig spelt differently from the
# markers', a failed fetch and a BAM with no `XM` tag all gave `0 0 0` with no message, and a
# marker with no read was written `0 0 0`: a value where there is no measurement.
# ---------------------------------------------------------------------------


def _bam(path, xms, contig="chr1", index=True):
    """A sorted BAM with one 5-bp read at `contig`:1000 per entry of `xms` (None: no XM tag)."""
    header = {"HD": {"VN": "1.0"}, "SQ": [{"LN": 5000, "SN": contig}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i, xm in enumerate(xms):
            a = pysam.AlignedSegment()
            a.query_name = f"read{i}"
            a.query_sequence = "CGATA"
            a.flag = 0
            a.reference_id = 0
            a.reference_start = 1000
            a.mapping_quality = 60
            a.cigar = ((0, 5),)
            if xm is not None:
                a.set_tag("XM", xm)
            out.write(a)
    pysam.sort("-o", str(path), str(path))
    if index:
        pysam.index(str(path))
    return path


def _uxm(bam, markers, out, *extra):
    """Run `krewlyzer uxm` on `bam` over the marker lines `markers`."""
    mark = out.parent / f"{out.name}.markers.bed"
    mark.write_text(markers)
    return CliRunner().invoke(
        app,
        ["uxm", "-i", str(bam), "-o", str(out), "-s", "sample", "-m", str(mark)]
        + list(extra),
    )


def _table(out):
    return pd.read_csv(out / "sample.UXM.tsv", sep="\t")


ONE_MARKER = "chr1\t1000\t1005\n"


@pytest.mark.parametrize("fmt", ["tsv", "parquet", "both"])
def test_a_bam_with_no_index_fails_and_writes_no_table(tmp_path, caplog, fmt):
    bam = _bam(tmp_path / "s.bam", ["ZZZ", "zzz"], index=False)
    out = tmp_path / "out"
    with caplog.at_level(logging.ERROR, logger="uxm"):
        result = _uxm(bam, ONE_MARKER, out, "-F", fmt)
    assert result.exit_code == 1, result.output
    assert not list(out.glob("sample.UXM.*")), "no table may be left behind"
    # Not just "index": the test's own folder name holds that word.
    assert "has no index htslib can read" in caplog.text, caplog.text


@pytest.mark.parametrize(
    "xms", [[None, None], [0, 3]], ids=["no-xm-tag", "integer-xm-tag-from-bwa"]
)
def test_a_bam_with_no_methylation_calls_fails(tmp_path, caplog, xms):
    """bwa and bowtie2 write `XM:i`, a mismatch count; Bismark's calls are an `XM:Z` string."""
    bam = _bam(tmp_path / "s.bam", xms)
    out = tmp_path / "out"
    with caplog.at_level(logging.ERROR, logger="uxm"):
        result = _uxm(bam, ONE_MARKER, out)
    assert result.exit_code == 1, result.output
    assert not list(out.glob("sample.UXM.*"))
    assert (
        "2 reads over the markers and none carries a Bismark methylation call string "
        "(an XM:Z tag)" in caplog.text
    ), caplog.text


def test_a_bam_named_without_chr_reads_chr_markers(tmp_path):
    """`chr1` markers over a `1`-named BAM: the repo's one contig rule (`contigs::norm_chrom`)."""
    chr_named = _bam(tmp_path / "chr.bam", ["ZZZ", "zzz"], contig="chr1")
    bare = _bam(tmp_path / "bare.bam", ["ZZZ", "zzz"], contig="1")
    assert _uxm(chr_named, ONE_MARKER, tmp_path / "a").exit_code == 0
    assert _uxm(bare, ONE_MARKER, tmp_path / "b").exit_code == 0
    pd.testing.assert_frame_equal(_table(tmp_path / "a"), _table(tmp_path / "b"))
    assert _table(tmp_path / "b")["total"].tolist() == [2]


def test_a_marker_with_no_read_is_empty_not_zero(tmp_path):
    bam = _bam(tmp_path / "s.bam", ["ZZZ", "zzz"])
    out = tmp_path / "out"
    result = _uxm(bam, ONE_MARKER + "chr1\t3000\t3005\n", out)
    assert result.exit_code == 0, result.output
    table = _table(out)
    assert list(table.columns) == ["region", "total", "U", "X", "M"]
    covered, uncovered = table.iloc[0], table.iloc[1]
    assert (covered["total"], covered["U"], covered["X"], covered["M"]) == (
        2,
        0.5,
        0.0,
        0.5,
    )
    assert uncovered["region"] == "chr1:3000-3005"
    assert uncovered["total"] == 0
    assert uncovered[["U", "X", "M"]].isna().all(), dict(uncovered)


def test_uxm_writes_its_shares_at_the_decimals_the_gate_assumes(tmp_path):
    """`validate-output` lets U + X + M miss 1 by the rounding of `UXM_SHARE_DECIMALS` decimals,
    so that must be what UXM writes. The raw `-F tsv` text: pandas rewrites `both` and
    `--compress`, dropping trailing zeros and writing `NaN` as an empty cell."""
    from krewlyzer.validate.checks import UXM_SHARE_DECIMALS

    bam = _bam(tmp_path / "s.bam", ["ZZZ", "zzz", "Zzz"])  # one M, one U, one X
    out = tmp_path / "out"
    result = _uxm(bam, ONE_MARKER + "chr1\t3000\t3005\n", out)
    assert result.exit_code == 0, result.output
    rows = [r.split("\t") for r in (out / "sample.UXM.tsv").read_text().splitlines()]
    assert rows[0] == ["region", "total", "U", "X", "M"]
    assert rows[1][1] == "3", rows[1]
    covered, uncovered = rows[1][2:], rows[2][2:]
    share = re.compile(rf"\d\.\d{{{UXM_SHARE_DECIMALS}}}")
    assert all(share.fullmatch(cell) for cell in covered), covered
    assert uncovered == ["NaN"] * 3, uncovered


def test_two_bams_give_two_tables(tmp_path):
    """Invariant 1: a different BAM gives a different table.

    A guard, not a regression test: classification over an indexed BAM with `XM` tags already
    varied before UXM learned to fail. Here so a fix that fails too eagerly, or a constant table,
    cannot pass.
    """
    mixed = _bam(tmp_path / "mixed.bam", ["ZZZ", "zzz"])
    methylated = _bam(tmp_path / "methylated.bam", ["ZZZ", "ZZZ", "ZZZ"])
    assert _uxm(mixed, ONE_MARKER, tmp_path / "a").exit_code == 0
    assert _uxm(methylated, ONE_MARKER, tmp_path / "b").exit_code == 0
    a, b = _table(tmp_path / "a").iloc[0], _table(tmp_path / "b").iloc[0]
    assert (a["total"], a["U"], a["M"]) == (2, 0.5, 0.5)
    assert (b["total"], b["U"], b["M"]) == (3, 0.0, 1.0)


def _read(name, start, xm, flag=0, mapq=60, length=50, mate=None):
    """A `length`-bp read at chr1:`start`; `xm` maps offsets in the read to `Z`/`z` calls."""
    a = pysam.AlignedSegment()
    a.query_name = name
    a.query_sequence = "A" * length
    a.flag = flag
    a.reference_id = 0
    a.reference_start = start
    a.mapping_quality = mapq
    a.cigar = ((0, length),)
    if mate is not None:
        a.next_reference_id = 0
        a.next_reference_start = mate
        a.template_length = (
            mate + length - start if mate >= start else -(start + length - mate)
        )
    calls = ["."] * length
    for offset, call in xm.items():
        calls[offset] = call
    a.set_tag("XM", "".join(calls))
    return a


def _calls(*calls):
    """`Z`/`z` calls ten bases apart from offset 5, inside a 50-bp read."""
    return {5 + 10 * i: c for i, c in enumerate(calls)}


#: One marker per claim of uxm.md's "What krewlyzer counts" and "Classification": its reads,
#: and the (total, U, X, M) the page says UXM writes for them.
_PAGE_CASES = {
    "both mates of a proper pair count": (
        1000,
        [
            _read("pair", 1000, _calls(*"zzzz"), flag=99, mate=1010),
            _read("pair", 1010, _calls(*"zzzz"), flag=147, mate=1000),
        ],
        (2, 1.0, 0.0, 0.0),
    ),
    "calls outside the marker count": (
        2000,
        # Read 1950-2020 over marker 2000-2050: four Z before the marker, one z inside it.
        [
            _read(
                "outside", 1950, {5: "Z", 15: "Z", 25: "Z", 35: "Z", 55: "z"}, length=70
            )
        ],
        (1, 0.0, 0.0, 1.0),
    ),
    "one call is enough": (3000, [_read("one", 3000, _calls("z"))], (1, 1.0, 0.0, 0.0)),
    "a QC-fail read is kept": (
        4000,
        [_read("qcfail", 4000, _calls(*"zzzz"), flag=0x200)],
        (1, 1.0, 0.0, 0.0),
    ),
    "a pair that is not proper is kept": (
        5000,
        [_read("improper", 5000, _calls(*"zzzz"), flag=97, mate=15000)],
        (1, 1.0, 0.0, 0.0),
    ),
    "mapping quality 20 is kept, 19 is not": (
        6000,
        [
            _read("mapq19", 6000, _calls(*"ZZZZ"), mapq=19),
            _read("mapq20", 6000, _calls(*"zzzz"), mapq=20),
        ],
        (1, 1.0, 0.0, 0.0),
    ),
    "duplicate, unmapped, secondary and supplementary reads are skipped": (
        7000,
        [
            _read("kept", 7000, _calls(*"zzzz")),
            _read("dup", 7000, _calls(*"ZZZZ"), flag=0x400),
            # Placed, at mapq 60: only its unmapped flag can drop it.
            _read("unmapped", 7000, _calls(*"ZZZZ"), flag=0x4),
            _read("secondary", 7000, _calls(*"ZZZZ"), flag=0x100),
            _read("supplementary", 7000, _calls(*"ZZZZ"), flag=0x800),
        ],
        (1, 1.0, 0.0, 0.0),
    ),
    "75% methylated is M": (
        9000,
        [_read("m", 9000, _calls(*"ZZZz"))],
        (1, 0.0, 0.0, 1.0),
    ),
    "25% methylated is U": (
        10000,
        [_read("u", 10000, _calls(*"Zzzz"))],
        (1, 1.0, 0.0, 0.0),
    ),
    "50% methylated is X": (
        11000,
        [_read("x", 11000, _calls(*"ZZzz"))],
        (1, 0.0, 1.0, 0.0),
    ),
}


def test_uxm_counts_what_its_page_says(tmp_path):
    """Each claim of `docs/features/methylation/uxm.md`'s "What krewlyzer counts" and
    "Classification", on its own marker.

    UXM classifies reads, not fragments, by every call in `XM` (msk-access/krewlyzer#119). The
    page says so and says which reads are kept; this holds the code to the page, so a change to
    either fails here until the other follows.
    """
    path = tmp_path / "s.bam"
    header = {"HD": {"VN": "1.0"}, "SQ": [{"LN": 20000, "SN": "chr1"}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for _, reads, _ in _PAGE_CASES.values():
            for read in reads:
                out.write(read)
    pysam.sort("-o", str(path), str(path))
    pysam.index(str(path))
    markers = "".join(f"chr1\t{s}\t{s + 50}\n" for s, _, _ in _PAGE_CASES.values())

    result = _uxm(path, markers, tmp_path / "out", "-F", "tsv")
    assert result.exit_code == 0, result.output
    rows = _table(tmp_path / "out").set_index("region")
    found = {
        case: tuple(rows.loc[f"chr1:{s}-{s + 50}", ["total", "U", "X", "M"]])
        for case, (s, _, _) in _PAGE_CASES.items()
    }
    wrong = {
        case: f"page says {expected}, UXM wrote {found[case]}"
        for case, (_, _, expected) in _PAGE_CASES.items()
        if found[case] != expected
    }
    assert not wrong, (
        "UXM no longer counts what uxm.md's 'What krewlyzer counts' and 'Classification' "
        "say (#119); "
        f"change the page with the code: {wrong}"
    )

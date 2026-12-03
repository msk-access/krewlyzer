"""A table that cannot be read, or written in full, is named.

pandas, gzip and zlib say what is wrong with the bytes ("CRC check failed",
"No columns to parse from file") and never which file holds them. A run that
reads a table per feature per sample then stopped with an error that gave no
way to find the damaged file.

Each damaged file below is built by hand, so it fails the same way whatever
zlib compressed it. The exception types are what each reader raised before the
fix, and must not change: callers catch by type (an empty table is
``EmptyDataError``, damaged gzip an ``OSError``).
"""

import gzip
import logging
import os
import re
import struct
import zlib

import pandas as pd
import pytest

from krewlyzer.core import motif_processor
from krewlyzer.core.motif_processor import write_end_motif_1mer
from krewlyzer.core.output_utils import read_exact_table, read_table

TABLE = ("gene\tdepth\n" + "".join(f"G{i}\t{i}\n" for i in range(5000))).encode()

#: ID1 ID2, deflate, no flags, no mtime, no extra flags, OS unknown (RFC 1952 section 2.3).
GZIP_HEADER = b"\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\xff"


def _bad_crc() -> bytes:
    """Every row intact, but the CRC32 in the trailer does not match them."""
    blob = bytearray(gzip.compress(TABLE))
    blob[-8] ^= 0xFF  # the first byte of the 8-byte trailer is the CRC32's
    return bytes(blob)


def _bad_deflate() -> bytes:
    """The header line in a stored block, then a block of the reserved type 3.

    zlib decodes the first block and then rejects the second as an invalid block
    type: damage part-way through the data, the way a flipped bit shows up.
    """
    head = b"gene\tdepth\n"
    stored = b"\x00" + struct.pack("<HH", len(head), 0xFFFF ^ len(head)) + head
    return GZIP_HEADER + stored + b"\x07"  # BFINAL=1, BTYPE=11


def _truncated() -> bytes:
    """Cut short, as a full disk or a killed run leaves it."""
    blob = gzip.compress(TABLE)
    return blob[: len(blob) // 2]


def _not_utf8() -> bytes:
    """A name written in Latin-1: 0xE9 is 'é' there and not valid UTF-8."""
    return gzip.compress(b"gene\tdepth\nG\xe9ne\t1\n")


def _footer_after_empty_member() -> bytes:
    """A krewlyzer <= 0.8.3 file whose table is empty: the recovery finds nothing to read."""
    return gzip.compress(b"") + b"# c_fraction\t0.358953\n"


DAMAGE = {
    "bad_crc": (_bad_crc, gzip.BadGzipFile),
    "bad_deflate": (_bad_deflate, zlib.error),
    "zero_byte": (lambda: b"", pd.errors.EmptyDataError),
    "truncated": (_truncated, EOFError),
    "not_utf8": (_not_utf8, UnicodeDecodeError),
    "footer_after_empty_member": (_footer_after_empty_member, pd.errors.EmptyDataError),
}

CASES = [
    pytest.param(reader, damage, id=f"{reader.__name__}-{damage}")
    for reader in (read_table, read_exact_table)
    for damage in DAMAGE
    # read_table's truncated-gzip check raises its own error, already naming the file
    # (test_read_table_refuses_a_truncated_gzip covers what it chains to).
    if (reader, damage) != (read_table, "truncated")
    # Only read_table recovers a <= 0.8.3 file; read_exact_table reads it as damaged gzip.
    and (reader, damage) != (read_exact_table, "footer_after_empty_member")
]


@pytest.mark.parametrize("reader, damage", CASES)
def test_a_tsv_gz_that_cannot_be_read_is_named(tmp_path, reader, damage):
    build, expected = DAMAGE[damage]
    path = tmp_path / "S.FSC.gene.tsv.gz"
    path.write_bytes(build())

    with pytest.raises(expected) as raised:
        reader(path)

    error = raised.value
    assert (
        type(error) is expected
    ), "callers catch by type: not a subclass, not a wrapper"
    assert str(error).count(path.name) == 1
    # pandas' own error is kept as the cause, and what it said is still said.
    assert type(error.__cause__) is expected
    assert str(error.__cause__) in str(error)


@pytest.mark.parametrize("reader", [read_table, read_exact_table])
def test_an_empty_plain_tsv_is_named_too(tmp_path, reader):
    """The same holds without gzip: a zero-byte .tsv names itself."""
    path = tmp_path / "S.FSC.gene.tsv"
    path.write_bytes(b"")

    with pytest.raises(pd.errors.EmptyDataError) as raised:
        reader(path)

    assert type(raised.value) is pd.errors.EmptyDataError
    assert str(raised.value).count(path.name) == 1


def test_an_error_that_already_names_the_file_is_not_named_again(tmp_path):
    """read_table's truncated-gzip error names the file itself: it passes through as raised."""
    path = tmp_path / "S.FSC.gene.tsv.gz"
    path.write_bytes(_truncated())

    with pytest.raises(EOFError) as raised:
        read_table(path)

    assert str(raised.value).count(path.name) == 1
    # Raised as it was, not re-raised from itself: pandas' EOFError is still its context.
    assert raised.value.__cause__ is None


ROOT = hasattr(os, "geteuid") and os.geteuid() == 0
COUNTS = {"AAAA": 10, "CCCC": 20, "GGGG": 10, "TTTT": 10}


@pytest.fixture
def footer_cannot_be_appended(monkeypatch):
    """The table is written, then made read-only, so only the footer's append fails."""
    real_write_table = motif_processor.write_table

    def write_then_lock(df, base, **kwargs):
        real_write_table(df, base, **kwargs)
        for written in base.parent.glob(base.name + ".*"):
            written.chmod(0o444)

    monkeypatch.setattr(motif_processor, "write_table", write_then_lock)


@pytest.mark.skipif(ROOT, reason="root can append to a read-only file")
def test_the_1mer_writer_stops_when_it_cannot_append_a_compressed_footer(
    tmp_path, footer_cannot_be_appended
):
    """Under --compress the footer is a second gzip member, so a failed append stops the write.

    A write that fails part-way leaves a partial member after the table, which
    read_table refuses as damaged. The writer cannot tell how much reached the
    disk, so it raises, naming the table; it used to log at DEBUG and go on.
    """
    table = tmp_path / "S.EndMotif1mer.tsv.gz"

    with pytest.raises(OSError, match=re.escape(table.name)) as raised:
        write_end_motif_1mer(
            COUNTS,
            tmp_path / "S.EndMotif1mer",
            sample_name="S",
            output_format="tsv",
            compress=True,
        )
    assert isinstance(raised.value.__cause__, PermissionError)


@pytest.mark.skipif(ROOT, reason="root can append to a read-only file")
def test_the_1mer_writer_warns_when_it_cannot_append_a_plain_footer(
    tmp_path, footer_cannot_be_appended, caplog
):
    """A plain .tsv whose footer is cut short still reads, so the run goes on, warned.

    The '#' lines are comments to every reader, and nothing reads the metrics
    from them: callers take the returned dict. Stopping the run here would cost
    every table after this one for a footer no one reads.
    """
    table = tmp_path / "S.EndMotif1mer.tsv"

    with caplog.at_level(logging.WARNING):
        metrics = write_end_motif_1mer(
            COUNTS,
            tmp_path / "S.EndMotif1mer",
            sample_name="S",
            output_format="tsv",
            compress=False,
        )

    warned = [r for r in caplog.records if r.levelno == logging.WARNING]
    assert len(warned) == 1 and table.name in warned[0].getMessage()
    assert metrics["c_fraction"] == pytest.approx(0.4)
    assert len(read_exact_table(table)) == 4

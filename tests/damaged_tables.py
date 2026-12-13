"""One corruption for every test of a table its reader cannot read, whichever route reads it, and
one for a table it reads and cannot use, having no rows.

The damage leaves the file in place, with the start a reader sniffs intact, so only a reader that
reads the whole file finds it: the failure a reader that skips or stops early let through.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

#: Binary bytes after a gzip member: a second member whose header is wrong.
GZIP_DAMAGE = b"\x1f\x8b\x08\x00\xde\xad\xbe\xef\x00\xff" * 4

#: A last line that is not text.
TEXT_DAMAGE = b"\xff\xfe\xfa\tnot\ttext\n"


def damage(path: Path) -> None:
    """Leave ``path`` in place, and unreadable by a reader that reads it whole.

    A gzip gets binary bytes after its member. A plain TSV keeps its header and rows, and gets a
    last line that is not text. A Parquet keeps its footer, so its schema reads and the names
    screen (`names_reason`) passes it, and loses the header of its last column's first data page.
    """
    if path.name.endswith(".gz"):
        with open(path, "ab") as handle:
            handle.write(GZIP_DAMAGE)
        return
    if path.suffix == ".tsv":
        with open(path, "ab") as handle:
            handle.write(TEXT_DAMAGE)
        return
    import pyarrow.parquet as pq

    row_group = pq.ParquetFile(path).metadata.row_group(0)
    offset = row_group.column(row_group.num_columns - 1).data_page_offset
    data = bytearray(path.read_bytes())
    data[offset : offset + 8] = b"\xff" * 8
    path.write_bytes(bytes(data))


def header_only(path: Path) -> None:
    """Keep the Parquet table's columns and none of its rows."""
    pd.read_parquet(path).iloc[:0].to_parquet(path, index=False)

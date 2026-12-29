"""
Shared output utilities for Krewlyzer Python modules.

Provides two boilerplate-free I/O helpers used by all Python feature writers:

- ``write_table``:  Write a DataFrame to TSV and/or Parquet based on
  ``--output-format`` and ``--compress`` flags. Replaces all ``df.to_csv()``
  call sites in FSR, FSC, region entropy, and metadata writers.

- ``read_table``:  Parquet-first reader that falls back to plain TSV or
  gzip-compressed TSV. Replaces ``pd.read_csv(path, sep="\\t")`` everywhere a
  file may now be in any of the three formats.

Design principles
-----------------
* Single responsibility — each helper does one thing well.
* No hidden state — all behaviour is controlled by explicit arguments.
* Logging at DEBUG level for every write/read so operators can trace I/O.
* Graceful degradation — ``read_table`` returns ``None`` (not an exception)
  when no candidate exists; callers can then decide what to do.
"""

from __future__ import annotations

import contextlib
import gzip
import io
import zlib
import logging
from pathlib import Path
from typing import Iterator, List, Optional, Sequence, TYPE_CHECKING

if TYPE_CHECKING:
    import pandas as pd

logger = logging.getLogger("krewlyzer.core.output_utils")

#: Columns that name something -- a chromosome, gene, region, tissue, sample -- and are never a
#: quantity. Both readers below return a TSV's as text, whatever their values look like, and
#: refuse a Parquet that stores them as numbers; every writer stores them as text.
#:
#: pandas types a column by its contents, so a name that looks like a number came back as one: a
#: gene called `01017` as 1017, and a chromosome column of `1`..`22` as int64 beside a string
#: wherever an X row was present. Its C parser also infers per chunk of rows, so a long table with
#: numbered chromosomes in one chunk and `X` in the next came back as a mix of int and str, which
#: pyarrow refuses to write. By name, not by table: the same column is a label in every table
#: that has it. Flags such as `is_e1` are not labels; the output contract declares them numeric.
#: `strand`, `region_type` and `joined` are categories rather than names, listed so they are stored
#: as text.
LABEL_COLUMNS = frozenset(
    {
        "arm",
        "base",
        "chrom",
        "Chrom",
        "gene",
        "group_id",
        "joined",
        "label",
        "Motif",
        "name",
        "region",
        "region_id",
        "region_name",
        "region_type",
        "Sample",
        "sample_id",
        "strand",
        "tissue",
    }
)


class NamesStoredAsNumbersError(ValueError):
    """A name column holds a value that is not text.

    Raised where a table is written (a krewlyzer bug) and where an older Parquet is read (a file
    to regenerate); each says which, and what to do.
    """


def number_names(frame: "pd.DataFrame") -> "list[tuple[str, str]]":
    """``(column, kind)`` for each name column in *frame* that holds something other than text.

    *kind* is pandas' inferred kind (``"integer"``, ``"floating"``, ``"mixed-integer"`` ...). The
    rule, in this order:

    1. A column with no values passes: nothing in it can be wrong.
    2. A categorical is judged by its categories.
    3. Otherwise every value must be a ``str``.

    The order matters. pandas calls an all-NaN float column "floating" and an all-NA ``Int64``
    column "integer", even with nothing left after ``dropna``.
    """
    import pandas as pd  # local import, as elsewhere in this module

    found = []
    for column in frame.columns:
        if column not in LABEL_COLUMNS:
            continue
        values = frame[column].dropna()
        if values.empty:
            continue
        if isinstance(frame[column].dtype, pd.CategoricalDtype):
            values = pd.Series(frame[column].cat.categories)
        kind = pd.api.types.infer_dtype(values, skipna=True)
        if kind != "string":
            found.append((column, kind))
    return found


def require_text_names(frame: "pd.DataFrame", *, table: str) -> None:
    """Stop a write whose name column holds numbers.

    Every reader returns names as text, so a number here means a table reached the writer
    without them: a krewlyzer bug, and one that would store `01017` as 1017 for good.
    """
    found = number_names(frame)
    if found:
        column, kind = found[0]
        raise NamesStoredAsNumbersError(
            f"{table}: name column '{column}' holds {kind} values, not text. A name read as a "
            "number loses its leading zeros (01017 becomes 1017). Report this as a krewlyzer "
            "bug: the table was read without read_table or read_exact_table."
        )


#: What to do about a sample's table that stores names as numbers.
REGENERATE_SAMPLE = (
    "Regenerate it: re-run run-all for this sample with this version of krewlyzer."
)
#: What to do about a PON that stores names as numbers: a PON is made by `build-pon`, not run-all.
REBUILD_PON = "Rebuild it with `build-pon` using this version of krewlyzer."


def number_column_reason(column: str, kind: str) -> str:
    """Why a table whose name column *column* is stored as numbers (*kind*) cannot be used.

    The one wording: the readers' refusal, `validate-output`'s `WRONG_KIND` and the PON donor
    screen all say this, followed by their remedy.
    """
    return (
        f"name column '{column}' is stored as numbers ({kind}). An older krewlyzer wrote names "
        "that way, and any leading zero is lost (01017 was stored as 1017)."
    )


def number_names_reason(frame: "pd.DataFrame") -> Optional[str]:
    """Why *frame* cannot be used as read, when a name column in it is stored as numbers."""
    found = number_names(frame)
    return number_column_reason(*found[0]) if found else None


def refuse_number_names(
    frame: "pd.DataFrame", path: Path, remedy: str
) -> "pd.DataFrame":
    """*frame*, read from the Parquet at *path*, unless a name column in it is stored as numbers.

    An older krewlyzer wrote a numeric-looking name to Parquet as a number, and lost any leading
    zero doing it. Converting it back would key `01017` as `1017`, so the table is refused, with
    *remedy*: `REGENERATE_SAMPLE` for a sample's table, `REBUILD_PON` for a PON. Required, so no
    reader inherits a remedy meant for another kind of file.
    """
    reason = number_names_reason(frame)
    if reason:
        raise NamesStoredAsNumbersError(f"{path.name}: {reason} {remedy}")
    return frame


def read_failure(path: Path, exc: Exception) -> str:
    """What to say about the table at *path* when reading it raised *exc*.

    A refusal of names stored as numbers keeps its own message, which says what to do. Any other
    failure (a zero-byte or truncated file) is named with the file and the error, so a report or
    a PON build can list the table instead of stopping with a traceback that names no file.
    """
    if isinstance(exc, NamesStoredAsNumbersError):
        return str(exc)
    return f"{path.name}: cannot be read ({type(exc).__name__}: {exc})"


def arrow_type_is_text(arrow_type) -> bool:
    """Whether a Parquet column of this Arrow type stores text: string, or a dictionary of it."""
    import pyarrow as pa

    if pa.types.is_dictionary(arrow_type):
        arrow_type = arrow_type.value_type
    return pa.types.is_string(arrow_type) or pa.types.is_large_string(arrow_type)


def write_parquet(frame: "pd.DataFrame", path: Path) -> None:
    """Write *frame* to exactly *path*, its name columns stored as text.

    Stops with :class:`NamesStoredAsNumbersError` when a name column holds numbers. A name
    column with no values is stored as ``string``: pyarrow would store it as ``null``, or as the
    numeric type pandas gave it, and a reader would then see a number column. It goes in as
    plain ``None`` first, so the file's pandas metadata does not record a nullable type
    (``Int64``, ``boolean``, ``Float64``, Arrow ``null``) that the stored text contradicts: every
    reader fails on that mismatch. The caller's frame is not changed.
    """
    import pandas as pd  # local import, as elsewhere in this module
    import pyarrow as pa
    import pyarrow.parquet as pq

    require_text_names(frame, table=path.name)
    logger.debug(
        "write_parquet: writing Parquet (%d rows \u00d7 %d cols) \u2192 %s",
        len(frame),
        len(frame.columns),
        path,
    )
    empty = [c for c in frame.columns if c in LABEL_COLUMNS and frame[c].isna().all()]
    if empty:
        frame = frame.assign(
            **{c: pd.Series(None, index=frame.index, dtype=object) for c in empty}
        )
    table = pa.Table.from_pandas(frame, preserve_index=False)
    for i, field in enumerate(table.schema):
        if field.name in LABEL_COLUMNS and not arrow_type_is_text(field.type):
            # Only a column with no values gets here; require_text_names refused the rest.
            table = table.set_column(
                i, pa.field(field.name, pa.string()), table.column(i).cast(pa.string())
            )
    pq.write_table(table, path)
    logger.info("write_parquet: wrote %s", path.name)


def _read_csv(source, **csv_kwargs) -> "pd.DataFrame":
    """``pd.read_csv(source(), **csv_kwargs)`` with every name column read as text, as written.

    *source* returns what to read, afresh on each call: the header is read first. Two things are
    added unless the caller passes its own:

    * ``dtype``: every name column is ``str``, so `01017` is not read as 1017. A caller's own
      dtype map is merged over it.
    * ``na_values``: pandas reads `NA`, `None`, `null`, `nan` and the rest of its default list
      as missing, which turned a gene or TF of that name into a missing value. In a name column
      only an empty field is missing; every other column keeps pandas' default list. A caller's
      own ``na_values`` or ``keep_default_na`` is used as given.
    """
    import pandas as pd  # local import, as elsewhere in this module

    # pandas' default missing-value spellings, the list in `read_csv`'s documentation.
    from pandas._libs.parsers import STR_NA_VALUES

    dtype = csv_kwargs.get("dtype")
    if dtype is None or isinstance(dtype, dict):
        csv_kwargs["dtype"] = {**{c: str for c in LABEL_COLUMNS}, **(dtype or {})}
    if "na_values" not in csv_kwargs and "keep_default_na" not in csv_kwargs:
        header = pd.read_csv(source(), **{**csv_kwargs, "nrows": 0}).columns
        csv_kwargs["keep_default_na"] = False
        csv_kwargs["na_values"] = {
            c: [""] if c in LABEL_COLUMNS else sorted(STR_NA_VALUES) for c in header
        }
    return pd.read_csv(source(), **csv_kwargs)


# ---------------------------------------------------------------------------
# Writer
# ---------------------------------------------------------------------------


def write_table(
    df: "pd.DataFrame",
    output_path: Path,
    output_format: str = "tsv",
    compress: bool = False,
    float_format: str | None = None,
) -> None:
    """Write *df* to TSV and/or Parquet based on *output_format*.

    Parameters
    ----------
    df:
        DataFrame to persist.
    output_path:
        Base path **without** a trailing extension, e.g.
        ``Path("out/sample.FSR")``.  The correct extension(s) are appended
        automatically:

        * ``tsv``     → ``{output_path}.tsv``  (or ``.tsv.gz`` with *compress*)
        * ``parquet`` → ``{output_path}.parquet``
        * ``both``    → both of the above

    output_format:
        One of ``"tsv"``, ``"parquet"``, or ``"both"``.  Any other value
        is treated as ``"tsv"`` with a warning.
    compress:
        When *True* and TSV is being written, compress with gzip
        (``.tsv.gz``).  Has no effect on Parquet output.
    float_format:
        Optional ``printf``-style format string for floating-point columns
        (e.g. ``"%.6f"``).  Forwarded to ``DataFrame.to_csv``.

    Raises
    ------
    ValueError
        If *output_format* is not one of the recognised values (after warning
        it will fall back to ``"tsv"``, so this is only raised when the caller
        explicitly wants strict validation — currently unused).
    NamesStoredAsNumbersError
        If a column in :data:`LABEL_COLUMNS` holds numbers. Nothing is written.
    IOError
        If the underlying file-system write fails.

    Examples
    --------
    >>> write_table(df, Path("out/sample.FSR"), output_format="both", compress=False)
    # → writes out/sample.FSR.tsv  and  out/sample.FSR.parquet
    >>> write_table(df, Path("out/sample.FSR"), output_format="tsv", compress=True)
    # → writes out/sample.FSR.tsv.gz
    """

    if output_format not in ("tsv", "parquet", "both"):
        logger.warning(
            "write_table: unknown output_format %r — defaulting to 'tsv'", output_format
        )
        output_format = "tsv"
    # Normalize base path: strip any existing known extension so callers that pass
    # 'sample.FSC.tsv' (legacy) and callers that pass 'sample.EndMotif' (no extension)
    # both work correctly.
    # IMPORTANT: do NOT use .with_suffix('') — Python's with_suffix() replaces only the
    # last dot-segment, so 'sample.EndMotif'.with_suffix('') gives 'sample' (treats
    # 'EndMotif' as an extension). Instead, strip only well-known format extensions.
    _name = output_path.name
    for _known in (".tsv.gz", ".tsv", ".parquet"):
        if _name.endswith(_known):
            _name = _name[: -len(_known)]
            break
    _base = output_path.parent / _name
    # Before any format is written, so a refused table leaves no file behind.
    require_text_names(df, table=_base.name)

    if output_format in ("tsv", "both"):
        ext = ".tsv.gz" if compress else ".tsv"
        tsv_path = _base.parent / (_base.name + ext)
        logger.debug(
            "write_table: writing TSV (%d rows \u00d7 %d cols) \u2192 %s",
            len(df),
            len(df.columns),
            tsv_path,
        )
        df.to_csv(
            tsv_path,
            sep="\t",
            index=False,
            float_format=float_format,
            compression="gzip" if compress else None,
        )
        logger.info("write_table: wrote %s", tsv_path.name)

    if output_format in ("parquet", "both"):
        write_parquet(df, _base.parent / (_base.name + ".parquet"))


def cleanup_intermediate_tsv(
    tsv_path: Path,
    output_format: str,
    compress: bool,
) -> None:
    """Remove the raw ``.tsv`` left by Rust after ``write_table()`` produced the target format.

    Call this **after** ``write_table()`` whenever the source was a Rust-produced
    ``.tsv`` that has been re-written as ``.tsv.gz`` and/or ``.parquet``.

    Deletes *tsv_path* when:

    - ``output_format == "parquet"`` — only ``.parquet`` was written.
    - ``compress is True`` — ``.tsv.gz`` replaces the original ``.tsv``.

    Does **not** delete when ``output_format`` is ``"tsv"`` or ``"both"`` and
    ``compress`` is ``False``, because the ``.tsv`` *is* the desired output.

    Args:
        tsv_path: Path to the intermediate ``.tsv`` file.
        output_format: ``"tsv"``, ``"parquet"``, or ``"both"``.
        compress: Whether gzip compression was applied.
    """
    if not tsv_path.exists():
        return
    if output_format == "parquet" or compress:
        tsv_path.unlink()
        logger.debug("Cleaned up intermediate TSV: %s", tsv_path.name)


def convert_rust_tsv(tsv_path: Path, *, output_format: str, compress: bool) -> None:
    """Rewrite a table Rust wrote as ``.tsv`` into exactly this run's formats.

    Reads that exact file (`read_exact_table`, never a sibling an earlier run left), writes it
    with `write_table`, then removes the raw ``.tsv`` unless it *is* an output
    (`cleanup_intermediate_tsv`). Leaving it put a second format in the folder, which
    `validate-output` reads as a later run's (``FORMAT.MIXED``). Raises `FileNotFoundError` when
    Rust wrote nothing: a stage that converted no table did not run.
    """
    if output_format == "tsv" and not compress:
        if not tsv_path.exists():
            raise FileNotFoundError(f"{tsv_path.name} was not written")
        return  # the raw TSV is the output
    df = read_exact_table(tsv_path)
    if df is None:
        raise FileNotFoundError(f"{tsv_path.name} was not written")
    write_table(
        df, tsv_path.with_suffix(""), output_format=output_format, compress=compress
    )
    cleanup_intermediate_tsv(tsv_path, output_format, compress)


# ---------------------------------------------------------------------------
# Reader
# ---------------------------------------------------------------------------


def _read_gzip_member_prefix(path: Path) -> "str | None":
    """Decompress the FIRST gzip member of ``path``, when only a '#' footer follows it.

    krewlyzer <= 0.8.3 appended the EndMotif1mer metadata footer as plain text
    to an already-gzipped file, yielding ``<gzip member><raw text>``. Both
    :func:`gzip.decompress` and pandas reject that with ``BadGzipFile``. zlib
    stops at the member boundary and exposes the remainder as ``unused_data``,
    so the table itself is fully recoverable.

    That is the only file this recovers. zlib also hands back whatever it
    decompressed from a stream that simply stops, so two checks keep a damaged
    file from passing as a legacy one:

    * The first member must be complete (``eof``: zlib has read its trailer and
      checked the CRC32 and length), or this raises ``EOFError``. The file was
      cut short, by a full disk or a killed run, and any rows it gives back are
      some of the table, not the table.
    * Every line after the member must start with ``'#'``, or this raises
      ``BadGzipFile``. 0.8.3 appended nothing but '#' lines, and ``read_table``
      skips such lines anyway (``comment='#'``). Anything else (a second member
      cut short, a row appended as text) is more of the table, and skipping it
      would return part of the table as if it were all of it.

    Both errors name ``path``. This runs while ``read_table`` is handling
    pandas' error, so that error stays attached as their ``__context__``.

    Returns the decoded text of the first member, or ``None``, in which case
    ``read_table`` raises pandas' error, naming the file, when ``path`` is not
    gzip at all, zlib rejects its data (a bad CRC), or nothing follows the
    member: that file is not a 0.8.3 one, and pandas failed on it for another
    reason.
    """
    raw = path.read_bytes()
    if not raw.startswith(b"\x1f\x8b"):
        return None
    dco = zlib.decompressobj(16 + zlib.MAX_WBITS)
    try:
        data = dco.decompress(raw) + dco.flush()
    except zlib.error:
        return None
    if not dco.eof:
        raise EOFError(
            f"{path}: the gzip stream ends before the end of its first member; "
            "the file is truncated"
        )
    trailing = dco.unused_data
    if not trailing:
        return None
    if not all(line.startswith(b"#") for line in trailing.splitlines()):
        raise gzip.BadGzipFile(
            f"{path}: the {len(trailing)} bytes after the first gzip member are "
            "not a '#' metadata footer"
        )
    return data.decode("utf-8", errors="replace")


#: What a failed read of a table raises: pandas' own errors (``EmptyDataError``,
#: ``ParserError`` and ``UnicodeDecodeError`` are ``ValueError``) and those of
#: the gzip and zlib layers under it (``BadGzipFile`` is an ``OSError``).
_READ_ERRORS = (OSError, EOFError, ValueError, zlib.error)


@contextlib.contextmanager
def _naming_the_file(path: Path) -> Iterator[None]:
    """Re-raise a failed read of ``path`` as the same type, saying which file it was.

    pandas, gzip and zlib say what is wrong with the bytes (``CRC check
    failed``, ``No columns to parse from file``) and never which file holds
    them, so a run reading a table per feature, or a PON build reading
    hundreds, stopped without saying which one was damaged.

    The type is kept because callers catch by it: an empty table is
    ``EmptyDataError``, damaged gzip an ``OSError``. The original is the new
    error's ``__cause__``, and its message is kept beside the file's name. An error
    that already names the file (the operating system's, or the truncated-gzip
    one ``_read_gzip_member_prefix`` raises) passes through unchanged.
    """
    try:
        yield
    except _READ_ERRORS as exc:
        if path.name in str(exc):
            raise
        if isinstance(exc, UnicodeDecodeError):
            # Its constructor takes the bytes and the span, not a message.
            raise UnicodeDecodeError(
                exc.encoding,
                exc.object,
                exc.start,
                exc.end,
                f"{exc.reason} in {path.name}",
            ) from exc
        raise type(exc)(f"{path.name}: {exc}") from exc


TABLE_EXTENSIONS = (".tsv", ".tsv.gz", ".parquet")


def table_extensions(*, output_format: str, compress: bool) -> List[str]:
    """The extensions a run of this format writes, Parquet first: exactly, never a fallback.

    ``parquet`` -> ``.parquet``; ``tsv`` -> ``.tsv`` (``.tsv.gz`` with ``compress``); ``both`` ->
    both. The one statement of what `write_table` produces, for every reader that must find *this*
    run's file rather than whatever an earlier run left (`resolve_table_path` and `read_table`
    take the first that exists, in their own order).
    """
    if output_format not in ("tsv", "parquet", "both"):
        raise ValueError(f"unknown output format {output_format!r}")
    tsv = ".tsv.gz" if compress else ".tsv"
    return {"parquet": [".parquet"], "tsv": [tsv], "both": [".parquet", tsv]}[
        output_format
    ]


def table_formats(*, output_format: str, compress: bool) -> str:
    """`table_extensions` as one recorded value, e.g. ``.parquet`` or ``.parquet,.tsv``.

    What a folder's tables are written in, so a rerun in another format can be refused: two
    settings become one value, and ``-F parquet --compress`` equals ``-F parquet`` because
    compression changes no Parquet file.
    """
    return ",".join(table_extensions(output_format=output_format, compress=compress))


def table_paths(base: Path, *, output_format: str, compress: bool) -> List[Path]:
    """The files a run of this format writes for ``base`` (a path without its extension).

    By name, not `Path.with_suffix`: compound names such as ``S.EndMotif`` would lose a segment.
    """
    return [
        base.parent / (base.name + ext)
        for ext in table_extensions(output_format=output_format, compress=compress)
    ]


def strip_table_extension(name: str) -> str:
    """Strip a known table extension, handling compound ones like ``.tsv.gz``.

    ``Path.stem`` only removes the LAST dot-segment, so
    ``Path("s.FSC.regions.tsv.gz").stem`` is ``"s.FSC.regions.tsv"`` -- which
    silently corrupts any name derived from it.
    """
    for ext in (".tsv.gz", ".csv.gz", ".tsv", ".csv", ".parquet"):
        if name.endswith(ext):
            return name[: -len(ext)]
    return name


def remove_earlier_tables(paths: Sequence[Path], left: str) -> List[Path]:
    """Remove each of ``paths`` an earlier run left, and return those that were there.

    A table that cannot be removed would be read as this run's, so it raises `RuntimeError` naming
    it, why it was there (``left``), and the copies removed before it, which no other line
    reports: the class a failed feature pass raises, which the tools and run-all catch and log (an
    `OSError` escaped the tools' handlers as a bare traceback). The caller names what it removed
    in a WARNING.
    """
    removed: List[Path] = []
    for path in paths:
        try:
            path.unlink()
        except FileNotFoundError:
            continue
        except OSError as e:
            already = (
                f" (removed before it: {', '.join(p.name for p in removed)})"
                if removed
                else ""
            )
            raise RuntimeError(
                f"cannot remove {path.name}, {left} ({e.strerror or e}); it would be read as "
                f"this run's{already}"
            ) from e
        removed.append(path)
    return removed


def drop_tables(
    output_dir: Path, sample: str, stems: Sequence[str], reason: str
) -> List[Path]:
    """Say that this run wrote none of ``stems``, and remove each in every format left in the
    folder.

    For a writer that skips a table (a panel run whose fragments reached no target writes no
    on-target table): without this an earlier run's copy stayed in the folder and was read as this
    run's (#143). What a stage wrote before it failed goes the same way: no stage of this run
    completed it. Called once the run has decided, after the pass that would have written them,
    never before it starts, so a run that fails earlier leaves the folder as the record describes
    it. Logs one WARNING with ``reason``, whether or not anything was removed: a table absent for
    a reason is not the same as a table that was not asked for. Returns the paths removed; one
    that cannot be removed stops the run (`remove_earlier_tables`).
    """
    removed = remove_earlier_tables(
        [
            Path(output_dir) / f"{sample}.{stem}{ext}"
            for stem in stems
            for ext in TABLE_EXTENSIONS
        ],
        "which no completed stage of this run wrote",
    )
    message = f"{', '.join(stems)} not written for {sample}: {reason}"
    if removed:
        message += (
            f"; removed {len(removed)} table(s) left in the folder: "
            + ", ".join(p.name for p in removed)
        )
    logger.warning(message)
    return removed


def written_table(path: Path, *, output_format: str, compress: bool) -> Path:
    """The table a run of this format wrote for ``path``: its Parquet when it wrote one, else its TSV.

    ``path`` may carry any table extension; callers usually name the ``.tsv``. For a reader that
    must take *this* run's file: `resolve_table_path` takes the first file that exists, in its own
    order, and so can take one an earlier run left in the folder. Parquet first because under
    ``both`` it is the full-precision copy (several TSVs are written at four decimals).
    """
    path = Path(path)
    base = path.parent / strip_table_extension(path.name)
    return table_paths(base, output_format=output_format, compress=compress)[0]


def resolve_table_path(base: Path) -> "Path | None":
    """Find the file actually written for ``base``, whatever the output format.

    ``base`` may be given with or without an extension. Writers honour
    ``--output-format`` and ``--compress``, so the same logical output can land
    as ``.tsv``, ``.tsv.gz`` or ``.parquet``; probing a single hard-coded
    extension silently misses the file.
    """
    base = Path(base)
    stem = strip_table_extension(base.name)
    for ext in TABLE_EXTENSIONS:
        candidate = base.parent / f"{stem}{ext}"
        if candidate.exists():
            return candidate
    return None


def read_exact_table(path: Path, **csv_kwargs) -> "pd.DataFrame | None":
    """Read *this* file. No sibling resolution, no format preference.

    The counterpart to :func:`read_table`, and the right choice immediately
    after a write. ``read_table`` is deliberately parquet-first, which is
    correct when you are looking for "whatever was produced for this output" —
    and wrong when you have *just written* a specific file and want it back.

    That distinction has cost real data twice. The Rust backends write plain
    TSV, Python reads it back to honour ``--output-format``; where a stale
    ``.parquet`` sibling was sitting in the directory from an earlier run,
    ``read_table`` preferred it and the freshly computed values were discarded
    silently. FSD lost its log-ratios that way (``c92ed86``); region entropy
    would have emitted a *previous* run's z-scores on any re-run into the same
    directory, which is what a Nextflow retry or ``-resume`` produces.

    Returns ``None`` when the path does not exist, matching ``read_table``.
    Raises ``ValueError`` when a row of a TSV has more fields than its header.
    Columns in :data:`LABEL_COLUMNS` come back from a TSV as text; a Parquet that stores them as
    numbers raises :class:`NamesStoredAsNumbersError`.
    A TSV that cannot be read (empty, damaged gzip, not UTF-8) raises the type
    pandas raised, with the file's name in its message.
    """
    import pandas as pd  # local import, as elsewhere in this module

    path = Path(path)
    if not path.exists():
        return None
    if path.suffix == ".parquet":
        return refuse_number_names(pd.read_parquet(path), path, REGENERATE_SAMPLE)
    csv_kwargs.setdefault("sep", "\t")
    csv_kwargs.setdefault("comment", "#")
    with _naming_the_file(path):
        try:
            frame = _read_csv(lambda: path, **csv_kwargs)
        except pd.errors.ParserError as e:
            # pandas names the line, not the file: a too-wide row after the first one lands here.
            raise ValueError(f"{path.name}: {e}".rstrip()) from e
    # A row with more fields than the header makes pandas take its first field(s) as the index and
    # shift the rest left, every column keeping its name: UXM's error rows came back with `region`
    # as the index and `M` empty, and were written to Parquet that way. No caller asks for an index.
    if "index_col" not in csv_kwargs and not isinstance(frame.index, pd.RangeIndex):
        raise ValueError(
            f"{path.name}: a row has more fields than the header's {len(frame.columns)}"
        )
    return frame


def read_first_rows(
    path: Path, rows: int, columns: "list[str] | None" = None
) -> "tuple[pd.DataFrame, int]":
    """The first ``rows`` rows of a Parquet file, and how many it has in all, which its footer
    says. The rest is not read."""
    import pyarrow as pa
    import pyarrow.parquet as pq

    handle = pq.ParquetFile(path)
    n_rows = handle.metadata.num_rows
    if n_rows <= rows:
        return handle.read(columns=columns).to_pandas(), n_rows
    batches = []
    seen = 0
    for batch in handle.iter_batches(batch_size=min(rows, 4096), columns=columns):
        batches.append(batch)
        seen += batch.num_rows
        if seen >= rows:
            break
    return pa.Table.from_batches(batches).slice(0, rows).to_pandas(), n_rows


def read_table(path: Path, **csv_kwargs) -> "pd.DataFrame | None":
    """Parquet-first reader with TSV and ``.tsv.gz`` fallback.

    Tries candidate paths in the following priority order:

    1. ``{path.stem}.parquet``      (format-free stem + .parquet)
    2. ``{path}``                   (as given, typically ``.tsv``)
    3. ``{path}.gz``                (gzip-compressed)

    Parameters
    ----------
    path:
        The *expected* TSV path (e.g. ``sample.FSR.tsv``).  The Parquet
        candidate is derived by replacing the ``.tsv`` suffix with
        ``.parquet``.
    **csv_kwargs:
        Extra keyword arguments forwarded to ``pd.read_csv`` when a TSV or
        ``.tsv.gz`` candidate is selected (e.g. ``dtype``, ``usecols``).

    Returns
    -------
    DataFrame | None
        The loaded DataFrame, or ``None`` if no candidate was found on disk.
        Columns in :data:`LABEL_COLUMNS` come back from a TSV as text; a Parquet
        that stores them as numbers raises :class:`NamesStoredAsNumbersError`.

    Raises
    ------
    EOFError, OSError, ValueError, zlib.error
        A TSV or ``.tsv.gz`` that cannot be read (damaged gzip, empty, not
        UTF-8) raises the type pandas raised, the file's name in its message
        and pandas' error as its ``__cause__``. A ``.tsv.gz`` cut short, or
        with more than ``#`` lines after its table, raises the ``EOFError`` or
        ``BadGzipFile`` of :func:`_read_gzip_member_prefix`, which names the
        file itself and keeps pandas' error as its context.

    Examples
    --------
    >>> df = read_table(Path("out/sample.FSR.tsv"))
    >>> if df is None:
    ...     raise FileNotFoundError("FSR output missing")
    """
    import pandas as pd  # local import

    # NOTE: Do NOT use path.with_suffix('.parquet') — same compound-extension bug.
    # Use name+ext pattern to find the Parquet sibling of a TSV base path.
    parquet_candidate = (
        path.parent / (path.stem + ".parquet")
        if path.suffix == ".tsv"
        else path.parent / (path.name + ".parquet")
    )
    candidates = [
        parquet_candidate,
        path,
        Path(str(path) + ".gz"),
    ]

    for candidate in candidates:
        if candidate.exists():
            logger.debug("read_table: found %s", candidate)
            if candidate.suffix == ".parquet":
                df = refuse_number_names(
                    pd.read_parquet(candidate), candidate, REGENERATE_SAMPLE
                )
                logger.debug(
                    "read_table: loaded Parquet %s (%d rows × %d cols)",
                    candidate.name,
                    len(df),
                    len(df.columns),
                )
                return df
            # Plain TSV or gzip TSV
            from typing import Literal, cast

            compression_arg = cast(
                "Literal['gzip'] | None",
                "gzip" if str(candidate).endswith(".gz") else None,
            )
            # Several krewlyzer TSVs append '#'-prefixed metadata footers
            # (e.g. EndMotif1mer writes '# c_fraction', '# entropy',
            # '# c_bias', '# sample' after the data rows). Without
            # comment='#' those lines are parsed as data and propagate into
            # the unified features JSON as junk keys with NaN values.
            # Callers may override by passing comment= explicitly.
            csv_kwargs.setdefault("comment", "#")
            # Any failure below, the recovery's included, names the file.
            with _naming_the_file(candidate):
                try:
                    df = _read_csv(
                        lambda: candidate,
                        sep="\t",
                        compression=compression_arg,
                        **csv_kwargs,
                    )
                except (gzip.BadGzipFile, OSError, EOFError):
                    # Recovery path for files written by krewlyzer <= 0.8.3 with
                    # --compress: the metadata footer was appended as PLAIN text
                    # after the gzip member, so the file is a valid gzip member
                    # followed by raw bytes. gzip/pandas reject the whole file.
                    # zlib stops cleanly at the end of the first member and hands
                    # the trailing bytes back via unused_data, which is exactly
                    # the footer we want to skip anyway.
                    recovered = _read_gzip_member_prefix(candidate)
                    if recovered is None:
                        raise
                    logger.warning(
                        "read_table: %s has a plain-text footer appended after the "
                        "gzip member (written by krewlyzer <= 0.8.3 with --compress); "
                        "recovered the table and skipped the footer.",
                        candidate.name,
                    )
                    text = recovered  # a str here; the lambda reads it twice
                    df = _read_csv(lambda: io.StringIO(text), sep="\t", **csv_kwargs)
            logger.debug(
                "read_table: loaded TSV %s (%d rows × %d cols)",
                candidate.name,
                len(df),
                len(df.columns),
            )
            return df

    logger.debug(
        "read_table: no file found for %s (tried %d candidates)", path, len(candidates)
    )
    return None

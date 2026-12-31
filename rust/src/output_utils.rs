//! Shared output utilities for Krewlyzer Rust modules.
//!
//! Provides two boilerplate-free write functions used by all output modules:
//! - [`write_parquet_batch`]: Write Arrow arrays to Parquet (Snappy compressed).
//! - [`write_tsv_batch`]: Write header + rows to TSV, with optional gzip.
//! - [`tsv_path`]: Resolve `.tsv` vs `.tsv.gz` output path.
//!
//! ## Design
//! Every Rust output module builds its schema + typed arrays and calls these
//! utilities — no repeated `ArrowWriter` or `BufWriter`/`GzEncoder` boilerplate.
//!
//! ## Usage
//! ```rust
//! use crate::output_utils::{write_parquet_batch, write_tsv_batch, tsv_path};
//!
//! // Parquet write
//! write_parquet_batch(&output_path, Arc::new(schema), arrays)?;
//!
//! // TSV write (with optional gzip)
//! write_tsv_batch(&tsv_path(&base_path, compress), &["col1", "col2"], rows, compress)?;
//! ```

use arrow::array::ArrayRef;
use arrow::datatypes::SchemaRef;
use arrow::record_batch::RecordBatch;
use flate2::{write::GzEncoder, Compression as GzCompression};
use parquet::arrow::ArrowWriter;
use parquet::basic::Compression;
use parquet::file::properties::WriterProperties;
use parquet::format::KeyValue;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use anyhow::{Context, Result};
use log::{debug, info};

/// The whole file or none: `write` fills a new file beside `output_path`, which is then renamed over it.
/// When anything fails, an earlier `output_path` stays as it was and the new file goes. A file that is
/// already there under the new one's name is another run's, or a killed one's: it is left alone, and
/// the next free name is taken.
pub(crate) fn write_whole<E: From<std::io::Error>>(
    output_path: &Path,
    write: impl FnOnce(std::fs::File) -> std::result::Result<(), E>,
) -> std::result::Result<(), E> {
    let (partial, file) = (0u32..)
        .find_map(|n| {
            let mut name = output_path.file_name().unwrap_or_default().to_os_string();
            name.push(format!(".partial{n}"));
            let partial = output_path.with_file_name(name);
            match std::fs::File::create_new(&partial) {
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => None,
                created => Some(created.map(|file| (partial, file))),
            }
        })
        .expect("one of the names is free")?;
    let written = write(file).and_then(|()| std::fs::rename(&partial, output_path).map_err(E::from));
    if written.is_err() {
        let _ = std::fs::remove_file(&partial);
    }
    written
}

/// Write typed Arrow arrays to a Parquet file (Snappy compressed).
///
/// Constructs a single `RecordBatch` from the provided schema and arrays,
/// then writes it using `ArrowWriter` with Snappy compression, whole or not at all.
///
/// # Arguments
/// * `output_path` - Destination `.parquet` file path (created or overwritten).
/// * `schema` - Arrow schema matching the number and types of `arrays`.
/// * `arrays` - Column data; must align 1-to-1 with `schema` fields.
///
/// # Errors
/// Returns an error if the file cannot be created, the batch is invalid, or writing fails.
///
/// # Example
/// ```rust
/// use arrow::array::{ArrayRef, Float64Array};
/// use arrow::datatypes::{DataType, Field, Schema};
/// use std::sync::Arc;
/// use crate::output_utils::write_parquet_batch;
///
/// let schema = Schema::new(vec![Field::new("score", DataType::Float64, false)]);
/// let arrays: Vec<ArrayRef> = vec![Arc::new(Float64Array::from(vec![1.0, 2.0]))];
/// write_parquet_batch(Path::new("out.parquet"), Arc::new(schema), arrays).unwrap();
/// ```
pub fn write_parquet_batch(output_path: &Path, schema: SchemaRef, arrays: Vec<ArrayRef>) -> Result<()> {
    write_parquet_with_metadata(output_path, schema, arrays, Vec::new())
}

/// [`write_parquet_batch`], with key-value `metadata` in the file's footer.
pub(crate) fn write_parquet_with_metadata(
    output_path: &Path,
    schema: SchemaRef,
    arrays: Vec<ArrayRef>,
    metadata: Vec<(&str, String)>,
) -> Result<()> {
    debug!("output_utils: writing Parquet → {:?}", output_path);

    let batch = RecordBatch::try_new(schema.clone(), arrays)
        .context("Building RecordBatch for Parquet output")?;

    let metadata: Vec<KeyValue> =
        metadata.into_iter().map(|(k, v)| KeyValue::new(k.to_string(), Some(v))).collect();
    let props = WriterProperties::builder()
        .set_compression(Compression::SNAPPY)
        .set_key_value_metadata(Some(metadata))
        .build();

    write_whole(output_path, |file| -> Result<()> {
        let mut writer = ArrowWriter::try_new(file, batch.schema(), Some(props))
            .context("Creating ArrowWriter")?;
        writer.write(&batch).context("Writing RecordBatch to Parquet")?;
        writer.close().context("Finalizing Parquet file")?;
        Ok(())
    })
    .with_context(|| format!("Writing Parquet file: {:?}", output_path))?;

    info!("output_utils: wrote {} rows → {:?}", batch.num_rows(), output_path);
    Ok(())
}

/// Write a header row and data rows to a TSV file, with optional gzip compression.
///
/// Uses `BufWriter` for efficiency. When `compress` is true, wraps in a `GzEncoder`;
/// the caller is responsible for passing a path with `.gz` extension (use [`tsv_path`]).
///
/// # Arguments
/// * `output_path` - Destination file path. Pass result of [`tsv_path`] for correct extension.
/// * `headers` - Column names written as the first line (tab-separated).
/// * `rows` - Data rows, each a `Vec<String>` aligned with `headers`.
/// * `compress` - If `true`, wraps output in gzip; path should end in `.gz`.
///
/// # Errors
/// Returns an error if the file cannot be created or if any write operation fails.
pub fn write_tsv_batch(
    output_path: &Path,
    headers: &[&str],
    rows: Vec<Vec<String>>,
    compress: bool,
) -> Result<()> {
    debug!(
        "output_utils: writing TSV ({} rows, compress={}) → {:?}",
        rows.len(), compress, output_path
    );

    let file = std::fs::File::create(output_path)
        .with_context(|| format!("Creating TSV file: {:?}", output_path))?;

    // Dynamic dispatch: gzip or plain buffered writer
    let mut writer: Box<dyn Write> = if compress {
        Box::new(GzEncoder::new(BufWriter::new(file), GzCompression::default()))
    } else {
        Box::new(BufWriter::new(file))
    };

    writeln!(writer, "{}", headers.join("\t"))
        .context("Writing TSV header")?;

    for row in &rows {
        writeln!(writer, "{}", row.join("\t"))
            .context("Writing TSV row")?;
    }

    // Explicitly flush so GzEncoder finalizes the gzip stream
    writer.flush().context("Flushing TSV writer")?;

    info!(
        "output_utils: wrote {} rows → {:?}",
        rows.len(), output_path
    );
    Ok(())
}

/// Resolve the output path for a TSV file, respecting the `--compress` flag.
///
/// Appends `.gz` to the path when `compress` is true. The base path should
/// already have the `.tsv` extension; this function appends `.gz` on top.
///
/// # Example
/// ```rust
/// use crate::output_utils::tsv_path;
/// use std::path::Path;
///
/// let p = tsv_path(Path::new("sample.FSD.tsv"), false); // → "sample.FSD.tsv"
/// let p = tsv_path(Path::new("sample.FSD.tsv"), true);  // → "sample.FSD.tsv.gz"
/// ```
pub fn tsv_path(base: &Path, compress: bool) -> PathBuf {
    if compress {
        // Append .gz to the full path (e.g. sample.FSD.tsv → sample.FSD.tsv.gz)
        PathBuf::from(format!("{}.gz", base.display()))
    } else {
        base.to_path_buf()
    }
}

/// Remove a file an earlier run left at a name this pass would have written, if one is there.
///
/// A writer that skips a table (a panel pass whose fragments reached no target writes no
/// on-target table) calls this for each file it would have written, so that after the pass the
/// file is present exactly when this pass wrote it (#143). Returns whether a file was removed.
/// An absent file is `Ok(false)`; any other failure is an error naming the path, never skipped:
/// a table that cannot be removed would be read as this run's.
pub fn remove_if_present(path: &Path) -> Result<bool> {
    match std::fs::remove_file(path) {
        Ok(()) => Ok(true),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(false),
        Err(e) => Err(e).with_context(|| {
            format!("removing {}, which an earlier run left and this one did not write", path.display())
        }),
    }
}

/// Determine output_format from a string slice, with a safe default of "tsv".
///
/// Centralises validation so all modules handle unknown values consistently.
/// Unknown values fall back to "tsv" with a warning logged.
///
/// # Returns
/// One of `"tsv"`, `"parquet"`, or `"both"`.
pub fn validated_output_format(output_format: &str) -> &str {
    match output_format {
        "tsv" | "parquet" | "both" => output_format,
        other => {
            log::warn!(
                "output_utils: unknown output_format '{}'; defaulting to 'tsv'",
                other
            );
            "tsv"
        }
    }
}

/// Returns true if TSV output should be written for the given format.
#[inline]
pub fn should_write_tsv(output_format: &str) -> bool {
    output_format == "tsv" || output_format == "both"
}

/// Returns true if Parquet output should be written for the given format.
#[inline]
pub fn should_write_parquet(output_format: &str) -> bool {
    output_format == "parquet" || output_format == "both"
}

/// Six decimals, or the literal `NaN`: the one way a TSV cell tells a measurement from its absence.
///
/// `format!("{:.6}", f64::NAN)` already yields "NaN", but relying on that is
/// relying on a formatting detail to carry the release's central distinction
/// between a measurement and its absence. Written out so it cannot drift.
/// Used by FSD's log-ratios and UXM's class shares.
pub fn fmt6(value: f64) -> String {
    if value.is_finite() {
        format!("{:.6}", value)
    } else {
        "NaN".to_string()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use arrow::array::{Array, DurationSecondArray, Float64Array};
    use arrow::datatypes::{DataType, Field, Schema};
    use std::sync::Arc;
    use tempfile::tempdir;

    #[test]
    fn remove_if_present_removes_a_file_and_reports_it() {
        let dir = tempdir().unwrap();
        let path = dir.path().join("S.FSD.ontarget.tsv");
        std::fs::write(&path, "earlier run\n").unwrap();
        assert!(remove_if_present(&path).unwrap());
        assert!(!path.exists());
        assert!(!remove_if_present(&path).unwrap(), "an absent file is not an error");
    }

    /// A split table that cannot be removed would ship as this run's: an error naming it.
    #[test]
    fn remove_if_present_fails_naming_what_it_could_not_remove() {
        let dir = tempdir().unwrap();
        let path = dir.path().join("S.FSD.ontarget.parquet");
        std::fs::create_dir(&path).unwrap();
        let err = remove_if_present(&path).unwrap_err();
        assert!(format!("{err:#}").contains("S.FSD.ontarget.parquet"), "{err:#}");
        assert!(path.exists());
    }

    #[test]
    fn test_tsv_path_no_compress() {
        let base = Path::new("sample.FSD.tsv");
        assert_eq!(tsv_path(base, false), PathBuf::from("sample.FSD.tsv"));
    }

    #[test]
    fn test_tsv_path_compress() {
        let base = Path::new("sample.FSD.tsv");
        assert_eq!(tsv_path(base, true), PathBuf::from("sample.FSD.tsv.gz"));
    }

    #[test]
    fn test_write_tsv_batch_plain() {
        let dir = tempdir().unwrap();
        let path = dir.path().join("test.tsv");
        let headers = &["a", "b"];
        let rows = vec![vec!["1".into(), "2.5".into()], vec!["3".into(), "4.0".into()]];
        write_tsv_batch(&path, headers, rows, false).unwrap();
        let content = std::fs::read_to_string(&path).unwrap();
        assert!(content.starts_with("a\tb\n"));
        assert!(content.contains("1\t2.5\n"));
    }

    #[test]
    fn test_write_tsv_batch_gzip() {
        use flate2::read::GzDecoder;
        use std::io::Read;
        let dir = tempdir().unwrap();
        let path = dir.path().join("test.tsv.gz");
        let headers = &["x"];
        let rows = vec![vec!["42".into()]];
        write_tsv_batch(&path, headers, rows, true).unwrap();
        let f = std::fs::File::open(&path).unwrap();
        let mut gz = GzDecoder::new(f);
        let mut content = String::new();
        gz.read_to_string(&mut content).unwrap();
        assert!(content.contains("x\n"));
        assert!(content.contains("42\n"));
    }

    #[test]
    fn test_write_parquet_batch() {
        let dir = tempdir().unwrap();
        let path = dir.path().join("test.parquet");
        let schema = Schema::new(vec![Field::new("score", DataType::Float64, false)]);
        let arrays: Vec<ArrayRef> = vec![Arc::new(Float64Array::from(vec![1.0, 2.5, 3.0]))];
        write_parquet_batch(&path, Arc::new(schema), arrays).unwrap();
        assert!(path.exists());
    }

    /// A reader takes a file that is there for a whole one: a write that fails part way leaves the
    /// earlier table as it was, and nothing else in the folder. No write touches a file it did not
    /// make, such as the unfinished one of another run at the same table.
    #[test]
    fn a_failed_write_leaves_the_earlier_table() {
        let dir = tempdir().unwrap();
        let path = dir.path().join("test.parquet");
        let not_ours = [".partial", ".partial0"].map(|end| dir.path().join(format!("test.parquet{end}")));
        not_ours.iter().for_each(|other| std::fs::write(other, "another run's").unwrap());
        let schema = Schema::new(vec![Field::new("score", DataType::Float64, false)]);
        write_parquet_batch(&path, Arc::new(schema), vec![Arc::new(Float64Array::from(vec![1.0]))]).unwrap();
        let earlier = std::fs::read(&path).unwrap();
        // A type Parquet cannot hold: the writer refuses it once the file is open.
        let seconds = DurationSecondArray::from(vec![1]);
        let schema = Schema::new(vec![Field::new("took", seconds.data_type().clone(), false)]);
        write_parquet_batch(&path, Arc::new(schema), vec![Arc::new(seconds)]).unwrap_err();
        assert_eq!(std::fs::read(&path).unwrap(), earlier);
        for other in &not_ours {
            assert_eq!(std::fs::read(other).unwrap(), b"another run's", "{other:?}");
        }
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 1 + not_ours.len(), "nothing new beside it");
    }

    #[test]
    fn test_validated_output_format() {
        assert_eq!(validated_output_format("tsv"), "tsv");
        assert_eq!(validated_output_format("parquet"), "parquet");
        assert_eq!(validated_output_format("both"), "both");
        assert_eq!(validated_output_format("unknown"), "tsv");
    }

    #[test]
    fn test_should_write_flags() {
        assert!(should_write_tsv("tsv"));
        assert!(should_write_tsv("both"));
        assert!(!should_write_tsv("parquet"));
        assert!(should_write_parquet("parquet"));
        assert!(should_write_parquet("both"));
        assert!(!should_write_parquet("tsv"));
    }

    /// An absent measurement formats as NaN, never as a number.
    #[test]
    fn non_finite_values_are_written_as_nan() {
        assert_eq!(fmt6(f64::NAN), "NaN");
        assert_eq!(fmt6(f64::INFINITY), "NaN");
        assert_eq!(fmt6(-1.5), "-1.500000");
        assert_eq!(fmt6(0.0), "0.000000", "a real zero still prints as one");
    }
}

//! `{sample}.fragments.parquet`: a row for each line of the fragment BED, in the BED's order, with
//! what is lost of the fragment's two reads once the BAM has been read. `--fragment-export` writes it.
//!
//! A row group never holds two contigs, so one contig can be read alone, and a region of it by the
//! statistics of `start`. "Left" is read 1 when its template length is not negative, else its mate.

use std::collections::BTreeMap;
use std::fs::File;
use std::io;
use std::sync::Arc;

use arrow::array::{ArrayRef, BooleanArray, DictionaryArray, Float32Array, Int32Array, UInt16Array, UInt32Array, UInt8Array};
use arrow::datatypes::{Int32Type, Int8Type};
use arrow::record_batch::RecordBatch;
use parquet::arrow::ArrowWriter;
use parquet::basic::{Compression, Encoding};
use parquet::file::properties::WriterProperties;
use parquet::format::KeyValue;
use parquet::schema::types::ColumnPath;

use crate::contigs::norm_chrom;
use crate::fragment::{Joined, ReadDetail};

/// The most rows a row group holds.
pub const ROW_GROUP_ROWS: usize = 1_000_000;

/// How many rows are turned into columns at once.
const BATCH_ROWS: usize = 65_536;

/// Columns whose neighbouring rows are close: stored as differences, not through a dictionary.
const DELTA_COLUMNS: [&str; 3] = ["start", "end", "target_distance"];

/// One read of a fragment.
#[derive(Debug, Clone, Copy)]
pub struct Side {
    pub reverse: bool,
    pub detail: ReadDetail,
    /// How many of its `end_kmer`'s bases are not the reference's. `None` without one, or where the
    /// reference does not say its base.
    pub end_mismatch: Option<u8>,
}

/// One row, without its contig.
#[derive(Debug, Clone, Copy)]
pub struct FragmentRow {
    pub start: u32,
    pub end: u32,
    pub first: Side,
    /// Read 2, whether or not the filter passes it: `joined` says.
    pub second: Option<Side>,
    pub joined: Joined,
    /// Whether read 1 is the left read.
    pub first_is_left: bool,
    /// How far the outermost bases of both reads lie from `start` and `end`; `None` without read 2.
    pub outer_shift: Option<(i32, i32)>,
    pub gc: Option<f32>,
    pub gc_count: Option<u16>,
    pub captured: bool,
    /// `None` without targets.
    pub target_overlap: Option<u32>,
    /// `None` without targets on the contig.
    pub target_distance: Option<u32>,
}

impl FragmentRow {
    fn left(&self) -> Option<&Side> {
        if self.first_is_left { Some(&self.first) } else { self.second.as_ref() }
    }

    fn right(&self) -> Option<&Side> {
        if self.first_is_left { self.second.as_ref() } else { Some(&self.first) }
    }
}

/// The file's columns: each with its name, whether it can be null, and its values in `rows`.
fn columns(chrom: &str, rows: &[&FragmentRow]) -> Vec<(&'static str, ArrayRef, bool)> {
    /// A column that is never null, and one that can be.
    macro_rules! always {
        ($name:expr, $array:ty, |$row:ident| $value:expr) => {
            ($name, Arc::new(rows.iter().map(|$row| Some($value)).collect::<$array>()) as ArrayRef, false)
        };
    }
    macro_rules! maybe {
        ($name:expr, $array:ty, |$row:ident| $value:expr) => {
            ($name, Arc::new(rows.iter().map(|$row| $value).collect::<$array>()) as ArrayRef, true)
        };
    }
    /// The left read's column and the right read's, null where there is no such read.
    macro_rules! each_read {
        ($left:expr, $right:expr, $array:ty, |$read:ident| $value:expr) => {
            [
                maybe!($left, $array, |row| row.left().and_then(|$read| $value)),
                maybe!($right, $array, |row| row.right().and_then(|$read| $value)),
            ]
        };
        ($name:literal, $array:ty, |$read:ident| $value:expr) => {
            each_read!(concat!($name, "_left"), concat!($name, "_right"), $array, |$read| $value)
        };
    }

    let mut columns = vec![
        // A wide index, for a reader that joins the names of all contigs into one list.
        ("chrom", Arc::new(rows.iter().map(|_| chrom).collect::<DictionaryArray<Int32Type>>()) as ArrayRef, false),
        always!("start", UInt32Array, |row| row.start),
        always!("end", UInt32Array, |row| row.end),
        ("joined", Arc::new(rows.iter().map(|row| row.joined.name()).collect::<DictionaryArray<Int8Type>>()) as ArrayRef, false),
        maybe!("outer_start_shift", Int32Array, |row| row.outer_shift.map(|(start, _)| start)),
        maybe!("outer_end_shift", Int32Array, |row| row.outer_shift.map(|(_, end)| end)),
        always!("r1_is_left", BooleanArray, |row| row.first_is_left),
        always!("proper_pair", BooleanArray, |row| row.first.detail.proper_pair),
        always!("is_duplicate", BooleanArray, |row| row.first.detail.duplicate),
        always!("has_supplementary", BooleanArray, |row| {
            row.first.detail.supplementary || row.second.is_some_and(|read| read.detail.supplementary)
        }),
    ];
    columns.extend(each_read!("left_span", "right_span", UInt32Array, |read| Some(read.detail.span)));
    columns.extend(each_read!("left_reverse", "right_reverse", BooleanArray, |read| Some(read.reverse)));
    columns.extend(each_read!("ins_bp", UInt32Array, |read| Some(read.detail.ins_bp)));
    columns.extend(each_read!("del_bp", UInt32Array, |read| Some(read.detail.del_bp)));
    columns.extend(each_read!("mapq", UInt8Array, |read| Some(read.detail.mapq)));
    columns.extend(each_read!("mean_bq", UInt8Array, |read| read.detail.mean_bq));
    columns.extend(each_read!("nm", UInt32Array, |read| read.detail.nm));
    columns.extend(each_read!("as", Int32Array, |read| read.detail.alignment_score));
    columns.extend(each_read!("soft_clip_end", UInt32Array, |read| Some(read.detail.soft_clip_end)));
    columns.extend(each_read!("soft_clip_inner", UInt32Array, |read| Some(read.detail.soft_clip_inner)));
    columns.extend(each_read!("hard_clip_end", UInt32Array, |read| Some(read.detail.hard_clip_end)));
    columns.extend(each_read!("hard_clip_inner", UInt32Array, |read| Some(read.detail.hard_clip_inner)));
    columns.extend(each_read!("read_kmer", UInt16Array, |read| read.detail.end_kmer.map(|(kmer, _)| kmer)));
    columns.extend(each_read!("end_mismatch", UInt8Array, |read| read.end_mismatch));
    columns.extend(each_read!("family_pos", UInt32Array, |read| read.detail.family.map(|(pos, _)| pos)));
    columns.extend(each_read!("family_neg", UInt32Array, |read| read.detail.family.map(|(_, neg)| neg)));
    columns.extend([
        maybe!("consensus_depth_max", UInt32Array, |row| row.first.detail.depth_max),
        maybe!("consensus_depth_min", UInt32Array, |row| row.first.detail.depth_min),
        maybe!("consensus_error", Float32Array, |row| row.first.detail.error),
        maybe!("gc", Float32Array, |row| row.gc),
        maybe!("gc_count", UInt16Array, |row| row.gc_count),
        always!("captured_repeat", BooleanArray, |row| row.captured),
        maybe!("target_overlap_bp", UInt32Array, |row| row.target_overlap),
        maybe!("target_distance", UInt32Array, |row| row.target_distance),
    ]);
    columns
}

fn batch(chrom: &str, rows: &[&FragmentRow]) -> io::Result<RecordBatch> {
    RecordBatch::try_from_iter_with_nullable(columns(chrom, rows)).map_err(io::Error::other)
}

/// The file, written contig by contig.
pub struct FragmentWriter {
    writer: ArrowWriter<File>,
    /// The contig of the row group being filled.
    chrom: String,
}

impl FragmentWriter {
    /// `group_rows` is [`ROW_GROUP_ROWS`] but in a test.
    pub fn new(file: File, group_rows: usize) -> io::Result<Self> {
        let mut properties = WriterProperties::builder()
            .set_compression(Compression::ZSTD(Default::default()))
            .set_max_row_group_size(group_rows);
        for name in DELTA_COLUMNS {
            properties = properties
                .set_column_dictionary_enabled(ColumnPath::from(name), false)
                .set_column_encoding(ColumnPath::from(name), Encoding::DELTA_BINARY_PACKED);
        }
        let schema = batch("", &[])?.schema();
        let writer = ArrowWriter::try_new(file, schema, Some(properties.build()))?;
        Ok(Self { writer, chrom: String::new() })
    }

    /// Add rows of `chrom`, with or without its `chr`. A contig's rows can come in several calls,
    /// one after the other.
    pub fn write<'a>(&mut self, chrom: &str, mut rows: impl Iterator<Item = &'a FragmentRow>) -> io::Result<()> {
        let chrom = norm_chrom(chrom);
        if self.chrom != chrom {
            self.writer.flush()?;
            self.chrom = chrom.to_string();
        }
        loop {
            let next: Vec<&FragmentRow> = rows.by_ref().take(BATCH_ROWS).collect();
            if next.is_empty() {
                return Ok(());
            }
            self.writer.write(&batch(chrom, &next)?)?;
        }
    }

    /// Write what is left, and the `metadata`.
    pub fn finish(mut self, metadata: BTreeMap<String, String>) -> io::Result<()> {
        for (key, value) in metadata {
            self.writer.append_key_value_metadata(KeyValue::new(key, value));
        }
        self.writer.close()?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use parquet::file::reader::{FileReader, SerializedFileReader};
    use rust_htslib::bam::record::{Cigar, CigarString, Record};

    #[test]
    fn a_row_group_ends_at_the_cap_and_with_its_contig() {
        let mut read = Record::new();
        read.set(b"read1", Some(&CigarString(vec![Cigar::Match(50)])), &[b'A'; 50], &[40; 50]);
        let first = Side { reverse: false, detail: ReadDetail::of(&read), end_mismatch: Some(0) };
        let row = |start| FragmentRow {
            start, end: start + 167, first, second: None, joined: Joined::MateAbsent, first_is_left: true,
            outer_shift: None, gc: Some(0.5), gc_count: Some(73), captured: false, target_overlap: Some(0), target_distance: Some(1_000 - start),
        };
        let file = tempfile::NamedTempFile::new().unwrap();
        let mut writer = FragmentWriter::new(file.reopen().unwrap(), 3).unwrap();
        // chr1 in two calls, chr2 without a row
        for (chrom, starts) in [("chr1", 0..2), ("chr1", 2..7), ("chr2", 0..0), ("chr3", 0..2)] {
            writer.write(chrom, starts.map(row).collect::<Vec<_>>().iter()).unwrap();
        }
        writer.finish(BTreeMap::new()).unwrap();

        let reader = SerializedFileReader::new(file.reopen().unwrap()).unwrap();
        let groups = reader.metadata().row_groups();
        assert_eq!(groups.iter().map(|g| g.num_rows()).collect::<Vec<_>>(), [3, 3, 1, 2]);
        for (group, contig) in groups.iter().zip(["1", "1", "1", "3"]) {
            for column in group.columns() {
                let (name, statistics) = (column.column_path().string(), column.statistics());
                let bounds = statistics.map(|s| (s.min_bytes_opt(), s.max_bytes_opt()));
                if name == "chrom" {
                    assert_eq!(bounds, Some((Some(contig.as_bytes()), Some(contig.as_bytes()))));
                }
                if DELTA_COLUMNS.contains(&name.as_str()) {
                    assert!(matches!(bounds, Some((Some(_), Some(_)))), "{name} cannot be searched");
                    assert!(column.encodings().contains(&Encoding::DELTA_BINARY_PACKED), "{name}");
                }
            }
        }
    }
}

# Samplesheet Format

The Nextflow pipeline accepts a CSV samplesheet with the following columns:

## Columns

```csv
sample,bam,mfsd_bam,meth_bam,vcf,bed,maf,single_sample_maf,assay,pon,targets
```

| Column | Type | Required | Description |
|--------|------|----------|-------------|
| `sample` | TEXT | ✓ | Sample identifier, one row per sample |
| `bam` | PATH | run-all | WGS/Panel BAM file (all_unique for panels) |
| `mfsd_bam` | PATH | | Duplex BAM for mFSD (falls back to `bam` if empty) |
| `meth_bam` | PATH | | Bisulfite BAM for UXM |
| `vcf` | PATH | | VCF for mFSD, used when `maf` is empty |
| `bed` | PATH | | Pre-extracted `.bed.gz`, read in tool-level mode when `bam` is empty |
| `maf` | PATH | | MAF for mFSD (takes precedence over `vcf`) |
| `single_sample_maf` | BOOL | | Skip MAF filtering if `true` |
| `assay` | TEXT | | Assay code: `XS1`, `XS2`, `WGS`, in any case; empty for another panel, with `pon` and `targets` |
| `pon` | PATH | | Sample-specific PON (overrides assay) |
| `targets` | PATH | | Sample-specific targets (overrides assay) |

## Input Logic

A row runs the tools its columns name. Run-all mode (`use_runall`, the
default) reads every feature from a BAM, so a row without a `bam` runs only in
tool-level mode.

| Row has | Run-all mode | Tool-level mode |
|---------|--------------|-----------------|
| `bam` | Extract, then every feature | Extract, then each tool |
| `bam` + `vcf`/`maf` | + mFSD | + mFSD |
| `bam` + `mfsd_bam` + `vcf`/`maf` | + mFSD on the duplex BAM | + mFSD on the duplex BAM |
| `bam` + `meth_bam` | + UXM | + UXM |
| `bed` | Refused | FSC, FSR, FSD, WPS, OCF, region entropy |
| `bed` + `meth_bam` | Refused | The six above + UXM |
| `meth_bam` | Refused | UXM |
| `mfsd_bam` + `vcf`/`maf` | Refused | mFSD |

A row with both `bam` and `bed` extracts the BAM and ignores the BED, with a
warning in the log naming the sample.

A `bed` row is not extracted, so its tools correct for GC with the factor
tables `krewlyzer extract` wrote beside that BED; a linked BED is read with the
tables beside the file it links to. Without them each tool logs a warning and
runs without GC correction. `--gc_correct false` turns the correction off in
`fsc`, `fsr`, `ocf` and `wps`, as it does for a BAM row
([Outputs](outputs.md#tool-level-mode-use_runall-false)).

### Rows the pipeline refuses

The samplesheet is checked before any task starts. A row the pipeline cannot
run stops the run with one error that names every such row by its line:

- a header naming a column not listed above: a misspelled column (`methbam`)
  would be read as absent, and its tool would never run;
- a header naming a column twice, of which each row would keep only the
  last value;
- a second header line, as two samplesheets joined end to end would leave;
- a row with more or fewer fields than the header. Give every row all of
  the header's fields, empty ones included: a value could otherwise be read
  into the wrong column;
- a row with no `sample`, or a sample on a second row (give each sample one
  row, holding all its inputs);
- in run-all mode, a row without a `bam`. To run it, give `--use_runall false`;
- a row with nothing to run: no `bam`, `bed` or `meth_bam`, and no `mfsd_bam`
  with a `vcf` or `maf`;
- a row with a `vcf` or `maf` and neither a `bam` nor an `mfsd_bam` for mFSD
  to read;
- an `assay` other than `XS1`, `XS2` or `WGS`. Case is ignored (`xs1` is
  `XS1`); a row for another panel leaves `assay` empty and gives its `pon`
  and `targets`;
- a path the row reads that does not exist, or a BAM it reads with no index
  beside it (`x.bam.bai` or `x.bai`; make one with `samtools index`; a `.csi`
  is not used);
- a `--targets`, `--wps_anchors`, `--wps_background` or `--asset_dir` that
  does not exist;
- a samplesheet with no rows.

A row reads its `bam`, `meth_bam` and `maf`; its `mfsd_bam` when it has a
`maf` or `vcf`; its `vcf` when it has no `maf`; its `bed` when it has no
`bam`; and its `pon` and `targets` when it has a `bam` or `bed`, unless
`--skip_pon` or `--skip_target_regions` skips them. A path it does not read
may be missing: a `vcf` beside a `maf`, a `bed` beside a `bam` and an
`mfsd_bam` with no `maf` or `vcf` are ignored, with a warning, and not
staged. Each path is looked up once, when the run starts, and each BAM's
index is staged beside it.

A header refused for its columns is reported alone: no row under it can be
read, so the rows are checked once the header is fixed. A row refused for
its shape or content is not checked for its paths, which may be misread.

A line whose first field starts with `#` is a comment, and a line of empty
fields is skipped; neither is a row, and either may come before the header,
which is the first line that is a row. Spaces around a value are removed, so
`XS1 ` is read as `XS1`.

### Variants for mFSD

mFSD reads one variant file per sample, in both `--use_runall true` and
tool-level mode:

- **`maf`**: filtered to the sample's `Tumor_Sample_Barcode` rows, unless
  `single_sample_maf` is `true`.
- **`vcf`**: used as given, every record. The pipeline does not filter a VCF
  by sample, so give each row a VCF of that sample's calls.
- **Both set**: the MAF is used and the VCF is ignored, with a warning in the
  log naming the sample.
- **Neither set**: run-all receives a header-only placeholder MAF and records
  `mfsd_status=no_variants` in `{sample}.metadata`; tool-level mode skips the
  mFSD process.

The file type is detected from the extension: `.vcf` or `.vcf.gz` is read as
VCF, anything else as MAF. Either may be gzipped (bgzip included); compression
is recognised from the file's contents.

## Assay Resolution

A row's PON is its `pon`, else `--pon_model`. With neither, krewlyzer uses its bundled PON for
the row's assay, `--pon_variant` and `--genome`. One is bundled only for `XS1` and `XS2` on
GRCh37 (`--genome hg19` or `GRCh37`), so any other row with neither runs unscored if its targets
resolve: a `WGS` row is checked only when it has targets, its own or `--targets`, and then for
those alone, and an `XS1` or `XS2` row on hg38, where no targets are bundled either, needs its
own `targets` or `--targets`, or its check stops the run; with them it runs unscored, which its
check says only in the check task's output.
A row's targets are its `targets`, else `--targets`. With neither, an `XS1` or `XS2` row uses
krewlyzer's bundled targets for `--genome`, and stops the run at its check on hg38, where none are
bundled; a `WGS` row, or one with no assay, runs without targets. Each
setting a row with a `bam` or a `bed` runs with, its assay, its PON and its targets, is checked
once before any sample starts, under `--skip_pon` too, and a PON built on other targets than the
row's, or targets that cannot be resolved, stop the run. `--asset_dir` is
read for WPS anchors only, not for a PON or targets.

| Assay | Bundled PON (GRCh37, `--pon_variant all_unique`) | Bundled targets (GRCh37) | Genes |
|-------|-----|---------|:-----:|
| `XS1` | `xs1.all_unique.pon.parquet` | `xs1.targets.bed.gz` | 128 |
| `XS2` | `xs2.all_unique.pon.parquet` | `xs2.targets.bed.gz` | 146 |
| `WGS` | None | None | - |

The bundled PONs record no targets digest, so until they are rebuilt each is refused, and a row
that resolves one (an `XS1` or `XS2` row on GRCh37 with no `pon` of its own and no `--pon_model`)
stops the run at its check, before any sample starts. Meanwhile, `--skip_pon` writes its features
unscored; to score them, name a PON built with this version on the row's targets. Container runs
use the last release's image, which has no `check-pon`, so until the next release a container run
with a PON, an assay or targets stops at the check, under `--skip_pon` too.

## Example

```csv
sample,bam,mfsd_bam,meth_bam,vcf,bed,maf,single_sample_maf,assay,pon,targets
# MSK-ACCESS V1 samples (auto-resolve PON/targets)
ACCESS_001,/data/sample1.bam,,,,,,,XS1,,
ACCESS_002,/data/sample2.bam,,,,,/data/cohort.maf,false,XS2,,

# MSK-ACCESS V2 with duplex BAM for mFSD
ACCESS_V2,/data/sample.all_unique.bam,/data/sample.duplex.bam,,,,maf.tsv,true,XS2,,

# WGS (no targets)
WGS_001,/data/wgs.bam,,,/data/wgs.vcf,,,,WGS,,

# Custom PON/targets
CUSTOM,/data/custom.bam,,,,,,,,/data/custom.pon.parquet,/data/custom.bed
```


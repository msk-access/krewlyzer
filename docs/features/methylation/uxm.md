# Fragment-level Methylation (UXM)

**Command**: `krewlyzer uxm`

> **Plain English**: UXM measures, at each methylation marker, the shares of reads that are
> unmethylated, mixed or methylated. Different tissues have unique methylation signatures—like a
> "fingerprint" for each cell type.
>
> **Use case**: the method's use is cell-type deconvolution - whether cfDNA comes from liver, immune
> cells, tumor, etc. krewlyzer's values cannot be used for it yet: see
> [What krewlyzer counts](#what-krewlyzer-counts).

---

## Purpose
Computes the proportions of Unmethylated (U), Mixed (X), and Methylated (M) reads over each methylation marker. The method is built for cell-type deconvolution; krewlyzer does not deconvolve, and its shares are not yet comparable with the atlas (see [What krewlyzer counts](#what-krewlyzer-counts)).

---

## Processing Flowchart

```mermaid
flowchart LR
    BAM["Bisulfite BAM"] --> RUST["Rust Backend"]
    MARKERS["Methylation Markers"] --> RUST
    
    RUST --> UXM["UXM.tsv"]
    
    subgraph "Per Read"
        RUST --> CLASS{"CpG Methylation"}
        CLASS -->|"≤25%"| U["Unmethylated (U)"]
        CLASS -->|"25-75%"| X["Mixed (X)"]
        CLASS -->|"≥75%"| M["Methylated (M)"]
    end
```

---

## Biological Context

Fragment-level methylation (UXM, [Loyfer et al., 2022](../../resources/citation.md#uxm)) reveals cell-of-origin and cancer-specific methylation patterns in cfDNA. In the method, each cfDNA fragment over a marker is classified by the share of its CpGs inside the marker that are methylated. krewlyzer does not count fragments yet: see [What krewlyzer counts](#what-krewlyzer-counts).

---

## Usage

```bash
# Basic usage
krewlyzer uxm -i bisulfite.bam -o output_dir/ --genome hg19

# With custom marker file
krewlyzer uxm -i bisulfite.bam -o output/ \
    --mark-input custom_markers.bed.gz
```

## CLI Options

| Option | Short | Type | Default | Description |
|--------|-------|------|---------|-------------|
| `--input` | `-i` | PATH | *required* | Bisulfite sequencing BAM |
| `--output` | `-o` | PATH | *required* | Output directory |
| `--sample-name` | `-s` | TEXT | | Override sample name |
| `--mark-input` | `-m` | PATH | Auto | Path to genomic marker file |
| `--genome` | `-G` | TEXT | hg19 | Genome build (hg19/hg38) |
| `--verbose` | `-v` | FLAG | | Enable verbose logging |
| `--threads` | `-t` | INT | 0 | Number of threads (0=all) |
| `--output-format` | `-F` | TEXT | tsv | `tsv`, `parquet` or `both` |
| `--compress` | | FLAG | | Gzip the TSV |

---

## Output Format

Output: `{sample}.UXM.tsv` (or `.parquet`, `.tsv.gz`: the run's `--output-format`), one row per
marker, in the marker file's order.

| Column | Type | Description |
|--------|------|-------------|
| `region` | str | `chrom:start-end`, the marker file's spelling of the contig |
| `total` | int | Reads classified: they passed the filters and carry at least one CpG call |
| `U` | float | Share of `total` that is U; `NaN` when `total` is 0 |
| `X` | float | Share of `total` that is X; `NaN` when `total` is 0 |
| `M` | float | Share of `total` that is M; `NaN` when `total` is 0 |

A marker whose contig the BAM lacks under either spelling (`chr1` or `1`) has `total` 0.

### What UXM refuses

UXM exits non-zero and writes no table when:

- the marker file or the BAM with its index cannot be opened (`OSError`);
- the marker file holds no marker, or a line is not `chrom start end` with start before end
  (`ValueError`, naming the line);
- no marker's contig is in the BAM (`ValueError`);
- a fetch or a read fails part-way (`OSError`);
- no marker has a classified read: the message says whether no read passed the filters, the reads
  carry no Bismark methylation string (`XM:Z`; bwa's and bowtie2's `XM:i` is a mismatch count, not
  one), or none had enough CpG calls (`ValueError`).

Under `run-all` the failure is recorded as `uxm_status=failed`, with the error's class in
`uxm_error`; the message is in the log. The rest of the sample's features are still written.

An extraction into the folder (`extract`, or `run-all` extracting again) removes the sample's UXM
table, with a warning naming it, unless the record it replaces names the code now running. UXM
reads the BAM, not the BED, so a new BED leaves the table current, but only that record says
which code made it. A table `krewlyzer uxm` wrote into a folder without a record goes too: run
`uxm` after the extraction, or into a folder of its own.

---

## What krewlyzer counts

krewlyzer classifies **reads**, not fragments:

- Each read is classified on its own, so both mates of a pair over a marker are counted.
- Every CpG call in the read's `XM` string counts, inside the marker or not.
- One call is enough (`MIN_CPG = 1`).
- A read needs a mapping quality of at least 20 (`MAP_QUALITY`). Duplicate, unmapped, secondary
  and supplementary reads are skipped; QC-fail reads, and pairs that are not proper pairs, are
  kept.
- These filters are fixed. None of run-all's read filters reaches UXM: `--mapq`, `--minlen`,
  `--maxlen`, `--skip-duplicates`, `--require-proper-pair` and `--exclude-regions` apply to the
  sample's own BAM, not to the bisulfite BAM.

!!! warning "Not yet comparable with the atlas"
    So `total`, U, X and M are not yet comparable with the Loyfer et al. atlas, or with
    `wgbstools` run as it built the atlas (`homog -l 4`, which clips each fragment to the marker).
    Those count each fragment once, use only its CpGs inside the marker and need at least 4 of
    them; and their reads are filtered differently: mapq at least 10, proper pairs only, QC-fail
    reads dropped, supplementary ones kept. Making UXM count the same way is
    [#119](https://github.com/msk-access/krewlyzer/issues/119).

---

## Classification

```
                   CpG Methylation Level
    ├──────────────┬──────────────┬──────────────┤
    0%            25%            75%           100%
    │      U      │      X       │      M      │
    │ Unmethylated│    Mixed     │ Methylated  │
```

| Class | Threshold | Interpretation |
|-------|-----------|----------------|
| **U** | ≤25% CpGs methylated | Cell-type specific unmethylated |
| **X** | 25-75% | Heterogeneous/mosaic |
| **M** | ≥75% CpGs methylated | Stably methylated |

> [!NOTE]
> These thresholds are defined as `METHY_THRESHOLD = 0.75` and
> `UNMETHY_THRESHOLD = 0.25` in `src/krewlyzer/uxm.py`. They must straddle a
> gap: if both are set to the same value the backend's `ratio >= methy` test
> fires first and the **X class becomes unreachable**, silently emitting
> `X = 0.0` for every region.

---

## Clinical Interpretation

The figures below are the atlas's, computed from fragments. Read
[What krewlyzer counts](#what-krewlyzer-counts) before setting krewlyzer's values beside them.

### Healthy cfDNA Composition

Based on the Human Methylation Atlas:

| Cell Type | Contribution |
|-----------|--------------|
| Megakaryocytes | ~31% |
| Granulocytes | ~30% |
| Monocytes/Macrophages | ~20% |
| Endothelial | ~6% |
| Hepatocytes | ~3% |
| Lymphocytes | ~3% |

### Cancer Detection

| Pattern | Interpretation |
|---------|----------------|
| Altered tissue proportions | Tumor shifts composition |
| Non-hematopoietic increase | Possible tumor cfDNA |
| Resolution | Can detect ~0.1% tumor fractions |

---

## See Also

- [Citation](../../resources/citation.md#uxm) - Loyfer et al. paper
- [Troubleshooting](../../resources/troubleshooting.md) - Common issues

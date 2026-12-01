# Fragment-level Methylation (UXM)

**Command**: `krewlyzer uxm`

> **Plain English**: UXM analyzes methylation patterns to determine which cell types contributed cfDNA.
> Different tissues have unique methylation signatures—like a "fingerprint" for each cell type.
>
> **Use case**: Cell-type deconvolution - determine if cfDNA comes from liver, immune cells, tumor, etc.

---

## Purpose
Computes the proportions of Unmethylated (U), Mixed (X), and Methylated (M) fragments per genomic region for cell-type deconvolution.

---

## Processing Flowchart

```mermaid
flowchart LR
    BAM["Bisulfite BAM"] --> RUST["Rust Backend"]
    MARKERS["Methylation Markers"] --> RUST
    
    RUST --> UXM["UXM.tsv"]
    
    subgraph "Per Fragment"
        RUST --> CLASS{"CpG Methylation"}
        CLASS -->|"≤25%"| U["Unmethylated (U)"]
        CLASS -->|"25-75%"| X["Mixed (X)"]
        CLASS -->|"≥75%"| M["Methylated (M)"]
    end
```

---

## Biological Context

Fragment-level methylation (UXM, [Loyfer et al., 2022](../../resources/citation.md#uxm)) reveals cell-of-origin and cancer-specific methylation patterns in cfDNA. Each fragment is classified by its CpG methylation level within marker regions.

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

---

## Fragment Classification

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

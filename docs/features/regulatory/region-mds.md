# Region MDS — Per-Exon Motif Diversity Score

**Command**: `krewlyzer region-mds`

!!! info "Plain English"
    Region MDS calculates motif diversity at each gene's exons individually.
    This reveals *where* aberrant fragmentation is occurring rather than just *if* it's happening globally.

    **Key metric**: E1 MDS - **lower E1 MDS = aberrant fragmentation at first exon = possible cancer signal**

---

## Purpose

Calculates per-region Motif Diversity Score (Shannon entropy of 4-mer end motifs) from BAM files, enabling detection of localized fragmentation patterns at individual genes.

---

## Processing Flowchart

```mermaid
flowchart LR
    BAM[BAM File] --> RUST[Rust Backend]
    REF[Reference FASTA] --> RUST
    BED[Gene BED] --> RUST
    RUST --> EXON["MDS.exon.tsv"]
    RUST --> GENE["MDS.gene.tsv"]
    
    subgraph "Gene-Level Aggregation"
        EXON --> AGG[Aggregate by gene]
        AGG --> GENE
    end
```

---

## Biological Context

Based on **Helzer et al. (2025)**, cfDNA fragments show characteristic 4-mer end motif patterns that vary by genomic location. In cancer:

- E1 (first exon) near promoters shows most pronounced MDS changes
- Lower MDS indicates restricted motif usage (potentially tumor-derived)
- Per-gene analysis enables detection of specific aberrant loci

See [Citation & Scientific Background](../../resources/citation.md#region-mds) for methodology details.

---

## Usage

```bash
# Panel mode with bundled gene BED
krewlyzer region-mds sample.bam ref.fa output/ --assay xs2

# WGS mode
krewlyzer region-mds sample.bam ref.fa output/ --assay wgs

# Custom gene BED
krewlyzer region-mds sample.bam ref.fa output/ --gene-bed custom.bed
```

---

## Options

| Option | Short | Type | Default | Description |
|--------|-------|------|---------|-------------|
| `bam_input` | | PATH | *required* | Input BAM file (indexed) |
| `reference` | | PATH | *required* | Reference genome FASTA, the one the BAM was aligned to: another assembly is refused. XS1 motifs come from it, whose reads were [trimmed at both ends](../core/extract.md#reads-that-marianas-trimmed-xs1) |
| `output` | | PATH | *required* | Output directory |
| `--sample-name` | `-s` | TEXT | | Override sample name (default: derived from BAM filename) |
| `--gene-bed` | `-g` | PATH | | Custom gene/exon BED file |
| `--genome` | `-G` | TEXT | hg19 | Genome build (hg19/hg38) |
| `--assay` | `-a` | TEXT | | Assay code (xs1, xs2, wgs) for bundled gene BED |
| `--target-regions` | `-T` | PATH | | Targets BED: only fragments that share a base with one are counted, and the PON is compared with them (default: the assay's bundled targets) |
| `--skip-target-regions` | | FLAG | | No targets (WGS): count every fragment, even when `--assay` has bundled targets |
| `--e1-only` | | FLAG | | Only output E1 (first exon) results |
| `--mapq` | | INT | 20 | Minimum mapping quality |
| `--minlen` | | INT | 65 | Minimum fragment length |
| `--maxlen` | | INT | 1000 | Maximum fragment length |
| `--pon-model` | `-P` | PATH | | PON model for z-score computation |
| `--pon-variant` | | TEXT | all_unique | PON variant: `all_unique` or `duplex` |
| `--skip-pon` | | FLAG | | Skip PON z-score normalization |
| `--threads` | `-t` | INT | 0 | Number of threads (0 = all cores) |
| `--verbose` | `-v` | FLAG | | Enable verbose logging |
| `--silent` | | FLAG | | Suppress progress bar |

---

## Output Files

| File | Description |
|------|-------------|
| `{sample}.MDS.exon.tsv` | Per-exon/target MDS scores |
| `{sample}.MDS.gene.tsv` | Gene-level aggregated MDS |

### MDS.exon.tsv Columns

| Column | Description |
|--------|-------------|
| `gene` | Gene symbol |
| `name` | Exon/region name |
| `chrom` | Chromosome, without `chr` (`1`..`22`, `X`, `Y`, `M`) whatever the gene BED's naming |
| `start` | Start position |
| `end` | End position |
| `strand` | Strand (+/-) |
| `n_fragments` | Fragment count |
| `mds` | Motif Diversity Score |
| `mds_z` | Z-score against the PON's per-exon baseline (with `--pon-model`) |

!!! note "Label columns are text"
    `gene`, `name`, `chrom` and `strand` are strings in Parquet, in each table
    that has them, even when every value is a number (`chrom` of `1`, a numeric
    gene identifier).
    Before this, their type followed their contents, and a table as large as the
    WGS gene BED's failed to write at all.

!!! note "`mds_z` needs a PON built by 0.9.0 or later"
    The per-exon baseline (`region_mds_exon`) is new in 0.9.0. Against an
    older PON the column is `NaN` and a line is logged saying so — the exon
    score itself is unaffected.

    `NaN` also appears where the exon is absent from the baseline, which
    usually means the PON was built for a different panel. Measured on a real
    cohort, exon coverage is much better than "per-exon" suggests: every exon
    appears in every sample of its assay, and under 0.25% carry fewer than 10
    fragments. So a `NaN` here is worth investigating rather than assuming
    thin coverage.

### MDS.gene.tsv Columns

| Column | Description |
|--------|-------------|
| `gene` | Gene symbol |
| `n_exons` | Number of exons |
| `n_fragments` | Total fragment count |
| `mds_mean` | Mean MDS across exons |
| `mds_e1` | MDS of first exon (E1) |
| `mds_std` | Standard deviation |
| `mds_z` | Z-score vs PON (with `--pon-model`) |
| `mds_e1_z` | E1 z-score vs PON (with `--pon-model`) |

---

## Formulas

### Motif Diversity Score (MDS)

MDS is the Shannon entropy of the 4-mer end-motif distribution, **normalised by
the maximum possible entropy** so it lands in `[0, 1]`:

$$
\text{MDS} = \frac{-\sum_{i} p_i \times \log_2(p_i)}{\log_2(256)}
$$

**Variables:**
- $p_i$ = frequency of the i-th 4-mer motif (256 possible)
- $\log_2(256) = 8$ — the entropy of a perfectly uniform 4-mer distribution
- Result range: **0 to 1** (higher = more diverse)

**Interpretation:**

| MDS Value | Meaning |
|-----------|---------|
| Higher (~0.95–1.0) | Random/diverse motifs (healthy) |
| Lower (~0.75–0.90) | Stereotyped motifs (potentially aberrant) |

> [!IMPORTANT]
> This section previously showed the **unnormalised** formula and a "~6.0 to
> ~8.0" range — the raw entropy in bits, which the tool has never emitted. The
> clinical table further down this same page quoted ~0.95–1.0, so the page
> contradicted itself. `motif_utils.rs` divides by 8, and
> `tests/invariants/test_biological_direction.py` asserts the result stays
> inside `[0, 1]`.
>
> If you built a threshold from the old numbers, it is off by a factor of 8.

---

## E1 (First Exon) Significance

The first exon of each gene is identified by **transcription order** (which
depends on strand) and tracked separately:

1. **Promoter proximity**: E1 is closest to the promoter region
2. **Transcription start**: Contains or abuts the TSS
3. **Cancer sensitivity**: Shows most pronounced MDS changes in cancer

### Strand handling

E1 is the transcriptionally first exon, **not** simply the lowest coordinate:

| Strand | E1 is the exon with the... |
|--------|----------------------------|
| `+`    | **lowest** start coordinate |
| `-`    | **highest** start coordinate |

> [!IMPORTANT]
> Strand handling depends on which gene BED you feed it, and until 0.9.0 the
> panel assets carried **no strand column at all** — the parser substituted
> `+` for every region. So the strand-aware fix applied only to WGS; on
> `xs1`/`xs2` the lowest coordinate still won, and `mds_e1` reported the
> **last** exon for every minus-strand gene.
>
> The 0.9.0 assets carry strand *and* a precomputed `is_e1`, which
> `region-mds` now reads directly instead of re-deriving. If you have
> `MDS.gene.tsv` from an earlier version, minus-strand `mds_e1` / `mds_e1_z`
> are not comparable — for panels that is **every** minus-strand gene.
>
> Feeding a legacy 5-column panel BED still works but now logs a warning
> saying E1 will not be strand-aware, rather than silently producing a
> plausible number.

> [!WARNING]
> **On a targeted panel, "first exon" is ambiguous — genes have several.**
> Alternative promoters are the norm: a gene carries a median of 13 distinct
> annotated first exons. The panel captures the *canonical* (MANE) exon 1 for
> only 25 of 128 `xs1` genes, but another basic protein-coding transcript's
> first exon for 15 more — so 40 have a genuine transcription start captured,
> and 88 have none.
>
> The bundled gene BEDs record all three cases separately, so a model can weigh
> them rather than treating every `mds_e1` as promoter signal:
>
> | column | meaning |
> |---|---|
> | `is_e1` | overlaps the canonical transcript's exon 1 |
> | `is_alt_e1` | overlaps another basic protein-coding transcript's exon 1 |
> | `is_first_captured` | most 5′ captured tile; always exists, often internal |
>
> Which transcript counts as canonical is configurable — see
> `--transcript-overrides` in `scripts/build_gene_bed.py` — because a panel
> designed around specific clinical transcripts should not have MANE imposed
> on it.
>
> WGS is unaffected: every exon of the canonical transcript is present.

> [!NOTE]
> `mds_e1` has three distinguishable states:
>
> | value | meaning |
> |---|---|
> | a number | E1 exists and had fragments |
> | `0.0` | E1 exists but had **no** fragments |
> | `NaN` | this gene has **no E1 region at all** |
>
> The `NaN` case used to collapse into `0.0`, which is the worst available
> choice — MDS lives in `[0, 1]` and *lower means more abnormal*, so a
> fabricated `0.0` reads as maximal tumour signal. It is common rather than
> rare: 88 of 128 `xs1` genes have no tile on any annotated first exon.
>
> It never falls through to the next exon with coverage.

!!! tip
    Focus on `mds_e1` in the gene output for maximum sensitivity to promoter-proximal aberrations.

---

## PON Z-Score Normalization

When `--pon-model` is provided, z-scores enable comparison against healthy baseline:

```bash
krewlyzer region-mds sample.bam ref.fa output/ --assay xs2 \
    --pon-model healthy_cohort.pon.parquet
```

The PON is compared with the run's targets before any work, as every tool compares them: `-T`,
else none under `--skip-target-regions`, else the assay's bundled targets. A PON built on other
targets is refused, as a usage error (exit 2). The targets must also be those the sample folder's
record names, as every tool's must, scored or not: they select the fragments Region MDS counts.

**Which fragments count.** With targets, Region MDS counts only on-target fragments: those whose
span (the outer bases of the read pair, not the read alone) shares at least one base with a
target. An off-target fragment inside an exon counts nowhere. Without targets (WGS, or
`--skip-target-regions`), every fragment in the gene BED's regions counts.

### Z-Score Formula

```
z = (observed_mds - expected_mds) / std_mds
```

### Z-Score Interpretation

| Z-Score | Meaning |
|---------|---------|
| -2 to +2 | Within normal range |
| < -2 | **Abnormally low diversity** (possible tumor) |
| > +2 | Unusually high (check data quality) |

---

## Gene BED Format

The tool supports two formats (see [Input Formats](../../reference/input-formats.md)):

### Panel Format (5 columns)
```
chr1	1000	2000	TP53	exon_01
chr1	3000	4000	TP53	exon_02
```

### WGS Format (8 columns)
```
chr1	1000	2000	ENSG00000141510	NM_000546	TP53	1	+
chr1	3000	4000	ENSG00000141510	NM_000546	TP53	2	+
```

---

## Integration with run-all

Region MDS runs automatically when `--assay` is specified:

```bash
krewlyzer run-all -i sample.bam -r ref.fa -o output/ --assay xs2 --generate-json
```

### E1-Only Mode

For promoter-focused analysis, use `--region-mds-e1-only` to process only first exons:

```bash
# Standalone
krewlyzer region-mds sample.bam ref.fa output/ --assay xs2 --e1-only

# Via run-all
krewlyzer run-all -i sample.bam -r ref.fa -o output/ --assay xs2 --region-mds-e1-only
```

!!! tip
    E1-only mode reduces processing time and output size for promoter-centric cancer detection.

See [Panel Mode](../../guides/panel-mode.md) for details on panel-specific processing.

---

## Clinical Interpretation

| Metric | Healthy | Cancer (ctDNA) |
|--------|---------|----------------|
| Gene MDS Mean | Higher (~0.95-1.0) | Lower at affected genes |
| E1 MDS | Similar to mean | **Decreased at oncogenes/TSGs** |
| Cross-gene std | Low (consistent) | Variable (heterogeneous) |

### Biological Basis

- cfDNA fragmentation reflects chromatin accessibility and nuclease activity
- Promoter-proximal regions (E1) are sensitive to transcriptional state
- Cancer-associated genes show altered fragmentation near promoters

---

## See Also

- [Citation & Scientific Background](../../resources/citation.md#region-mds) - Helzer et al. (2025)
- [Motif Extraction](motif.md) - Global MDS analysis
- [OCF](ocf.md) - Orientation-aware fragmentation
- [JSON Output](../output/json-output.md) - File format details

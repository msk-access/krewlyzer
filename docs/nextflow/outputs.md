# Nextflow Outputs

Output files produced by the Krewlyzer Nextflow pipeline.

## WGS Output Directory

```
results/
├── {sample}.bed.gz                         # Extracted fragments
├── {sample}.bed.gz.tbi                     # Tabix index
├── {sample}.fragments.parquet              # A row a fragment (only with --fragment_export)
├── {sample}.metadata.tsv                   # Run metadata and QC metrics (tabular)
├── {sample}.gc_model.parquet               # GC model of the off-target fragments (WGS: all)
├── {sample}.EndMotif.tsv                   # 4-mer end motif frequencies
├── {sample}.EndMotif1mer.tsv               # 1-mer end motif + Jagged Index
├── {sample}.BreakPointMotif.tsv            # Breakpoint motif frequencies
├── {sample}.MDS.tsv                        # Motif Diversity Score
├── {sample}.FSC.tsv                        # Fragment size coverage
├── {sample}.FSR.tsv                        # Fragment size ratio
├── {sample}.FSD.tsv                        # Fragment size distribution (per arm)
├── {sample}.WPS.parquet                    # WPS nucleosome profiles (foreground)
├── {sample}.WPS_background.parquet         # WPS Alu stacking (background)
├── {sample}.OCF.tsv                        # OCF tissue-of-origin scores
├── {sample}.OCF.sync.tsv                   # OCF sync scores (detail)
├── {sample}.TFBS.tsv                       # TFBS entropy (808 TFs)
├── {sample}.ATAC.tsv                       # ATAC entropy (23 cancer types)
└── {sample}.features.json                  # Unified ML features (--generate_json)
```

## Panel Mode Outputs (with `--assay` or `--targets`)

When assay or targets are provided, additional on-target and panel-specific files are generated.
Each table holds one population: every main table above holds the off-target fragments, each
`.ontarget` table the on-target ones, and the gene FSC, region FSC and region MDS tables the
on-target fragments in their regions, as `WPS.panel` does at the anchors near a target.

```
results/
├── ... (all WGS outputs above) ...
│
│── # GC Correction
├── {sample}.gc_model.ontarget.parquet          # GC model of the on-target fragments
│
│── # Motif (on-target split)
├── {sample}.EndMotif.ontarget.tsv
├── {sample}.BreakPointMotif.ontarget.tsv
├── {sample}.MDS.ontarget.tsv
│
│── # FSC (gene-centric + regions)
├── {sample}.FSC.ontarget.tsv                   # On-target FSC
├── {sample}.FSC.gene.tsv                       # Gene-level FSC (e.g., 146 genes for xs2)
├── {sample}.FSC.regions.tsv                    # Per-exon/target FSC
├── {sample}.FSC.regions.e1only.tsv             # E1-only FSC (first exon per gene)
│
│── # FSD (on-target split)
├── {sample}.FSD.ontarget.tsv
│
│── # WPS on-target (the anchors with a target within reach)
├── {sample}.WPS.panel.parquet                  # Their WPS profiles
│
│── # OCF on-target (the main OCF tables hold the off-target fragments)
├── {sample}.OCF.ontarget.tsv
├── {sample}.OCF.ontarget.sync.tsv
│
│── # TFBS/ATAC (on-target + sync)
├── {sample}.TFBS.ontarget.tsv
├── {sample}.TFBS.sync.tsv
├── {sample}.TFBS.ontarget.sync.tsv
├── {sample}.ATAC.ontarget.tsv
├── {sample}.ATAC.sync.tsv
├── {sample}.ATAC.ontarget.sync.tsv
│
│── # Region MDS (per-gene/exon)
├── {sample}.MDS.exon.tsv                       # Per-exon MDS scores
└── {sample}.MDS.gene.tsv                       # Gene-level aggregated MDS
```

## mFSD Variant Outputs (with VCF/MAF in samplesheet)

```
results/
├── {sample}.mFSD.tsv                       # Per-variant mFSD summary
└── {sample}.mFSD.distributions.tsv         # Per-variant size distributions (optional)
```

## UXM Methylation Outputs (with `meth_bam` in samplesheet)

```
results/
└── {sample}.UXM.tsv                        # Fragment-level methylation
```

## Validation Artifacts (Parquet runs)

Written per sample by `run-all`, and gathered once per cohort:

| File | Scope | Contents |
|------|-------|----------|
| `{sample}.validation.json` | sample | Contract findings for that sample |
| `{sample}.fingerprint.json` | sample | ~20 KB summary — a hash and two counts per column |
| `cohort.validation.json` | cohort | Cross-sample degeneracy findings, and each expected sample with no fingerprint. In `{outdir}/pipeline_info/` |

The split exists because **degeneracy is inherently cross-sample**: every sample
can pass on its own while a metric is constant across all of them. A sample
directory is ~1.5 GB, so the gather step compares fingerprints rather than
re-reading tables.

The gather step is also the one step that sees the whole cohort, so it is given
the samplesheet's samples and reports each one with no fingerprint as
`EXPECTED.NO_FINGERPRINT` (ERROR). That is a sample whose run-all was refused or
failed and then ignored, as the institutional profile does after its retries,
including one that `--strict_validation` failed after its fingerprint was written;
or one whose run-all finished but whose output check did not run (its log says
`Output validation failed to run`). Without it, such a sample is simply absent and
the run ends with exit status 0. Under a profile that does not ignore a failed
task, such as `local` or `slurm` here, a failed run-all stops the run instead. A
fingerprint for a sample not in the samplesheet is `EXPECTED.UNEXPECTED_SAMPLE`
(WARN).

The step reports; it never fails the run. Its ERROR and WARN findings are printed
as `WARN` lines on the console and in `.nextflow.log`, the first few of them, and
every one is in `cohort.validation.json`. If the step itself fails, it is retried
three times and then ignored, and the run says that it wrote no report: a
`cohort.validation.json` already in `pipeline_info` is then from an earlier run.

Skipped entirely unless `--output_format` is `parquet` or `both` — see
[Parameters](parameters.md#output-parameters).

!!! note "Tool-level mode"
    `--use_runall false` produces no fingerprints, so cohort validation is
    skipped rather than run on a partial set, which would report degeneracy
    findings that are artefacts of the missing samples. Nor is a sample that
    produced nothing reported; the run warns so. Check completion after the run
    with `krewlyzer validate-output {outdir} --expect samplesheet.csv`.

## Tool-level mode (`--use_runall false`)

Each tool runs as its own task. It is given the sample's assay, targets, PON and WPS anchors,
as run-all is, and publishes its tables into `{outdir}/{sample}/`, the folder run-all publishes
into.

!!! warning "No completion marker yet"
    `{sample}.metadata.*` is not published in this mode. Downstream takes that file to mean the
    sample is complete, and extraction's record would appear before any feature table, without
    `krewlyzer_version` or `pon_applied`. So a sample from a fresh `--outdir` is not read
    downstream, and `krewlyzer validate-output` reports `COMPLETION.MARKER_ABSENT`. Use run-all
    for a cohort.

!!! warning "Refused over a run-all sample"
    A sample whose `{outdir}/{sample}/` already holds a record (`*.metadata.parquet`, `.tsv` or
    `.tsv.gz`), which only run-all publishes, stops the pipeline before any of that sample's
    tool-level tasks runs. Every tool-level module publishes into that folder, so the run would
    replace run-all's BED, GC models and feature tables while run-all's record still said
    `ran`, and keep a model the new extraction did not fit. Use a fresh `--outdir`. Samples
    are checked as they arrive, so other samples' tasks may already have published when one is
    refused. Not covered: over an earlier tool-level run's folder nothing is refused (there is no
    record, so `-resume` works), and files the second run does not write, such as a GC model
    it could not fit, stay; nor is run-all over a tool-level folder, where tool-level tables
    run-all does not write stay beside its new record.

Left out of `--outdir`: `fsr`'s copy of `fsc_counts` (`fsc` copies the same table there).

Still different from run-all:

- mFSD is GC-corrected only for a sample the run extracts: it reads the BAM and is given
  extraction's tables, so for a samplesheet BED's sample (the BED tools read the tables beside
  that BED) and an `mfsd_bam`-only row it runs uncorrected. Run-all always extracts.
- `--region_mds_e1_only` is not applied: `krewlyzer region-mds` has no such option.
- A sample with no variants in the MAF gets a 0-row `mFSD` table. Run-all writes none and records
  `mfsd_status = no_variants`. Tool-level mode drops only filtered MAFs of 100 bytes or less, and a
  real MAF's header alone is longer.
- On a genome with no bundled OCF regions (hg38), the `ocf` task succeeds and writes no table; only
  a WARNING in its log says why. Run-all writes none either, and records it in the sample's
  metadata (`ocf_status = unavailable`).

---

## Output Changes in 0.9.0

Six output families changed value semantics. Values are **not comparable**
across this boundary, and PON baselines built on uncollapsed input should be
rebuilt.

| Output | Change |
|--------|--------|
| Every positional family — `WPS`, `OCF`, TFBS/ATAC, `MDS.exon/gene`, `FSC.gene/regions` | Fragment coordinates corrected when R1 is the rightmost mate (~48% of reads on uncollapsed input) |
| `FSC.gene.*`, `FSC.regions.*` | Size bands aligned to the genome-bin bands; new `ultra_long` and `ultra_long_ratio` |
| `FSC.regions.*` | New `strand`, `is_e1`, `is_alt_e1` columns |
| `FSC.regions.e1only.*` | Selects on the E1 flags; genes with no annotated first exon are omitted rather than represented by an internal exon |
| `MDS.gene.mds_e1`, `mds_e1_z` | Strand-aware on panel data for the first time; `NaN` where the gene has no E1, instead of a fabricated `0.0` |
| `WPS_background.*` | NRL family is data-dependent; new `nrl_at_band_limit` marks a right-censored estimate |

---

## Available Modules

| Module | Description |
|--------|-------------|
| `KREWLYZER_EXTRACT` | Fragment extraction |
| `KREWLYZER_FSC` | Fragment Size Coverage |
| `KREWLYZER_FSR` | Fragment Size Ratio |
| `KREWLYZER_FSD` | Fragment Size Distribution |
| `KREWLYZER_WPS` | Windowed Protection Score |
| `KREWLYZER_OCF` | Orientation cfDNA Fragmentation |
| `KREWLYZER_MOTIF` | End Motif & MDS |
| `KREWLYZER_REGION_ENTROPY` | TFBS/ATAC entropy |
| `KREWLYZER_REGION_MDS` | Per-gene MDS |
| `KREWLYZER_UXM` | Methylation |
| `KREWLYZER_MFSD` | Mutant Fragment Size |
| `KREWLYZER_RUNALL` | Full pipeline |
| `KREWLYZER_BUILD_PON` | Build PON |

# Troubleshooting

## Common Issues

### File Not Found Error
**Error**: `FileNotFoundError: [Errno 2] No such file or directory`

**Solution**: Ensure all input files (BAM, FASTA, BED) exist and paths are correct. Use absolute paths.

---

### BAM is empty, truncated or cannot be read
**Error**: `BAM sample.bam is empty (0 bytes)`, `BAM sample.bam is truncated: it has no
end-of-file marker ...`, `BAM sample.bam has no index htslib can read ...`, or
`BAM sample.bam: a read in chr1:0-10000000 cannot be decoded ...`

**Cause**: Every BAM is checked before it is read: the file is not empty, htslib can read it,
its index and its header, and it ends with the BGZF end-of-file marker. extract, motif, run-all,
mfsd, uxm and region-mds check their input BAM before they write their outputs. run-all's
`--mfsd-bam` and `--bisulfite-bam` fail their own stage instead, which the sample's record shows
as `failed`, and build-pon refuses the donor. A BAM without that marker was cut short, usually by
an interrupted copy or write. Most commands used to read it up to the cut and featurise it as if
it were whole. A BAM that is whole but has a damaged block passes the check, and fails when the
extraction reaches the block ("cannot be decoded"); those reads used to be skipped.

**Solution**: Copy or regenerate the BAM and its index again. `samtools quickcheck -v sample.bam`
makes the same end-of-file check. Outputs an earlier version wrote from such a BAM hold only part
of the sample, and run-all reuses its cached `.bed.gz` when rerun into the same folder: rerun into
a new folder, or delete the sample's outputs first.

---

### Reference FASTA is empty, cut short or cannot be indexed
**Error**: `reference FASTA hg19.fa is empty (0 bytes)`, `... is cut short: its index says ...`,
or `... cannot be indexed by htslib`

**Solution**: Point `--reference` at the genome FASTA, and keep its `.fai` beside it (or let
htslib write one: the folder must then be writable). A FASTA is cut short when it ends before
its `.fai` says it does: copy it again, or rebuild the `.fai` if it came from another file. An
empty or cut-short reference used to crash with a segmentation fault (exit 139).

---

### Fragment file (`.bed.gz`) is cut short or damaged
**Error**: `S.bed.gz is cut short: it has no BGZF end-of-file marker ...`, `S.bed.gz is empty
(0 bytes) ...`, or `S.bed.gz cannot be read past its first N fragments (InvalidData) ...`

**Cause**: The fragment file extract writes ends with the BGZF end-of-file marker. One without it
was cut short, usually by an interrupted copy; one with a block that cannot be decoded was damaged
there. fsc, fsr, fsd, wps, ocf, region-entropy and run-all (reusing its `.bed.gz`) stop before
writing a table. They used to count the fragments before the damage and write every table, exit
0. The same check refuses a bin, region, target or marker `.bed.gz`, a GC model
and an mfsd variant file (`-V`) cut short.

**Solution**: Run extract again from the BAM, into a new folder or after deleting the sample's
outputs. `bgzip -t S.bed.gz` fails on a damaged block, but on a file cut between two blocks it
exits 0 with only the warning `EOF marker is absent`. Tables an earlier version wrote from such a
file hold only part of the sample.

---

### Permission Error
**Error**: `PermissionError: [Errno 13] Permission denied`

**Solution**: Check write permissions for the output directory.

---

### Missing Dependencies
**Error**: `ModuleNotFoundError: No module named '...'`

**Solution**: Ensure Krewlyzer is installed correctly:
```bash
uv pip install krewlyzer
```
Or use the Docker image for a complete environment.

---

### Reference Mismatch
**Issue**: Results look wrong or empty.

**Solution**: Ensure BAM files and reference FASTA are from the **same genome build** (both hg19 or both hg38). Krewlyzer defaults to hg19 for bundled data files.

---

### Memory Errors
**Issue**: Process crashes on large BAM files.

**Solutions**:
1. Increase available RAM (≥16GB recommended)
2. Reduce thread count: `--threads 4`
```bash
krewlyzer extract -i sample.bam -r hg19.fa -o output/ --threads 4
```

---

### Nextflow run on Slurm never ends
**Issue**: The console shows `NOTE: Error submitting process ... -- Error is ignored`, then nothing more.

**Solution**: Nextflow 26.04 and 26.10 wait for good once Slurm refuses a task that is then
ignored. Run the pipeline on 26.11.0-edge or later, and check that every sample ran, since such a
run then ends with exit status 0: see
[On a Slurm cluster](../nextflow/index.md#refused-submissions).

---

## Duplex/Consensus BAM Issues {#duplex-bam}

### "FILTER COMPATIBILITY WARNING: 0% of reads pass"

**Cause**: Duplex or consensus BAMs don't have proper pair flags set correctly. The default `--require-proper-pair` filter removes all reads.

**What's happening**:
- Standard BAMs: R1+R2 reads are flagged as "proper pairs"
- Duplex BAMs: Consensus reads are often single-ended or unpaired
- Result: `--require-proper-pair` (default) filters out everything

**Solution**: Disable proper pair requirement:
```bash
krewlyzer extract -i duplex.bam -r hg19.fa -o output/ \
    --no-require-proper-pair

krewlyzer run-all -i duplex.bam -r hg19.fa -o output/ \
    --no-require-proper-pair
```

### Auto-detection in run-all

`run-all`, `extract`, `motif` and `mfsd` sample the BAM first and detect this situation, naming
the BAM (for run-all, the main BAM or the `--mfsd-bam`):

```
⚠️ FILTER COMPATIBILITY WARNING: sample.duplex.bam
   Only 0.00% of the reads sampled from sample.duplex.bam would pass current filters.
   • Only 0.0% of reads are marked as proper pairs. This is common for duplex/consensus BAMs.

   Rerun the same command with: --no-require-proper-pair
```

If you see this warning, rerun the same command with `--no-require-proper-pair`.

### Which BAM types need --no-require-proper-pair?

| BAM Type | Proper Pairs? | Need Flag? |
|----------|---------------|------------|
| Standard WGS | ✅ Yes | No |
| Standard Panel | ✅ Yes | No |
| Duplex/UMI | ❌ No | **Yes** |
| Consensus | ❌ No | **Yes** |
| Single-end | ❌ No | **Yes** |

---

## GC Correction Issues {#gc-correction}

### "The GC model cannot be fitted without ..."
**Cause**: Extraction (`extract`, run-all, `build-pon`) fits a GC model for each population, and the
off-target one leaves out a bundled list: the places no read can be placed in (a whole genome), or the
repeats the panel's probes also capture (XS1 and XS2). The data folder has no such file, has only its
unfetched Git LFS pointer, or has one that cannot be read; the message says which. The extraction fails
before its pass over the BAM, rather than writing no model.

**Solutions**:
1. Point `KREWLYZER_DATA_DIR` at a data clone with the LFS files fetched (a pip install carries
   no data folder), and check the genome build:
   ```bash
   krewlyzer extract -i sample.bam -r hg19.fa -o output/ -G hg19
   ```
2. Use `--no-gc-correct` to extract without GC correction (`extract` and `run-all` only: a PON
   is built from GC-corrected features, so `build-pon` needs the list):
   ```bash
   krewlyzer extract -i sample.bam -r hg19.fa -o output/ --no-gc-correct
   ```

### "No off-target GC model" or "No on-target GC model"
**Cause**: The warning says why: most often too few fragments in the regions the model is fitted
against (100,000 are needed on target, 25,000 otherwise). That population's fragments then count uncorrected in every table, and a PON is
refused for the sample.

**Solutions**:
1. Look at `gc_fit_fragments_*` in `{sample}.metadata`: how many fragments there were for a fit
2. Add `--skip-pon` to write the features unscored

### The GC weights look extreme
**Diagnosis**: `gc_capped_share_*` in `{sample}.metadata` is the share of the sample's weight in cells
held at 10 times up or down, and `gc_widened_share_*` the share of its fragments at lengths with too
few of them. `krewlyzer report` draws the weights.

**Solution**: Check the BAM for quality issues (duplicates, low MAPQ) and for its depth.

---

## hg38 / GRCh38 Issues {#hg38}

### "OCF regions not available for hg38"
**Cause**: Bundled OCF regions only exist for hg19/GRCh37.

**Solutions**:
1. Provide a custom OCR file:
   ```bash
   krewlyzer ocf -i sample.bed.gz -o output/ -G hg38 \
       -r custom_ocr_regions.bed.gz
   ```
2. In `run-all`, OCF is automatically skipped for hg38 with a warning

### Missing assets for hg38
**Cause**: Some bundled assets only exist for hg19.

**Affected**:
- OCF regions (hg19 only)
- Some methylation markers

**Solution**: Use `-G hg19` if your data supports both, or provide custom files.

---

## Asset Validation {#asset-validation}

### Validating custom files before running

If you're using custom override files (e.g., `--arms-file`, `--wps-anchors`), validate their format first:

```bash
# Validate specific files
krewlyzer validate --gene-bed my_genes.bed
krewlyzer validate --arms-bed my_arms.bed --wps-anchors my_anchors.bed
```

Validation checks column counts, data types, and format requirements. If a file fails validation, you'll see a detailed error with:
- Expected format and columns
- Line number of the first error
- Example of correct format
- Link to documentation

See [Input File Formats](../reference/input-formats.md) for complete format specifications.

### Validating bundled assets

After updating krewlyzer or modifying data files, validate bundled assets:

```bash
# Validate all bundled assets for a genome
krewlyzer validate --genome hg19

# Also validate assay-specific assets
krewlyzer validate --genome hg19 --assay xs2
```

### Validation during analysis

For production pipelines, use `--validate-assets` to verify bundled files before each run:

```bash
# Recommended: validate once when setting up a new environment
krewlyzer run-all -i sample.bam -r hg19.fa -o output/ \
    --validate-assets

# Or with build-pon
krewlyzer build-pon samples.txt -a xs2 -r hg19.fa -o pon.parquet \
    --validate-assets
```

!!! tip
    Use `--validate-assets` after krewlyzer updates or when debugging unexpected errors.
    For routine processing, validation overhead (~100ms) can be skipped.

### Common format errors

| Error | Cause | Solution |
|-------|-------|----------|
| "Expected at least N columns" | Missing columns | Ensure file is tab-delimited with all required columns |
| "Invalid arm format" | Wrong arm name | Use patterns like `1p`, `1q`, `22p` (not `Arm1`) |
| "Expected numeric" | Non-numeric coordinates | Check start/end columns are integers |

---

## PON Model Issues {#pon}

### "PON ... was built for assay 'xs1', and this run is 'xs2'"
**Cause**: The PON was built from donors of another assay. Its baselines are fitted to the
regions those donors were measured on, so z-scores against it would compare the sample with
regions it was not measured on.

**Impact**: run-all and every feature tool stop before any work and write nothing. Assays
compare without case; a run without `--assay`, or a PON that records no assay, is not compared.

**Solution**: Pass the PON built for the run's assay (with `--assay` and no `-P`, krewlyzer uses
the bundled one), or `--skip-pon` to write the features unscored:
```bash
krewlyzer fsc -i sample.bed.gz -o output/ --assay xs2 \
    -P xs2.all_unique.pon.parquet
```

### PON normalization looks wrong
**Diagnosis**: Check log-ratio columns:
- `*_logR` should be centered around 0 for healthy samples
- Extreme values (>5 or <-5) indicate mismatch

**Solutions**:
1. Verify PON matches assay and genome build
2. Run without PON to get raw values:
   ```bash
   krewlyzer fsc -i sample.bed.gz -o output/
   ```

---

## Panel Data Issues {#panel}

### FSC/FSR output is all zeros
**Cause**: Default 100kb bins don't overlap panel targets.

**Solution**: Provide custom bins matching your panel:
```bash
krewlyzer fsc -i sample.bed.gz -o output/ \
    --bin-input panel_targets.bed
```

### On-target vs off-target confusion
**Solution**: Use `--target-regions` to generate separate outputs:
```bash
krewlyzer run-all -i sample.bam -r ref.fa -o output/ \
    --target-regions panel_targets.bed
```
- `.tsv` files = off-target (unbiased)
- `.ontarget.tsv` files = on-target (capture-biased)

---

## Getting Help

If your issue isn't listed:

1. Check [GitHub Issues](https://github.com/msk-access/krewlyzer/issues)
2. Run with `--verbose` for detailed logging
3. Open a new issue with:
   - Command used
   - Error message
   - Krewlyzer version (`krewlyzer --version`)

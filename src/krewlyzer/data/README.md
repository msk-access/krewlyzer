# Krewlyzer Reference Data

This folder contains bundled reference genome and annotation files required for cfDNA feature extraction. Assets are auto-loaded based on the `--genome` flag (hg19/hg38).

> **See Also**: [Installation Guide](https://msk-access.github.io/krewlyzer/installation/) | [Glossary](https://msk-access.github.io/krewlyzer/glossary/)

---

## Directory Structure

```
data/
├── ChromosomeArms/      # Chromosome arm definitions (p/q arms)
├── ChromosomeBins/      # 100kb genomic windows for FSC/FSR
├── OpenChromatinRegion/ # OCF tissue-specific regions
├── WpsAnchors/          # WPS anchor regions (TSS + CTCF)
│   └── GRCh37/
│       └── hg19.wps_anchors.bed.gz     # Genome-wide
├── WpsBackground/       # Alu elements for background stacking
├── MethMark/            # Methylation markers for UXM
├── gc/                  # GC reference files for correction
├── exclude-regions/     # Blacklist regions (centromeres, etc.)
├── genes/               # Gene-grouped BED files for panels
│   └── GRCh37/
│       ├── xs1.genes.bed.gz            # MSK-ACCESS v1 (128 genes)
│       └── xs2.genes.bed.gz            # MSK-ACCESS v2 (146 genes)
├── targets/             # Target region BEDs for panels
│   └── GRCh37/
│       ├── xs1.targets.bed.gz          # MSK-ACCESS v1 targets (probe-A + probe-B)
│       ├── xs2.targets.bed.gz          # MSK-ACCESS v2 targets
│       └── sources/                    # The probe lists both are built from
├── pon/                 # Panel of Normals models
├── DIGEST               # Which krewlyzer version's data this is
├── TFBS/                # Transcription factor binding sites for region entropy
└── ATAC/                # ATAC-seq peaks for region entropy
```

---

## Asset Descriptions

### ChromosomeArms
Chromosome arm boundary BED files for FSD arm-level analysis.
- `hg19.arms.bed` - GRCh37/hg19 arm coordinates
- `hg38.arms.bed` - GRCh38/hg38 arm coordinates

### ChromosomeBins
100kb genomic windows for FSC/FSR bin-based counting.
- `hg19_window_100kb.bed`
- `hg38_window_100kb.bed`

### WpsAnchors
Combined TSS + CTCF anchor regions for WPS foreground profiling.
- `hg19.wps_anchors.bed.gz`
- `hg38.wps_anchors.bed.gz`

There is no file per panel, here or in `TFBS/` and `ATAC/`: a panel run splits the genome-wide
regions by its own targets.

### WpsBackground
Alu element coordinates for WPS background hierarchical stacking.
- `hg19.alu_consensus.bed.gz`
- `hg38.alu_consensus.bed.gz`

### OpenChromatinRegion
Tissue-specific open chromatin regions for OCF analysis.
- `7specificTissue.all.OC.bed` - 7 tissue types (hg19 only)

> **Note**: OCF regions currently hg19 only. Use `--ocr-input` for custom hg38 regions.

### MethMark
Methylation marker BED files from the Loyfer et al. atlas.
- `Markers.U250.hg19.bed.gz` / `Markers.U250.hg38.bed.gz` - the markers UXM reads by default
  (`assets.methylation_markers`)
- `Atlas.U25.l4.*` and `Atlas.U250.l4.*` - the atlas's own marker tables, up to 25 and 250
  markers per cell type, with a `.full` version of each (for hg38, only the `.full` U250 table);
  no code reads them

### gc
What the GC models are fitted against.
- `hg19.not_unique.bed.gz` / `hg38.not_unique.bed.gz` - the places a 100-base read cannot be placed
  in, left out for a whole genome. `scripts/build_not_unique.py` makes them from UCSC's tracks
  `wgEncodeCrgMapabilityAlign100mer` (hg19, up to 2 mismatches) and Umap `k100.Unique.Mappability`
  (hg38, no mismatch); the two therefore differ a little in what they call unique
- `xs1.gc_mask.bed.gz` / `xs2.gc_mask.bed.gz` (GRCh37) - the off-target repeats each panel's probes
  also capture: the 375 families of `captured_families.txt` in UCSC's hg19 repeat table (`rmsk`), each
  copy with 250 bases on either side (`scripts/add_captured_repeats.py`), and on the autosomes the
  1 kb windows still over 10 times the usual depth for their GC. Which they are was read from the
  pooled depth of healthy donors, as a PON is. The GC model is fitted without them, and off target a
  fragment on one counts as 1
- `hg19.wgs.gc_expected.parquet`, `hg19.xs1.gc_expected.parquet`, `hg19.xs2.gc_expected.parquet` -
  how many windows of each length and GC count the model's regions hold, made by
  `krewlyzer build-gc-reference`. A run uses one only for the regions it was counted for, so make
  them again after a change to the lists above, the blacklist or an assay's targets

### exclude-regions
Blacklist regions excluded from analysis (centromeres, telomeres, low-mappability).
- `hg19-blacklist.v2.bed.gz`
- `hg38-blacklist.v2.bed.gz`

### pon
Panel of Normals (PON) models for z-score normalization.
- `GRCh37/xs1.pon.parquet` - MSK-ACCESS v1 (xs1)
- `GRCh37/xs2.pon.parquet` - MSK-ACCESS v2 (xs2)

### targets
Target region BED files for panel sequencing.
- `xs1.targets.bed.gz` - MSK-ACCESS v1 capture probes (probe-A + probe-B)
- `xs2.targets.bed.gz` - MSK-ACCESS v2 capture probes
- `sources/` - the probe lists `scripts/build_targets.py` builds them from (see `targets/README.md`)

### genes
Gene-grouped target regions for gene-centric analysis.
- `xs1.genes.bed.gz` - MSK-ACCESS v1 (128 genes)
- `xs2.genes.bed.gz` - MSK-ACCESS v2 (146 genes)

---

## Auto-Resolution

When using `--genome hg19` or `--genome hg38`, Krewlyzer automatically resolves:

```bash
# These are equivalent:
krewlyzer fsc -i sample.bed.gz -o out/ --genome hg19
krewlyzer fsc -i sample.bed.gz -o out/ \
    --bin-input data/ChromosomeBins/hg19_window_100kb.bed
```

---

## Custom Data Files

Override bundled assets with your own files:

```bash
# Custom bins
krewlyzer fsc -i sample.bed.gz -o out/ --bin-input /path/to/custom.bed

# Custom PON
krewlyzer fsr -i sample.bed.gz -o out/ -P /path/to/custom.pon.parquet

# Custom targets (panel mode)
krewlyzer run-all -i sample.bam -r ref.fa -o out/ \
    --target-regions /path/to/panel_targets.bed
```

---

## Data Sources

- **Blacklists**: [ENCODE Blacklist v2](https://github.com/Boyle-Lab/Blacklist)
- **Chromosome arms**: [UCSC cytoBand](https://hgdownload.soe.ucsc.edu/goldenPath/)
- **Alu elements**: [RepeatMasker](http://www.repeatmasker.org/)
- **Methylation markers**: [Loyfer et al., Nature 2022](https://doi.org/10.1038/s41586-022-04480-x)

---

*Reference: Asset structure inspired by [cfDNAFE](https://github.com/Cuiwanxin1998/cfDNAFE).*

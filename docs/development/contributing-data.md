# Contributing Data Files

This guide explains how to add or modify data files in the Krewlyzer repository.

## Git LFS Setup

The `src/krewlyzer/data/` folder uses **Git LFS** (Large File Storage) for binary files.

### File Types Tracked

```gitattributes
src/krewlyzer/data/**/*.gz filter=lfs diff=lfs merge=lfs -text
src/krewlyzer/data/**/*.parquet filter=lfs diff=lfs merge=lfs -text
src/krewlyzer/data/**/*.bed filter=lfs diff=lfs merge=lfs -text
```

### Prerequisites

1. Install Git LFS:
   ```bash
   # macOS
   brew install git-lfs
   
   # Ubuntu
   apt-get install git-lfs
   ```

2. Initialize LFS in your clone:
   ```bash
   cd krewlyzer
   git lfs install
   ```

### Cloning with LFS

```bash
# Clone with LFS files
git clone https://github.com/msk-access/krewlyzer.git

# If LFS files weren't pulled, fetch them
git lfs pull
```

---

## Adding New Panel Assets

### 1. Target Regions

Place in `src/krewlyzer/data/targets/GRCh37/`. Use the panel's capture probes, not its designed
regions: a fragment is on-target when it overlaps a target. `scripts/build_targets.py` builds the
file from probe lists: put them in the `sources/` folder there, add the assay and its lists to
`SOURCES` in the script, then run it with `--assay`. A list holds the rows of a Picard interval
list without its `@` header lines: tab-separated contig (`1`-`22`, `X` or `Y`, no `chr`), first
base and last base (1-based, both included), then any further fields.

The on-target TFBS and ATAC tables read the genome-wide sites these targets overlap, so a panel
needs no site files of its own. The targets file itself:

```bash
# File: {assay}.targets.bed.gz
# Format: BED3 or BED4
chr1  11166102  11166202  MTOR_exon1
chr1  27022522  27022622  ARID1A_exon1
```

---

## File Format Requirements

| File Type | Format | Index | Notes |
|-----------|--------|-------|-------|
| Targets | BED3/4 | Optional | 0-based coordinates |
| TFBS | BED4 | `.tbi` | Col4 = TF name |
| ATAC | BED4 | `.tbi` | Col4 = cancer type |
| WPS Anchors | BED6 | `.tbi` | TSS/CTCF regions |
| Gene BEDs | BED6 | None | Per-gene exon regions |

### Compression

- Use **bgzip** (not gzip) for indexed files:
  ```bash
  bgzip file.bed
  tabix -p bed file.bed.gz
  ```

- BGZF format is required for tabix indexing

---

## Registering Assets

`AssetManager` in `src/krewlyzer/assets.py` finds a new assay's targets by name, as
`targets/{genome}/{assay}.targets.bed.gz`. Its gene BED also needs the assay added to the ones
`get_bundled_gene_bed` in `src/krewlyzer/core/gene_bed.py` accepts. A new kind of file needs a
lookup in `AssetManager`.

Adding, changing or removing a file that krewlyzer reads changes the digest by which it recognises
a data folder of its own version:

1. Stage the change with `git add`, a removed file's too. The test reads the files git lists, so it
   misses a new file that is not staged.
2. Run `pytest tests/unit/test_external_data_dir.py`. It fails and shows the new value.
3. Write that value to `src/krewlyzer/data/DIGEST` and to `DATA_DIGEST` in `src/krewlyzer/assets.py`.

---

## Committing LFS Files

```bash
# Stage new files, and the digest they change
git add src/krewlyzer/data/targets/GRCh37/new_assay.targets.bed.gz \
    src/krewlyzer/data/DIGEST src/krewlyzer/assets.py

# Verify LFS tracking
git lfs status

# Commit
git commit -m "feat: add new_assay target regions"

# Push (uploads to LFS)
git push origin main
```

---

## Troubleshooting

### "LFS object not found"

```bash
git lfs fetch --all
git lfs checkout
```

### Large clone size

```bash
# Clone without LFS content (faster)
GIT_LFS_SKIP_SMUDGE=1 git clone https://github.com/msk-access/krewlyzer.git

# Pull only needed LFS files
git lfs pull --include="src/krewlyzer/data/gc/**"
```

# Installation

## Quick Reference

| Method | Best For | Includes Data |
|--------|----------|---------------|
| **Docker/Singularity** | Production & HPC | ✅ All bundled |
| **Clone + Install** | Development | ✅ Via Git LFS |
| **pip + Data Clone** | Custom environments | ⚠️ Requires env var |

---

## Option 1: Docker (Recommended)

The easiest way to run Krewlyzer with all dependencies and data:

```bash
# Use a specific release tag (no :latest tag is published)
docker pull ghcr.io/msk-access/krewlyzer:X.Y.Z
```

!!! important "Versioned Tags Only"
    We publish versioned tags only (e.g., `:0.5.3`). There is no `:latest` tag.
    Replace `X.Y.Z` with the version from [releases](https://github.com/msk-access/krewlyzer/releases).

### Running with Docker

```bash
docker run --rm -v $PWD:/data ghcr.io/msk-access/krewlyzer:X.Y.Z \
    run-all -i /data/sample.bam \
    --reference /data/hg19.fa \
    --output /data/results/ \
    --assay xs2
```

!!! tip "Volume Mounting"
    Use `-v $PWD:/data` to mount your current directory. All paths use the `/data/` prefix. For Nextflow pipelines, volume mounting is automatic.

---

## Option 2: Singularity/Apptainer (HPC)

For HPC clusters where Docker isn't available:

```bash
# Pull and convert to Singularity Image Format (SIF)
singularity pull krewlyzer.sif docker://ghcr.io/msk-access/krewlyzer:X.Y.Z

# Or using Apptainer (newer name for Singularity)
apptainer pull krewlyzer.sif docker://ghcr.io/msk-access/krewlyzer:X.Y.Z
```

### Running with Singularity

```bash
singularity exec krewlyzer.sif krewlyzer run-all \
    -i /path/to/sample.bam \
    --reference /path/to/hg19.fa \
    --output /path/to/results/ \
    --assay xs2
```

!!! tip "HPC Bind Paths"
    Singularity auto-binds `$HOME`, `/tmp`, and `$PWD`. For other paths, use `-B /scratch:/scratch`.

---

## Option 3: Clone Repository

Full installation with bundled data (for development or when Docker isn't available):

```bash
# Clone repository with LFS data
git clone https://github.com/msk-access/krewlyzer.git
cd krewlyzer
git lfs pull

# Install in development mode
pip install -e .

# Verify
krewlyzer --version
```

!!! info "Why This Works Without Configuration"
    With `pip install -e .` (editable mode), Python runs code directly from the source directory.
    Asset paths resolve to `src/krewlyzer/data/` where all LFS files exist.

!!! note "Which commit an install names"
    Every sample's record names the commit of the code that made it (`krewlyzer_commit`), and
    `build-pon` runs only from code that names one, with no uncommitted changes. An editable
    install reads the checkout's commit, and whether it has uncommitted changes, from git each
    time it runs. A plain `pip install .` names none, and run-all then extracts every sample again
    rather than reuse a BED no commit vouches for. The release wheels and the Docker image name
    theirs. A build of your own names one only when given both `KREWLYZER_BUILD_COMMIT` (the full
    SHA) and `KREWLYZER_BUILD_DIRTY` (`true` or `false`), and stops on the first without the
    second.

---

## Option 4: pip Install + Data Clone

For environments where you want PyPI code with external data:

### Step 1: Install Package

```bash
pip install krewlyzer
```

### Step 2: Clone Data Repository

```bash
# Shallow clone (faster, code not needed)
VERSION="$(krewlyzer --version | cut -d' ' -f2)"
git clone --depth 1 --branch "$VERSION" \
    https://github.com/msk-access/krewlyzer.git ~/.krewlyzer-data-"$VERSION" \
    && cd ~/.krewlyzer-data-"$VERSION" && git lfs pull
```

If git says the folder already exists, that release was cloned before: go to the folder and take
Step 3. After any other error, delete the folder, which is not complete, and run the commands again.

The clone takes the data of the release you installed. krewlyzer refuses the data of another
version, so after each upgrade take Steps 2 and 3 again. The earlier clone stays as it was, for the
runs still using it and for going back to that release: delete it once neither needs it.

Do not update a clone in place. `git checkout` reports success even when it could not replace a
file, which leaves the new version's `DIGEST` beside the earlier data, and krewlyzer cannot tell.
A run still going when the files change can also use some of each version, and its record can name
the new targets for work done with the earlier ones.

If you installed from a commit and not a release, take the data of that commit, as the data of the
release whose number it reports may differ:

```bash
git clone --no-checkout https://github.com/msk-access/krewlyzer.git ~/.krewlyzer-data-COMMIT \
    && cd ~/.krewlyzer-data-COMMIT && git checkout COMMIT && git lfs pull
```

### Step 3: Configure Environment Variable

```bash
# From the clone's folder: set it for this session, and in the shell profile for later ones
cd src/krewlyzer/data && export KREWLYZER_DATA_DIR="$PWD" \
    && printf 'export KREWLYZER_DATA_DIR=%q\n' "$KREWLYZER_DATA_DIR" >> ~/.bashrc
```

!!! warning "Required for pip Install"
    The `KREWLYZER_DATA_DIR` environment variable is **required** when installing via pip.
    The wheel carries no `data/` folder. Without the variable, an assay's bundled targets
    and the genome's default blacklist cannot be found, and a run that needs either stops
    with an error naming the missing folder. Passing them explicitly (`-T`, `-x`) clears
    those two errors only: the PON, GC reference, gene BED and WPS anchors are bundled too,
    and a run without them records each stage it could not do.

---

## Requirements

- **OS**: Linux or macOS (tested on Ubuntu 20.04+, macOS 12+)
- **Python**: 3.10+
- **RAM**: ≥16GB recommended for large BAM files
- **Reference**: Indexed FASTA file (hg19 or hg38)

---

## Reference Genome Setup

Download and index the reference genome:

=== "hg19 (GRCh37)"
    ```bash
    wget https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.fa.gz
    gunzip hg19.fa.gz
    samtools faidx hg19.fa
    ```

=== "hg38 (GRCh38)"
    ```bash
    wget https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz
    gunzip hg38.fa.gz
    samtools faidx hg38.fa
    ```

---

## Bundled Data Files

Krewlyzer includes annotation files in `src/krewlyzer/data/`:

| Directory | Contents |
|-----------|----------|
| `ChromosomeBins/` | 100kb genome bins (hg19, hg38) |
| `ChromosomeArms/` | Chromosome arm definitions |
| `WpsAnchors/` | WPS anchor regions (TSS + CTCF) |
| `OpenChromatinRegion/` | Tissue-specific OCR for OCF |
| `MethMark/` | Methylation markers for UXM |
| `pon/` | Panel of Normals models |
| `TFBS/` | GTRD meta-clusters for region entropy |
| `ATAC/` | TCGA ATAC peaks for region entropy |

---

## Troubleshooting

### "Asset not found" or "PON not found"

If you installed via `pip install krewlyzer`, you need to set up the data directory, as in
[Step 2](#step-2-clone-data-repository) and [Step 3](#step-3-configure-environment-variable).

### "KREWLYZER_DATA_DIR holds the data of another krewlyzer version"

`KREWLYZER_DATA_DIR` still names the clone of the version you upgraded from. Clone this version's
data and point the variable at it, as in [Step 2](#step-2-clone-data-repository) and
[Step 3](#step-3-configure-environment-variable). A data folder of your own making is refused as well,
unless it holds the `DIGEST` file of this version's `src/krewlyzer/data/`: copy that file only
if the folder's files are this version's.

### "ModuleNotFoundError: krewlyzer._core"

The Rust extension failed to build. Ensure you have:

- Python 3.10+
- C compiler (`gcc` or `clang`)
- Rust toolchain (install via [rustup](https://rustup.rs/))

Reinstall with verbose output:

```bash
pip install krewlyzer -v
```

### "htslib not found"

Install htslib development files:

=== "Ubuntu/Debian"
    ```bash
    sudo apt-get install libhts-dev
    ```

=== "macOS"
    ```bash
    brew install htslib
    ```

### Memory Errors

For large BAM files, increase available memory or reduce the thread count:

```bash
krewlyzer extract -i sample.bam -r hg19.fa -o output/ --threads 4
```

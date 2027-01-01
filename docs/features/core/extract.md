# Fragment Extraction

**Command**: `krewlyzer extract`

!!! info "Plain English"
    Extract converts your BAM file into cfDNA fragments with quality information.
    It's the first step for most analyses—think of it as "preprocessing" your sequencing data.

    **Key output**: `.bed.gz` file containing fragment coordinates and GC, and the GC model fitted on them.

---

## Purpose
The `extract` module serves as the entry point for most analysis workflows. It processes a BAM file to extract valid cell-free DNA (cfDNA) fragments and saves them in a standardized, compressed BED format with GC content.

---

## Processing Flowchart

```mermaid
flowchart LR
    BAM[BAM File] --> RUST[Rust Backend]
    REF[Reference FASTA] --> RUST
    GC_REF["Places a GC model leaves out"] --> RUST
    
    RUST --> BED["sample.bed.gz"]
    RUST --> META["metadata.tsv"]
    RUST --> MODEL["gc_model.parquet"]
    
    subgraph "With --target-regions"
        TARGETS[Target BED] --> RUST
        RUST --> GC_ON["gc_model.ontarget.parquet"]
    end
```

---

## Biological Context
Raw sequencing data (BAM) contains reads that must be paired and filtered to reconstruct physical DNA fragments. This step standardizes the data, removing PCR duplicates and low-quality mappings, ensuring downstream analysis focuses on high-confidence unique molecules.

---

## Usage
```bash
krewlyzer extract -i sample.bam -r hg19.fa -o output_dir/ [options]
```

## Options

| Option | Short | Type | Default | Description |
|--------|-------|------|---------|-------------|
| `--input` | `-i` | PATH | *required* | Input BAM file |
| `--reference` | `-r` | PATH | *required* | Reference genome FASTA (indexed) |
| `--output` | `-o` | PATH | *required* | Output directory |
| `--genome` | `-G` | TEXT | hg19 | Genome build for bundled assets (targets, blacklist, the places a GC model leaves out); an unknown build is an error, and so is a bundled file the run needs that is missing (see `--assay` and `--exclude-regions`) |
| `--assay` | `-A` | TEXT | | Assay code (xs1/xs2) for auto-loading bundled targets. A named assay whose bundled targets are missing is an error, not WGS; `wgs` has none by design |
| `--target-regions` | `-T` | PATH | | Target BED (panel mode: one GC model per population) |
| `--skip-target-regions` | | FLAG | | Disable panel mode even when --assay is specified |
| `--gc-correct` | | FLAG | True | Fit a [GC model](../../guides/gc-correction.md) for each population. The list of places the model leaves out (for a whole genome, or for XS1 and XS2) must then be in the data folder (`KREWLYZER_DATA_DIR`, or the copy in the package): a missing one, an unfetched LFS pointer, or a file that cannot be read, fails the run before the pass over the BAM. `--no-gc-correct` skips only the models: `--assay` targets and the blacklist still apply, as in `run-all` |
| `--exclude-regions` | `-x` | PATH | bundled blacklist | BED file of regions to exclude (default: the genome's bundled blacklist, with or without `--gc-correct`; if it is missing, that is an error). To exclude nothing, pass an empty file or `/dev/null`. A directory is refused, and so is anything else not a regular file (a pipe, as process substitution gives, or a device, which may never end). So is a file with a line that cannot be read (fewer than 3 tab-separated fields, a coordinate that is not a whole number or is above 2147483647, an end not past its start), named with its line |
| `--mapq` | `-q` | INT | 20 | Minimum mapping quality |
| `--minlen` | | INT | 65 | Minimum fragment length |
| `--maxlen` | | INT | 1000 | Maximum fragment length |
| `--skip-duplicates` | | FLAG | True | Skip duplicate reads |
| `--require-proper-pair` | | FLAG | True | Require proper read pairs |
| `--fragment-export` | | FLAG | | Also write `{sample}.fragments.parquet`, [a row for each fragment](#the-fragments-file) |
| `--sample-name` | `-s` | TEXT | | Override sample name |
| `--verbose` | `-v` | FLAG | | Enable verbose logging |
| `--threads` | `-t` | INT | 0 | Number of threads (0=all) |

---

## Output Files

| File | Description |
|------|-------------|
| `{sample}.bed.gz` | [One line for each fragment](#the-fragment-bed): its place and its GC, block-gzipped |
| `{sample}.bed.gz.tbi` | Tabix index for random access |
| `{sample}.metadata.tsv`  | Run statistics and configuration (tabular) |
| `{sample}.gc_model.parquet`, `{sample}.gc_model.ontarget.parquet` | The [GC model](../../reference/output-files.md#gc-models) of the off-target fragments and, with targets, of the on-target ones: for each population with [enough fragments](../../reference/output-files.md#gc-models) to fit it on. Not with `--no-gc-correct` |
| `{sample}.fragments.parquet` | With `--fragment-export`: a row for each line of the BED |

`{sample}.metadata.*` is the sample's record, and downstream's completion marker. It repeats the
filters this run applied (`filters_mapq`, `filters_min_length`, `filters_max_length`,
`filters_skip_duplicates`, `filters_require_proper_pair`, and `filters_blacklist_sha256`, the
blacklist's SHA-256) and names each population's GC model, or says why it has none
(`gc_model_offtarget`, `gc_model_ontarget`).

`extract` refuses, before writing anything, a folder that holds any feature table for the sample
(UXM's aside: it reads the BAM at a fixed mapq, never the BED) or whose record run-all or a single
tool has written into: a new BED would leave the tables made from the old one looking current, and
replacing that record would drop its provenance and stage columns. Rerunning `extract` over a
folder it wrote alone is allowed, with the same genome, assay, targets, format and filters; other
filters are refused like any other setting. The targets are compared by file name and by their
intervals (`target_regions_sha256`): another `targets.bed` of the same name is refused, and the same
file at another path, as Nextflow stages it, is accepted. run-all reuses a BED `extract` wrote only when the
filters match; with others it is refused. It also reuses one only when the record names this run's
commit and neither run had uncommitted changes (`krewlyzer_commit`, `krewlyzer_dirty`); otherwise
it extracts the BED again, with its GC models and motif tables, so the record never names code
that did not make them. From a tree with uncommitted changes, or an install that names no commit
(a plain `pip install .`), every run-all extracts again.

A record written before `target_regions_sha256` names its target BED by file name only, which
cannot show which target BED split the BED. run-all extracts such a BED again, under this run's
target BED, and rewrites or removes every table it was split for: a panel folder from an earlier
release is extracted again on its first run-all, one more read of the BAM. Whenever run-all
extracts again, it first removes, with the earlier record, the earlier run's tables made from the
BED it replaces, and UXM's, which reads the BAM, unless that record names this run's code. A run-all
stopped after moving the new BED in (a time limit, a preempted node) leaves that BED and its
record with none of them beside it until the next run-all, not the earlier run's tables under a
record naming this run's code. The tools reading the BED
cannot extract: under such a record, the folder's or the one beside
a BED they are given from another folder, they compare the target BED by name only and say so
in a WARNING, and their on-target tables are corrected with the GC
model fitted on the earlier split until run-all extracts the BED again. Both refuse a folder where the BED, its index, the record,
a GC model or the fragments file is a link to a file elsewhere: every check would read it as this folder's own,
and the record is stamped in place, through the link into the other folder.

A rerun writes its BED, index, GC models, fragments file and record into a hidden folder inside the output
folder (`.{sample}.extracting.*`) and moves them in only once every one is written, so a rerun
that fails before then (a BAM damaged mid-file, a full disk while the BED, its index, a GC
model or the record is written, a bundled GC file that cannot be read, Ctrl-C) exits non-zero and
leaves the earlier files byte-identical, still matching each other. Only a population with too few
fragments for a fit writes no model and goes on with a warning; like any rerun
that writes none, it removes the earlier one. The earlier record is removed before anything moves
and the new one moves in last, so a record is in the folder only once every other file of its run
is. If a move
itself fails, or is interrupted, the folder holds no record, so
nothing vouches for what is left, and the error says to run again into a fresh output folder (a
folder holding feature tables refuses `extract` and run-all without a record). With
`--output-format both`, a move failing between the record's two copies leaves the new set whole,
and the error names the copy that is in; if a copy of the earlier record cannot be removed, nothing
has moved, and the error names the copies left. A successful rerun replaces the index, and removes
the earlier GC models whether or not it fitted its own, since a model belongs to the BED it was fitted
on. The
earlier BED stays until the new one is moved in, so the folder needs room for both. The hidden
folder is removed however the run fails, unless the process is ended by a signal (a scheduler's
time limit or cancellation, `kill`): then it is left behind, with what it held, a BED among it.
Nothing reads it, and the next extraction of the sample into the folder names it in a warning;
once no extraction is running into the folder, it can be deleted. run-all's extraction, and the
PON build's for each donor, work the same way.

`--chromosomes` was removed. It was accepted and ignored, so a run asking for one chromosome
wrote the whole genome; it is now refused as an unknown option. There is no chromosome subset:
to lower memory, lower `--threads`.

### The Fragment BED

`{sample}.bed.gz` has six tab-separated columns and no header, sorted by contig and start:

| Column | Description |
|--------|-------------|
| `chrom`, `start`, `end` | The fragment, 0-based and half-open |
| `gc` | GC fraction of all its bases on the reference, to 4 decimals. `NA` where the reference has no A, C, G or T there, or lacks the contig |
| `gc_count` | How many of its bases are G or C, without the outer 10 on each side: with the length, what the [GC model](../../guides/gc-correction.md) looks it up by. `.` where one of the bases counted is unknown (N), or fewer than 20 are left to count |
| `captured_repeat` | `1` where the fragment shares a base with a repeat that the panel's probes also capture ([listed for XS1 and XS2 on hg19](../../guides/gc-correction.md)), else `0`. Off target such a fragment counts as 1 in every GC-weighted value. `0` throughout without targets, or without a list for them |

Every feature but the motifs, mFSD and UXM is computed from this file. A line that is not of this form
is an error that names it, and no table is written. So is a BED of an earlier version, which has fewer
columns: extract the sample again.

### The Fragments File

The BED keeps six values of each fragment. `--fragment-export` also
writes `{sample}.fragments.parquet`, with what else the fragment's two reads say of it: how they
align, their qualities, clips and first 8 bases, the raw reads behind a consensus read, and the
fragment's distance to the nearest target. Row *i* of the file is line *i* of the BED.
[Output files](../../reference/output-files.md#fragments) lists its 50 columns and shows how to read
one region of it.

- No feature is computed from it, and no other output changes when it is written.
- It is as sensitive as the BAM. Keep it where the BAM may be kept.
- Expect 12 to 16 bytes a fragment: about 150 MB for 10 million fragments. Before the pass over the BAM,
  the run stops if the disk has less than 17 bytes free for every two reads that the BAM's index
  counts. It does not see a quota. A CRAM's index counts no reads, so there the run says that
  nothing was checked, and goes on.
- It is one set with its BED. `run-all` keeps both when it reuses the BED, with or without the flag.
  When it extracts again without the flag, it removes the earlier file and names it in a warning. With
  the flag, over a BED that has none, it extracts again.
- The record says whether the run wrote one: `fragment_export_status` is `ran` or `not_requested`.

### How a Fragment's Two Reads Are Used

A fragment is written once, from its read 1: that read's outer end and the aligner's template
length give the interval. Its two reads are joined by name as the BAM is read, and the log says how
they compare:

| In the log | The fragment is written | Meaning |
|------------|:---:|---------|
| pairs agree | yes | Both reads pass the filters, and their outermost bases are the interval written |
| pairs that do not | yes | Both pass, and their outermost bases are another interval |
| no read 2 joined | yes | Read 1 passes and no read 2 was joined to it |
| read 2 refused | yes | Read 2 fails MAPQ, or the duplicate or proper-pair filter |
| no read 1 joined | **no** | Read 2 passes and no read 1 was joined to it |
| read 1 refused | **no** | Read 2 passes; read 1 fails MAPQ, or the duplicate or proper-pair filter |

A read is joined to none when the BAM lacks its mate, or holds it unmapped, QC-fail or with a template
length outside the limits. Such a read 2 is a fragment that `extract` loses today, as is one whose
read 1 is refused. A read can also miss a mate that the BAM does hold: when the two start further
apart than the maximum length, when several fragments share one name, or when a mate position is wrong
within the maximum length of one of the 10 Mb borders between the parts that threads read. If both
pass, each is then counted in its own row and nothing is lost: the fragment is written from its read 1.

Fragments that the blacklist excludes are in none of the counts. The end motifs come from every read
that passes and is at least as long as a motif, so a lost fragment still gives one unless its read is
shorter. XS1's come from the reference instead, whatever the read's length: see the next section.

### Reads That Marianas Trimmed (XS1)

Marianas, which makes XS1's consensus reads, deletes 3 bases from both ends of each one it writes,
after it has removed the UMI. Its reads therefore place a fragment 3 bases inside its own ends: 6
bases too short, with bases 4 to 7 where its end motif should be. Extraction puts the 3 bases back
at each end of every read whose name starts with `Marianas:`. No other read changes.

- **Position and length** reach 3 bases further at both ends. The length limits, the blacklist, the
  targets and GC all use the fragment as restored.
- **Motifs** come from the reference, because the reads no longer hold those bases. A variant in the
  last bases of a fragment is therefore not seen in its motif.
- **At a contig's end** a fragment is restored only as far as the contig goes, and an end that lies
  past it gives no motif. Nor does any end on a contig that the reference lacks. A warning says how
  many there are.

The UMI is not used, nor the positions in the read's name. XS2's reads (fgbio) are not trimmed. XS1
and XS2 end-motif tables still differ for reasons other than the trim, so do not compare one with
the other.

---

## Panel Mode (--assay or --target-regions)

For targeted sequencing panels (MSK-ACCESS), use `--assay` to auto-load bundled targets, or `--target-regions` for a custom target file:

```bash
# Recommended: Auto-load bundled targets for xs2 assay
krewlyzer extract -i sample.bam -r hg19.fa -o output/ --assay xs2

# Alternative: Explicit target file
krewlyzer extract -i sample.bam -r hg19.fa -o output/ \
    --target-regions MSK-ACCESS_targets.bed
```

### Why This Matters

```mermaid
flowchart TB
    subgraph "Without --target-regions"
        ALL[All Fragments] --> GC_ALL["GC model biased by capture"]
        GC_ALL --> BAD["❌ Incorrect correction"]
    end
    
    subgraph "With --target-regions"
        OFF[Off-Target Only] --> GC_OFF["GC model from unbiased reads"]
        GC_OFF --> GOOD["✅ Accurate correction"]
    end
```

**Problem**: On-target fragments carry the probes' GC bias, and off-target ones do not. One model for both would fit neither.

**Solution**: With `--target-regions`, extraction fits two GC models, each from its own population's fragments: each against the windows that population could have come from. Every table weights each fragment by its own population's model ([GC correction](../../guides/gc-correction.md#panel-data-target-regions)).

### Outputs in Panel Mode

| Output | Description |
|--------|-------------|
| `sample.gc_model.parquet` | The GC model of the **off-target** fragments |
| `sample.gc_model.ontarget.parquet` | The GC model of the **on-target** fragments, fitted against the targets' GC |
| `sample.bed.gz` | All fragments (on + off-target) |

!!! tip
    Every table weights each fragment by its own population's model. For `krewlyzer mfsd`, give
    both: `--gc-model` the off-target one, `--gc-model-ontarget` the on-target one, with the assay (`--assay`) for XS1 and XS2, which
    finds the targets and the list of captured repeats, or your own targets (`--target-regions`). run-all passes them itself.

!!! important
    The BED file contains all fragments. Target filtering happens **per-tool** using the same `--target-regions` flag in FSC, FSD, WPS, etc.

---

## BAM Compatibility

### Duplex/Consensus BAMs

If you're using duplex or consensus BAMs, disable the proper pair filter:

```bash
krewlyzer extract -i duplex.bam -r hg19.fa -o output/ \
    --no-require-proper-pair
```

| BAM Type | Proper Pairs? | Flag Needed? |
|----------|---------------|--------------|
| Standard WGS | ✅ Yes | Default works |
| Standard Panel | ✅ Yes | Default works |
| Duplex/UMI | ❌ No | `--no-require-proper-pair` |
| Consensus | ❌ No | `--no-require-proper-pair` |

### Auto-Detection

The `run-all` command automatically detects BAM compatibility issues and suggests the correct flags.

---

## See Also

- [GC Correction](../../guides/gc-correction.md) - How the models are fitted and used
- [Troubleshooting](../../resources/troubleshooting.md) - Common issues
- [Glossary](../../reference/glossary.md) - Terminology reference

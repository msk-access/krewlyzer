# Target Regions Directory

The capture targets bundled for each assay, by genome build. An assay's targets are resolved
from here by `--assay` and `--genome` (`AssetManager.get_target_bed`), or from the folder that
`KREWLYZER_DATA_DIR` names.

## Files

| Assay | File |
|-------|------|
| `xs1` (MSK-ACCESS V1) | `GRCh37/xs1.targets.bed.gz` |
| `xs2` (MSK-ACCESS V2) | `GRCh37/xs2.targets.bed.gz` |

No targets are bundled for GRCh38: a run with `--assay xs1` or `xs2` on that build is refused,
never run as WGS.

## What they are

The capture probes of each panel, not the regions it was designed to cover: a fragment caught by
the part of a probe that reaches past a designed region is on-target all the same, and a designed
base that no probe covers is not a target. Each probe is one row, padded on both
sides by the `PAD` of `scripts/build_targets.py`, and probes may overlap or repeat.

They are built from the probe lists in `GRCh37/sources/`, which are the rows of the panels' Picard
interval lists (1-based, both ends included):

| Assay | Probe lists |
|-------|-------------|
| `xs1` | `xs1.probe-A.intervals.tsv`, `xs1.probe-B.intervals.tsv` |
| `xs2` | `xs2.probes.intervals.tsv` |

To rebuild one after its probe lists or the padding change:

```bash
python scripts/build_targets.py --assay xs2
```

A test rebuilds both and compares them with the bundled files. Changing either file changes its
digest (below), so every PON built on it has to be built again.

## How a targets file is read

One reader (`rust/src/region_file.rs`) reads every targets file, bundled or given with
`--target-regions`, for every route:

- a line needs at least 3 tab-separated fields: contig, start, end (0-based, half-open); further
  fields, such as a name, are ignored;
- coordinates are non-negative integers up to 2147483647, and an end is larger than its start (a zero-length entry
  covers no base); anything else is an error naming the file and the line, as is a file with no
  interval;
- blank lines and `#`, `track` and `browser` lines are skipped;
- contigs are compared with every leading `chr` removed, and every contig is kept.

A fragment is on-target when it shares at least one base with a target, in every table.

## The targets digest

A run and a PON record the targets as `target_regions_sha256`: a digest of the parsed intervals,
sorted, duplicates kept, with every leading `chr` removed from each contig. The same targets plain
or gzipped, `chr`-named or not, in any order, give one digest; a duplicated interval changes it.
It does not cover the file's name, its comments, or any field after the third.

Scoring refuses a PON whose digest differs from the run's (see `docs/reference/pon-models.md`,
"Targets compatibility"). A PON that records no digest, the bundled ones included, is refused
until it is rebuilt.

## PONs

The PONs built on these targets are in the adjacent `pon/` folder, by build and variant:
`pon/GRCh37/all_unique/xs1.all_unique.pon.parquet`, and likewise for `duplex` and `xs2`.

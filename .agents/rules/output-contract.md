---
description: What downstream consumers rely on, and how to change it safely
alwaysApply: false
---

# Output contract

The immediate consumer is `kreview`. It reads **Parquet only** — its own rules
forbid `features.json` — and resolves each sample as
`{results_dir}/{sample_id}/{sample_id}{suffix}`.

Two properties make this contract unusually unforgiving:

**`.metadata.parquet` is a completion marker.** A sample lacking it is dropped
from the cohort silently. Not warned about, not errored on — the sample simply
never enters the analysis.

**Every reader swallows exceptions** and yields an empty feature dict. A
malformed table degrades to missing columns rather than a crash. So a defect
travels all the way to a model fit without anyone seeing it, and nothing
downstream can tell us we shipped something wrong.

That is why the contract is asserted here: `src/krewlyzer/validate/contract.py`
declares it, and `krewlyzer validate-output` checks it.

## Changing the contract

- **Adding a table or renaming a suffix** needs an entry in `contract.py` *and*,
  for a table kreview reads, a matching declaration there. A suffix nothing
  declares is a suffix nothing reads.
- **Every table krewlyzer writes gets column rules**, whether or not kreview
  reads it: a wrong value is a defect whoever reads it, and UXM ships in
  Parquet and `features.json`. Whether a missing table is a fault
  (`TableRule.consumed`) sets only the severity of its absence and of the stage
  findings about it. It is true for every table kreview reads (kreview's own
  `source_file` declarations), and for the genome-wide OCF table and the three
  OCF `.sync` tables, which kreview does not read. Every run with OCF writes the
  genome-wide table and its `.sync`, so an absent one is a table the run
  dropped; the on- and off-target `.sync` are written with the summaries kreview
  reads, only when a fragment end of that kind falls in an OCF region, so a run
  without targets is reported missing them as it is the summaries (#110). Eleven tables have no
  rules yet (`NOT_CONSUMED`: mFSD, FSC e1only, `fsc_counts` and its on-target
  copy, `correction_factors`, the two GC models, and the TFBS and ATAC `.sync` tables and their
  on-target copies) and are only listed.
- **Adding a numeric column** requires choosing its `vary` (`ColumnRule.vary`;
  the default is `Vary.CROSS`). If it is legitimately constant, `Vary.NEVER`
  demands a written `constant_reason` — silencing a degeneracy finding should
  cost a sentence the next person can judge. A column that is legitimately
  **mostly NaN** (WPS `prot_frac_tf` on panel data) takes a written
  `sparse_reason` instead: the gate then judges it only on samples that have
  values, and reports a SKIP quoting the reason when none do. Add
  `sparse_only_unscored` when the emptiness is a missing PON's (TFBS and ATAC
  `z_score`), so a scored sample left empty is still judged. Without a reason,
  an all-NaN column is identical in every sample — an error.
- **Changing a value's semantics** (a boundary, a denominator, a units change)
  is a release-note event. Precedent: the region-MDS E1 entry, which carries an
  explicit "values are not comparable" warning.

## Things that look like bugs and are not

- **WPS and the fragments file are Parquet-only by design.** Do not "fix" them
  to honour `--output-format`.
- **`ultra_long` (401-1000bp) is deliberate**, added for necrosis and fetal
  cfDNA detection. The 1000bp ceiling is load-bearing.
- **Channels are non-overlapping on purpose** — overlapping ones would make the
  ML features collinear.

## Known divergences

Recorded in `src/krewlyzer/validate/claims.py` under `KNOWN_DIVERGENCES`, which
asserts they are *still* present so that fixing one fails the test and forces
the entry out rather than leaving a stale note. Two today: the GC length-bin
ceiling, and `mono_nucl` meaning 150-220bp genome-wide but 150-259bp per gene.

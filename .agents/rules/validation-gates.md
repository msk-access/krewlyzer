---
description: What each gate catches, what it cannot, and the order to run them in
alwaysApply: false
---

# Validation gates

`AGENTS.md` lists which gate applies to which change. This file is about the
part that keeps going wrong: the **order** they must run in, and what each one
is blind to.

## Order matters more than the list

```bash
maturin develop --release --manifest-path rust/Cargo.toml   # 1. rebuild
pytest tests/ -q                                            # 2. then test
cargo test --manifest-path rust/Cargo.toml                  # 3. reads source
```

**Step 1 is not optional after any `rust/src/` change.** `pytest` imports
whatever `.so` was built last, so skipping the rebuild means the Python suite is
testing the *previous* binary and passing for the wrong reason. `cargo test`
reads the source directly and is unaffected — which is exactly why the two can
disagree, and why **Python passing is the weaker signal**.

In a checkout, every `krewlyzer` command, and so every test that goes through
the CLI, refuses an extension built from other Rust sources than the checkout's
(`krewlyzer.identity.check_extension_is_current`, which hashes `rust/src`,
`Cargo.toml` and `Cargo.lock` as `rust/build.rs` did for the binary). A test
that calls Python functions directly is not checked, and an installed package
has no sources beside it to compare with.

This bites hardest when switching branches. A suite that passed on branch A and
fails on branch B — or vice versa — is usually a stale extension, not a real
difference. Rebuild before believing either result.

## What each gate cannot catch

| Gate | Blind to |
|---|---|
| `pytest tests/ -q` | Anything in Rust you did not rebuild. Also every test that passes vacuously — see below. In a tree with uncommitted edits, or an install that names no commit, the tests that take `own_code` (a kept cache rebuilt from the donors a build's worker processes made) skip: build-pon refuses donors made by such code (#99). The tests that build a PON, or rerun run-all over its own work, run as one clean commit (`clean_commit`), since build-pon runs from no other code and run-all reuses no other code's work: they cannot see what that code's identity does. Run them from a commit, as CI does |
| `cargo test` | Any path only reachable through the Python API, and anything about the *bundled assets*, which it never loads |
| `black` / `ruff` / `mypy` | Only `src/krewlyzer/` and `tests/` are checked in CI. `scripts/` is **not** linted |
| `check_output_format.py` | Whether a CLI *exposes* an option — it only verifies internal call sites forward it |
| `nextflow lint` | What only a run shows. Each passed with no error, measured: an input a module declares and its command never uses, a channel of the wrong tuple shape, a misspelt flag on a command line. It fails on errors, not on its warnings |
| `test_claims_registry.py` | A number that appears in a doc but has no registry entry. The registry only checks what it knows about |
| `validate-output` | A single sample. Degeneracy is cross-sample by nature; use `validate-cohort`. Of a rerun into a used folder it sees another format (`FORMAT.MIXED`, where the record holds `table_formats`) and a stage's table the rerun did not write (`STAGE.STALE_TABLE`, `STAGE.UNEXPECTED_TABLE`; WARN for UXM and the tables without column rules), but another assay, targets or genome leaves nothing it can read. The pipeline runs no `validate-output` on the published folder, so run it on `--outdir` yourself. The values of the nine tables with no column rules yet (`NOT_CONSUMED`: mFSD, the TFBS and ATAC `.sync` tables, and four more). And `FLAT` counts `NaN` as a value, so a column constant wherever it was measured passes if any row was not. UXM's columns must differ between samples, not between markers, so one sample's UXM table whose every marker reads the same passes; what UXM promises per marker is checked instead (`UXM.UXM_SHARES_FOLLOW_TOTAL`) |
| `validate-cohort` | A column declared mostly empty (`sparse_reason`; today `prot_frac_tf`, and TFBS's and ATAC's `z_score`) is judged only on the samples whose rows it read hold a value, and a PON's column (`sparse_only_unscored`) also on every sample a PON scored. A defect that empties it in most samples passes if the rest still vary. When none hold a value, the column is a SKIP, never an error; when fewer than `--min-samples` do, only the comparison between samples is a SKIP, and a column constant down the rows of every sample that holds a value is still a `FLAT` error. The pipeline runs it with `--exit-zero`, and its warnings leave SKIPs out, so they are only in `cohort.validation.json`: read that, not the exit code |
| `check_phi_guard.sh` | Identifiers inside `.gitleaks.toml` itself — gitleaks skips its own config. Of home and cluster paths (assertion 5): an LFS payload, plain text included, and what is inside a compressed tracked file (a BAM, a gzip, a PDF stream); a path added in one commit and removed in a later one, since it reads the final tree and a merge commit keeps both; a commit message; edits not yet staged, since it reads the index; anything before CI, since the hooks do not run it; a folder it does not list; a name after a variable (`${USER:-name}`); a username outside a path (`user@host`, `~user`, a pasted prompt), and a Windows path |

## What a review has to ask

Every gate above passed on #89, and so did our own reviews, each of which read one commit's diff.
The automated PR review read the whole branch and found four real defects, all four in the
branch's **first** commit. Two rules follow:

- **Review the whole branch,** `git merge-base origin/develop HEAD`..`HEAD`, not the newest
  commit. Give the reviewer the code and these questions, not your conclusions or an "out of
  scope" list: those point it where you already looked.
- **The PR's automated review is part of the gate.** Read it before calling the PR ready and say
  what it found.

Then ask these five, every time. Each is a defect from #89 that every gate passed:

1. **Leftover state.** Run it again into a directory an earlier run used: what does it find
   there, and will it read it? An empty GC fit wrote no factor table, so the previous run's table
   was used, and the metadata recorded the correction as applied.
2. **Sibling paths.** Where else is the same question answered: in-process against
   `--from-outputs`, run-all against a single tool, Rust against Python? Do they agree? The
   in-process PON build refused a panel donor without on-target factors; `--from-outputs`
   accepted it.
3. **Outcome or intent.** Is every *found*, *applied* or *succeeded* flag set from what happened?
   A factor table counted as found because the file existed, even when it could not be read.
4. **Where errors land.** Follow each new error up to whatever catches it. If that code logs and
   carries on, the error is silent again. The strict loader raised; gene FSC, panel WPS, TFBS and
   ATAC each caught it and continued.
5. **Claims against code.** For every *strict*, *validates* or *always* in a comment, docstring or
   CHANGELOG entry, does the code do all of it? The "strict" loaders never required
   `length_bin_max`.

## A test that passes proves nothing until it has failed

Every significant defect in this repo was *present, plausible, and passing*.
Adding a test that passes on fixed code tells you nothing about whether it would
have caught the bug.

**Revert the fix, watch the test fail, restore the fix.** It takes one rebuild
and it is the only reliable check. Real examples from this repo:

- A conservation suite reported *"exact match: True"* on **zero fragments**,
  because the BAM's proper-pair flag filtered everything out. Caught only by
  printing counts alongside the verdict.
- A first pass at the FSC band tests had **10 of 12 passing against the broken
  code** — a fragment in the wrong channel still sums correctly, so partition
  and ratio checks cannot see a routing bug.
- Three E1 tests built `RegionInfo` by hand and never called `parse_gene_bed`,
  so the entire format-detection path was untested and a column-count change
  silently disabled strand handling.

If you cannot make a new test fail, you have not established what it tests.

## Strict xfail as a forcing function

Pin a known defect with `@pytest.mark.xfail(strict=True)`. When the fix lands
the test **XPASSes and fails the build**, forcing the marker out. A non-strict
xfail rots silently instead.

## Assets are not covered by the Python gates

`pyproject.toml` excludes `data/` from the wheel, so the installed package has
no assets and anything resolving paths through `krewlyzer.__file__` finds
nothing in CI. Tests that validate the *committed* asset files must read from
the checkout (`Path(__file__).parents[2] / "src" / ...`); `conftest.requires_data`
is for tests that need the *runtime* to load them, and skipping is wrong for
the former.

After regenerating anything under `src/krewlyzer/data/`, `git lfs push --all`
before pushing the branch, or the push is rejected for unknown LFS objects.

## Before blessing a cohort

```bash
krewlyzer validate-output RESULTS_DIR --expect SAMPLESHEET    # one sample, or a directory of them
krewlyzer validate-cohort FINGERPRINTS --expect SAMPLESHEET   # cross-sample degeneracy
```

Without `--expect`, a sample that produced nothing is not seen: there is no folder
or fingerprint to find, so the cohort is simply smaller than intended.

Exit `0` satisfied, `1` contract violation, `2` structural. A workflow should
retry on 2 and escalate on 1.

**Do not add a column to an exception list to make the gate green.** Declaring a
column legitimately constant requires a written `constant_reason`, and that cost
is the point.

## The local cohort gate

```bash
KREWLYZER_TEST_CORPUS=/path/to/scored/cohort python -m pytest tests/real_data -q
```

**Local only.** Unset the variable and it skips, so `pytest tests/` stays green
and CI never sees it. No cohort data is committed, and nothing here may put a
patient identifier in a test name, a parameter id, an assertion message or a
written artifact — sample directories are named for the patient (invariant #4).
`sample_label()` gives a non-reversible handle when output needs one.

**What it catches that nothing else does.** Every defect the PON audit found
needed a cohort to see:

| defect | what a single fixture showed |
|---|---|
| `wps_background` fabricated | nothing — one sample cannot reveal a constant |
| FSD unnormalised under parquet | nothing — the fixture PON matches no arm |
| single-sample WPS anchors | nothing — needs per-anchor `n` across samples |
| `wps_baseline` consumed by nothing | nothing — the code reads fine |

The unit suite proves a scorer *can* run; only a cohort proves it *did*, and
only a cohort can tell a varying metric from a constant one.

**Blind spot.** The corpus is tumour samples, not the healthy cohort the PON
was fitted on, so a shifted z-score mean is expected biology. The calibration
checks here are deliberately loose — they reject a scale error (a floored
sigma, a mismatched baseline), not a shifted one.

## Nextflow lint

```bash
nextflow lint nextflow/
```

CI runs it in `test.yml`'s `nextflow-lint` job, with `NXF_VER` set there, and
fails on an error. It reads the pipeline as Nextflow's parser does, without
running it: a process called with more or fewer arguments than it declares
inputs is an error. Run it with the same `NXF_VER` before pushing a change to
`nextflow/`; what it cannot see is in the table above.

## The local Nextflow gate

```bash
KREWLYZER_NEXTFLOW=/path/to/nextflow NXF_VER=26.04.0 python -m pytest tests/nextflow_stub -q
```

**Local only**, like the cohort gate: unset the variable and it skips, and CI
runs no pipeline (its one Nextflow is the `nextflow-lint` job's). It runs the pipeline with
`-stub` on samplesheets of each kind of row and reads which tasks each sample
reached, so it sees what the text tests on `nextflow/` cannot: what Nextflow
actually builds from the files. Run it on
26.04.0, the pipeline's floor, and again with `NXF_VER` set to the release the
launch environment runs: the one it installs, or the `NXF_VER` set in it
(`micromamba env config vars list -n nf-env`). `scripts/run_krewlyzer_iris.sh`
pins none, so that release is the one that runs. An older version is refused at launch, and one
test asserts that with 25.10.4 when it is cached.

`test_boolean_params.py` gives its params on the command line, where 26.04
types a value only for a param `main.nf` types; the other module gives them in
a `-params-file`, which is typed on every version and so could not see that.
To read the flags each module put on its `krewlyzer` command line, it launches
without `-stub`, with a stand-in `krewlyzer` that exits 3 and `errorStrategy
'ignore'`, so each task created has the command in its `.command.sh`. A task fed
by another task's output is not created, as the stand-in writes none: the
tool-level BED tools after EXTRACT (a BED row covers them). The cohort
validation after run-all is created with no fingerprints, and fails.
`test_cohort_validation.py` launches with another stand-in, whose `run-all`
writes a fingerprint or fails for the samples named, and whose `validate-cohort`
is the real command from this checkout, under the institutional profile's
retry-then-ignore policy. It sees what the run says of a dropped sample, a
complete cohort, a crashed check, an unreadable lines file and a `-resume`; not a
container run, whose image is the last release's, nor Slurm.
Its institutional-profile test unsets `NXF_OFFLINE`, so the pipeline includes a
simulated profile through `custom_config_base` as it includes the real one.

It counts each sample's tasks, so a row sent to one tool twice fails it too.

**Blind spot.** A stub task runs no tool, so it shows only routing: which
tasks a row reaches and which rows are refused, never what a tool computes from
its inputs. Nor does it reach mFSD for a tool-level row with a multi-sample
MAF: FILTER_MAF's stub writes a header-only MAF, which the workflow drops as
empty before mFSD. And it stages by symlink, as every profile here does: a
missing file a task does not read would be staged without complaint, which
copy staging would not do, so the stub tests assert an unread one is not
staged at all. Nor does a stub tool open a BAM: htslib looks for an index
beside the staged link, and run-all once staged no `meth_bam` index, so UXM
counted nothing for every sample in the default mode while every stub run passed.
The stub tests now assert each index is staged in the task that reads it.
The stand-in launches show the command line a module built, not what the tool
then did with each flag: that is for the tools' own tests.

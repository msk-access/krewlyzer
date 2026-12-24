# Release Guide

This guide documents the process for releasing new versions of Krewlyzer following Git Flow.

---

## Prerequisites

- Git LFS installed and configured
- Access to push to `origin`
- All tests passing on develop branch

!!! important
    **Version Format**: Use `0.5.2` (no `v` prefix) everywhere - code, filenames, and git tags.

---

## Git Flow Overview

```mermaid
gitGraph
    commit id: "develop"
    branch release/X.Y.Z
    commit id: "bump version"
    commit id: "update CHANGELOG"
    checkout main
    merge release/X.Y.Z tag: "X.Y.Z"
    checkout develop
    merge release/X.Y.Z
```

---

## Phase 1: Create Release Branch

```bash
# Ensure you're on latest develop
git checkout develop
git pull origin develop

# Create release branch
git checkout -b release/X.Y.Z

# Verify
git branch --show-current
```

---

## Phase 2: Update Version Files

### Version Locations

Line numbers are deliberately omitted: the previous table pointed at
`wrapper.py:674` and `feature_serializer.py:54,291`, none of which held a
version by the time anyone read it. A stale pointer in a release checklist is
worse than no pointer, because it invites editing the wrong line.

| Category | File | Notes |
|----------|------|-------|
| **Python** | `src/krewlyzer/__init__.py` | `__version__` — the single source of truth |
| **Python** | `pyproject.toml` | packaging metadata |
| **Rust** | `rust/Cargo.toml` | crate version |
| **Rust** | `rust/Cargo.lock` | auto-updated by `cargo check` |
| **Nextflow** | `nextflow/nextflow.config` | `manifest.version` — **not** a container tag; there is no container pin in this file, and the `sed` over container tags never matches it. 0.9.0 shipped with this still reading 0.8.3. Pinned by `tests/unit/test_nextflow_version.py` |
| **Nextflow** | `nextflow/main.nf` | container tag |
| **Modules** | `nextflow/modules/local/krewlyzer/*/main.nf` | 2 per module (container + `versions.yml`) |

Everything on the Python side other than `__init__.py` imports `__version__`.
`wrapper.py` and `core/feature_serializer.py` used to keep their own copies;
`tests/unit/test_version_stamp.py` fails if one reappears.

### Quick Update Script

```bash
VERSION="X.Y.Z"
OLD_VERSION="A.B.C"  # Current version before bump

# Python
# src/krewlyzer/__init__.py is the single source of truth for the Python side.
# wrapper.py and core/feature_serializer.py used to carry their own copies and
# needed their own sed lines; they now import __version__, so there is nothing
# to substitute. tests/unit/test_version_stamp.py fails if a copy reappears.
sed -i '' "s/__version__ = \".*\"/__version__ = \"${VERSION}\"/g" src/krewlyzer/__init__.py
sed -i '' "s/version = \"${OLD_VERSION}\"/version = \"${VERSION}\"/g" pyproject.toml

# Rust
sed -i '' "s/version = \"${OLD_VERSION}\"/version = \"${VERSION}\"/g" rust/Cargo.toml
cd rust && cargo check && cd ..

# Nextflow
sed -i '' "s/${OLD_VERSION}/${VERSION}/g" nextflow/nextflow.config
sed -i '' "s/${OLD_VERSION}/${VERSION}/g" nextflow/main.nf
find nextflow/modules -name "main.nf" -exec sed -i '' "s/${OLD_VERSION}/${VERSION}/g" {} \;
```

!!! warning "Verify the bump landed"
    Every command above depends on `OLD_VERSION` being exactly right, and
    nothing in `sed` reports a pattern that matched nothing. Run this
    afterwards — it fails if `__init__.py`, `pyproject.toml` and
    `rust/Cargo.toml` disagree, or if any module has reintroduced a version
    literal of its own:

    ```bash
    pytest tests/unit/test_version_stamp.py -q
    ```

    Then confirm nothing is left behind:

    ```bash
    git grep -n "${OLD_VERSION}" -- . ':!CHANGELOG.md' ':!docs'
    ```

    Remaining hits in `CHANGELOG.md` and `docs/` are expected: those are
    historical references to how an older release behaved, and rewriting them
    would falsify the record.

---

## Phase 2.5: Update Documentation Versions

Docker image versions are referenced in documentation files:

| File | Version Location |
|------|------------------|
| `docs/index.md` | Docker pull and run examples |

Verify rather than trust this table — it previously named three files that hold
no version at all, which is the stale pointer this guide warns about in Phase 2:

```bash
grep -rn "ghcr.io/msk-access/krewlyzer:[0-9]" docs/ README.md
```

### Update Script

```bash
OLD_VERSION="A.B.C"
VERSION="X.Y.Z"

# Substitute only the container tag, never a bare version number: docs contain
# historical references ("default changed in 0.9.0") that a blanket sed would
# falsify.
grep -rln "krewlyzer:${OLD_VERSION}" docs/ README.md \
  | xargs sed -i '' "s|krewlyzer:${OLD_VERSION}|krewlyzer:${VERSION}|g"

# Verify
grep -rn "ghcr.io/msk-access/krewlyzer:[0-9]" docs/ README.md
```

!!! note "`:latest` is published"
    `release.yml` tags every release as both `:X.Y.Z` and `:latest`, and the
    README's quick-start pulls `:latest` deliberately. This guide previously
    claimed the opposite; three sources disagreed with it.

    Pin an explicit version anywhere reproducibility matters -- a pipeline
    module, a paper's methods -- and leave `:latest` to the quick-start.

---

## Phase 2.6: Regenerate the aggregated documentation

`krewlyzer_all_docs.md` is a single-file concatenation of `docs/`, generated
rather than hand-maintained. Any doc edit in the release — including the
version bumps in Phase 2.5 — leaves it stale.

```bash
python scripts/build_all_docs.py
```

CI runs `--check` and fails if it is out of date, so this cannot be skipped
silently.

---

## Phase 2.7: Stamp the bundled PONs — only if they were rebuilt

**Skip this unless the models changed in this release.** A stamp is a claim
about which krewlyzer semantics a model's baselines match, not a shipping
label, and re-stamping an unchanged model rewrites 543 MB of Parquet to say
something it already said. Every rewrite is a new immutable LFS object, so a
release cadence of six a year adds ~3 GB annually of byte-different,
information-identical blobs — against a download quota that is already
exhausted.

It is also a footgun. Phase 2.8 warns that raising the floor requires a
*rebuild*, "not merely a re-stamp", because stamping a model that predates a
semantic change "would launder exactly the incompatibility the floor exists to
catch". Stamping by default puts that laundering one command away, two sections
earlier in the same checklist.

A model stamped 0.9.0 keeps clearing a `(0, 9, 0)` floor at any later release,
so nothing breaks by leaving it alone. 0.9.1 skipped this step for exactly that
reason.

When the models *were* rebuilt: the version-update script in Phase 2 uses
`sed`, and a PON is a Parquet file — so they are the one place a version
literal does not get updated by it. They record the version of whatever built
them, which is a `develop` checkout still reporting the previous release.

```bash
krewlyzer stamp-pon src/krewlyzer/data/pon/GRCh37/*/*.parquet --version X.Y.Z
krewlyzer validate-pon src/krewlyzer/data/pon/GRCh37/*/*.parquet
```

A stamp changes the file, and so the data folder's digest: update it as
[Registering Assets](contributing-data.md#registering-assets) says.

`stamp-pon` refuses to stamp a model that fails `validate-pon`, so a broken
model cannot be blessed by this step. Re-run `validate-pon` afterwards anyway:
the file that ships should be the file that was checked.

Commit the restamped models with `git lfs push --all` **before** pushing the
branch, or the pointers land without the objects.

## Phase 2.8: Does this release change what a PON means?

Almost always **no**, and then there is nothing to do here.

`MIN_PON_VERSION` in `src/krewlyzer/pon/provenance.py` is a compatibility
floor, not the package version. It is a tuple — `(0, 9, 0)` — precisely so the
`sed` in Phase 2 cannot move it, and so a PON stamped 0.9.0 keeps working
across ordinary releases. Ordinary releases leave it alone.

Raise it **only** when this release changes what an existing feature *means*,
such that a PON built before it would score samples against a different
quantity. The 0.9.0 examples:

- `wps_background` held a hardcoded `167.0 / 5.0` for every group
- six σ floors turned "no spread measured" into a divisor
- region-MDS was fitted over 65–400 bp while samples are measured over
  65–1000 bp — a median bias of +1.15 σ in every gene

The next release is one: it ships the new WPS coordinate convention (#83), which
moves every WPS value a baseline holds. Its version bump fails
`test_a_release_after_the_wps_convention_change_raises_the_floor` until the floor
moves past the last release built with the old convention.

Raising it is two edits: the tuple, and its `pon.min_version` entry in
`src/krewlyzer/validate/claims.py`, which pins the value the docs quote. The
tests read the floor rather than restating it, so they move with it.

Adding a *new* feature or block is not that: an older PON simply lacks it, and
`validate-pon`'s packing-list check reports the absence.

If you do raise it, every bundled PON must be rebuilt — not merely re-stamped.
Stamping a model that predates the change would launder exactly the
incompatibility the floor exists to catch.

Raising it also refuses, when scored against a PON, every sample an older release
extracted: its GC factor tables are held to the same floor, by the release recorded
beside its BED. Cohorts scored against the rebuilt PONs are re-extracted, not only
re-scored.

The floor guards one direction only. A release before it refuses only a model
older than *its own* floor, so it accepts a model built by a release that raised
it and scores against it with no error: after the WPS convention change, WPS
measured one way against baselines measured the other. Rolling back past a
raised floor therefore takes the PONs back too. The models bundled in the
Docker image go back with the image. A model from outside the image does not:
one passed by path (`--pon-model`, or the pipeline's `--pon_model` or a
samplesheet's `pon` column), or one read from the data
folder `KREWLYZER_DATA_DIR` names, which takes the place of the image's own.
(A release that checks that folder's `DIGEST` refuses another release's folder;
one from before the check does not.)
Point each at the earlier release's models, or skip PON scoring: `--skip-pon`
on the command line, which refuses `--pon-model` beside it, or `--skip_pon` in
the pipeline, which ignores every PON source.

To answer the question, diff this release against the commit each bundled PON
was built from, rather than relying on memory. A PON records it
(`krewlyzer_commit`: build-pon runs only from a commit with no uncommitted
changes), `stamp-pon` leaves it alone, and `validate-pon` prints it on each
model's first line ("built by krewlyzer X.Y.Z at commit <sha>"):

```bash
krewlyzer validate-pon src/krewlyzer/data/pon/GRCh37/*/*.parquet
git diff <sha> -- rust/src src/krewlyzer
```

A model built before the commit was recorded says "commit unrecorded"; for it,
memory is all there is.

## Phase 3: Update CHANGELOG

Add new entry at the top of `CHANGELOG.md`:

```markdown
## [X.Y.Z] - YYYY-MM-DD

### Added
- Feature descriptions

### Changed
- Breaking changes and modifications

### Fixed
- Bug fixes

### Documentation
- Doc updates
```

---

## Phase 4: Verify and Commit

```bash
# Run tests
pytest tests/ -v --tb=short

# Verify Rust compiles
cd rust && cargo check && cd ..

# Check version
python -c "from krewlyzer import __version__; print(__version__)"

# Commit
git add -A
git commit -m "chore: bump version to X.Y.Z"

# Push release branch for review
git push -u origin release/X.Y.Z
```

---

## Phase 4.5: Re-pin the data image — only if the bundled data changed

**Skip this unless `src/krewlyzer/data/**` changed in this release.**

CI reads the bundled data out of the release image rather than pulling 674 MB of
LFS on every push, pinned by digest in `.github/data-image.txt`. The pin is a
digest and not `:latest` so a re-run of an old commit's CI uses the same bytes
the original run did.

Do this **after** the tag has published the image, since the digest does not
exist until then:

```bash
TOKEN=$(curl -s "https://ghcr.io/token?scope=repository:msk-access/krewlyzer:pull" | jq -r .token)
curl -sI -H "Authorization: Bearer $TOKEN" \
  -H "Accept: application/vnd.oci.image.index.v1+json" \
  "https://ghcr.io/v2/msk-access/krewlyzer/manifests/X.Y.Z" | grep -i docker-content-digest
```

Put that digest on the last line of `.github/data-image.txt`, update the version
comment above it, and land it on `develop` with the back-merge.

!!! note "Forgetting this costs LFS budget, and it announces itself"
    The pin only has to move when the *data* moves. CI takes a file from the
    image only when it is byte-identical to the one this commit records, and
    downloads the others from LFS (`scripts/restore_lfs_objects.py`), so a stale
    pin cannot serve the wrong data. But every run downloads the changed files
    again, and a notice on the run names them and their size. The bundled PONs
    are 570 MB of the 674 MB, so merge a change to them just before the release.

---

## Phase 5: Finalize Release

Open a PR from the release branch into `main` and get it reviewed. `main` has no
`pull_request` rule, so GitHub will report `BLOCKED` from the `update` rule while
an admin merge still goes through — that status is not a real blocker.

**Merge with a merge commit, never squash.** The tag sits on this history; a
squash flattens the release branch into one commit and the `--no-ff` shape the
rest of this guide assumes is gone.

```bash
# After the PR is merged, tag the merge commit on main
git checkout main
git pull origin main

# Confirm you are tagging the right thing before you publish anything
grep -h '"X.Y.Z"' pyproject.toml rust/Cargo.toml src/krewlyzer/__init__.py | wc -l   # expect 3
krewlyzer validate-pon src/krewlyzer/data/pon/GRCh37/*/*.parquet                     # expect 0 findings

git tag -a X.Y.Z -m "Release X.Y.Z"
git push origin X.Y.Z
```

Pushing the tag triggers `release.yml`, which **publishes to PyPI and pushes the
container**. PyPI cannot be un-published, only yanked — so verify before pushing
the tag, not after.

### Sync develop: merge `main`, not the release branch

```bash
# Open a PR: base develop, head main  (develop requires one approval)
gh pr create --base develop --head main --title "Merge main back to develop after X.Y.Z"
```

Git Flow's usual advice is `git merge --no-ff release/X.Y.Z` into `develop`. **Do
not do that here.** It leaves each branch holding a merge commit the other lacks,
so `main` sits permanently one commit ahead and there is no cheap way to ask
whether everything released is also in `develop`.

Merging `main` instead makes it an ancestor of `develop`, so the question has a
one-line answer that is valid after every release:

```bash
git merge-base --is-ancestor main develop && echo "develop has everything released"
```

The two produce identical *files*; only the graph differs. Adopted during 0.9.0.

### The GitHub Release

`release.yml` creates it, using the CHANGELOG section for the tag as the body.
Two consequences worth knowing before you tag:

- **A missing CHANGELOG section fails the step.** It runs last, so PyPI and the
  container are already published if this is what breaks — write the section
  first.
- **Long sections are truncated** at a heading boundary with a link to the full
  entry. 0.9.0's was 103,376 characters against GitHub's 125,000 limit.

Before 0.9.0 this was manual and got forgotten, which is why the guide now says
so explicitly rather than leaving the Releases page to habit.

### Confirm it actually published

The `Published artifacts` workflow runs automatically once `Release` finishes
and asks the registries directly — PyPI, GHCR, the docs site's `stable` alias,
and the Release object. Same check by hand:

```bash
python scripts/check_release_artifacts.py
```

It exists because 0.9.0 passed every workflow while the docs site served 0.8.3
and no Release object existed. Green CI means the steps that *are* configured
ran; it says nothing about steps that were deleted or never written. Exit 2 is
"could not reach a registry" and is not a pass — rerun it.

### Clean up

```bash
git branch -d release/X.Y.Z
git push origin --delete release/X.Y.Z
```

---

## Git LFS

Large files are tracked via Git LFS (see `.gitattributes`):

```
src/krewlyzer/data/**/*.gz filter=lfs diff=lfs merge=lfs -text
src/krewlyzer/data/**/*.parquet filter=lfs diff=lfs merge=lfs -text
src/krewlyzer/data/**/*.bed filter=lfs diff=lfs merge=lfs -text
```

Ensure Git LFS is installed before cloning:

```bash
git lfs install
git clone https://github.com/msk-access/krewlyzer.git
```

---

## Nextflow Module Locations

Each module has 2 version references:

| Module | Container Line | versions.yml Line |
|--------|----------------|-------------------|
| build_pon | 13 | 63 |
| extract | 13 | 68 |
| fsc | 14 | 67 |
| fsd | 13 | 60 |
| fsr | 13 | 63 |
| mfsd | 13 | 62 |
| motif | 13 | 55 |
| ocf | 13 | 63 |
| region_entropy | 14 | 73 |
| region_mds | 14 | 79 |
| runall | 18 | 183 |
| uxm | 13 | 55 |
| wps | 14 | 76 |

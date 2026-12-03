#!/usr/bin/env bash
# Verify that the PHI/secret guard still works -- in BOTH directions.
#
# This script does not scan for PHI; gitleaks and .gitleaks.toml do that. This
# checks that the scanner would still fire if it had to. A scanner that never
# fires is worse than no scanner: it produces a false sense of safety, and
# nothing about a silent pass distinguishes "clean" from "broken".
#
# Assertions:
#   1. NEGATIVE  -- the TRACKED tree is clean. Guards against a rule that
#      false-positives and blocks every commit. Tracked-only on purpose: a
#      filesystem scan drowns in nextflow/.nextflow/ (hundreds of cached sample
#      ids, gitignored, never pushed).
#   2. POSITIVE  -- synthetic PHI is detected and EVERY rule fires. Guards
#      against a rule that silently stops matching after a typo, a bad regex or
#      an over-broad allowlist. The expected rule list is read from the config
#      rather than hardcoded, so adding a rule cannot leave it unprobed.
#   3. PLACEHOLDER -- the documented P-0000000 / C-000000-L000 placeholders are
#      NOT flagged, so docs and tests can show the shape of an identifier.
#   4. CONFIG SELF-CHECK -- .gitleaks.toml itself carries no real identifier.
#      gitleaks skips its own config, so anything pasted into a comment there is
#      invisible to the scanner and would be published unnoticed. Only this
#      assertion catches it. (It has already caught one.)
#   5. HOME AND CLUSTER PATHS -- no tracked file names a folder below a home
#      folder or below one of the cluster folders PATH_ROOTS lists (data,
#      software, scratch). gitleaks has no rule for these and they identify a
#      person as surely as a sample id does. A bare folder, a variable below it
#      and /path/to/<name> pass. Probed like 2 and 3: a synthetic path under
#      each folder, in the shapes a pasted command most often takes, must be
#      flagged, and the forms the docs use must not be. It greps the bytes the
#      index holds for each file, so an LFS payload and what is inside a
#      compressed file (a BAM, a gzip) are not read; and it runs in CI and by
#      hand, not in the hooks.
#
# Exit: 0 = guard healthy, 1 = guard broken (the message says which assertion).
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CONFIG="$REPO_ROOT/.gitleaks.toml"

fail() { echo "FAIL: $*" >&2; exit 1; }

# The guard reads the repository it lives in, and assertion 5 builds a probe
# repository of its own. A GIT_DIR, GIT_INDEX_FILE or GIT_WORK_TREE inherited
# from a hook would point both somewhere else, and the probe's `git add` would
# write into the caller's index.
unset GIT_DIR GIT_INDEX_FILE GIT_WORK_TREE

command -v gitleaks >/dev/null 2>&1 \
    || fail "gitleaks is not installed (brew install gitleaks)."
[ -f "$CONFIG" ] || fail "missing $CONFIG"

TMP="$(mktemp -d)"
cleanup() { rm -rf "$TMP"; }
trap cleanup EXIT

scan() {  # scan <path> -> exit 1 if findings
    gitleaks detect --source "$1" --config "$CONFIG" --no-git \
        --no-banner --redact --exit-code 1 >/dev/null 2>&1
}

# ---------------------------------------------------------------------------
echo "  [1/6] tracked tree is clean ..."
# git archive gives exactly the tracked files, so gitignored local artifacts
# cannot cause a false alarm.
#
# GIT_LFS_SKIP_SMUDGE exports the 132-byte LFS pointers instead of the hydrated
# blobs. Without it `git archive` runs the smudge filter and this scan covers
# 660 MB of parquet, gzipped BED and FASTA -- 75 seconds of the script's ~100,
# to search compressed binary for a regex that could only match plaintext.
#
# What this gives up, stated plainly: an identifier *inside* an LFS payload is
# no longer scanned. That is an accepted trade. Those payloads are machine-built
# reference data (PON models, GC references, panel BEDs), none of it carrying
# free text, and every one is compressed -- gitleaks was never going to match a
# patient id in a zstd page anyway. The pointers ARE what git stores, so this
# scan now covers exactly the tracked content.
mkdir -p "$TMP/tracked"
(cd "$REPO_ROOT" && GIT_LFS_SKIP_SMUDGE=1 git archive HEAD) | tar -x -C "$TMP/tracked"
if ! scan "$TMP/tracked"; then
    echo "        findings:" >&2
    gitleaks detect --source "$TMP/tracked" --config "$CONFIG" --no-git \
        --no-banner --redact --exit-code 0 2>&1 | sed 's/^/        /' >&2 || true
    fail "assertion 1: the tracked tree contains PHI or a secret, or a rule is
      over-broad. Either remove the identifier or narrow the rule -- do not
      widen the allowlist to make this pass."
fi
echo "        OK -- no findings in tracked files"

# ---------------------------------------------------------------------------
echo "  [2/6] every rule still fires ..."
# Read the rule ids out of the config so a newly added rule cannot go unprobed.
# Not `mapfile`: macOS ships bash 3.2, so that would pass CI on Ubuntu and fail
# for every developer running this locally -- the worst way for a guard to break.
RULE_IDS=()
while IFS= read -r rule_id; do
    [ -n "$rule_id" ] && RULE_IDS+=("$rule_id")
done < <(grep -E '^[[:space:]]*id[[:space:]]*=' "$CONFIG" | sed -E 's/.*"([^"]+)".*/\1/')
[ "${#RULE_IDS[@]}" -gt 0 ] || fail "assertion 2: no rule ids found in $CONFIG"

# Probe values are assembled at runtime. Written as literals they would make
# this file itself a finding, and assertion 1 would fail on the guard.
{
  printf 'patient  P-%s-T01-XS2\n' 1234567
  printf 'cmo      C-%s-L001-d01\n' ABC123
  printf 'ssn      %s-%s-%s\n'      123 45 6789
  printf 'mrn      MRN: %s\n'       9876543
  printf 'dob      DOB: %s/%s/%s\n' 03 14 1972
} > "$TMP/probe.md"

gitleaks detect --source "$TMP" --config "$CONFIG" --no-git --no-banner --redact \
    --exit-code 0 --report-format json --report-path "$TMP/probe.json" >/dev/null 2>&1

fired="$(python3 -c "
import json,sys
try:
    data = json.load(open('$TMP/probe.json'))
except Exception:
    sys.exit('could not read the probe report')
print(' '.join(sorted({f['RuleID'] for f in data})))
")"

for rule in "${RULE_IDS[@]}"; do
    case " $fired " in
        *" $rule "*) ;;
        *) fail "assertion 2: rule '$rule' did not fire on synthetic PHI. It has
      stopped matching -- a typo, a broken regex, or an allowlist that now
      swallows it. Real identifiers of that shape would pass unnoticed.
      Rules that fired: ${fired:-none}" ;;
    esac
done
echo "        OK -- all ${#RULE_IDS[@]} rule(s) fired: $fired"

# ---------------------------------------------------------------------------
echo "  [3/6] documented placeholders are allowed ..."
mkdir -p "$TMP/placeholder"
{
  echo 'Example output: P-0000000-T01-XS1.FSC.gene.parquet'
  echo 'Example sample: C-000000-L000-d01.bam'
} > "$TMP/placeholder/doc.md"
scan "$TMP/placeholder" \
    || fail "assertion 3: the documented placeholders are being flagged, so docs
      and tests cannot show the shape of an identifier. Check [allowlist] in
      $CONFIG."
echo "        OK -- P-0000000 and C-000000-L000 pass"

# ---------------------------------------------------------------------------
echo "  [4/6] the config itself carries no identifier ..."
# gitleaks refuses to scan its own config, so renaming it is the only way in.
mkdir -p "$TMP/configcopy"
cp "$CONFIG" "$TMP/configcopy/config-copy.txt"
scan "$TMP/configcopy" \
    || fail "assertion 4: $CONFIG contains a real identifier, most likely in a
      comment. gitleaks skips its own config, so nothing else would ever catch
      it and it would be published. Replace it with a placeholder."
echo "        OK -- no identifiers in the config"

# ---------------------------------------------------------------------------
echo "  [5/6] no home or cluster paths in tracked files ..."
# A path that names a folder below a person's home, or below one of a
# cluster's folders listed here, can name a person and works on one machine.
# gitleaks has no rule for it. The folders are bare words joined at runtime, so
# a search of the repository for such a path finds the file that leaks it, not
# this guard. A bare folder, a variable below it ($USER) and /path/to/<name>
# pass: none of them names anyone.
PATH_ROOTS="Users home data1 usersoftware scratch"
PATH_RE="/($(printf '%s' "$PATH_ROOTS" | tr ' ' '|'))/[A-Za-z0-9._-]"

# paths_in_tracked_files <repo>: "file:line" for each line of a tracked file
# that matches PATH_RE, and "file (symlink target)" for a tracked link whose
# target does. Positions only: the CI log of a public repository is public, so
# the path itself is never printed.
#
# --cached reads the index: what a commit publishes, and LFS pointers rather
# than the 660 MB of payloads (see assertion 1). -a, so a binary file is still
# reported rather than summarised. git grep exits 1 when nothing matches and
# above 1 when it could not search, and the second must not read as clean.
paths_in_tracked_files() {
    local status mode sha _stage path target
    set +e
    (cd "$1" && LC_ALL=C git grep --cached --no-color -a -n -E -e "$PATH_RE") \
        > "$TMP/paths.out" 2> "$TMP/paths.err"
    status=$?
    set -e
    [ "$status" -le 1 ] \
        || fail "assertion 5: git grep could not search $1 (exit $status): $(head -c 300 "$TMP/paths.err")"
    cut -d: -f1,2 < "$TMP/paths.out"
    # git grep skips symlinks, but git stores a link's target as its content,
    # so an absolute target is published like any line.
    (cd "$1" && git ls-files -s) > "$TMP/paths.ls" 2> "$TMP/paths.err" \
        || fail "assertion 5: could not list the tracked files of $1: $(head -c 300 "$TMP/paths.err")"
    while read -r mode sha _stage path; do
        [ "$mode" = 120000 ] || continue
        target="$(cd "$1" && git cat-file blob "$sha" 2> "$TMP/paths.err")" \
            || fail "assertion 5: could not read the symlink $path in $1: $(head -c 300 "$TMP/paths.err")"
        if [[ $target =~ $PATH_RE ]]; then
            printf '%s (symlink target)\n' "$path"
        fi
    done < "$TMP/paths.ls"
}

# Probe, as assertions 2 and 3 probe gitleaks: the same function, run on a
# throwaway repository that tracks a synthetic path under each folder, in the
# shapes a pasted command takes, plus the forms the docs use, which must pass.
# The folders are written out again on purpose: one misspelt in either list,
# dropped from PATH_ROOTS, or added to it with no probe, fails here.
PROBE_ROOTS="Users home data1 usersoftware scratch"
PROBE="$TMP/pathprobe"
mkdir -p "$PROBE/scripts" "$PROBE/docs" "$PROBE/bin" "$PROBE/links"
for root in $PROBE_ROOTS; do
    {
      printf 'cd /%s/analyst-a/krewlyzer\n' "$root"
      printf 'REF="${REF:-/%s/Analyst-B/hg19.fa}"\n' "$root"
      printf 'singularity exec -B/%s/0lab app.sif\n' "$root"
      printf 'rsync host:/%s/analyst-a/out .\n' "$root"
    } > "$PROBE/scripts/probe-$root.sh"
    {
      printf -- '--temp-dir /%s/analyst-a/tmp\n' "$root"
      printf 'Results are in `/%s/Analyst-B/results`.\n' "$root"
      printf -- '--output=/%s/0lab/results\n' "$root"
      printf '[log](file:///%s/analyst-a/log.txt)\n' "$root"
    } > "$PROBE/docs/probe-$root.md"
    printf 'BAM\001\000\000\000/%s/analyst-a/x.bam\n' "$root" > "$PROBE/bin/probe-$root.dat"
    ln -s "/$root/analyst-a/hg19.fa" "$PROBE/links/probe-$root"
done
{
  printf -- '-i /path/to/sample.bam --output /path/to/results/\n'
  printf -- '-B /%s:/%s\n' scratch scratch
  printf -- '--temp-dir /%s/$USER/pon_tmp\n' scratch
  printf 'cd /%s/${USER}/krewlyzer\n' home
  printf 'ls /%s\n' data1
  printf '/%s/<user>/krewlyzer\n' usersoftware
  printf 'https://github.com/msk-access/krewlyzer\n'
} > "$PROBE/docs/allowed.md"
# -f: a global excludes file must not leave a probe untracked, which would make
# the allowed forms pass without being read.
(cd "$PROBE" && git init -q . && git add -f -- scripts docs bin links) > "$TMP/probe.err" 2>&1 \
    || fail "assertion 5: could not build the probe repository in $PROBE: $(head -c 300 "$TMP/probe.err")"
probe_files="$(cd "$PROBE" && git ls-files | wc -l | tr -d ' ')"
probe_roots="$(printf '%s\n' $PROBE_ROOTS | wc -l | tr -d ' ')"
[ "$probe_files" -eq $((probe_roots * 4 + 1)) ] \
    || fail "assertion 5: the probe repository tracks $probe_files files, not $((probe_roots * 4 + 1))"

paths_in_tracked_files "$PROBE" > "$TMP/probe-flagged"
for root in $(printf '%s\n' $PATH_ROOTS $PROBE_ROOTS | LC_ALL=C sort -u); do
    for pos in "scripts/probe-$root.sh:1" "scripts/probe-$root.sh:2" \
               "scripts/probe-$root.sh:3" "scripts/probe-$root.sh:4" \
               "docs/probe-$root.md:1" "docs/probe-$root.md:2" \
               "docs/probe-$root.md:3" "docs/probe-$root.md:4" \
               "bin/probe-$root.dat:1" "links/probe-$root (symlink target)"; do
        grep -qxF "$pos" "$TMP/probe-flagged" \
            || fail "assertion 5: $pos holds a synthetic path under the '$root'
      folder and was not flagged. The pattern has stopped matching that folder
      or that shape, or PATH_ROOTS and PROBE_ROOTS no longer name the same
      folders. A real path of that kind would pass unnoticed."
    done
done
if grep -q '^docs/allowed.md:' "$TMP/probe-flagged"; then
    fail "assertion 5: a form the docs use was flagged
      ($(grep '^docs/allowed.md:' "$TMP/probe-flagged" | tr '\n' ' ')). A bare
      folder, a variable below it and /path/to/<name> name nobody; the pattern
      has become too broad."
fi

paths_in_tracked_files "$REPO_ROOT" > "$TMP/leaked"
TRACKED="$(cd "$REPO_ROOT" && git ls-files | wc -l | tr -d ' ')"
SCANNED="$(cd "$REPO_ROOT" && git ls-files -- . ':(exclude,attr:filter=lfs)' | wc -l | tr -d ' ')"
[ "$SCANNED" -gt 0 ] || fail "assertion 5: $REPO_ROOT tracks no files to scan"
if [ -s "$TMP/leaked" ]; then
    echo "        offending lines:" >&2
    sed 's/^/        /' "$TMP/leaked" >&2
    fail "assertion 5: a tracked file names a folder below a home folder or
      below one of the cluster folders this guard lists (data, software,
      scratch). That can name a person, and it works on one machine. Use /path/to/<name> (a name other
      than those folders), a variable such as \$USER, or a CLI argument. The
      match can sit anywhere in the line, inside a URL or a relative path too."
fi
echo "        OK -- every probe flagged; no home or cluster path in $SCANNED tracked
        files (not read: $((TRACKED - SCANNED)) LFS payloads, and what is inside a
        compressed file)"

# ---------------------------------------------------------------------------
echo "  [6/6] the hooks on disk are the hooks in the repo ..."
DRIFT=""
for hook in $(cd "$REPO_ROOT" && git ls-files .githooks/); do
    disk="$REPO_ROOT/$hook"
    [ -f "$disk" ] || { DRIFT="$DRIFT
        $hook -- MISSING from the working tree"; continue; }
    # Worktree vs INDEX, not vs HEAD. A hook you are deliberately editing is
    # staged, and should pass; an overwrite by `git lfs install` is not staged,
    # and should fail. Comparing against HEAD would flag every legitimate edit
    # and train people to ignore this assertion.
    if ! (cd "$REPO_ROOT" && git diff --quiet -- "$hook") 2>/dev/null; then
        DRIFT="$DRIFT
        $hook -- differs from the staged version"
    fi
done

# The guard is only armed if pre-push still delegates to git-lfs. Without this,
# `git lfs install` has a reason to run, and installing is what replaces the
# hook -- so a missing delegation is a latent version of assertion 6 failing.
grep -q 'git lfs pre-push' "$REPO_ROOT/.githooks/pre-push" 2>/dev/null \
    || DRIFT="$DRIFT
        .githooks/pre-push -- no longer delegates to git-lfs"

if [ -n "$DRIFT" ]; then
    echo "        drift:$DRIFT" >&2
    fail "assertion 6: a git hook on disk does not match the one in the repo.
      This is how the guard was lost during 0.9.0: checking out a commit that
      predates .githooks/ removes the hooks, and the next \`git lfs install\`
      writes its own three-line pre-push in place of the PHI scan. Nothing
      reports it -- the push simply stops being checked. Restore with
      \`git checkout -- .githooks/\` and confirm \`git config core.hooksPath\`
      is still .githooks."
fi
echo "        OK -- hooks match the repo and pre-push still chains git-lfs"

echo "PHI guard healthy."

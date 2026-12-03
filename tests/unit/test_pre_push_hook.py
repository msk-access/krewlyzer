"""`.githooks/pre-push` scans commit messages on Linux as well as on macOS.

The message scan wrote the outgoing messages to ``mktemp -t
krewlyzer-commit-msgs``. BSD ``mktemp`` (macOS) reads that name as a prefix;
GNU ``mktemp`` (Linux) needs at least three X's in the template, so it exited
1, and under ``set -e`` the hook exited with it. Every push from Linux was
refused with only ``mktemp: too few X's in template``, after the diff scan and
before the message scan and the hand-off to git-lfs. That fails closed, but a
hook that refuses every push teaches ``--no-verify``, which skips the PHI scan
altogether.

Each test pushes from a throwaway repository with ``core.hooksPath`` set to
this checkout's ``.githooks``, so git runs the hook as it does for a
contributor, through stubs of ``gitleaks`` and ``git-lfs`` that record each
call. Each runs twice: with this machine's ``mktemp``, and with a stub that
refuses a template as GNU's does and otherwise runs that same ``mktemp``, so a
run on macOS holds the hook to GNU's rule too.

The diff scan's report went to a fixed name in ``/tmp``, which another user
could create first and an interrupted push left behind. The last test holds it
to a ``mktemp`` file under ``$TMPDIR`` that is gone however the hook ends.
"""

from __future__ import annotations

import os
import shlex
import shutil
import subprocess
from pathlib import Path
from typing import List, Tuple

import pytest

_HOOKS = Path(__file__).resolve().parents[2] / ".githooks"

BASH = shutil.which("bash") or ""
GIT = shutil.which("git") or ""
MKTEMP = shutil.which("mktemp") or ""

pytestmark = pytest.mark.skipif(
    not (BASH and GIT and MKTEMP), reason="needs bash, git and mktemp"
)

#: Text the stub scanner reports as a finding.
_FINDING = "STUB-SCANNER-FINDING"

_STUBS = {
    # `detect` (the diff scan) lists $TMPDIR while its report is open, then finds
    # nothing, or with STUB_DETECT=interrupt kills the hook as Ctrl-C would. `stdin`
    # (the message scan) keeps what it was given and reports a finding when that
    # holds _FINDING.
    "gitleaks": (
        'if [ "$1" = detect ]; then\n'
        '    ls -A "$TMPDIR" > "$STUB_LOG/tmpdir.during-detect"\n'
        '    if [ "${STUB_DETECT:-}" = interrupt ]; then kill -TERM "$PPID"; sleep 2; fi\n'
        "fi\n"
        'if [ "$1" = stdin ]; then\n'
        '    cat > "$STUB_LOG/gitleaks.stdin"\n'
        f'    grep -q {_FINDING} "$STUB_LOG/gitleaks.stdin" && exit 1\n'
        "fi\n"
        "exit 0\n"
    ),
    # Keeps the ref list it would upload for.
    "git-lfs": 'cat > "$STUB_LOG/git-lfs.stdin"\n',
}


def _recorder(tool: str) -> str:
    """One call per line, each argument followed by a tab."""
    return (
        "#!/bin/sh\n"
        "{ for a in \"$@\"; do printf '%s\\t' \"$a\"; done; printf '\\n'; }"
        f' >> "$STUB_LOG/{tool}.calls"\n'
    )


def _gnu_mktemp(real: str) -> str:
    """``mktemp`` refusing a template as GNU coreutils does, then the real one.

    GNU counts the run of X's that ends at the template's last X, and exits 1
    with ``too few X's in template`` when it is shorter than three. The hook
    passes nothing but flags and a template.
    """
    return (
        "#!/bin/sh\n"
        'for a in "$@"; do\n'
        '    case "$a" in -*) continue ;; esac\n'
        '    t="${a##*/}"\n'
        '    case "${t%X*}" in\n'
        "        *XX) ;;\n"
        "        *) echo \"mktemp: too few X's in template '$a'\" >&2; exit 1 ;;\n"
        "    esac\n"
        "done\n"
        f'exec {shlex.quote(real)} "$@"\n'
    )


def _push(
    tmp_path: Path, message: str, mktemp: str, detect: str = "complete"
) -> Tuple["subprocess.CompletedProcess[str]", Path]:
    """Push one commit with ``message`` through the hook; return the result and the log folder.

    The environment is built from scratch, so the developer's git config,
    hooks and scanner cannot reach the run. ``detect="interrupt"`` kills the
    hook during the diff scan.
    """
    stub_dir = tmp_path / "bin"
    stub_dir.mkdir()
    for tool, body in _STUBS.items():
        stub = stub_dir / tool
        stub.write_text(_recorder(tool) + body)
        stub.chmod(0o755)
    if mktemp == "gnu":
        stub = stub_dir / "mktemp"
        stub.write_text(_gnu_mktemp(MKTEMP))
        stub.chmod(0o755)
    log_dir = tmp_path / "log"
    log_dir.mkdir()
    tmp_dir = tmp_path / "tmp"
    tmp_dir.mkdir()
    env = {
        "PATH": os.pathsep.join(
            [
                str(stub_dir),
                os.path.dirname(BASH),
                os.path.dirname(GIT),
                "/usr/bin",
                "/bin",
            ]
        ),
        "HOME": str(tmp_path),
        "TMPDIR": str(tmp_dir),
        "STUB_LOG": str(log_dir),
        "STUB_DETECT": detect,
        "GIT_CONFIG_NOSYSTEM": "1",
        "GIT_AUTHOR_NAME": "Test Author",
        "GIT_AUTHOR_EMAIL": "author@example.com",
        "GIT_COMMITTER_NAME": "Test Author",
        "GIT_COMMITTER_EMAIL": "author@example.com",
    }

    def git(cwd: Path, *args: str) -> None:
        subprocess.run(
            [GIT, *args], cwd=cwd, env=env, check=True, capture_output=True, text=True
        )

    remote = tmp_path / "remote.git"
    repo = tmp_path / "repo"
    git(tmp_path, "init", "-q", "--bare", str(remote))
    git(tmp_path, "init", "-q", str(repo))
    git(repo, "remote", "add", "origin", str(remote))
    git(repo, "commit", "-q", "--allow-empty", "-m", "base")
    # With no upstream, the hook scans what the push adds to origin/develop.
    git(repo, "update-ref", "refs/remotes/origin/develop", "HEAD")
    git(repo, "commit", "-q", "--allow-empty", "-m", message)

    result = subprocess.run(
        [
            GIT,
            "-c",
            f"core.hooksPath={_HOOKS}",
            "push",
            "origin",
            "HEAD:refs/heads/feature",
        ],
        cwd=repo,
        env=env,
        capture_output=True,
        text=True,
        timeout=60,
    )
    return result, log_dir


def _calls(log_dir: Path, tool: str) -> List[List[str]]:
    """Each call the stub of ``tool`` received, as its argument list."""
    log = log_dir / f"{tool}.calls"
    if not log.exists():
        return []
    return [line.split("\t")[:-1] for line in log.read_text().splitlines()]


_MKTEMPS = pytest.mark.parametrize(
    "mktemp", ["system", "gnu"], ids=["system-mktemp", "gnu-mktemp"]
)


@_MKTEMPS
def test_a_clean_push_scans_its_messages_and_reaches_git_lfs(
    tmp_path: Path, mktemp: str
) -> None:
    """The positive control: a hook that exits early passes every other assertion."""
    result, log = _push(tmp_path, "fix: an ordinary message", mktemp)

    assert result.returncode == 0, result.stderr
    assert [c[0] for c in _calls(log, "gitleaks")] == ["detect", "stdin"]
    assert "fix: an ordinary message" in (log / "gitleaks.stdin").read_text()
    assert [c[:2] for c in _calls(log, "git-lfs")] == [["pre-push", "origin"]]
    assert "refs/heads/feature" in (log / "git-lfs.stdin").read_text()


@_MKTEMPS
def test_a_flagged_message_still_blocks_the_push(tmp_path: Path, mktemp: str) -> None:
    result, log = _push(tmp_path, f"fix: a message holding {_FINDING}", mktemp)

    assert result.returncode != 0, "the push went through"
    # Refused by the message scan, not by anything before it.
    scanned = log / "gitleaks.stdin"
    assert scanned.exists(), f"the message scan never ran:\n{result.stderr}"
    assert _FINDING in scanned.read_text()
    assert "possible PHI or secret in a commit message" in result.stderr
    assert not _calls(log, "git-lfs"), "git-lfs ran for a push the hook refused"


@_MKTEMPS
@pytest.mark.parametrize(
    "message, detect",
    [
        ("fix: an ordinary message", "complete"),
        (f"fix: a message holding {_FINDING}", "complete"),
        ("fix: an ordinary message", "interrupt"),
    ],
    ids=["pushed", "refused", "interrupted"],
)
def test_the_scan_files_are_made_in_tmpdir_and_removed(
    tmp_path: Path, mktemp: str, message: str, detect: str
) -> None:
    """The diff scan's report is made by ``mktemp`` under ``$TMPDIR`` and removed
    however the hook ends. At a fixed name in a shared ``/tmp`` another user could
    create it first, and an interrupted push left it behind."""
    result, log = _push(tmp_path, message, mktemp, detect)

    during = (log / "tmpdir.during-detect").read_text().split()
    assert any(
        n.startswith("krewlyzer-gitleaks.") for n in during
    ), f"no diff-scan report in TMPDIR during the scan: {during}"
    assert not list((tmp_path / "tmp").iterdir()), "scan files left in TMPDIR"
    if detect == "interrupt":
        # The positive control: the hook really died during the diff scan.
        assert result.returncode != 0, "the interrupted push went through"
        assert not _calls(log, "git-lfs")

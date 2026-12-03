"""Submit a Slurm batch script as an operator would, through stubs of its tools.

The ``sbatch`` stub runs the script at once, in the caller's environment, as
Slurm's default ``--export=ALL`` hands it to the job; it ignores the
``#SBATCH`` lines. Each other stub records its calls and succeeds, printing
nothing, so ``eval "$(micromamba shell hook ...)"`` evaluates nothing.
"""

from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

BASH = shutil.which("bash") or ""

# One call per line, each argument followed by a tab.
_RECORDER = (
    "#!/bin/sh\n"
    "{ for a in \"$@\"; do printf '%s\\t' \"$a\"; done; printf '\\n'; }"
    ' >> "$STUB_LOG/{tool}.calls"\n'
)


def submit(
    script: Path,
    tmp_path: Path,
    tools: Sequence[str],
    settings: Dict[str, str],
    args: Sequence[str] = (),
) -> Tuple["subprocess.CompletedProcess[str]", Path]:
    """Run ``sbatch script *args`` with ``tools`` stubbed; return the result and the log folder.

    The environment is built from scratch, not copied from ``os.environ``: a
    setting the developer has exported would reach the script, and a test of
    that setting being missing would fail on a correct script.
    """
    stub_dir = tmp_path / "bin"
    stub_dir.mkdir()
    for tool in tools:
        stub = stub_dir / tool
        stub.write_text(_RECORDER.replace("{tool}", tool))
        stub.chmod(0o755)
    sbatch = stub_dir / "sbatch"
    sbatch.write_text('#!/bin/sh\nexec bash "$@"\n')
    sbatch.chmod(0o755)
    log_dir = tmp_path / "log"
    log_dir.mkdir()
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    env = {
        "PATH": os.pathsep.join(
            [str(stub_dir), os.path.dirname(BASH), "/usr/bin", "/bin"]
        ),
        "HOME": str(tmp_path),
        "STUB_LOG": str(log_dir),
        **settings,
    }
    result = subprocess.run(
        [str(sbatch), str(script), *args],
        cwd=run_dir,
        env=env,
        capture_output=True,
        text=True,
        timeout=60,
    )
    return result, log_dir


def calls(log_dir: Path, tool: str) -> List[List[str]]:
    """Each call the stub of ``tool`` received, as its argument list."""
    log = log_dir / f"{tool}.calls"
    if not log.exists():
        return []
    return [line.split("\t")[:-1] for line in log.read_text().splitlines()]

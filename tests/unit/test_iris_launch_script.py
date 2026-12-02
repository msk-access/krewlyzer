"""`scripts/run_krewlyzer_iris.sh` takes its site paths from the operator.

The repository is public. The script named one cluster's install folder, which
held a username, and one cluster's reference FASTA: a person, and a path that
works on one machine. It now reads them from ``KREWLYZER_PIPELINE`` and
``KREWLYZER_REF``, and a missing one stops it before ``nextflow run`` with a
message naming the setting. There is no default to fall back to: a fallback
path is the same leak, and a job that silently ran another install's pipeline
would look like a normal run.

The script is run as the operator runs it, ``sbatch run_krewlyzer_iris.sh``,
through stubs of ``sbatch``, ``micromamba`` and ``nextflow`` on ``PATH``. The
``sbatch`` stub runs the script at once with the caller's environment, as
Slurm's default ``--export=ALL`` hands it to the job.
"""

from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path
from typing import Dict, List, Tuple

import pytest

_SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "run_krewlyzer_iris.sh"
_SETTINGS = ("KREWLYZER_PIPELINE", "KREWLYZER_REF")

# Assembled at runtime, so this file does not hold the strings it looks for, and
# a search of the repository for one finds the script, not its test.
_SITE_PREFIXES = tuple(
    "/" + name for name in ("data1", "usersoftware", "scratch", "home/")
)

_BASH = shutil.which("bash") or ""
pytestmark = pytest.mark.skipif(not _BASH, reason="needs bash")

_STUBS = {
    # Records each argument on its own line, so a test can read the command.
    "nextflow": '#!/bin/sh\nprintf \'%s\\n\' "$@" > "$STUB_LOG/nextflow.args"\n',
    # `micromamba shell hook` prints nothing to eval; `activate` succeeds.
    "micromamba": "#!/bin/sh\nexit 0\n",
    # Runs the job now, in the submitting environment.
    "sbatch": '#!/bin/sh\nexec bash "$@"\n',
}


def _submit(
    tmp_path: Path, settings: Dict[str, str], args: List[str]
) -> Tuple["subprocess.CompletedProcess[str]", Path]:
    """Submit the script through the stubs; return the result and nextflow's log."""
    stub_dir = tmp_path / "bin"
    stub_dir.mkdir()
    for name, body in _STUBS.items():
        stub = stub_dir / name
        stub.write_text(body)
        stub.chmod(0o755)
    log_dir = tmp_path / "log"
    log_dir.mkdir()
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    # Not os.environ: a setting the developer has exported would reach the
    # script, and the missing-setting cases would fail on a correct script.
    env = {
        "PATH": os.pathsep.join(
            [str(stub_dir), os.path.dirname(_BASH), "/usr/bin", "/bin"]
        ),
        "HOME": str(tmp_path),
        "STUB_LOG": str(log_dir),
        **settings,
    }
    result = subprocess.run(
        [str(stub_dir / "sbatch"), str(_SCRIPT), *args],
        cwd=run_dir,
        env=env,
        capture_output=True,
        text=True,
        timeout=60,
    )
    return result, log_dir / "nextflow.args"


@pytest.mark.parametrize(
    "args, pipeline, ref",
    [
        ([], "/opt/site-a/krewlyzer/nextflow/main.nf", "/refs/site-a/b37.fasta"),
        (["--resume"], "/srv/site-b/kz/nextflow/main.nf", "/ref/site-b/grch37.fa"),
    ],
    ids=["first-run", "resume"],
)
def test_the_operators_paths_reach_nextflow(
    tmp_path: Path, args: List[str], pipeline: str, ref: str
) -> None:
    """The positive control: without it, a stub that never ran passes the rest."""
    result, nextflow_log = _submit(
        tmp_path, {"KREWLYZER_PIPELINE": pipeline, "KREWLYZER_REF": ref}, args
    )

    assert result.returncode == 0, result.stderr
    assert nextflow_log.exists(), "the script never ran nextflow"
    argv = nextflow_log.read_text().splitlines()
    assert argv[:2] == ["run", pipeline]
    assert argv[argv.index("--ref") + 1] == ref
    assert ("-resume" in argv) == bool(args)


@pytest.mark.parametrize("how", ["unset", "empty"])
@pytest.mark.parametrize("missing", _SETTINGS)
def test_a_missing_setting_stops_before_nextflow(
    tmp_path: Path, missing: str, how: str
) -> None:
    settings = {
        "KREWLYZER_PIPELINE": "/opt/site-a/krewlyzer/nextflow/main.nf",
        "KREWLYZER_REF": "/refs/site-a/b37.fasta",
    }
    if how == "unset":
        del settings[missing]
    else:
        settings[missing] = ""

    result, nextflow_log = _submit(tmp_path, settings, [])

    assert result.returncode != 0, "the script ran on without " + missing
    assert not nextflow_log.exists(), "nextflow ran without " + missing
    assert missing in result.stderr, result.stderr
    # An example of the setting, so the operator can copy it.
    assert f"export {missing}=/" in result.stderr, result.stderr


def test_the_script_names_no_site_path() -> None:
    text = _SCRIPT.read_text()
    found = [prefix for prefix in _SITE_PREFIXES if prefix in text]
    assert not found, f"{_SCRIPT.name} names a site path under {found}"

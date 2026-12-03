"""`scripts/run_krewlyzer_iris.sh` takes its site paths from the operator.

The repository is public. The script named one cluster's install folder, which
held a username, and one cluster's reference FASTA: a person, and a path that
works on one machine. It now reads them from ``KREWLYZER_PIPELINE`` and
``KREWLYZER_REF``, and a missing one stops it before ``nextflow run`` with a
message naming the setting. There is no default to fall back to: a fallback
path is the same leak, and a job that silently ran another install's pipeline
would look like a normal run.

The script is run as the operator runs it, ``sbatch run_krewlyzer_iris.sh``,
through stubs of ``sbatch``, ``micromamba`` and ``nextflow`` on ``PATH``
(``slurm_stubs``). That it names no folder below a home folder or a cluster's
data, software or scratch folder is checked by assertion 5 of
``scripts/check_phi_guard.sh``, over every tracked file.
"""

from __future__ import annotations

from pathlib import Path
from typing import List

import pytest

from . import slurm_stubs

_SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "run_krewlyzer_iris.sh"
_SETTINGS = ("KREWLYZER_PIPELINE", "KREWLYZER_REF")
_TOOLS = ("micromamba", "nextflow")

pytestmark = pytest.mark.skipif(not slurm_stubs.BASH, reason="needs bash")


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
    settings = {"KREWLYZER_PIPELINE": pipeline, "KREWLYZER_REF": ref}
    result, log = slurm_stubs.submit(_SCRIPT, tmp_path, _TOOLS, settings, args)

    assert result.returncode == 0, result.stderr
    nextflow = slurm_stubs.calls(log, "nextflow")
    assert len(nextflow) == 1, f"nextflow ran {len(nextflow)} times"
    argv = nextflow[0]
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

    result, log = slurm_stubs.submit(_SCRIPT, tmp_path, _TOOLS, settings)

    assert result.returncode != 0, "the script ran on without " + missing
    assert not slurm_stubs.calls(log, "nextflow"), "nextflow ran without " + missing
    assert missing in result.stderr, result.stderr
    # An example of the setting, so the operator can copy it.
    assert f"export {missing}=/" in result.stderr, result.stderr

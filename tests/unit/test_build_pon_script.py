"""`scripts/build_pon.sh` takes the reference FASTA from the operator.

``REFERENCE`` fell back to one cluster's reference FASTA, so a build submitted
without it used that file without a word, and the repository, which is public,
named the path. It is now required, in the form ``build_pon_array.sh`` already
uses: unset or empty, it stops the script before ``krewlyzer`` runs, with a
message naming it and giving an example.

The script is submitted as the operator submits it, ``sbatch build_pon.sh
<assay> <variant>``, through stubs of ``sbatch``, ``micromamba``,
``krewlyzer`` and the environment's ``python`` (``slurm_stubs``). That it
names no folder below a home folder or a cluster's data, software or scratch
folder is checked by assertion 5 of ``scripts/check_phi_guard.sh``, over every
tracked file.
"""

from __future__ import annotations

import runpy
from pathlib import Path
from typing import List

import pytest

from . import slurm_stubs

_SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "build_pon.sh"
_PROBES = _SCRIPT.with_name("check_pon_env.py")
# `python` is the activated environment's: the script runs the PON probes with it.
_TOOLS = ("micromamba", "krewlyzer", "python")

pytestmark = pytest.mark.skipif(not slurm_stubs.BASH, reason="needs bash")


def _sample_list(tmp_path: Path) -> str:
    sample_list = tmp_path / "donors.txt"
    sample_list.write_text("/bams/donor-a.bam\n/bams/donor-b.bam\n")
    return str(sample_list)


def _checkout(tmp_path: Path) -> Path:
    """A krewlyzer checkout as the script needs one: holding the PON probes it runs."""
    probes = tmp_path / "checkout" / "scripts" / "check_pon_env.py"
    probes.parent.mkdir(parents=True)
    probes.write_text("")
    return probes.parents[1]


@pytest.mark.parametrize(
    "args, reference",
    [
        (["xs1", "duplex"], "/refs/site-a/b37.fasta"),
        (["xs2", "all_unique"], "/ref/site-b/grch37.fa"),
    ],
    ids=["xs1-duplex", "xs2-all_unique"],
)
def test_the_operators_reference_reaches_build_pon(
    tmp_path: Path, args: List[str], reference: str
) -> None:
    """The positive control: without it, a stub that never ran passes the rest."""
    checkout = _checkout(tmp_path)
    settings = {
        "SAMPLE_LIST": _sample_list(tmp_path),
        "REFERENCE": reference,
        "KREWLYZER_REPO": str(checkout),
    }
    result, log = slurm_stubs.submit(_SCRIPT, tmp_path, _TOOLS, settings, args)

    assert result.returncode == 0, result.stderr
    probes = str(checkout / "scripts" / "check_pon_env.py")
    assert slurm_stubs.calls(log, "python") == [[probes]], "the PON probes did not run"
    builds = [c for c in slurm_stubs.calls(log, "krewlyzer") if c[:1] == ["build-pon"]]
    assert len(builds) == 1, f"build-pon ran {len(builds)} times"
    argv = builds[0]
    assert argv[argv.index("-r") + 1] == reference
    assert argv[argv.index("--assay") + 1] == args[0]


@pytest.mark.parametrize("how", ["unset", "empty"])
def test_a_missing_reference_stops_before_krewlyzer(tmp_path: Path, how: str) -> None:
    settings = {"SAMPLE_LIST": _sample_list(tmp_path)}
    if how == "empty":
        settings["REFERENCE"] = ""

    result, log = slurm_stubs.submit(
        _SCRIPT, tmp_path, _TOOLS, settings, ["xs1", "duplex"]
    )

    assert result.returncode != 0, "the script ran on without REFERENCE"
    assert not slurm_stubs.calls(log, "krewlyzer"), "krewlyzer ran without REFERENCE"
    assert "REFERENCE" in result.stderr, result.stderr
    # An example of the setting, so the operator can copy it.
    assert "REFERENCE=/" in result.stderr, result.stderr


_ARRAY = _SCRIPT.with_name("build_pon_array.sh")


@pytest.mark.parametrize(
    "held, runs",
    [(None, True), (".MDS.gene.tsv", True), (".MDS.gene.parquet", False)],
    ids=["new", "tsv-run", "parquet-run"],
)
def test_the_array_script_writes_its_donors_as_from_outputs_reads_them(
    tmp_path: Path, held, runs
) -> None:
    """`--from-outputs` reads Parquet only. The array script ran run-all at its default, TSV,
    so the rebuild it prints refused every donor; and it took a folder holding a TSV run's last
    table as finished, so resubmitting left that donor unreadable."""
    bam = tmp_path / "bams" / "donor-a.bam"
    bam.parent.mkdir()
    bam.write_text("")
    sample_list = tmp_path / "donors.txt"
    sample_list.write_text(f"{bam}\n")
    folder = tmp_path / "out" / "duplex.sample_outputs" / "donor-a"
    folder.mkdir(parents=True)
    if held:
        (folder / f"donor-a{held}").write_text("")
    settings = {
        "SAMPLE_LIST": str(sample_list),
        "SLURM_ARRAY_TASK_ID": "1",
        "REFERENCE": "/refs/site-a/b37.fasta",
        "OUTPUT_DIR": str(tmp_path / "out"),
    }

    result, log = slurm_stubs.submit(
        _ARRAY, tmp_path, ("micromamba", "krewlyzer"), settings, ["xs1", "duplex"]
    )

    runs_all = [c for c in slurm_stubs.calls(log, "krewlyzer") if c[:1] == ["run-all"]]
    assert len(runs_all) == int(runs), (runs_all, result.stderr)
    if runs:
        argv = runs_all[0]
        assert argv[argv.index("--output-format") + 1] == "parquet", argv
        # The stub writes nothing: a run that leaves no table is reported, by its name.
        assert result.returncode == 4, result.stderr
        assert "donor-a.MDS.gene.parquet" in result.stderr, result.stderr
    else:
        assert result.returncode == 0, result.stderr


def test_the_probes_pass_on_this_code(one_commit, capsys):
    """The script builds nothing unless they do. The one of build-pon's blacklist listed a donor it
    never made, so once the build checked its sample list first, it failed on every install.
    """
    assert runpy.run_path(str(_PROBES))["main"]() == 0, capsys.readouterr().out

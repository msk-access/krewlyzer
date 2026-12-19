"""A PON every sample would refuse, run through the pipeline itself. Local only.

Each sample loads its PON before any work and stops on one it cannot score against. Refused by
every sample under the institutional profile's policy, three retries then ``ignore``, that was a
run that ended 0 with no samples. ``KREWLYZER_CHECK_PON`` makes the refusal once per PON, before
any sample starts, and its refusal stops the run.

A stand-in launch: ``krewlyzer`` on ``PATH`` is a script whose ``check-pon`` refuses the PONs
named in ``STANDIN_REFUSE`` and accepts any other, and whose every other command fails. Its config
gives every process the institutional policy. A sample task submitted at all is a sample that
started; the stand-in's failing it is beside the point.

Blind spot: what ``check-pon`` itself refuses, which ``test_pon_version_guard`` runs, and a
container run, whose image is the last release's and has no ``check-pon`` (see the CHANGELOG).

Set ``KREWLYZER_NEXTFLOW`` as for ``test_samplesheet_rows``, with ``NXF_VER`` 26.04 or later.
"""

from __future__ import annotations

from pathlib import Path
from typing import List

import pytest

from .test_boolean_params import Launch, _launch
from .test_cohort_validation import _CONFIG
from .test_samplesheet_rows import _HEADER

_STAND_IN = """#!/bin/bash
case "$1" in
  --version) echo "krewlyzer version: 0.0.0-standin" ;;
  check-pon)
    for word in "${@:2}"; do
      case " $STANDIN_REFUSE " in
        *" $(basename -- "$word") "*) echo "stand-in: $(basename -- "$word") is refused" >&2; exit 1 ;;
      esac
    done ;;
  *) echo "stand-in: $1 fails" >&2; exit 3 ;;
esac
"""

#: Two samples on one PON and a third on another, each PON named on its row.
_SHEET = [
    _HEADER,
    "S_ONE,{i}/s.bam,,,,,,,,{i}/a.pon.parquet,",
    "S_TWO,{i}/m.bam,,,,,,,,{i}/a.pon.parquet,",
    "S_THREE,{i}/k.bam,,,,,,,,{i}/b.pon.parquet,",
]
_CHECK = "KREWLYZER_CHECK_PON"


#: A config whose own `withName` outranks the pipeline's for the check, as a site's might.
_OUTRANKED = "process {\n    withName: '%s' { errorStrategy = 'ignore' }\n}\n" % _CHECK


def _stand_in(folder: Path, config: str) -> Path:
    tool = folder / "krewlyzer"
    tool.write_text(_STAND_IN)
    tool.chmod(0o755)
    (folder / "ignore.config").write_text(config)
    return folder


@pytest.fixture(scope="module")
def stand_in(tmp_path_factory) -> Path:
    return _stand_in(tmp_path_factory.mktemp("pon_check_stand_in"), _CONFIG)


@pytest.fixture(scope="module")
def outranked(tmp_path_factory) -> Path:
    return _stand_in(
        tmp_path_factory.mktemp("pon_check_outranked"), _CONFIG + _OUTRANKED
    )


@pytest.fixture(scope="module")
def pons(inputs) -> Path:
    for name in ("a.pon.parquet", "b.pon.parquet"):
        (inputs / name).write_bytes(b"")
    return inputs


def _run(nextflow, inputs, stand_in, folder, *, refuse="", mode="runall", params=None):
    return _launch(
        nextflow,
        inputs,
        folder,
        _SHEET,
        params={**({"use_runall": False} if mode == "tool" else {}), **(params or {})},
        stand_in=stand_in,
        env={"STANDIN_REFUSE": refuse},
    )


def _samples(run: Launch) -> List[str]:
    return sorted(t for t in run.tasks if not t.startswith(_CHECK))


@pytest.mark.parametrize("mode", ["runall", "tool"])
@pytest.mark.parametrize("refuse", ["a.pon.parquet", "b.pon.parquet"])
@pytest.mark.parametrize(
    "policy, says",
    [
        ("pipeline", "stand-in: {refuse} is refused"),
        # The check ignored after its retries: the count still holds every sample.
        ("outranked", "1 of 2 PON checks did not finish, so no sample starts"),
    ],
)
def test_a_pon_every_sample_would_refuse_stops_the_run_before_any_sample(
    nextflow, pons, stand_in, outranked, tmp_path, mode, refuse, policy, says
):
    folder = stand_in if policy == "pipeline" else outranked
    run = _run(nextflow, pons, folder, tmp_path / "run", refuse=refuse, mode=mode)
    assert run.exit != 0, run.log[-3000:]
    assert says.format(refuse=refuse) in run.log, run.log[-3000:]
    assert f"{_CHECK} ({refuse})" in run.tasks
    assert _samples(run) == [], _samples(run)


@pytest.mark.parametrize("mode", ["runall", "tool"])
def test_each_pon_is_checked_once_and_then_the_samples_start(
    nextflow, pons, stand_in, tmp_path, mode
):
    """With the test above, invariant 1: the same run with a PON refused and with none
    refused differs, in whether any sample starts."""
    run = _run(nextflow, pons, stand_in, tmp_path / "run", mode=mode)
    checks = sorted(t for t in run.tasks if t.startswith(_CHECK))
    assert checks == [f"{_CHECK} (a.pon.parquet)", f"{_CHECK} (b.pon.parquet)"], run.log
    assert {"S_ONE", "S_TWO", "S_THREE"} <= {
        t.split("(")[1][:-1] for t in _samples(run)
    }


def test_a_run_without_a_pon_checks_none(nextflow, pons, stand_in, tmp_path):
    run = _run(nextflow, pons, stand_in, tmp_path / "run", params={"skip_pon": True})
    assert not [t for t in run.tasks if t.startswith(_CHECK)], run.tasks
    assert {"S_ONE", "S_TWO", "S_THREE"} <= {
        t.split("(")[1][:-1] for t in _samples(run)
    }

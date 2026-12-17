"""Every boolean param is typed in ``main.nf``, and its default stated once, in the config.

Nextflow 26.04's strict parser converts a command-line value only for a param the script
declares with a type. Untyped, ``--skip_pon false`` was the String ``"false"``, which is true, so
each boolean is typed in ``main.nf``'s ``params {}`` block. The block holds types only: a
default there would be a second home, and a config line added later would win over it in
silence. ``nextflow.config`` holds every default, as it is what Nextflow applies, what
``nextflow config`` prints and what a profile overrides. The schema, the parameters page and the
help text repeat the defaults, so they are held to the config here: the schema said
``require_proper_pair`` defaulted to true while the pipeline used false.

Text only: no test job has Nextflow, here or in CI (CI's ``nextflow-lint`` job only lints). That
the types take effect is the local gate's (``tests/nextflow_stub/test_boolean_params.py``).
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Dict, Set

import pytest

pytestmark = pytest.mark.unit

_ROOT = Path(__file__).resolve().parents[2]
_NEXTFLOW = _ROOT / "nextflow"
_CONFIG = _NEXTFLOW / "nextflow.config"
_MAIN = _NEXTFLOW / "main.nf"
_SCHEMA = _NEXTFLOW / "nextflow_schema.json"
_PAGES = _ROOT / "docs" / "nextflow"
_DOCS = _PAGES / "parameters.md"
_LAUNCH = _ROOT / "scripts" / "run_krewlyzer_iris.sh"
_CI = _ROOT / ".github" / "workflows" / "test.yml"

#: Typed in the block but not in nextflow.config: the institutional profile (``-profile iris``)
#: reads them, in a queue closure, which sees each task's value as the script typed it. The
#: launch script passes ``--isolated``; the docs show ``--preemptable``.
_PROFILE_BOOLEANS = {"isolated", "preemptable"}


def _block(path: Path) -> str:
    found = re.search(r"^params\s*\{(.*?)^\}", path.read_text(), re.M | re.S)
    assert found, f"no top-level params block in {path.name}"
    return found.group(1)


def _config_booleans() -> Dict[str, bool]:
    return {
        name: value == "true"
        for name, value in re.findall(
            r"^\s{4}(\w+)\s*=\s*(true|false)\b", _block(_CONFIG), re.M
        )
    }


def _typed(kind: str) -> Set[str]:
    return set(re.findall(rf"^\s*(\w+)\s*:\s*{kind}\b", _block(_MAIN), re.M))


def test_every_boolean_is_typed_in_main_nf():
    assert _typed("Boolean") == set(_config_booleans()) | _PROFILE_BOOLEANS


def test_the_block_states_types_only():
    """A typed param with no default takes the config's, and a Boolean with neither is false;
    every boolean but the profile's has one in the config (above)."""
    lines = [ln.split("//")[0].strip() for ln in _block(_MAIN).splitlines()]
    assert [ln for ln in lines if "=" in ln] == []


def test_the_schema_states_each_boolean_s_default_as_the_config_does():
    properties = json.loads(_SCHEMA.read_text())["properties"]
    schema = {
        name: spec.get("default")
        for name, spec in properties.items()
        if spec.get("type") == "boolean"
    }
    assert schema == _config_booleans()


def test_the_parameters_page_states_each_boolean_s_default_as_the_config_does():
    rows = dict(
        re.findall(
            r"^\|\s*`--(\w+)`\s*\|\s*`?([^`|]*?)`?\s*\|", _DOCS.read_text(), re.M
        )
    )
    documented = {name: rows.get(name) for name in _config_booleans() if name != "help"}
    assert documented == {
        name: str(value).lower()
        for name, value in _config_booleans().items()
        if name != "help"
    }


def test_the_help_states_each_boolean_default_it_gives_as_the_config_does():
    stated = dict(
        re.findall(r"^\s*--(\w+)\s.*\(default: (\w+)", _MAIN.read_text(), re.M)
    )
    booleans = _config_booleans()
    given = {name: stated[name] for name in stated if name in booleans}
    assert given, "the help states no boolean's default"
    assert given == {name: str(booleans[name]).lower() for name in given}


def _floor() -> str:
    floor = re.search(
        r"^\s*nextflowVersion\s*=\s*'!>=([0-9.]+)'", _CONFIG.read_text(), re.M
    )
    assert floor, "no hard nextflowVersion floor in nextflow.config"
    return floor.group(1)


def _stating(pattern: str, paths) -> Set[tuple]:
    return {
        (path.relative_to(_ROOT).as_posix(), found)
        for path in paths
        for found in re.findall(pattern, path.read_text())
    }


def test_the_docs_state_the_nextflow_the_manifest_requires():
    """The floor the types need is a number the docs and the launch script quote, so it is held
    to the one place it lives (invariant 5); the claims registry resolves Python and Rust
    constants, not the config. Here, not beside the manifest's version test, which imports the
    package and so cannot run in quick-checks.yml, the job that tests a docs-only change.
    """
    paths = [*sorted(_PAGES.glob("*.md")), _NEXTFLOW / "README.md", _LAUNCH]
    stated = _stating(r"Nextflow ([0-9]+\.[0-9]+\.[0-9]+) or later", paths)
    stated |= _stating(r"required version: >=([0-9.]+)", paths)
    assert "docs/nextflow/index.md" in dict(stated), "the Nextflow page states none"
    assert {version for _, version in stated} == {_floor()}, stated


def test_the_launch_script_runs_the_nextflow_its_environment_runs():
    """The environment the launch script activates is the one place the version is set: the
    release it installs, or the NXF_VER set in it (26.11.0-edge on a Slurm cluster,
    docs/nextflow/index.md#refused-submissions). A pin in the script as well was a second record
    of it, and the two disagreed: the script asked for one release and the environment held
    another. What stops a Nextflow too old for the typed params is the manifest's floor, not a
    pin."""
    pin = re.search(r"^\s*(?:export\s+)?NXF_VER=.*$", _LAUNCH.read_text(), re.M)
    assert pin is None, pin.group(0)


def test_every_nextflow_the_docs_name_is_at_the_floor_or_later():
    """The Nextflow page and the gate's rule name versions to run. One below the floor is refused
    at launch, so a page naming it sends the reader to a run that cannot start. CI's
    ``nextflow-lint`` job names the one it lints with, which below the floor would be a release
    the pipeline refuses to run on. There, a comment naming a version is not a pin."""
    paths = [_ROOT / ".agents" / "rules" / "validation-gates.md", *_PAGES.glob("*.md")]
    named = _stating(r"NXF_VER[=:]\s*\"?([0-9]+\.[0-9]+\.[0-9]+)", paths)
    assert named, "the docs name no Nextflow to run"
    pinned = _stating(r"(?m)^[^#\n]*NXF_VER[=:]\s*\"?([0-9]+\.[0-9]+\.[0-9]+)", [_CI])
    assert pinned, "CI's nextflow-lint job pins no NXF_VER"
    floor = [int(n) for n in _floor().split(".")]
    below = {
        (path, v)
        for path, v in named | pinned
        if [int(n) for n in v.split(".")] < floor
    }
    assert not below, sorted(below)


def _config_integers() -> Dict[str, int]:
    return {
        name: int(value)
        for name, value in re.findall(
            r"^\s{4}(\w+)\s*=\s*(\d+)\b", _block(_CONFIG), re.M
        )
    }


def test_every_integer_is_typed_in_main_nf():
    """The same defect for numbers: untyped, ``--mapq 20`` was the String "20", which is not
    20, so it was put on every task, and ``--mapq lots`` reached every task."""
    assert _typed("Integer") == set(_config_integers())


def test_the_schema_states_each_integer_s_default_as_the_config_does():
    properties = json.loads(_SCHEMA.read_text())["properties"]
    schema = {
        name: spec.get("default")
        for name, spec in properties.items()
        if spec.get("type") == "integer"
    }
    assert schema == _config_integers()

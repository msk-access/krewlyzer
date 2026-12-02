"""Every boolean param is typed in ``main.nf``, and its default stated once, in the config.

Nextflow 26.04's strict parser converts a command-line value only for a param the script
declares with a type. Untyped, ``--skip_pon false`` was the String ``"false"``, which is true, so
each boolean is typed in ``main.nf``'s ``params {}`` block. The block holds types only: a
default there would be a second home, and a config line added later would win over it in
silence. ``nextflow.config`` holds every default, as it is what Nextflow applies, what
``nextflow config`` prints and what a profile overrides. The schema, the parameters page and the
help text repeat the defaults, so they are held to the config here: the schema said
``require_proper_pair`` defaulted to true while the pipeline used false.

Text only: Nextflow is installed neither here nor in CI. That the types take effect is the local
gate's (``tests/nextflow_stub/test_boolean_params.py``).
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
_DOCS = _ROOT / "docs" / "nextflow" / "parameters.md"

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


def test_the_docs_state_the_nextflow_the_manifest_requires():
    """The floor the types need is a number the docs quote, so it is held to the one place it
    lives (invariant 5); the claims registry resolves Python and Rust constants, not the config.
    Here, not beside the manifest's version test, which imports the package and so cannot run in
    quick-checks.yml, the job that tests a docs-only change."""
    floor = re.search(
        r"^\s*nextflowVersion\s*=\s*'!>=([0-9.]+)'", _CONFIG.read_text(), re.M
    )
    assert floor, "no hard nextflowVersion floor in nextflow.config"
    pages = sorted((_ROOT / "docs" / "nextflow").glob("*.md")) + [
        _NEXTFLOW / "README.md"
    ]
    stated = [
        (page.relative_to(_ROOT).as_posix(), version)
        for page in pages
        for version in re.findall(
            r"Nextflow ([0-9]+\.[0-9]+\.[0-9]+) or later", page.read_text()
        )
    ]
    assert "docs/nextflow/index.md" in dict(stated), "the Nextflow page states none"
    assert {version for _, version in stated} == {floor.group(1)}, stated


def _config_integers() -> Dict[str, int]:
    return {
        name: int(value)
        for name, value in re.findall(
            r"^\s{4}(\w+)\s*=\s*(\d+)\b", _block(_CONFIG), re.M
        )
    }


def test_every_integer_is_typed_in_main_nf():
    """The same defect for numbers: untyped, ``--queue_size 200`` was the String "200" and
    ``--mapq lots`` reached every task."""
    assert _typed("Integer") == set(_config_integers())


def test_the_schema_states_each_integer_s_default_as_the_config_does():
    properties = json.loads(_SCHEMA.read_text())["properties"]
    schema = {
        name: spec.get("default")
        for name, spec in properties.items()
        if spec.get("type") == "integer"
    }
    assert schema == _config_integers()

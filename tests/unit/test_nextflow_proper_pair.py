"""`params.require_proper_pair = true` reaches every tool that takes the filter.

The modules pass `--no-require-proper-pair` when the parameter is false and nothing when it is
true, so the true path is the tool's own default. `krewlyzer mfsd` once defaulted to false, so a
tool-level run with `--require_proper_pair true` never applied the filter to mFSD while extraction
applied it. Each tool's default is pinned here, beside the module line that relies on it, so a
later change to either fails.
"""

from __future__ import annotations

import inspect

import pytest

import nextflow_modules as nf
from krewlyzer.extract import extract
from krewlyzer.mfsd import mfsd
from krewlyzer.motif import motif
from krewlyzer.wrapper import run_all

pytestmark = pytest.mark.unit

#: The proper-pair line every one of these modules carries.
FALSE_ONLY = 'def proper_pair_arg = params.require_proper_pair == false ? "--no-require-proper-pair" : ""'


@pytest.mark.parametrize(
    "module,command",
    [("extract", extract), ("motif", motif), ("mfsd", mfsd), ("runall", run_all)],
)
def test_require_proper_pair_true_is_the_tools_default(module, command):
    source = nf.text(module)
    assert (
        FALSE_ONLY in source
    ), f"{module}: the proper-pair argument changed; recheck this test"
    assert "$proper_pair_arg" in nf.script(module)
    default = inspect.signature(command).parameters["require_proper_pair"].default
    assert default.default is True, (
        f"{module}: passes nothing for require_proper_pair = true, so the tool's default must be "
        "true"
    )

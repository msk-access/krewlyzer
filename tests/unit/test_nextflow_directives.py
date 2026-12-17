"""No process directive reads a param when its module is included.

A directive that is not a closure is evaluated when the module is included, and there Nextflow
26.04 has a command-line value as the String it was typed as. FILTER_MAF's
``maxForks params.queue_size.intdiv(2)`` saw ``--queue_size 200`` as ``"200"`` and the launch
stopped: "Unknown method invocation `intdiv` on String type". The launch script passes
``--queue_size``. 25.10 converted the value first, which is how it survived. The config reads
command-line values as numbers, so the cap is set there. A closure (``publishDir path: { ... }``)
is evaluated per task and is not affected.

Text only: no test job has Nextflow, here or in CI (CI's ``nextflow-lint`` job only lints).
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

pytestmark = pytest.mark.unit

_ROOT = Path(__file__).resolve().parents[2]


def test_no_process_directive_reads_a_param_when_its_module_is_included():
    eager = []
    for path in sorted((_ROOT / "nextflow").rglob("*.nf")):
        directives = False
        for n, line in enumerate(path.read_text().splitlines(), 1):
            text = line.strip()
            if re.match(r"process\s+\w+\s*\{", text):
                directives = True
            elif re.match(r"(input|output|when|script|shell|exec|stub)\s*:", text):
                directives = False
            elif directives and "params." in text and not text.startswith("//"):
                # `{ ... params.x ... }` is a closure; `"${params.x}"` alone is not.
                if not re.search(r"(?<!\$)\{[^}]*params\.", text):
                    eager.append(f"{path.relative_to(_ROOT)}:{n}: {text}")
    assert not eager, eager

"""The local Nextflow gate's shared fixtures: the ``nextflow`` it runs, and the stub inputs."""

from __future__ import annotations

import os
from pathlib import Path

import pytest

ENV_VAR = "KREWLYZER_NEXTFLOW"


@pytest.fixture(scope="module")
def nextflow() -> str:
    exe = os.environ.get(ENV_VAR)
    if not exe:
        pytest.skip(f"{ENV_VAR} is not set (local-only gate; see validation-gates.md)")
    if not os.access(exe, os.X_OK):
        pytest.skip(f"{ENV_VAR}={exe} is not executable")
    return exe


@pytest.fixture(scope="module")
def inputs(tmp_path_factory) -> Path:
    folder = tmp_path_factory.mktemp("inputs")
    (folder / "ref.fa").write_text(">chr1\nACGT\n")
    (folder / "d.bam").mkdir()  # a folder whose name holds `.bam`
    for name in (
        "s.bam",
        "s.bam.bai",
        "m.bam",
        "m.bam.bai",
        "n.bam",  # no index
        "k.bam",
        "k.bai",  # the index's other name
        "d.bam/k.bam",
        "d.bam/k.bai",
        "g[1].bam",  # a glob character in the name
        "g[1].bam.bai",
        "f.bed.gz",
        "v.maf",
        "v.vcf",
    ):
        (folder / name).write_bytes(b"")
    (folder / "t.bed").write_text("chr1\t0\t4\n")
    (folder / "pon.parquet").write_bytes(b"")
    return folder

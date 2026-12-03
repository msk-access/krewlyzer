#!/usr/bin/env python
"""Does this install actually have the PON fixes? Ask the code, not the version.

`krewlyzer --version` reports the previous release until the bump, and a CLI
flag only proves the *Python* side is current. Neither can see a stale compiled
extension -- `_core*.so` is gitignored and rebuilt by the build backend, so a
`git pull` alone leaves the old binary in place and every Rust fix silently
absent.

That is not hypothetical. A cohort was re-aggregated after two Rust-adjacent
PRs merged and came back byte-identical, and telling "the build is stale" from
"the fix does not touch this path" took a column-by-column diff against the
previous model. This script answers it in a second.

Each probe drives the real backend on input whose correct answer is known, and
fails loudly with the remedy. Run it before any PON build:

    python scripts/check_pon_env.py && sbatch scripts/build_pon_array.sh ...
"""

from __future__ import annotations

import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

REMEDY = "    pip install -e '.[all]'   (or: maturin develop --release)"

WPS_SCHEMA = pa.schema(
    [
        ("region_id", pa.string()),
        ("wps_nuc", pa.list_(pa.float32())),
        ("wps_tf", pa.list_(pa.float32())),
    ]
)


def _wps_cohort(directory: Path, n: int, value: float) -> list[str]:
    """``n`` donors whose profiles are identical, so every sigma must be NaN."""
    paths = []
    for i in range(n):
        path = directory / f"s{i}.WPS.parquet"
        pq.write_table(
            pa.Table.from_pandas(
                pd.DataFrame(
                    {
                        "region_id": ["TSS|PROBE|1"],
                        "wps_nuc": [[value] * 200],
                        "wps_tf": [[value] * 200],
                    }
                ),
                schema=WPS_SCHEMA,
            ),
            path,
        )
        paths.append(str(path))
    return paths


def probe_vector_sigma() -> tuple[bool, str]:
    """`element_wise_std`: identical donor vectors must give NaN, not residue.

    21 copies of 0.1 -- the xs2 cohort size -- used to yield 7.6e-9, which
    passes every `std > 0` guard and becomes a divisor. A one-unit deviation
    against it scores z ~ 1e11.
    """
    from krewlyzer import _core

    with tempfile.TemporaryDirectory() as directory:
        paths = _wps_cohort(Path(directory), 21, 0.1)
        result = _core.pon_builder.compute_wps_baseline(paths)

    sigma = np.asarray(result["TSS|PROBE|1"]["wps_nuc_std"], dtype=float)
    finite = sigma[np.isfinite(sigma)]
    if finite.size:
        return (
            False,
            f"wps_nuc_std has {finite.size} finite values, max {finite.max():.3e}",
        )
    return True, "identical donor vectors give NaN"


def probe_near_zero_vector_sigma() -> tuple[bool, str]:
    """`element_wise_std`: donors that are all *numerically* zero must give NaN.

    The probe above covers donors that are byte-identical. The case that
    actually shipped is donors that differ by float residue.

    WPS is (fragments spanning a position) minus (fragments ending near it),
    and each fragment carries a fractional GC-correction weight. Where no donor
    had coverage, or where the two terms cancel, the true value is zero -- but
    it computes as ~1e-17 rather than exactly 0.0, so a max-equals-min test
    never fires and the residue becomes a divisor.

    Measured in the shipped models: 4.6% of positive sigmas in xs1.all_unique,
    55.4% in xs2.duplex. On a real XS2 plasma sample that produced 728,007
    `wps_nuc_z` values above 100 and 354,260 above 1e6, peaking at 6.1e18.
    """
    from krewlyzer import _core

    rng = np.random.default_rng(0)
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        paths = []
        for i in range(21):
            # Numerically zero, but not identically so -- the shape residue
            # takes after cancellation in a GC-weighted sum.
            noise = (rng.standard_normal(200) * 1e-17).astype(np.float32)
            path = root / f"s{i}.WPS.parquet"
            pq.write_table(
                pa.Table.from_pandas(
                    pd.DataFrame(
                        {
                            "region_id": ["TSS|PROBE|1"],
                            "wps_nuc": [noise.tolist()],
                            "wps_tf": [noise.tolist()],
                        }
                    ),
                    schema=WPS_SCHEMA,
                ),
                path,
            )
            paths.append(str(path))
        result = _core.pon_builder.compute_wps_baseline(paths)

    sigma = np.asarray(result["TSS|PROBE|1"]["wps_nuc_std"], dtype=float)
    usable = sigma[np.isfinite(sigma) & (sigma > 0)]
    if usable.size:
        worst = usable.min()
        return (
            False,
            f"{usable.size}/200 positions kept a residue sigma (smallest "
            f"{worst:.2e}); a real value of 0.1 there scores z = {0.1 / worst:.1e}",
        )
    return True, "donors that are numerically zero give NaN"


def probe_entropy_zscore() -> tuple[bool, str]:
    """`region_entropy`: an unmeasurable sigma must give NaN, not 0.0.

    A z-score of zero says "exactly at the healthy baseline" -- the most
    confident statement the column can make, from a comparison that could not
    be made.
    """
    from krewlyzer import _core

    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        raw = root / "s.TFBS.tsv"
        pd.DataFrame({"label": ["PROBE"], "entropy": [0.85]}).to_csv(
            raw, sep="\t", index=False
        )
        pon = root / "probe.pon.parquet"
        pd.concat(
            [
                pd.DataFrame([{"table": "metadata", "schema_version": "1.0"}]),
                pd.DataFrame(
                    {
                        "table": "tfbs_baseline",
                        "label": ["PROBE"],
                        "entropy_mean": [0.71],
                        "entropy_std": [0.0],
                    }
                ),
            ],
            ignore_index=True,
        ).to_parquet(pon)

        out = root / "s.TFBS.z.tsv"
        _core.region_entropy.apply_pon_zscore(
            str(raw), str(pon), str(out), "tfbs_baseline"
        )
        if not out.exists():
            return False, "apply_pon_zscore wrote nothing"
        z = pd.read_csv(out, sep="\t")["z_score"].iloc[0]

    if not np.isnan(z):
        return False, f"unmeasurable sigma scored z = {z}, expected NaN"
    return True, "unmeasurable sigma gives no z-score"


def probe_fsd_accepts_any_format() -> tuple[bool, str]:
    """`_compute_fsd_baseline` must read parquet, not silently skip it.

    The Rust reader takes plain TSV; a run-all directory has none. Handing it
    parquet used to yield zero arms.
    """
    from krewlyzer.pon.build import _compute_fsd_baseline

    bins = [f"{s}-{s + 4}" for s in range(65, 105, 5)]
    with tempfile.TemporaryDirectory() as directory:
        paths = []
        for i in range(3):
            frame = pd.DataFrame(
                [
                    {
                        "arm": arm,
                        **{b: float((j + 1) * (i + 1)) for j, b in enumerate(bins)},
                    }
                    for arm in ("1p", "1q")
                ]
            )
            path = Path(directory) / f"s{i}.FSD.parquet"
            frame.to_parquet(path)
            paths.append(str(path))
        baseline = _compute_fsd_baseline([], paths)

    if not baseline or len(baseline.arms) != 2:
        return False, "parquet FSD tables produced no baseline"
    return True, "FSD reads parquet as well as TSV"


_EXTRACT_WITH_A_MISSING_BLACKLIST = """
import sys
from pathlib import Path
from krewlyzer.core.sample_processor import extract_sample
bam, reference, missing = map(Path, sys.argv[1:])
try:
    extract_sample(bam, reference, exclude_regions=missing, write_bed=False)
except ValueError as exc:
    sys.exit(0 if missing.name in str(exc) else f"refused, not for the blacklist: {exc}")
sys.exit("a missing blacklist was run as none")
"""


def probe_extraction_refuses_a_missing_blacklist() -> tuple[bool, str]:
    """`extract_sample` must refuse a blacklist path that is not there.

    It used to treat one as no blacklist: every blacklisted fragment kept, the
    record saying none applied, exit 0. build-pon reaches it without the CLI's
    resolver, so this is the only check on that path. The input and reference
    only need to exist: the refusal comes before either is read. Run in a child
    process, because an install without the fix goes on to hand the empty input
    to the extractor, which crashes rather than raising.
    """
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        bam, reference = root / "probe.bam", root / "probe.fa"
        bam.touch()
        reference.touch()
        missing = root / "no_such_blacklist.bed"
        child = subprocess.run(
            [sys.executable, "-c", _EXTRACT_WITH_A_MISSING_BLACKLIST]
            + [str(bam), str(reference), str(missing)],
            capture_output=True,
            text=True,
            timeout=300,
        )
    if child.returncode == 0:
        return True, "a blacklist that is not there is an error"
    if child.returncode < 0:
        return False, (
            f"went on to extract (killed by signal {-child.returncode}): a missing "
            "blacklist is still run as none"
        )
    lines = child.stderr.strip().splitlines()
    return False, lines[-1] if lines else f"exit {child.returncode}"


def probe_build_pon_resolves_a_blacklist() -> tuple[bool, str]:
    """`build-pon` must resolve a blacklist for its donors, as run-all does.

    It never set one: every PON was fitted on donors with blacklisted fragments
    kept, while run-all drops them from every sample it scores. Asked for one
    that is not there, a build with the fix stops before reading any donor.
    """
    from typer.testing import CliRunner

    from krewlyzer.cli import app

    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        listing, reference = root / "samples.txt", root / "probe.fa"
        listing.write_text(f"{root / 'probe.bam'}\n")
        reference.touch()
        missing = root / "no_such_blacklist.bed"
        result = CliRunner().invoke(
            app,
            [
                "build-pon",
                str(listing),
                "--assay",
                "xs1",
                "-r",
                str(reference),
                "-o",
                str(root / "probe.pon.parquet"),
                "--skip-target-regions",
                "--exclude-regions",
                str(missing),
            ],
        )
    said = "".join(result.output.split())
    if result.exit_code == 1 and missing.name in said:
        return True, "a blacklist is resolved for the donors, by run-all's rule"
    if result.exit_code == 2:
        return False, "no --exclude-regions: donors are extracted with no blacklist"
    return False, f"exit {result.exit_code} without refusing the missing blacklist"


PROBES = (
    ("vector sigma (element_wise_std)", probe_vector_sigma),
    ("near-zero vector sigma (element_wise_std)", probe_near_zero_vector_sigma),
    ("entropy z-score (region_entropy.rs)", probe_entropy_zscore),
    ("FSD format normalisation", probe_fsd_accepts_any_format),
    (
        "blacklist refused when missing (extract_sample)",
        probe_extraction_refuses_a_missing_blacklist,
    ),
    ("blacklist applied to donors (build-pon)", probe_build_pon_resolves_a_blacklist),
)


def main() -> int:
    try:
        import krewlyzer

        print(
            f"krewlyzer {getattr(krewlyzer, '__version__', '?')} "
            f"from {Path(krewlyzer.__file__).parent}"
        )
    except Exception as exc:  # pragma: no cover - import failure is the answer
        print(f"FATAL: cannot import krewlyzer: {exc}")
        return 3

    failed = []
    for name, probe in PROBES:
        try:
            ok, detail = probe()
        except Exception as exc:
            ok, detail = False, f"{type(exc).__name__}: {exc}"
        print(f"  [{'ok  ' if ok else 'FAIL'}] {name}: {detail}")
        if not ok:
            failed.append(name)

    if failed:
        print(f"\n{len(failed)} probe(s) failed. This install predates the PON")
        print("fixes, most likely because the compiled extension was not rebuilt.")
        print("A `git pull` does not rebuild it:\n")
        print(REMEDY)
        return 1

    print("\nAll probes pass -- safe to build a PON with this install.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

"""A region BED that cannot be read to the end is an error naming it, not a shorter region set.

Extract's target and blacklist loader, and region entropy's target loader, skipped a BED they could
not open and stopped at the first line they could not read, keeping the regions before it. A
truncated target BED therefore put on-target fragments off-target (and an unopenable one switched
panel mode off); a truncated blacklist left in fragments it should remove. Neither said so.

The Rust tests (`cargo test --lib -- load_regions target_tests`) cover each kind of damage; these
check that the error reaches Python with the file's name in it. Region entropy's GC factor tables
too, named without their folders, which are named for the sample.
"""

import gzip
import re

import pytest

from krewlyzer import _core

from .synth import make_sample

pytestmark = [pytest.mark.invariant, pytest.mark.rust]


def _truncated_copy(bed, path):
    """`bed` repeated, gzip-compressed, then cut to half its bytes: the lines before the cut
    decompress, the rest are gone."""
    blob = gzip.compress(bed.read_bytes() * 200)  # long enough to cut mid-stream
    path.write_bytes(blob[: len(blob) // 2])
    return path


def _extract(sample, targets=None, exclude=None):
    return _core.extract_motif.process_bam_parallel(
        str(sample.bam),
        str(sample.reference),
        20,
        65,
        1000,
        4,
        1,
        None,
        None,
        str(exclude) if exclude else None,
        str(targets) if targets else None,
        True,
        True,
        True,
    )


@pytest.mark.parametrize("role", ["targets", "exclude"])
def test_extract_refuses_a_truncated_region_bed(tmp_path, role):
    sample = make_sample(tmp_path / "s")
    bed = _truncated_copy(sample.assets.targets, tmp_path / f"{role}.bed.gz")
    with pytest.raises(OSError, match=re.escape(bed.name)):
        _extract(sample, **{role: bed})


@pytest.mark.parametrize("role", ["target_regions", "exclude_regions"])
def test_extract_sample_refuses_a_truncated_region_bed(tmp_path, role):
    """Through `extract_sample`, which extract, motif, run-all and build-pon call: it re-raises
    the engine's error as a RuntimeError, and the file's name must survive that."""
    from krewlyzer.core.sample_processor import extract_sample

    sample = make_sample(tmp_path / "s")
    bed = _truncated_copy(sample.assets.targets, tmp_path / f"{role}.bed.gz")
    with pytest.raises(RuntimeError, match=re.escape(bed.name)):
        extract_sample(
            sample.bam, sample.reference, threads=1, write_bed=False, **{role: bed}
        )


@pytest.mark.parametrize("role", ["targets", "exclude"])
def test_extract_refuses_a_region_bed_it_cannot_open(tmp_path, role):
    sample = make_sample(tmp_path / "s")
    bed = tmp_path / f"missing-{role}.bed.gz"
    with pytest.raises(OSError, match=re.escape(bed.name)):
        _extract(sample, **{role: bed})


def _region_entropy(
    tmp_path, sample, regions, targets, off_target=None, on_target=None
):
    fragments = tmp_path / "fragments.bed.gz"
    _core.extract_motif.process_bam_parallel(
        str(sample.bam),
        str(sample.reference),
        20,
        65,
        1000,
        4,
        1,
        str(fragments),
        None,
        None,
        None,
        True,
        True,
        True,
    )
    return _core.region_entropy.run_region_entropy(
        str(fragments),
        str(regions),
        str(tmp_path / "out.TFBS.tsv"),
        str(off_target) if off_target else None,
        str(on_target) if on_target else None,
        str(targets) if targets else None,
        True,
    )


def test_region_entropy_refuses_a_truncated_target_bed(tmp_path):
    sample = make_sample(tmp_path / "s")
    targets = _truncated_copy(sample.assets.targets, tmp_path / "targets.bed.gz")
    with pytest.raises(RuntimeError, match=re.escape(targets.name)):
        _region_entropy(tmp_path, sample, sample.assets.regions, targets)


def test_region_entropy_refuses_a_target_bed_it_cannot_open(tmp_path):
    sample = make_sample(tmp_path / "s")
    targets = tmp_path / "missing-targets.bed.gz"
    with pytest.raises(RuntimeError, match=re.escape(targets.name)):
        _region_entropy(tmp_path, sample, sample.assets.regions, targets)


def test_region_entropy_names_a_truncated_region_bed(tmp_path):
    """The TFBS/ATAC region BED already raised on a read error, but without its name."""
    sample = make_sample(tmp_path / "s")
    regions = _truncated_copy(sample.assets.regions, tmp_path / "regions.bed.gz")
    with pytest.raises(RuntimeError, match=re.escape(regions.name)):
        _region_entropy(tmp_path, sample, regions, None)


@pytest.mark.parametrize("role", ["off_target", "on_target"])
def test_region_entropy_names_a_factor_table_it_cannot_load_by_its_name_alone(
    tmp_path, role
):
    """Its error gave the table's full path."""
    sample = make_sample(tmp_path / "s")
    table = tmp_path / "tables" / "s.correction_factors.tsv.gz"
    table.parent.mkdir()
    table.write_bytes(b"")
    with pytest.raises(ValueError) as raised:
        _region_entropy(tmp_path, sample, sample.assets.regions, None, **{role: table})
    message = str(raised.value)
    assert re.search(rf"(?<!/){re.escape(table.name)} is empty", message), message
    assert str(table.parent) not in message, message

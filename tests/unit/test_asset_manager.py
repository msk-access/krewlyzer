"""
Unit tests for AssetManager assay-aware methods.

Tests the new panel-specific asset resolution methods.

NOTE: These tests require bundled data files which are NOT included in PyPI installs.
They will be skipped in CI. Run locally with: git clone + pip install -e .
"""

import pytest

from krewlyzer.assets import AssetManager
from conftest import own_data_dir, requires_data

# =============================================================================
# Assay-aware asset resolution tests
# =============================================================================


@requires_data
class TestAssetManagerAssayMethods:
    """Tests for assay-aware asset resolution."""

    @pytest.fixture
    def manager(self):
        """Create an AssetManager for GRCh37."""
        return AssetManager("hg19")

    def test_list_available_assays(self, manager):
        """List available assays."""
        assays = manager.list_available_assays()
        assert "xs1" in assays
        assert "xs2" in assays

    def test_get_gene_bed_xs1(self, manager):
        """Get xs1 gene BED."""
        path = manager.get_gene_bed("xs1")
        assert path.exists()
        assert "xs1" in str(path)
        assert path.suffix == ".gz"

    def test_get_gene_bed_xs2(self, manager):
        """Get xs2 gene BED."""
        path = manager.get_gene_bed("xs2")
        assert path.exists()
        assert "xs2" in str(path)

    @pytest.mark.parametrize(
        "find", ["get_gene_bed", "get_target_bed", "get_pon", "gc_mask", "gc_expected"]
    )
    def test_an_assays_files_are_found_however_it_is_written(self, manager, find):
        """`--assay XS1` found no list of captured repeats, and ran on without it."""
        path = getattr(manager, find)("xs1")
        assert path is not None
        assert getattr(manager, find)("XS1") == path

    def test_get_gene_bed_unknown_raises(self, manager):
        """Unknown assay raises FileNotFoundError."""
        with pytest.raises(FileNotFoundError):
            manager.get_gene_bed("unknown")

    def test_get_target_bed_xs1(self, manager):
        """Get xs1 target BED."""
        path = manager.get_target_bed("xs1")
        assert path.exists()
        assert "xs1" in str(path)

    def test_get_target_bed_xs2(self, manager):
        """Get xs2 target BED."""
        path = manager.get_target_bed("xs2")
        assert path.exists()

    def test_get_pon_xs1(self, manager):
        """Get xs1 PON (may be legacy naming)."""
        try:
            path = manager.get_pon("xs1")
            assert path.exists()
        except FileNotFoundError:
            pytest.skip("PON for xs1 not bundled")

    def test_get_pon_xs2(self, manager):
        """Get xs2 PON (may be legacy naming)."""
        try:
            path = manager.get_pon("xs2")
            assert path.exists()
        except FileNotFoundError:
            pytest.skip("PON for xs2 not bundled")


@pytest.mark.parametrize("broken", ["gene_bed", "target_bed"])
def test_validate_refuses_a_malformed_bundled_assay_file(tmp_path, monkeypatch, broken):
    """`krewlyzer validate --genome --assay` recorded a bundled gene or targets file that failed
    its check as not available, so a malformed one passed."""
    import gzip

    files = {
        "gene_bed": tmp_path / "genes" / "GRCh37" / "xs2.genes.bed.gz",
        "target_bed": tmp_path / "targets" / "GRCh37" / "xs2.targets.bed.gz",
    }
    for name, path in files.items():
        path.parent.mkdir(parents=True)
        body = b"chr1\t100\n" if name == broken else b"chr1\t100\t200\tTP53\n"
        path.write_bytes(gzip.compress(body))
    monkeypatch.setenv("KREWLYZER_DATA_DIR", str(own_data_dir(tmp_path)))

    with pytest.raises(
        ValueError, match=f"Bundled asset '{broken}_xs2' has invalid format"
    ):
        AssetManager("hg19").validate(assay="xs2")

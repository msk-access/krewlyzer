# Developer Guide

This guide covers the Krewlyzer codebase architecture for contributors.

## Repository Structure

```
krewlyzer/
├── src/krewlyzer/          # Python package
│   ├── cli.py              # Typer CLI entry point
│   ├── wrapper.py          # run-all orchestration
│   ├── assets.py           # AssetManager for bundled data
│   ├── extract.py          # BAM → BED extraction
│   ├── fsc.py              # Fragment size coverage
│   ├── fsd.py              # Fragment size distribution
│   ├── fsr.py              # Fragment size ratio
│   ├── wps.py              # Windowed protection score
│   ├── ocf.py              # Orientation-aware fragmentation
│   ├── motif.py            # End motif analysis
│   ├── mfsd.py             # Mutant fragment size distribution
│   ├── region_entropy.py   # TFBS/ATAC region entropy
│   ├── region_mds.py       # Per-gene MDS
│   ├── uxm.py              # Fragment-level methylation
│   ├── build_gc_reference.py # GC reference generation
│   ├── core/               # Shared processors
│   │   ├── asset_resolution.py  # Target/PON resolution logic
│   │   ├── asset_validation.py  # Asset validation checks
│   │   ├── bam_utils.py         # BAM utilities
│   │   ├── feature_serializer.py # JSON output
│   │   ├── fsc_processor.py     # FSC post-processing
│   │   ├── fsd_processor.py     # FSD post-processing
│   │   ├── fsr_processor.py     # FSR post-processing
│   │   ├── gc_assets.py         # GC resolution helper
│   │   ├── gene_bed.py          # Gene BED parsing
│   │   ├── logging.py           # Startup banner and logging
│   │   ├── motif_processor.py   # Motif post-processing
│   │   ├── ocf_processor.py     # OCF post-processing
│   │   ├── pon_integration.py   # PON post-processing
│   │   ├── region_entropy_processor.py # TFBS/ATAC processor
│   │   ├── sample_processor.py  # Per-sample orchestration
│   │   ├── unified_processor.py # Unified pipeline Python layer
│   │   ├── wps_processor.py     # WPS post-processing
│   │   └── utils.py, resource_utils.py
│   ├── pon/                # PON model code
│   │   ├── model.py        # PonModel dataclass
│   │   └── build.py        # PON building logic
│   └── data/               # Bundled assets (Git LFS)
├── rust/                   # Rust backend
│   ├── Cargo.toml
│   └── src/
│       ├── lib.rs          # PyO3 module exports
│       ├── pipeline.rs     # Unified pipeline entry
│       ├── engine.rs       # Core engine utilities
│       ├── bed.rs          # BGZF/gzip BED reader
│       ├── filters.rs      # Which reads extraction uses
│       └── (feature modules: see table below)
├── tests/                  # Test suite (244 tests, 4 skipped)
├── docs/                   # MkDocs documentation
└── nextflow/               # Nextflow pipeline
    ├── main.nf
    ├── nextflow.config
    ├── modules/local/       # Per-tool NF modules
    └── subworkflows/local/  # Subworkflows
```

---

## Rust Backend Architecture

### Module Structure

```
lib.rs
├── extract_motif     # BAM extraction module
├── gc                # GC correction module  
├── run_unified_pipeline  # Main pipeline function
└── configure_threads # Thread pool setup
```

### Key Rust Modules

| Module | Purpose |
|--------|---------||
| `lib.rs` | PyO3 module exports and thread config |
| `pipeline.rs` | Unified pipeline coordination |
| `engine.rs` | Core engine utilities |
| `bed.rs` | BGZF/gzip BED reader |
| `inputs.rs` | The one way to open a BAM or reference FASTA: refuses one htslib cannot read |
| `fragment.rs` | One fragment, joined from both its reads, and where a read places it: the span rule, and the 3 bases Marianas trims, which extraction, region MDS and mFSD share |
| `intervals.rs` | The one overlap rule, a sorted search, for the targets and the blacklist |
| `region_file.rs` | The one reader of a targets file and a blacklist, and what one read of it gave: path, bytes and intervals |
| `targets.rs` | `Targets`: the one on-target check every route uses, and a digest of the intervals |
| `blacklist.rs` | `Blacklist`: the regions a run leaves out, and the digest of the file |
| `extract_motif.rs` | BAM parsing, fragment + motif extraction from `fragment.rs`'s records |
| `motif_utils.rs` | Shared 4-mer encoding, MDS, GC utils |
| `fsc.rs` | Fragment size coverage + gene aggregation |
| `fsd.rs` | Per-arm size distribution + PON log-ratio |
| `wps.rs` | Dual-stream WPS, FFT, smoothing |
| `ocf.rs` | Orientation-aware fragmentation + PON z-score |
| `mfsd.rs` | Mutant fragment size distribution |
| `region_entropy.rs` | TFBS/ATAC entropy + PON z-score |
| `region_mds.rs` | Per-gene MDS at exon boundaries |
| `uxm.rs` | Fragment-level methylation (UXM) |
| `gc_reference.rs` | The regions a GC model is fitted against, and the windows expected there |
| `gc_model.rs` | The GC model by exact length and GC count: the fit and its file |
| `gc_models.rs` | A run's GC models, and the one lookup every feature weights a fragment with |
| `pon_builder.rs` | PON model construction |
| `filters.rs` | Which reads extraction uses |


### Unified Pipeline

All feature computation goes through `run_unified_pipeline`:

```rust
pub fn run_unified_pipeline(
    _py: Python,
    bed_path: PathBuf,
    // GC correction: the models extraction fitted beside the BED (None = uncorrected)
    gc_model: Option<PathBuf>, gc_model_ontarget: Option<PathBuf>,
    // FSC
    fsc_bins: Option<PathBuf>, fsc_output: Option<PathBuf>,
    // WPS Foreground (TSS/CTCF anchors)
    wps_regions: Option<PathBuf>, wps_output: Option<PathBuf>, wps_panel_output: Option<PathBuf>,
    // WPS Background (Alu stacking)
    wps_background_regions: Option<PathBuf>, wps_background_output: Option<PathBuf>,
    wps_empty: bool,
    // FSD
    fsd_arms: Option<PathBuf>, fsd_output: Option<PathBuf>,
    // OCF
    ocf_regions: Option<PathBuf>, ocf_output: Option<PathBuf>,
    // Target regions for on/off-target split (panel mode)
    targets: Option<Py<Targets>>,
    // Output format: "tsv", "parquet", or "both"
    output_format: &str,
    // Gzip-compress TSV outputs
    compress: bool,
    silent: bool,
) -> PyResult<()>
```

### Adding a New Feature

1. **Create Rust module** (`rust/src/new_feature.rs`)
2. **Add to lib.rs** module exports
3. **Create Python wrapper** (`src/krewlyzer/new_feature.py`)
4. **Add to CLI** in `cli.py`
5. **Integrate with run_unified_pipeline** if applicable
6. **Add to FeatureSerializer** for JSON output
7. **Write tests** in `tests/unit/` and `tests/integration/`

---

## Python Architecture

### Tool Pattern

All standalone tools follow this pattern:

```python
def tool_name(
    input: Path = typer.Option(...),
    output: Path = typer.Option(...),
    # ... options
):
    # 1. Initialize AssetManager
    assets = AssetManager(genome)
    
    # 2. Run the unified pipeline through run_features, as run-all does. It finds the GC
    #    models extraction wrote beside the BED (core.gc_assets.resolve_gc_models), or runs
    #    uncorrected and says why: no feature step fits one.
    from .core.unified_processor import run_features
    outputs = run_features(input, output, sample_name, enable_<feature>=True, ...)
    
    # 3. Post-process (Python)
    from .core.tool_processor import process_tool
    process_tool(output_file, ...)
```

### AssetManager

Centralizes access to bundled data:

```python
assets = AssetManager("hg19")

# Properties
assets.not_unique        # Places no read can be placed in
assets.bins_100kb        # Default bins
assets.wps_anchors       # WPS anchors BED

# Assay-aware methods
assets.get_gene_bed("xs2")     # Panel gene BED
assets.get_pon("xs2")          # Bundled PON
```

### FeatureSerializer

Collects all features into unified JSON:

```python
serializer = FeatureSerializer(sample_id, version="X.Y.Z")
serializer.add_fsc(fsc_df)
serializer.add_fsc_e1(fsc_e1_df)
serializer.add_wps(wps_df)
serializer.add_motif(edm_df, bpm_df, mds, mds_z)
serializer.add_ocf(ocf_df)
serializer.add_mfsd(mfsd_df)
serializer.add_uxm(uxm_df)
serializer.add_qc("total_fragments", 1234567)
serializer.save(output_dir)

# Or load from existing outputs
serializer = FeatureSerializer.from_outputs(
    sample_id=sample_id,
    output_dir=output_dir,
    version="X.Y.Z"
)
```

---

## Testing

Krewlyzer has **244 tests** (4 skipped) across unit, integration, and e2e categories.

**→ [Testing Guide](testing-guide.md)** for complete documentation including:
- Feature → test file mapping
- Fixture reference
- Test writing examples

### Quick Commands

```bash
# All tests
pytest tests/

# Fast unit tests only
pytest tests/unit/

# Specific feature
pytest tests/unit/test_fsc.py

# With coverage
pytest tests/ --cov=krewlyzer --cov-report=html
```

!!! tip
    **Modifying a feature?** Check the [Feature → Test Map](testing-guide.md#feature--test-map) to find which test file to update.

---

## Rust Development

### Building

!!! warning "Always build from **project root**, not `rust/`"
    Running `maturin develop` from `rust/` builds a `krewlyzer_core` wheel that
    does NOT update the `.so` at `src/krewlyzer/_core.cpython-*.so`.
    Running from the project root builds the `krewlyzer` wheel which correctly
    installs the extension module.

```bash
# Debug build (fast compile, slow run)
maturin develop

# Release build (slow compile, fast run)
maturin develop --release

# Verify the installed build timestamp
python -c "import krewlyzer._core as c; import os, datetime; print(datetime.datetime.fromtimestamp(os.path.getmtime(c.__file__)))"
```

### Testing Rust

```bash
# Run Rust tests (currently minimal)
cargo test

# Check before committing
cargo clippy -- -D warnings
cargo fmt --check
```

### Debugging

```bash
# Enable verbose logging
RUST_LOG=debug krewlyzer run-all -i sample.bam ...

# Or in Python
python -c "
import logging
logging.basicConfig(level=logging.DEBUG)
from krewlyzer import _core
# ... your test code
"
```

---

## Code Style

### Python

- Use `typer` for CLIs
- Use `rich` for logging/progress
- Type hints for all public functions
- Docstrings (Google style)

### Rust

- Run `cargo fmt` before committing
- Address `cargo clippy` warnings
- Use `anyhow::Result` for error handling
- Log with `log::info!`, `log::debug!`

---

## Known Gotchas

### `Path.with_suffix()` and Compound Extensions

!!! danger "NEVER use `Path.with_suffix()` on paths with compound dot-separated names"

Krewlyzer output files use compound names like `sample.MDS.exon`, `sample.EndMotif.ontarget`,
`sample.FSC.regions.e1only`. Python's `Path.with_suffix()` replaces only the **last** dot-segment,
which silently corrupts these paths:

| Expression | Expected | Actual |
|---|---|---|
| `Path("P-XXX.MDS.exon").with_suffix(".tsv")` | `P-XXX.MDS.exon.tsv` | `P-XXX.MDS.tsv` ❌ |
| `Path("P-XXX.MDS.ontarget").with_suffix(".tsv")` | `P-XXX.MDS.ontarget.tsv` | `P-XXX.MDS.tsv` ❌ |
| `Path("P-XXX.EndMotif").with_suffix(".tsv")` | `P-XXX.EndMotif.tsv` | `P-XXX.tsv` ❌ |

**Safe pattern — always use string concatenation:**

```python
# ✅ CORRECT: preserves all dot-segments
output_path = base.parent / (base.name + ".tsv")

# ❌ WRONG: replaces last dot-segment
output_path = base.with_suffix(".tsv")
```

**Compound names in krewlyzer** (all vulnerable to `with_suffix()`):
`MDS.exon`, `MDS.gene`, `MDS.ontarget`, `EndMotif`, `EndMotif.ontarget`,
`BreakPointMotif`, `EndMotif1mer`, `FSC.gene`, `FSC.regions`,
`FSC.regions.e1only`, `OCF.sync`, `TFBS.sync`, `ATAC.sync`.

This gotcha caused a silent data loss bug in v0.8.0 where `MDS.exon.tsv` and
`MDS.gene.tsv` were never generated. Test coverage: `tests/unit/test_compound_extension.py`.

---

### PyO3 + Rayon: Always Release the GIL Before `par_iter`

When calling Rayon `par_iter()` from a `#[pyfunction]`, the GIL must be
released first. Otherwise, `pyo3-log` (our global logger) tries to acquire
the GIL from worker threads while the main thread holds it — **deadlock**.

```rust
// ✅ CORRECT: release GIL before parallel work
fn my_function(py: Python, ...) -> PyResult<...> {
    let results = py.allow_threads(|| {
        items.par_iter().map(|item| {
            info!("Processing {}", item);  // safe — GIL is released
            process(item)
        }).collect()
    });
    Ok(results)
}

// ❌ WRONG: GIL held during par_iter
fn my_function(...) -> PyResult<...> {
    let results = items.par_iter().map(|item| {
        info!("Log from worker");  // DEADLOCK — pyo3-log needs GIL
        process(item)
    }).collect();
    Ok(results)
}
```

**Affected modules** (all patched in v0.8.3):
`mfsd.rs`, `uxm.rs`, `extract_motif.rs`, `region_mds.rs`.

**Rule**: Any `#[pyfunction]` using `rayon::par_iter()` MUST accept `py: Python`
and wrap the parallel block in `py.allow_threads(|| { ... })`.

This gotcha caused 16-hour wall-time hangs on the IRIS HPC cluster in v0.8.2.

---

### `_core.pyi` — Rust Extension Stub Maintenance

`src/krewlyzer/_core.pyi` is a **type stub** for the compiled Rust/PyO3 extension
(`krewlyzer._core`). It tells mypy what functions and submodules exist without
inspecting the binary `.so` — following the same pattern as
[py-gbcms `_rs.pyi`](https://github.com/msk-access/py-gbcms/blob/main/src/gbcms/_rs.pyi).

**Update this file whenever you:**

- Add a new `#[pyfunction]` to any `rust/src/*.rs` file
- Add a new sub-PyModule registered in `rust/src/lib.rs`
- Change the signature (parameters or return type) of an existing exported function

```bash
# After updating rust/src/*.rs, update the stub and verify:
python -m mypy src/krewlyzer/ --ignore-missing-imports --no-error-summary
# Must exit 0 with no output. Commit .rs and .pyi changes together.
```

!!! warning "Stub drift causes CI failures"
    If `_core.pyi` is out of sync, mypy will report `attr-defined` errors in
    Python files that call the Rust functions, even if the code runs correctly at runtime.

---

## Contributing Checklist

- [ ] Code follows existing patterns
- [ ] Added/updated tests
- [ ] Updated documentation
- [ ] Ran `pytest tests/` — 357 pass, 4 skipped
- [ ] If Rust functions changed: updated `src/krewlyzer/_core.pyi` stub
- [ ] Ran Python lint (matches CI lint job):
    ```bash
    ruff check src/krewlyzer/
    black --check src/krewlyzer/
    python -m mypy src/krewlyzer/
    python scripts/check_output_format.py
    ```
- [ ] Ran Rust lint:
    ```bash
    cargo fmt && cargo clippy -- -D warnings
    ```
- [ ] Updated CHANGELOG.md

See [CONTRIBUTING.md](contributing.md) for full guidelines.

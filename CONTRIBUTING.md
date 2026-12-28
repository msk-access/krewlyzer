# Contributing to Krewlyzer

Thank you for your interest in contributing to Krewlyzer! This guide will help you get started.

## Development Setup

### Prerequisites

- Python 3.10+
- Rust toolchain ([rustup](https://rustup.rs/))
- C compiler (clang recommended)
- [uv](https://github.com/astral-sh/uv) (recommended)

### Clone and Install

```bash
git clone https://github.com/msk-access/krewlyzer.git
cd krewlyzer

# Create virtual environment
uv venv .venv
source .venv/bin/activate

# Install with dev dependencies
uv pip install -e ".[dev,test]"

# Verify installation
python -c "from krewlyzer import _core; print('Rust core:', _core.version())"
```

---

## Before your first commit: enable the guards

```bash
git config core.hooksPath .githooks
brew install gitleaks   # or see github.com/gitleaks/gitleaks
```

krewlyzer is developed against MSK-ACCESS clinical output, so a pasted path, a
debug print or a commit message can publish a patient identifier without anyone
deciding to. Once pushed it cannot be removed without rewriting history, which
is why the check sits before the push.

The hooks are tool-agnostic — they run whether a human, Claude, Cursor or Codex
drives the commit. `pre-commit` scans the staged diff and refuses stray data
artifacts; `pre-push` scans the outgoing commits **and their messages**, and
blocks direct pushes to `main`. CI repeats all of it as a backstop for anyone
who skipped the `git config` line above.

Use the `P-0000000` and `C-000000-L000` placeholders in docs and tests. Never a
real identifier, and never inside `.gitleaks.toml` itself — gitleaks skips its
own config, so only `scripts/check_phi_guard.sh` would catch it.

Write paths in docs and scripts as `/path/to/<name>`, or with a variable such as
`$USER`. `scripts/check_phi_guard.sh` fails CI on a name below a home folder or
below one of the cluster folders it lists (data, software, scratch), in any
tracked file. The hooks do not check paths, so after committing a change that
writes one, run it before you push: it reads what is staged.

To check the guard is healthy:

```bash
bash scripts/check_phi_guard.sh
```

## Code Style

### Python

We use [Ruff](https://docs.astral.sh/ruff/) for linting and formatting:

```bash
# Format
ruff format src/ tests/

# Lint
ruff check src/ tests/

# Auto-fix
ruff check --fix src/ tests/
```

### Rust

We use `cargo fmt` and `cargo clippy`:

```bash
cd rust
cargo fmt
cargo clippy
```

---

## Running Tests

### All Tests

```bash
pytest
```

### With Coverage

```bash
pytest --cov=krewlyzer --cov-report=html
open htmlcov/index.html
```

### Specific Test File

```bash
pytest tests/integration/test_fsc_cli.py -v
```

### Real Data Tests

Tests in `tests/integration/test_real_data.py` use fixtures in `tests/data/fixtures/`:

```bash
pytest tests/integration/test_real_data.py -v
```

---

## Making Changes

### Workflow

1. **Fork** the repository
2. **Create a branch**: `git checkout -b feature/my-feature`
3. **Make changes** and add tests
4. **Run tests**: `pytest`
5. **Format code**: `ruff format src/ tests/`
6. **Commit**: Use conventional commits (e.g., `feat:`, `fix:`, `docs:`)
7. **Push** and open a Pull Request

### Commit Messages

Follow [Conventional Commits](https://www.conventionalcommits.org/):

```
feat: add new FSR output column
fix: resolve GC correction edge case
docs: update WPS usage example
test: add integration test for mFSD
refactor: consolidate PON loading logic
```

---

## Rust Development

### Building the Extension

```bash
cd rust
maturin develop --release
```

### Adding a New Function

1. Create or edit a module in `rust/src/`
2. Export via PyO3 in `rust/src/lib.rs`
3. Test from Python:

```python
from krewlyzer import _core
result = _core.my_module.my_function(...)
```

### Debugging Rust

```bash
RUST_LOG=debug krewlyzer extract sample.bam -r hg19.fa -o out/
```

---

## Documentation

### Local Preview

```bash
mkdocs serve
# Open http://127.0.0.1:8000
```

### Adding a Page

1. Create `.md` file in `docs/`
2. Add to `mkdocs.yml` nav section
3. Verify build: `mkdocs build --strict`

---

## Pull Request Guidelines

- **One feature per PR** - Keep changes focused
- **Include tests** - All new features need tests
- **Update docs** - Add/update documentation as needed
- **Pass CI** - All checks must pass
- **Describe changes** - Clear PR description with context, starting with its fault list
  (`AGENTS.md`, "Testing rules")

### CI Checks

- Python linting (Ruff)
- Unit and integration tests (pytest)
- Rust build (maturin)
- Docker build
- MkDocs build

---

## Getting Help

- **Issues**: [GitHub Issues](https://github.com/msk-access/krewlyzer/issues)
- **Discussions**: [GitHub Discussions](https://github.com/msk-access/krewlyzer/discussions)

---

## License

By contributing, you agree that your contributions will be licensed under the AGPL-3.0 license.

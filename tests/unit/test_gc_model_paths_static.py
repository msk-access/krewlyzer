"""One place spells a GC model's file name, and nothing names the tables the models replaced.

Three call sites each built the name of a GC table by hand and tested whether it existed; production
wrote it in another format, so they found nothing and ran uncorrected. `gc_assets.gc_model_path`
builds the name now, from the output contract's (`GC_MODEL_TABLES`).
"""

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
#: Modules that name the file to read or describe an output, never to find a model to correct with.
DESCRIBES = {
    "src/krewlyzer/validate/contract.py",
    "src/krewlyzer/validate/meaning.py",
    "src/krewlyzer/validate/plots.py",
}
#: The LOESS factor tables, their options and their two reference files.
REPLACED = re.compile(
    r"correction[_-]factors|gc[_-]factors|factor_table|ref_genome_GC|valid_regions"
)
SHIPPED = ("src/krewlyzer", "rust/src", "nextflow", "scripts", "docs", ".agents/rules")
SUFFIXES = {".py", ".pyi", ".rs", ".nf", ".config", ".json", ".md", ".sh"}


def _lines(roots, suffixes):
    for root in roots:
        for path in sorted((ROOT / root).rglob("*")):
            if path.suffix in suffixes and path.is_file():
                name = path.relative_to(ROOT).as_posix()
                for n, line in enumerate(path.read_text().splitlines(), start=1):
                    yield name, n, line


def test_no_module_but_the_resolver_builds_a_gc_model_file_name():
    built = [
        f"{name}:{n}: {line.strip()}"
        for name, n, line in _lines(["src/krewlyzer"], {".py"})
        if name not in DESCRIBES
        and re.search(r"""\.gc_model(\.ontarget)?\.parquet["']""", line)
    ]
    assert not built, "use gc_assets.gc_model_path:\n" + "\n".join(built)


def test_nothing_shipped_names_the_tables_the_models_replaced():
    named = [
        f"{name}:{n}: {line.strip()[:120]}"
        for name, n, line in _lines(SHIPPED, SUFFIXES)
        if REPLACED.search(line) and "changelog" not in name.lower()
    ]
    assert not named, "\n".join(named)

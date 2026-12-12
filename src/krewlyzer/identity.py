"""Which code a run is: the Rust sources its extension was built from (#99).

``src/krewlyzer/_core*.so`` is built by hand and imported by whatever was built last, so after a
change under ``rust/src`` every run used the previous binary, and nothing said so.
"""

from __future__ import annotations

import hashlib
import os
from pathlib import Path


def rust_sources_sha256(crate_dir: Path) -> str:
    """The hash of the Rust sources under ``crate_dir``, as ``rust/build.rs`` computes it for the
    extension (`_core.build_info()`), so the two can be compared.

    Every regular file under ``src/``, then ``Cargo.toml`` and ``Cargo.lock`` where they exist,
    sorted by their path relative to ``crate_dir`` written with ``/``. Each feeds SHA-256 its
    path, a NUL, its length in decimal, a NUL and its bytes. Links are not followed.
    """
    files = []
    for folder, dirs, names in os.walk(crate_dir / "src"):
        files += [Path(folder) / name for name in names]
    files += [crate_dir / name for name in ("Cargo.toml", "Cargo.lock")]
    named = sorted(
        (path.relative_to(crate_dir).as_posix(), path)
        for path in files
        if path.is_file() and not path.is_symlink()
    )
    digest = hashlib.sha256()
    for relative, path in named:
        data = path.read_bytes()
        digest.update(relative.encode())
        digest.update(b"\0")
        digest.update(str(len(data)).encode())
        digest.update(b"\0")
        digest.update(data)
    return digest.hexdigest()

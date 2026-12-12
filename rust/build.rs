//! Records which Rust sources the extension is built from, for `_core.build_info()`.
//!
//! The extension is built by hand and Python imports whichever one was built last, so after a
//! change under `src/` every run used the previous binary and nothing said so (#99). The hash
//! lets a checkout compare its sources with the ones the binary holds
//! (`krewlyzer.identity.rust_sources_sha256` computes the same value). No `git` is run: a
//! commit that touches no Rust needs no rebuild, and an sdist or image has no `.git`.
//!
//! The hash covers every regular file under `src/`, then `Cargo.toml` and `Cargo.lock` where they
//! exist as regular files, sorted by their path relative to the crate written with `/`. Each
//! feeds SHA-256 its path, a NUL, its length in decimal, a NUL and its bytes. Links are not
//! followed, here or under `src/`: Python leaves them out, and a linked `Cargo.lock` hashed here
//! made every run refuse the extension as stale, rebuilt or not. A file or folder whose name
//! starts with `.` is not a source (a Mac's `.DS_Store`, an editor's swap file) and is left out.
//!
//! `KREWLYZER_BUILD_COMMIT` and `KREWLYZER_BUILD_DIRTY` are passed through as set at build time,
//! or empty: a build from a checkout leaves them to be read from git when the extension runs. The
//! commit must be the full SHA (`git rev-parse HEAD`): a PON admits donors whose commit equals its
//! own, and a short one would never equal the one a checkout reads. A build given a commit must
//! also say whether its tree had uncommitted changes, `true` or `false`: by default every such
//! build reported a clean tree, which nobody had looked at.

use sha2::{Digest, Sha256};
use std::env;
use std::fs;
use std::path::{Path, PathBuf};

/// The environment values `build_info` reports, as the build was given them.
const PASSED_THROUGH: [&str; 2] = ["KREWLYZER_BUILD_COMMIT", "KREWLYZER_BUILD_DIRTY"];

/// Every regular file under `dir`, recursively, not following links, and not hidden.
fn regular_files(dir: &Path, found: &mut Vec<PathBuf>) {
    let entries = fs::read_dir(dir).unwrap_or_else(|e| panic!("cannot list {}: {e}", dir.display()));
    for entry in entries {
        let entry = entry.unwrap_or_else(|e| panic!("cannot list {}: {e}", dir.display()));
        if entry.file_name().to_string_lossy().starts_with('.') {
            continue;
        }
        let kind = entry
            .file_type()
            .unwrap_or_else(|e| panic!("cannot stat {}: {e}", entry.path().display()));
        if kind.is_dir() {
            regular_files(&entry.path(), found);
        } else if kind.is_file() {
            found.push(entry.path());
        }
    }
}

fn main() {
    let crate_dir = PathBuf::from(env::var("CARGO_MANIFEST_DIR").expect("cargo sets CARGO_MANIFEST_DIR"));

    let mut files = Vec::new();
    regular_files(&crate_dir.join("src"), &mut files);
    for name in ["Cargo.toml", "Cargo.lock"] {
        let path = crate_dir.join(name);
        // Not `is_file()`, which follows a link.
        if fs::symlink_metadata(&path).is_ok_and(|meta| meta.is_file()) {
            files.push(path);
        }
    }
    let mut named: Vec<(String, PathBuf)> = files
        .into_iter()
        .map(|path| {
            let relative = path
                .strip_prefix(&crate_dir)
                .expect("found under the crate")
                .components()
                .map(|part| part.as_os_str().to_str().expect("a UTF-8 path").to_owned())
                .collect::<Vec<_>>()
                .join("/");
            (relative, path)
        })
        .collect();
    named.sort();

    let mut hasher = Sha256::new();
    for (relative, path) in &named {
        let bytes = fs::read(path).unwrap_or_else(|e| panic!("cannot read {relative}: {e}"));
        hasher.update(relative.as_bytes());
        hasher.update(b"\0");
        hasher.update(bytes.len().to_string().as_bytes());
        hasher.update(b"\0");
        hasher.update(&bytes);
    }
    let hex: String = hasher.finalize().iter().map(|b| format!("{b:02x}")).collect();
    println!("cargo:rustc-env=KREWLYZER_RUST_SOURCES_SHA256={hex}");

    for var in PASSED_THROUGH {
        println!("cargo:rerun-if-env-changed={var}");
        println!("cargo:rustc-env={var}={}", env::var(var).unwrap_or_default());
    }
    let commit = env::var("KREWLYZER_BUILD_COMMIT").unwrap_or_default();
    let full_sha = commit.len() == 40 && commit.bytes().all(|b| matches!(b, b'0'..=b'9' | b'a'..=b'f'));
    if !commit.is_empty() && !full_sha {
        panic!(
            "KREWLYZER_BUILD_COMMIT is {commit:?}, not a full commit SHA: set it to `git rev-parse HEAD`"
        );
    }
    let dirty = env::var("KREWLYZER_BUILD_DIRTY").unwrap_or_default();
    if !commit.is_empty() && dirty != "true" && dirty != "false" {
        panic!(
            "KREWLYZER_BUILD_COMMIT is set, so KREWLYZER_BUILD_DIRTY must say whether the tree it is \
             built from has uncommitted changes, `true` or `false`, not {dirty:?}. From a checkout, \
             `pip install -e .` reads both from git when it runs."
        );
    }
    for path in ["src", "Cargo.toml", "Cargo.lock"] {
        println!("cargo:rerun-if-changed={path}");
    }
}

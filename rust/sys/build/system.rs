//! Dynamically links an installed version of Mt-KaHyPar.

use std::env;
use std::fs;
use std::path::{Path, PathBuf};

use crate::{env_var, Result};

type Version = (u64, u64, u64);

pub fn link() -> Result<()> {
    if env::var("HOST") != env::var("TARGET") && env_var("MTKAHYPAR_DIR")?.is_none() {
        println!("cargo::warning=cross-compiling without MTKAHYPAR_DIR, relying on pkg-config");
    }
    match env_var("MTKAHYPAR_DIR")? {
        Some(dir) => link_from_dir(Path::new(&dir)),
        None => link_via_pkg_config(),
    }
}

/// Minimum version of the library, in addition to the default rule (same major and minor version).
///
/// Needs to be updated if a patch release changes the C interface, e.g., adds a new function.
/// It has no effect anymore once the minor version is increased, thus there is no need to reset it.
const MIN_LIBRARY_VERSION: Version = (1, 7, 1); // mt_kahypar_terminate

/// By default, the patch version of the library may be older than the crate.
/// A new major version of the library has an incompatible ABI.
fn version_range() -> (Version, Version) {
    let (major, minor, _) =
        parse_version(env!("CARGO_PKG_VERSION")).expect("invalid package version");
    let min = MIN_LIBRARY_VERSION.max((major, minor, 0));
    (min, (major + 1, 0, 0))
}

/// Also accepts versions with less than three components, such as `1.7`.
fn parse_version(text: &str) -> Option<Version> {
    let mut parts = text.trim().split('.').map(|part| part.parse::<u64>());
    let major = parts.next()?.ok()?;
    let minor = parts.next().unwrap_or(Ok(0)).ok()?;
    let patch = parts.next().unwrap_or(Ok(0)).ok()?;
    parts.next().is_none().then_some((major, minor, patch))
}

fn display((major, minor, patch): Version) -> String {
    format!("{major}.{minor}.{patch}")
}

fn link_via_pkg_config() -> Result<()> {
    // The version is checked by us, since pkg-config considers 1.8 to be smaller than 1.8.0.
    let library = pkg_config::Config::new()
        .probe("mtkahypar")
        .map_err(|error| {
            format!(
                "no installation of Mt-KaHyPar found via pkg-config. Install version >= {} \
                 or set MTKAHYPAR_DIR to the installation prefix.\n\n{error}",
                display(version_range().0)
            )
        })?;
    check_version(parse_version(&library.version), "pkg-config")?;
    for dir in &library.link_paths {
        println!("cargo::metadata=libdir={}", dir.display());
    }
    Ok(())
}

fn link_from_dir(prefix: &Path) -> Result<()> {
    let lib_dir = find_lib_dir(prefix).ok_or_else(|| {
        format!(
            "MTKAHYPAR_DIR is set to {}, but it doesn't contain the Mt-KaHyPar library",
            prefix.display()
        )
    })?;
    println!("cargo::rerun-if-changed={}", lib_dir.display());
    let pc_file = lib_dir.join("pkgconfig").join("mtkahypar.pc");
    check_version(read_version(&pc_file), &pc_file.display().to_string())?;

    println!("cargo::rustc-link-search=native={}", lib_dir.display());
    println!("cargo::rustc-link-lib=dylib=mtkahypar");
    println!("cargo::metadata=libdir={}", lib_dir.display());
    if env::var_os("CARGO_CFG_UNIX").is_some() {
        // only affects the tests of this crate, cargo does not propagate it to dependents
        println!("cargo::rustc-link-arg=-Wl,-rpath,{}", lib_dir.display());
    }
    Ok(())
}

fn find_lib_dir(prefix: &Path) -> Option<PathBuf> {
    let file_name = match env::var("CARGO_CFG_TARGET_OS").as_deref() {
        Ok("macos") => "libmtkahypar.dylib",
        Ok("windows") => "mtkahypar.lib",
        _ => "libmtkahypar.so",
    };
    let arch = env::var("CARGO_CFG_TARGET_ARCH").unwrap_or_default();
    // the last one is the multiarch directory on debian-based systems
    [
        "lib".into(),
        "lib64".into(),
        format!("lib/{arch}-linux-gnu"),
    ]
    .into_iter()
    .map(|dir: String| prefix.join(dir))
    .find(|dir| dir.join(file_name).exists())
}

fn read_version(pc_file: &Path) -> Option<Version> {
    let content = fs::read_to_string(pc_file).ok()?;
    let version = content
        .lines()
        .find_map(|line| line.strip_prefix("Version:"))?;
    parse_version(version)
}

fn check_version(version: Option<Version>, origin: &str) -> Result<()> {
    let Some(version) = version else {
        println!("cargo::warning=could not determine the version of Mt-KaHyPar via {origin}");
        return Ok(());
    };

    let (min, max) = version_range();
    if version < min || version >= max {
        return Err(format!(
            "found Mt-KaHyPar {}, but a version >= {} and < {} is required",
            display(version),
            display(min),
            display(max)
        ));
    }
    Ok(())
}

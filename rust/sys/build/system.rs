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

/// The bindings need a library that is at least as new,
/// while a new major version has an incompatible ABI.
fn version_range() -> (Version, Version) {
    let required = parse_version(env!("CARGO_PKG_VERSION")).expect("invalid package version");
    (required, (required.0 + 1, 0, 0))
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
    let (min, max) = version_range();
    let library = pkg_config::Config::new()
        .range_version(display(min).as_str()..display(max).as_str())
        .probe("mtkahypar")
        .map_err(|error| {
            format!(
                "no compatible installation of Mt-KaHyPar found via pkg-config. Install version >= {} \
                 or set MTKAHYPAR_DIR to the installation prefix.\n\n{error}",
                display(min)
            )
        })?;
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
    check_version(&lib_dir.join("pkgconfig").join("mtkahypar.pc"))?;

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

fn check_version(pc_file: &Path) -> Result<()> {
    let version = fs::read_to_string(pc_file).ok().and_then(|content| {
        let line = content
            .lines()
            .find_map(|line| line.strip_prefix("Version:"))?;
        parse_version(line)
    });
    let Some(version) = version else {
        println!(
            "cargo::warning=could not determine the version of Mt-KaHyPar from {}",
            pc_file.display()
        );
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

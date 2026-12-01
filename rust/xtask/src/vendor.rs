//! Collects the source code of Mt-KaHyPar and its dependencies, such that
//! the published crate can be built without network access.

use std::fs;
use std::io::Write;
use std::path::Path;
use std::process::Command;

use crate::{Result, repo_dir, rust_dir};

/// The parts of the repository that are necessary for configuring and building the library.
const SOURCES: [&str; 9] = [
    "CMakeLists.txt",
    "LICENSE",
    "cmake",
    "dependencies",
    "include",
    "lib/CMakeLists.txt",
    "lib/mtkahypar.cpp",
    "mt-kahypar",
    "tools",
];

/// Name and required parts of each dependency. The names must match with sys/build/source.rs
/// and the order with cmake/modules/SetupRust.cmake.
const DEPENDENCIES: [(&str, &[&str]); 5] = [
    (
        "cli11",
        &[
            "CMakeLists.txt",
            "LICENSE",
            "cmake",
            "fuzz/CMakeLists.txt",
            "include",
            "src",
            "single-include/CMakeLists.txt",
        ],
    ),
    (
        "kahypar-shared-resources",
        &["LICENSE", "kahypar-resources"],
    ),
    (
        "WHFC",
        &[
            "LICENSE",
            "algorithm",
            "datastructure",
            "definitions.h",
            "external",
            "io",
            "logger.h",
            "util",
        ],
    ),
    ("parlay", &["LICENSE", "include"]),
    (
        "tbb",
        &[
            "CMakeLists.txt",
            "LICENSE.txt",
            "README.md",
            "cmake",
            "include",
            "integration",
            "src",
            "third-party-programs.txt",
        ],
    ),
];

pub fn vendor(dependency_dirs: Vec<String>) -> Result<()> {
    if dependency_dirs.len() != DEPENDENCIES.len() {
        return Err("expected the source directories of all dependencies as arguments".into());
    }
    warn_if_uncommitted()?;

    let target = rust_dir().join("sys/vendor");
    if target.exists() {
        fs::remove_dir_all(&target)?;
    }

    let result = copy_all(&dependency_dirs, &target);
    if result.is_err() && target.exists() {
        // ensure that incomplete sources can't be published
        fs::remove_dir_all(&target)?;
    }
    result
}

/// Copies the library to the crate of the platform, together with the licenses of everything it contains.
pub fn prebuilt(args: Vec<String>) -> Result<()> {
    let [platform, library, dependency_dirs @ ..] = &args[..] else {
        return Err("expected the platform, the library and the dependencies as arguments".into());
    };
    if dependency_dirs.len() != DEPENDENCIES.len() {
        return Err("expected the source directories of all dependencies as arguments".into());
    }
    warn_if_uncommitted()?;

    let target = rust_dir().join("prebuilt").join(platform);
    let licenses = target.join("licenses");
    let lib_dir = target.join("lib");
    for dir in [&licenses, &lib_dir] {
        if dir.exists() {
            fs::remove_dir_all(dir)?;
        }
        fs::create_dir_all(dir)?;
    }

    for (dir, (name, _)) in dependency_dirs.iter().zip(DEPENDENCIES) {
        copy_licenses(Path::new(dir), name, &licenses)?;
    }
    // the header contains the license of the third-party code in WHFC
    fs::copy(
        Path::new(&dependency_dirs[2]).join("external/dynamic_bitset.hpp"),
        licenses.join("dynamic_bitset.hpp"),
    )?;
    let growt = repo_dir().join("dependencies/growt");
    copy_licenses(&growt, "growt", &licenses)?;
    copy_licenses(&growt.join("utils"), "growt-utils", &licenses)?;
    // last, such that the library only exists if everything was successful
    let library = Path::new(library);
    let name = library
        .file_name()
        .and_then(|name| name.to_str())
        .ok_or("invalid library")?;
    if platform.starts_with("windows") {
        // otherwise, the crate would exceed the size limit of crates.io
        compress(library, &lib_dir.join(format!("{name}.xz")))?;
    } else {
        fs::copy(library, lib_dir.join(name))?;
    }
    Ok(())
}

fn compress(source: &Path, target: &Path) -> Result<()> {
    let options = lzma_rust2::XzOptions::with_preset(9);
    let file = std::io::BufWriter::new(fs::File::create(target)?);
    let mut writer = lzma_rust2::XzWriter::new(file, options)?;
    std::io::copy(&mut fs::File::open(source)?, &mut writer)?;
    writer.finish()?.flush()?;
    Ok(())
}

fn copy_licenses(source: &Path, name: &str, target: &Path) -> Result<()> {
    let mut found = false;
    for file in ["LICENSE", "LICENSE.txt", "third-party-programs.txt"] {
        if source.join(file).exists() {
            let file_name = format!("{name}-{}.txt", file.trim_end_matches(".txt"));
            fs::copy(source.join(file), target.join(file_name))?;
            found = true;
        }
    }
    if !found {
        return Err(format!("no license found in {}", source.display()).into());
    }
    Ok(())
}

fn copy_all(dependency_dirs: &[String], target: &Path) -> Result<()> {
    copy_tracked(repo_dir(), &SOURCES, target)?;
    for (dir, (name, paths)) in dependency_dirs.iter().zip(DEPENDENCIES) {
        copy_tracked(Path::new(dir), paths, &target.join("external").join(name))?;
    }
    Ok(())
}

/// Publishing the crate requires --allow-dirty, i.e., this is not checked by cargo. Note that untracked
/// files are not copied, thus the result is possibly incomplete.
fn warn_if_uncommitted() -> Result<()> {
    let output = Command::new("git")
        .args(["status", "--porcelain", "--untracked-files=all", "--"])
        .args(SOURCES)
        .current_dir(repo_dir())
        .output()?;
    if !output.status.success() {
        return Err("git status failed".into());
    }
    if !output.stdout.is_empty() {
        let files = String::from_utf8_lossy(&output.stdout);
        eprintln!("WARNING: the sources contain uncommitted changes:\n{files}");
    }
    Ok(())
}

/// Only copies files that are tracked by git, i.e., no build artifacts or similar.
fn copy_tracked(source: &Path, paths: &[&str], target: &Path) -> Result<()> {
    for path in paths {
        let output = Command::new("git")
            .args(["ls-files", "-z", "--"])
            .arg(path)
            .current_dir(source)
            .output()?;
        let files = String::from_utf8(output.stdout)?;
        if !output.status.success() || files.is_empty() {
            return Err(format!("{path} not found in {}", source.display()).into());
        }
        for file in files.split_terminator('\0').filter(|file| !is_hidden(file)) {
            let destination = target.join(file);
            fs::create_dir_all(destination.parent().unwrap())?;
            fs::copy(source.join(file), destination)?;
        }
    }
    Ok(())
}

fn is_hidden(file: &str) -> bool {
    file.split('/').any(|part| part.starts_with('.'))
}

//! Collects the source code of Mt-KaHyPar and its dependencies, such that
//! the published crate can be built without network access.

use std::collections::HashMap;
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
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

/// Name and required parts of each dependency. The names are the ones used by FetchContent, which are passed by
/// cmake/modules/SetupRust.cmake. They are also used for the directories in sys/vendor/external.
const DEPENDENCIES: [(&str, &[&str]); 5] = [
    ("cli11", &["LICENSE", "include"]),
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
        "TBB",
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

struct Dependency {
    name: &'static str,
    sources: &'static [&'static str],
    dir: PathBuf,
}

/// Parses the arguments `<name>=<source directory>`, which must contain exactly the dependencies in [`DEPENDENCIES`].
fn dependencies(args: &[String]) -> Result<Vec<Dependency>> {
    let mut dirs = HashMap::new();
    for arg in args {
        let (name, dir) = arg
            .split_once('=')
            .ok_or_else(|| format!("expected <name>=<source directory>, got `{arg}`"))?;
        dirs.insert(name, dir);
    }
    let dependencies = DEPENDENCIES
        .iter()
        .map(|&(name, sources)| {
            let dir = dirs
                .remove(name)
                .ok_or_else(|| format!("the source directory of {name} is missing"))?;
            Ok(Dependency {
                name,
                sources,
                dir: PathBuf::from(dir),
            })
        })
        .collect::<Result<Vec<_>>>()?;
    if let Some(name) = dirs.keys().next() {
        return Err(format!(
            "unknown dependency {name}, add it to DEPENDENCIES in xtask/src/vendor.rs"
        )
        .into());
    }
    Ok(dependencies)
}

pub fn vendor(args: Vec<String>) -> Result<()> {
    let dependencies = dependencies(&args)?;
    warn_if_uncommitted()?;

    let target = rust_dir().join("sys/vendor");
    if target.exists() {
        fs::remove_dir_all(&target)?;
    }

    let result = copy_all(&dependencies, &target);
    if result.is_err() && target.exists() {
        // ensure that incomplete sources can't be published
        fs::remove_dir_all(&target)?;
    }
    result
}

/// Copies the library to the crate of the platform, together with the licenses of everything it contains.
pub fn prebuilt(args: Vec<String>) -> Result<()> {
    let [platform, library, args @ ..] = &args[..] else {
        return Err("expected the platform, the library and the dependencies as arguments".into());
    };
    let dependencies = dependencies(args)?;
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

    for dependency in &dependencies {
        copy_licenses(&dependency.dir, dependency.name, &licenses)?;
        if dependency.name == "WHFC" {
            // the header contains the license of the third-party code in WHFC
            fs::copy(
                dependency.dir.join("external/dynamic_bitset.hpp"),
                licenses.join("dynamic_bitset.hpp"),
            )?;
        }
    }
    let growt = repo_dir().join("dependencies/growt");
    copy_licenses(&growt, "growt", &licenses)?;
    copy_licenses(&growt.join("utils"), "growt-utils", &licenses)?;
    // last, such that the library only exists if everything was successful
    let library = Path::new(library);
    let name = library
        .file_name()
        .and_then(|name| name.to_str())
        .ok_or("invalid library")?;
    // the crate for Windows would exceed the size limit of crates.io otherwise, and it saves about 40% for the others
    compress(library, &lib_dir.join(format!("{name}.xz")))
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

fn copy_all(dependencies: &[Dependency], target: &Path) -> Result<()> {
    copy_tracked(repo_dir(), &SOURCES, target)?;
    for dependency in dependencies {
        let destination = target.join("external").join(dependency.name);
        copy_tracked(&dependency.dir, dependency.sources, &destination)?;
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

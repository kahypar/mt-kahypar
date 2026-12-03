//! Builds Mt-KaHyPar from source via cmake and links it statically.

use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use crate::{Mode, Result, env_var, link_system_libraries, required_env};

const ENV_TBB: &str = "MTKAHYPAR_SYS_TBB";
const ENV_EXTENDED: &str = "MTKAHYPAR_SYS_EXTENDED_INSTRUCTIONS";
const ENV_CMAKE_ARGS: &str = "MTKAHYPAR_SYS_CMAKE_ARGS";

/// Variables that are read by cmake itself and influence the configuration.
const CMAKE_ENV_VARS: [&str; 11] = [
    "CC",
    "CXX",
    "CFLAGS",
    "CXXFLAGS",
    "LDFLAGS",
    "CMAKE_GENERATOR",
    "CMAKE_PREFIX_PATH",
    "CMAKE_TOOLCHAIN_FILE",
    "MACOSX_DEPLOYMENT_TARGET",
    "TBB_DIR",
    "PKG_CONFIG_PATH",
];

/// The parts of the source tree which are used by the library.
const SOURCES: [&str; 6] = [
    "CMakeLists.txt",
    "cmake",
    "dependencies",
    "include",
    "lib",
    "mt-kahypar",
];

#[derive(Clone, Copy, PartialEq, Eq)]
enum Tbb {
    Static,
    Dynamic,
    System,
}

impl Tbb {
    fn select() -> Result<Tbb> {
        match env_var(ENV_TBB)?.as_deref() {
            Some("static") => Ok(Tbb::Static),
            Some("dynamic") => Ok(Tbb::Dynamic),
            Some("system") => Ok(Tbb::System),
            Some(other) => Err(format!(
                "invalid value `{other}` for {ENV_TBB}, expected `static`, `dynamic` or `system`"
            )),
            None if cfg!(feature = "tbb-system") => Ok(Tbb::System),
            None if cfg!(feature = "tbb-dynamic") => Ok(Tbb::Dynamic),
            None => Ok(Tbb::Static),
        }
    }
}

/// The variables have no effect in the other modes, which should not be silently ignored.
pub fn reject_env_vars(mode: Mode) -> Result<()> {
    for name in [ENV_TBB, ENV_EXTENDED, ENV_CMAKE_ARGS] {
        if env_var(name)?.is_some() {
            return Err(format!(
                "{name} is set, but it is only supported when building from source \
                 (the current mode is {mode:?})"
            ));
        }
    }
    Ok(())
}

pub fn build_and_link() -> Result<()> {
    if required_env("HOST")? != required_env("TARGET")? {
        return Err(
            "cross-compilation is not supported when building Mt-KaHyPar from source".into(),
        );
    }

    let source_dir = find_source_dir()?;
    let build_dir = PathBuf::from(required_env("OUT_DIR")?).join("build");
    let link_info = build_dir.join("link_info.txt");

    configure(&source_dir, &build_dir, &link_info)?;
    let mut build = Command::new("cmake");
    build.arg("--build").arg(&build_dir);
    build.args([
        "--target",
        "mtkahypar_link_libraries",
        "--config",
        "Release",
    ]);
    build.args(["--parallel", &required_env("NUM_JOBS")?]);
    execute(build)?;

    link(&link_info)
}

fn find_source_dir() -> Result<PathBuf> {
    let manifest_dir = PathBuf::from(required_env("CARGO_MANIFEST_DIR")?);
    // The repository has precedence, since in this case the vendored sources might be outdated.
    let repo_dir = manifest_dir.join("../..");
    let source_dir = if repo_dir.join("rust/Cargo.toml.in").exists() {
        repo_dir
    } else {
        // the published crate includes all sources
        manifest_dir.join("vendor")
    };
    if !source_dir.join("CMakeLists.txt").exists() {
        return Err("the source code of Mt-KaHyPar was not found".into());
    }
    for path in SOURCES {
        watch_files(&source_dir.join(path))?;
    }
    Ok(source_dir)
}

/// Dependencies that are part of the published crate do not need to be downloaded. Their directories are named like
/// the dependencies in cmake (see xtask/src/vendor.rs).
fn vendored_dependency_args(source_dir: &Path) -> Result<Vec<String>> {
    let external_dir = source_dir.join("external");
    if !external_dir.exists() {
        return Ok(Vec::new());
    }
    let error = |error| format!("could not read {}: {error}", external_dir.display());
    let mut dirs = fs::read_dir(&external_dir)
        .map_err(error)?
        .map(|entry| entry.map(|entry| entry.path()).map_err(error))
        .collect::<Result<Vec<_>>>()?;
    // otherwise, the arguments might change, which would trigger a fresh configuration
    dirs.sort();

    let mut args = vec!["-DFETCHCONTENT_FULLY_DISCONNECTED=ON".to_owned()];
    for dir in dirs {
        let name = dir.file_name().and_then(|name| name.to_str());
        let name = name.ok_or_else(|| format!("invalid directory: {}", dir.display()))?;
        let option = format!("FETCHCONTENT_SOURCE_DIR_{}", name.to_ascii_uppercase());
        args.push(format!("-D{option}={}", path_str(&dir)?));
    }
    Ok(args)
}

/// Registers all files with cargo. We don't use the directories directly, since their timestamp might
/// change even if no source file is modified (e.g., due to temporary files created by an editor).
/// Note that new files are still detected, because they must be added to a CMakeLists.txt.
fn watch_files(path: &Path) -> Result<()> {
    if path.is_dir() {
        let error = |error| format!("could not read {}: {error}", path.display());
        for entry in fs::read_dir(path).map_err(error)? {
            watch_files(&entry.map_err(error)?.path())?;
        }
    } else {
        println!("cargo::rerun-if-changed={}", path.display());
    }
    Ok(())
}

fn configure(source_dir: &Path, build_dir: &Path, link_info: &Path) -> Result<()> {
    let mut args = cmake_args()?;
    args.push(format!("-DKAHYPAR_LINK_INFO_FILE={}", path_str(link_info)?));
    args.extend(vendored_dependency_args(source_dir)?);
    // user-provided arguments come last, such that they take precedence
    if let Some(user_args) = env_var(ENV_CMAKE_ARGS)? {
        args.extend(user_args.split_whitespace().map(String::from));
    }

    // Arguments are cached by cmake. If the configuration changes, we need to start from scratch
    // since otherwise arguments that are not present anymore would still have an effect.
    let mut config = args.join("\n");
    for name in CMAKE_ENV_VARS {
        let value = env_var(name)?.unwrap_or_default();
        config.push_str(&format!("\n{name}={value}"));
    }
    let config_file = build_dir.join("rust_config.txt");
    let is_unchanged = fs::read_to_string(&config_file).is_ok_and(|old| old == config);

    let mut command = Command::new("cmake");
    if !is_unchanged {
        command.arg("--fresh");
    }
    command.arg("-S").arg(source_dir).arg("-B").arg(build_dir);
    command.args(&args);
    execute(command)?;
    fs::write(&config_file, config)
        .map_err(|error| format!("could not write {}: {error}", config_file.display()))
}

fn cmake_args() -> Result<Vec<String>> {
    let tbb = Tbb::select()?;
    let extended_instructions = match env_var(ENV_EXTENDED)? {
        Some(value) => parse_bool(ENV_EXTENDED, &value)?,
        None => true,
    };

    let define = |name: &str, value: bool| format!("-D{name}={}", if value { "ON" } else { "OFF" });
    let mut args = vec![
        // A debug build would use sanitizers, which is not compatible with the Rust build.
        "-DCMAKE_BUILD_TYPE=Release".into(),
        define("BUILD_SHARED_LIBS", false),
        define("CMAKE_POSITION_INDEPENDENT_CODE", true),
        // the library always contains all features, but this is necessary to enable growt
        define("KAHYPAR_ENABLE_GRAPH_PARTITIONING_FEATURES", true),
        define("KAHYPAR_ENABLE_STEINER_TREE_METRIC", true),
        define(
            "KAHYPAR_ENABLE_EXTENDED_INSTRUCTIONS",
            extended_instructions,
        ),
        define(
            "KAHYPAR_ENABLE_ARCH_COMPILE_OPTIMIZATIONS",
            cfg!(feature = "native"),
        ),
        define("KAHYPAR_DISABLE_HWLOC", !cfg!(feature = "hwloc")),
        define("KAHYPAR_DOWNLOAD_TBB", tbb != Tbb::System),
        define("KAHYPAR_STATIC_LINK_TBB", tbb == Tbb::Static),
        // avoids symbol clashes if the program also contains another instance of TBB
        define("KAHYPAR_MERGE_STATIC_LIBRARIES", tbb == Tbb::Static),
    ];
    if target_env() == "msvc" {
        // must be the same C runtime that is used by Rust
        let features = env::var("CARGO_CFG_TARGET_FEATURE").unwrap_or_default();
        let is_static = features.split(',').any(|feature| feature == "crt-static");
        let runtime = if is_static {
            "MultiThreaded"
        } else {
            "MultiThreadedDLL"
        };
        args.push(format!("-DCMAKE_MSVC_RUNTIME_LIBRARY={runtime}"));
    }
    Ok(args)
}

/// Links all libraries that are listed in the file (see cmake/modules/WriteLinkInfo.cmake).
fn link(link_info: &Path) -> Result<()> {
    let content = fs::read_to_string(link_info)
        .map_err(|error| format!("could not read {}: {error}", link_info.display()))?;
    let mut lib_dir = None;
    for line in content.lines().filter(|line| !line.is_empty()) {
        let [kind, file, dir] = line.split('|').collect::<Vec<_>>()[..] else {
            return Err(format!("invalid line in {}: {line}", link_info.display()));
        };
        match kind {
            "SYSTEM_LIBRARY" => println!("cargo::rustc-link-lib=dylib={file}"),
            "LINK_DIRECTORY" => add_search_path(Some(Path::new(dir))),
            "STATIC_LIBRARY" => {
                add_search_path(Path::new(file).parent());
                println!("cargo::rustc-link-lib=static={}", library_name(file)?);
            }
            _ => {
                add_search_path(Path::new(file).parent());
                // on Windows, the dll is possibly not in the same directory as the import library
                add_search_path(Some(Path::new(dir)));
                println!("cargo::rustc-link-lib=dylib={}", library_name(file)?);
                lib_dir = Some(dir);
            }
        }
    }

    if let Some(dir) = lib_dir {
        println!("cargo::metadata=libdir={dir}");
    }

    link_system_libraries()
}

fn add_search_path(dir: Option<&Path>) {
    // Default directories are skipped, since they might contain other versions of unrelated libraries.
    let is_default = |dir: &Path| {
        let dir = dir.to_string_lossy();
        let dir = dir.strip_prefix("/usr").unwrap_or(&dir);
        // including the multiarch directories of debian-based systems
        dir == "/lib" || dir == "/lib64" || dir.starts_with("/lib/") && dir.ends_with("-linux-gnu")
    };
    if let Some(dir) = dir.filter(|dir| !is_default(dir)) {
        println!("cargo::rustc-link-search=native={}", dir.display());
    }
}

/// For example, both `libtbb.so.12.11` and `tbb.lib` are mapped to `tbb`.
fn library_name(file: &str) -> Result<&str> {
    let name = Path::new(file).file_name().and_then(|name| name.to_str());
    let stem = name.and_then(|name| name.split('.').next());
    let stem = stem.ok_or_else(|| format!("invalid library file: {file}"))?;
    match target_env().as_str() {
        "msvc" => Ok(stem),
        _ => Ok(stem.strip_prefix("lib").unwrap_or(stem)),
    }
}

fn execute(mut command: Command) -> Result<()> {
    println!("running: {command:?}");
    let status = command.status().map_err(|error| {
        format!("could not execute cmake, which is required to build from source: {error}")
    })?;
    if !status.success() {
        return Err(format!(
            "building Mt-KaHyPar failed ({status}), see the output above. Note that cmake >= 3.26 \
             and a compiler with support for C++20 are required\n\ncommand: {command:?}"
        ));
    }
    Ok(())
}

fn parse_bool(name: &str, value: &str) -> Result<bool> {
    match value.to_ascii_lowercase().as_str() {
        "on" | "true" | "1" => Ok(true),
        "off" | "false" | "0" => Ok(false),
        _ => Err(format!(
            "invalid value `{value}` for {name}, expected `ON` or `OFF`"
        )),
    }
}

fn path_str(path: &Path) -> Result<&str> {
    path.to_str()
        .ok_or_else(|| format!("{} is not valid unicode", path.display()))
}

fn target_env() -> String {
    env::var("CARGO_CFG_TARGET_ENV").unwrap_or_default()
}

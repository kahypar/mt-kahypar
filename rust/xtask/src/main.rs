//! Development tasks for the Rust bindings.

mod shorten;
mod vendor;

use std::error::Error;
use std::fs;
use std::path::{Path, PathBuf};

type Result<T> = std::result::Result<T, Box<dyn Error>>;

const USAGE: &str = "Usage: cargo xtask <command>

Commands:
  bindgen    regenerate sys/src/bindings.rs from include/mtkahypar.h (requires libclang)
  check      verify that sys/src/bindings.rs is up to date
  shorten    rename the internal symbols of a static library to short names (only for Windows)
  vendor     collect all sources in sys/vendor (use the cmake target rust-vendor instead)
  prebuilt   copy the library to prebuilt/<platform> (use the cmake target rust-prebuilt instead)";

fn main() -> Result<()> {
    match std::env::args().nth(1).as_deref() {
        Some("bindgen") => Ok(fs::write(bindings_path(), generate()?)?),
        Some("check") => check(),
        Some("prebuilt") => vendor::prebuilt(std::env::args().skip(2).collect()),
        Some("shorten") => shorten::shorten(std::env::args().skip(2).collect()),
        Some("vendor") => vendor::vendor(std::env::args().skip(2).collect()),
        _ => Err(USAGE.into()),
    }
}

fn rust_dir() -> &'static Path {
    Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap()
}

fn repo_dir() -> &'static Path {
    rust_dir().parent().unwrap()
}

fn bindings_path() -> PathBuf {
    rust_dir().join("sys/src/bindings.rs")
}

fn generate() -> Result<String> {
    let header = repo_dir().join("include/mtkahypar.h");
    let bindings = bindgen::Builder::default()
        .header(header.to_str().ok_or("path is not valid unicode")?)
        // the result must not depend on the host platform
        .clang_arg("--target=x86_64-unknown-linux-gnu")
        .allowlist_item("mt_kahypar_.*")
        // a Rust enum would be undefined behavior if the library returns an unknown value
        .default_enum_style(bindgen::EnumVariation::NewType {
            is_bitfield: false,
            is_global: false,
        })
        .prepend_enum_name(false)
        .use_core()
        // the assertions are specific to the target
        .layout_tests(false)
        .rust_target(bindgen::RustTarget::stable(85, 0).map_err(|_| "invalid rust target")?)
        .rust_edition(bindgen::RustEdition::Edition2024)
        .disable_header_comment()
        .raw_line("// Generated from include/mtkahypar.h via `cargo xtask bindgen`, do not edit.")
        .generate()?;
    Ok(bindings.to_string())
}

fn check() -> Result<()> {
    if fs::read_to_string(bindings_path())?.replace("\r\n", "\n") != generate()? {
        return Err("bindings.rs is outdated, run `cargo xtask bindgen`".into());
    }

    Ok(())
}

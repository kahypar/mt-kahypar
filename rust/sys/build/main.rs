mod prebuilt;
mod source;
mod system;

use std::env;
use std::process::exit;

type Result<T> = std::result::Result<T, String>;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Mode {
    Prebuilt,
    Source,
    System,
}

impl Mode {
    /// The environment variable always wins. Otherwise, a fixed precedence is necessary since
    /// cargo features are additive, i.e., any crate in the dependency graph might enable a mode.
    fn select() -> Result<Mode> {
        match env_var("MTKAHYPAR_SYS_MODE")?.as_deref() {
            Some("prebuilt") => Ok(Mode::Prebuilt),
            Some("source") => Ok(Mode::Source),
            Some("system") => Ok(Mode::System),
            Some(other) => Err(format!(
                "invalid value `{other}` for MTKAHYPAR_SYS_MODE, expected `prebuilt`, `source` or `system`"
            )),
            None if cfg!(feature = "system") => Ok(Mode::System),
            None if cfg!(feature = "source") => Ok(Mode::Source),
            None if cfg!(feature = "prebuilt") => Ok(Mode::Prebuilt),
            None => Err(
                "no mode selected, enable one of the features `prebuilt`, `source` or `system`"
                    .into(),
            ),
        }
    }
}

/// Reads an environment variable (empty is equivalent to unset) and registers it with cargo.
fn env_var(name: &str) -> Result<Option<String>> {
    println!("cargo::rerun-if-env-changed={name}");
    match env::var(name) {
        Ok(value) if value.is_empty() => Ok(None),
        Ok(value) => Ok(Some(value)),
        Err(env::VarError::NotPresent) => Ok(None),
        Err(env::VarError::NotUnicode(_)) => Err(format!("{name} is not valid unicode")),
    }
}

fn run() -> Result<()> {
    println!("cargo::rerun-if-changed=build");
    // docs.rs has neither network access nor the library, and doesn't need to link anything
    if env_var("DOCS_RS")?.is_some() {
        return Ok(());
    }

    let mode = Mode::select()?;
    if mode != Mode::Source {
        source::reject_env_vars(mode)?;
    }
    match mode {
        Mode::Prebuilt => prebuilt::link(),
        Mode::Source => source::build_and_link(),
        Mode::System => system::link(),
    }
}

fn required_env(name: &str) -> Result<String> {
    env::var(name).map_err(|error| format!("could not read {name}: {error}"))
}

/// Links the libraries which are necessary in addition to the static library.
fn link_cpp_runtime() -> Result<()> {
    let is_msvc = required_env("CARGO_CFG_TARGET_ENV")? == "msvc";
    match required_env("CARGO_CFG_TARGET_OS")?.as_str() {
        _ if is_msvc => {
            println!("cargo::rustc-link-lib=dylib=advapi32");
            println!("cargo::rustc-link-lib=dylib=shell32");
        }
        "macos" | "freebsd" | "openbsd" => println!("cargo::rustc-link-lib=dylib=c++"),
        _ => {
            println!("cargo::rustc-link-lib=dylib=stdc++");
            println!("cargo::rustc-link-lib=dylib=dl");
        }
    }
    Ok(())
}

fn main() {
    if let Err(message) = run() {
        eprintln!("\nmtkahypar-sys: {message}\n");
        exit(1);
    }
}

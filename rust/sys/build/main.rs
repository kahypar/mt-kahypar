#[cfg(feature = "system")]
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

    match Mode::select()? {
        Mode::Prebuilt => not_implemented("prebuilt"),
        Mode::Source => not_implemented("source"),
        #[cfg(feature = "system")]
        Mode::System => system::link(),
        #[cfg(not(feature = "system"))]
        Mode::System => {
            Err("MTKAHYPAR_SYS_MODE=system requires that the feature `system` is enabled".into())
        }
    }
}

fn not_implemented(mode: &str) -> Result<()> {
    Err(format!(
        "the `{mode}` mode is not implemented yet. Install Mt-KaHyPar and enable the feature `system`"
    ))
}

fn main() {
    if let Err(message) = run() {
        eprintln!("\nmtkahypar-sys: {message}\n");
        exit(1);
    }
}

//! Renames the internal symbols of a static library on Windows to short names.
//!
//! The symbols of a static library can't be hidden on Windows, since COFF toolchains don't support relocatable
//! linking (as done with `ld -r` for Linux, see cmake/modules/MergeStaticLibraries.cmake). Thus, the internal symbols
//! might clash with other libraries in the same program, especially with another instance of TBB. In addition, MSVC
//! uses extremely long names for symbols that involve templates, which make up the majority of the library (several
//! hundred MB).
//!
//! Therefore, every symbol that is defined in the library gets a short unique name, unless its name must be preserved
//! (see [`Keep`]). The renaming is applied by `llvm-objcopy` to all object files at once, such that definitions and
//! references within the library stay consistent.

use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use crate::Result;

/// Prefixes of the global allocation functions (`operator new`, `operator delete` and their array versions).
const ALLOCATION_PREFIXES: [&str; 4] = ["??2@", "??3@", "??_U@", "??_V@"];

/// The placement versions of the global allocation functions, which can't be replaced by a program.
const PLACEMENT_ALLOCATION_FUNCTIONS: [&str; 4] = [
    "??2@YAPEAX_KPEAX@Z",
    "??_U@YAPEAX_KPEAX@Z",
    "??3@YAXPEAX0@Z",
    "??_V@YAXPEAX0@Z",
];

/// The reasons for preserving the name of a symbol that is defined in the library.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Keep {
    /// A function of the C interface (as declared in sys/src/bindings.rs).
    Interface,
    /// Sections (e.g., `.text$mn`) and symbols that are interpreted by the linker (e.g., `@feat.00`).
    Special,
    /// Mentioned in a linker directive (e.g., `/alternatename:name=default`).
    Directive,
    /// `__imp_<name>` is referenced, which the linker resolves via the name if the symbol is defined locally.
    Imported,
    /// A local symbol whose name is also used by a reference to a symbol outside of the library. Since `llvm-objcopy`
    /// renames by name, the reference would be renamed as well.
    SharedName,
    /// A local symbol with at most 8 characters, which are stored without the string table. Renaming it saves nothing
    /// and, unlike for external symbols, there is no risk of clashes.
    Short,
}

struct Symbols {
    interface: BTreeSet<String>,
    defined: BTreeSet<String>,
    external: HashSet<String>,
    undefined: HashSet<String>,
    in_directives: HashSet<String>,
}

impl Symbols {
    fn read(library: &Path) -> Result<Symbols> {
        Ok(Symbols {
            interface: interface_functions()?,
            defined: symbols(library, &["--defined-only"])?,
            external: symbols(library, &["--defined-only", "--extern-only"])?
                .into_iter()
                .collect(),
            undefined: symbols(library, &["--undefined-only"])?
                .into_iter()
                .collect(),
            in_directives: symbols_in_directives(library)?,
        })
    }

    /// Returns why the name of a defined symbol must be preserved, if this is the case.
    fn keep(&self, name: &str) -> Option<Keep> {
        let is_local = !self.external.contains(name);
        if self.interface.contains(name) {
            Some(Keep::Interface)
        } else if name.starts_with(['.', '@']) {
            Some(Keep::Special)
        } else if self.in_directives.contains(name) {
            Some(Keep::Directive)
        } else if self.undefined.contains(&format!("__imp_{name}")) {
            Some(Keep::Imported)
        } else if is_local && self.undefined.contains(name) {
            // there is no external definition, thus the reference is resolved outside of the library
            Some(Keep::SharedName)
        } else if is_local && name.len() <= 8 {
            Some(Keep::Short)
        } else {
            None
        }
    }
}

pub fn shorten(args: Vec<String>) -> Result<()> {
    let [library] = &args[..] else {
        return Err("expected the library as argument".into());
    };
    let library = Path::new(library);
    let symbols = Symbols::read(library)?;
    check_allocation_functions(&symbols)?;

    let mut renamed = BTreeMap::new();
    let mut kept = BTreeMap::new();
    for name in &symbols.defined {
        if let Some(reason) = symbols.keep(name) {
            kept.insert(name.as_str(), reason);
        } else {
            renamed.insert(name.as_str(), short_name(renamed.len()));
        }
    }
    if renamed.is_empty() {
        return Err("no symbols found".into());
    }

    let names_file = library.with_extension("names.txt");
    let names: String = renamed
        .iter()
        .map(|(name, short)| format!("{name} {short}\n"))
        .collect();
    fs::write(&names_file, names)?;
    // allows to review which names are preserved
    let kept_file = library.with_extension("kept.txt");
    let report: String = kept
        .iter()
        .map(|(name, reason)| format!("{reason:?} {name}\n"))
        .collect();
    fs::write(&kept_file, report)?;

    let mut command = Command::new(llvm_tool("llvm-objcopy")?);
    command.arg(format!("--redefine-syms={}", names_file.display()));
    // the section only contains hashes of the other sections and is hardly compressible
    command.args(["--strip-debug", "--remove-section=.chks64"]);
    let size_before = fs::metadata(library)?.len();
    if !command.arg(library).status()?.success() {
        return Err("llvm-objcopy failed".into());
    }
    let size_after = fs::metadata(library)?.len();
    verify(library, &symbols.interface, &renamed, &kept)?;

    let mut counts = BTreeMap::new();
    for reason in kept.values() {
        *counts.entry(*reason).or_insert(0) += 1;
    }
    println!(
        "renamed {} of {} symbols, size: {} MB -> {} MB",
        renamed.len(),
        symbols.defined.len(),
        size_before / 1_000_000,
        size_after / 1_000_000
    );
    println!(
        "kept (see {}): {counts:?}",
        kept_file.file_name().unwrap().display()
    );
    Ok(())
}

/// The replaceable allocation functions must be shared with the rest of the program, thus renaming them would silently
/// change their behavior. Since the library doesn't define any of them, this is not supported.
fn check_allocation_functions(symbols: &Symbols) -> Result<()> {
    let defined: Vec<_> = symbols
        .defined
        .iter()
        .filter(|name| {
            ALLOCATION_PREFIXES
                .iter()
                .any(|prefix| name.starts_with(prefix))
        })
        .filter(|name| !PLACEMENT_ALLOCATION_FUNCTIONS.contains(&name.as_str()))
        .collect();
    if !defined.is_empty() {
        return Err(format!(
            "the library defines replaceable allocation functions, which is not supported: {}",
            list(&defined)
        )
        .into());
    }
    Ok(())
}

/// Checks that the C interface is complete, that every other external symbol of the result was renamed or preserved for
/// a reason, and that no symbol of TBB is visible (its clashes would be most likely).
fn verify(
    library: &Path,
    interface: &BTreeSet<String>,
    renamed: &BTreeMap<&str, String>,
    kept: &BTreeMap<&str, Keep>,
) -> Result<()> {
    let external = symbols(library, &["--defined-only", "--extern-only"])?;
    let missing: Vec<_> = interface.difference(&external).collect();
    if !missing.is_empty() {
        return Err(format!(
            "functions of the C interface are missing: {}",
            list(&missing)
        )
        .into());
    }
    let short_names: HashSet<&str> = renamed.values().map(String::as_str).collect();
    let preserved: Vec<_> = external
        .iter()
        .filter(|name| !short_names.contains(name.as_str()))
        .collect();
    let unexpected: Vec<_> = preserved
        .iter()
        .copied()
        .filter(|name| !kept.contains_key(name.as_str()))
        .collect();
    if !unexpected.is_empty() {
        return Err(format!("unexpected symbols after renaming: {}", list(&unexpected)).into());
    }
    let tbb: Vec<_> = preserved
        .iter()
        .copied()
        .filter(|name| name.to_ascii_lowercase().contains("tbb"))
        .collect();
    if !tbb.is_empty() {
        return Err(format!("symbols of TBB are still visible: {}", list(&tbb)).into());
    }
    Ok(())
}

/// Formats at most ten names.
fn list(names: &[&String]) -> String {
    let mut result = names
        .iter()
        .take(10)
        .map(|name| name.as_str())
        .collect::<Vec<_>>()
        .join(", ");
    if names.len() > 10 {
        result.push_str(&format!(" (and {} more)", names.len() - 10));
    }
    result
}

/// The name has 8 characters, which is the maximum length that is stored without the string table.
fn short_name(mut index: usize) -> String {
    const DIGITS: &[u8; 36] = b"0123456789abcdefghijklmnopqrstuvwxyz";
    let mut suffix = [b'0'; 5];
    for digit in suffix.iter_mut().rev() {
        *digit = DIGITS[index % 36];
        index /= 36;
    }
    assert_eq!(index, 0, "too many symbols");
    format!("mtk{}", std::str::from_utf8(&suffix).unwrap())
}

fn interface_functions() -> Result<BTreeSet<String>> {
    let bindings = fs::read_to_string(crate::bindings_path())?;
    let functions: BTreeSet<String> = bindings
        .split("pub fn ")
        .skip(1)
        .filter_map(|declaration| declaration.split('(').next())
        .map(String::from)
        .collect();
    if functions.is_empty() {
        return Err("no functions found in bindings.rs".into());
    }
    Ok(functions)
}

fn symbols(library: &Path, filter: &[&str]) -> Result<BTreeSet<String>> {
    let mut args = vec!["--format=just-symbols"];
    args.extend(filter);
    let text = run_llvm_tool("llvm-nm", &args, library)?;
    // the names of the object files are followed by a colon
    let is_symbol = |line: &&str| !line.is_empty() && !line.ends_with(':');
    Ok(text
        .lines()
        .map(str::trim)
        .filter(is_symbol)
        .map(String::from)
        .collect())
}

/// Finds all symbols that are referenced by a linker directive (`/alternatename`, `/include` or `/export`) in any
/// object file of the library.
fn symbols_in_directives(library: &Path) -> Result<HashSet<String>> {
    let text = run_llvm_tool("llvm-readobj", &["--coff-directives"], library)?;
    let mut result = HashSet::new();
    for directives in text
        .lines()
        .filter_map(|line| line.strip_prefix("Directive(s):"))
    {
        for directive in directives.split_whitespace() {
            let Some((option, value)) = directive.trim_start_matches(['/', '-']).split_once(':')
            else {
                continue;
            };
            if ["alternatename", "include", "export"]
                .iter()
                .any(|name| option.eq_ignore_ascii_case(name))
            {
                // `name=default`, `name` or `name[=internal][,@ordinal][,DATA]`
                let value = value.split(',').next().unwrap_or_default();
                result.extend(
                    value
                        .split('=')
                        .map(|name| name.trim_matches('"').to_owned()),
                );
            }
        }
    }
    Ok(result)
}

fn run_llvm_tool(name: &str, args: &[&str], library: &Path) -> Result<String> {
    let output = Command::new(llvm_tool(name)?)
        .args(args)
        .arg(library)
        .output()?;
    if !output.status.success() {
        return Err(format!("{name} failed: {}", String::from_utf8_lossy(&output.stderr)).into());
    }
    Ok(String::from_utf8(output.stdout)?)
}

fn llvm_tool(name: &str) -> Result<PathBuf> {
    let rustc = |args: &[&str]| -> Result<String> {
        let output = Command::new("rustc").args(args).output()?;
        Ok(String::from_utf8(output.stdout)?)
    };
    let sysroot = rustc(&["--print", "sysroot"])?;
    let version = rustc(&["-vV"])?;
    let host = version
        .lines()
        .find_map(|line| line.strip_prefix("host: "))
        .ok_or("unknown host")?;
    let dir = Path::new(sysroot.trim())
        .join("lib/rustlib")
        .join(host)
        .join("bin");
    let tool = dir.join(format!("{name}{}", std::env::consts::EXE_SUFFIX));
    if !tool.exists() {
        return Err(format!("{name} not found, run `rustup component add llvm-tools`").into());
    }
    Ok(tool)
}

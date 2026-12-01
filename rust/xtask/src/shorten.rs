//! Reduces the size of a static library on Windows by replacing the names of internal symbols.
//!
//! MSVC uses extremely long names for symbols that involve templates, which make up the majority of the library
//! (several hundred MB). In addition, this avoids clashes with other libraries, since it is not possible to
//! hide the symbols of a static library on Windows.

use std::collections::{BTreeSet, HashSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use crate::Result;

/// Symbols with C linkage that are renamed, since they might clash with another instance of TBB.
const TBB_PREFIXES: [&str; 4] = ["scalable_", "safer_scalable_", "__TBB_", "__itt_"];

pub fn shorten(args: Vec<String>) -> Result<()> {
    let [library] = &args[..] else {
        return Err("expected the library as argument".into());
    };
    let library = Path::new(library);
    let external = symbols(library, &["--defined-only", "--extern-only"])?;
    let all = symbols(library, &["--defined-only"])?;
    let undefined = symbols(library, &["--undefined-only"])?;
    let fixed = symbols_in_directives(&fs::read(library)?);

    let mut names = String::new();
    let mut count = 0;
    for name in &all {
        // The names of local symbols are irrelevant for the linker, except for special names such as sections (.text)
        // or @feat.00. They are mostly caused by unwind data and include the name of the corresponding function.
        // If another object file refers to an external symbol with the same name (e.g., of the C runtime), renaming
        // the local symbol would also affect the reference.
        let is_long_local = name.len() > 8
            && !name.starts_with(['.', '@'])
            && !external.contains(name)
            && !undefined.contains(name);
        let is_internal =
            name.starts_with('?') || TBB_PREFIXES.iter().any(|prefix| name.starts_with(prefix));
        // if an import symbol is used, the linker derives its name from the name of the symbol
        let is_imported = undefined.contains(&format!("__imp_{name}"));
        // can be replaced by the user, thus they must be shared with the rest of the program
        let is_allocation = ["??2@", "??3@", "??_U@", "??_V@"]
            .iter()
            .any(|prefix| name.starts_with(prefix));
        if (is_internal || is_long_local)
            && !is_imported
            && !is_allocation
            && !fixed.contains(name.as_bytes())
        {
            names.push_str(&format!("{name} {}\n", short_name(count)));
            count += 1;
        }
    }
    if count == 0 {
        return Err("no symbols found".into());
    }

    let names_file = library.with_extension("names.txt");
    fs::write(&names_file, names)?;
    let mut command = Command::new(llvm_tool("llvm-objcopy")?);
    command.arg(format!("--redefine-syms={}", names_file.display()));
    // the section only contains hashes of the other sections and is hardly compressible
    command.args(["--strip-debug", "--remove-section=.chks64"]);
    let size_before = fs::metadata(library)?.len();
    if !command.arg(library).status()?.success() {
        return Err("llvm-objcopy failed".into());
    }
    let size_after = fs::metadata(library)?.len();
    println!(
        "renamed {count} of {} symbols, size: {} MB -> {} MB",
        all.len(),
        size_before / 1_000_000,
        size_after / 1_000_000
    );
    Ok(())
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

fn symbols(library: &Path, filter: &[&str]) -> Result<BTreeSet<String>> {
    let output = Command::new(llvm_tool("llvm-nm")?)
        .arg("--format=just-symbols")
        .args(filter)
        .arg(library)
        .output()?;
    if !output.status.success() {
        return Err(format!(
            "llvm-nm failed: {}",
            String::from_utf8_lossy(&output.stderr)
        )
        .into());
    }
    let text = String::from_utf8(output.stdout)?;
    // the names of the object files are followed by a colon
    let is_symbol = |line: &&str| !line.is_empty() && !line.ends_with(':');
    Ok(text
        .lines()
        .map(str::trim)
        .filter(is_symbol)
        .map(String::from)
        .collect())
}

/// Finds all symbols that are part of a linker directive in any object file.
fn symbols_in_directives(library: &[u8]) -> HashSet<Vec<u8>> {
    const DIRECTIVES: [&[u8]; 4] = [b"alternatename:", b"include:", b"export:", b"merge:"];
    let is_end = |byte: &u8| matches!(byte, 0 | b' ' | b'"' | b'\'' | b'\n');

    let mut result = HashSet::new();
    let starts = library
        .iter()
        .enumerate()
        .filter(|(_, byte)| **byte == b'/' || **byte == b'-');
    for (start, _) in starts {
        let text = &library[start + 1..];
        for directive in DIRECTIVES {
            if text.len() > directive.len()
                && text[..directive.len()].eq_ignore_ascii_case(directive)
            {
                let value = &text[directive.len()..];
                // the value might be quoted
                let value = value.strip_prefix(b"\"").unwrap_or(value);
                let end = value.iter().position(is_end).unwrap_or(value.len());
                // `name1=name2` or `name,DATA`
                let names = value[..end].split(|byte| matches!(byte, b'=' | b','));
                result.extend(names.map(<[u8]>::to_vec));
            }
        }
    }
    result
}

/// The tools are available via `rustup component add llvm-tools`.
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

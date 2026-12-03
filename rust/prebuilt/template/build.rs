//! Decompresses the library and passes its directory to the build script of mtkahypar-sys.
//!
//! The library is compressed, since it would exceed the size limit of crates.io (10 MB) otherwise.

use std::env;
use std::fs::{self, File};
use std::io::{BufReader, BufWriter, Write};
use std::path::Path;

fn main() {
    println!("cargo::rerun-if-changed=build.rs");
    let library = if env::var("CARGO_CFG_TARGET_ENV").unwrap() == "msvc" {
        "mtkahypar_merged.lib"
    } else {
        "libmtkahypar_merged.a"
    };
    let manifest_dir = env::var_os("CARGO_MANIFEST_DIR").unwrap();
    let out_dir = env::var_os("OUT_DIR").unwrap();
    let compressed = Path::new(&manifest_dir)
        .join("lib")
        .join(format!("{library}.xz"));
    let library = Path::new(&out_dir).join(library);

    println!(
        "cargo::metadata=libdir={}",
        library.parent().unwrap().display()
    );
    println!("cargo::rerun-if-changed={}", compressed.display());
    if compressed.exists() {
        // write to a temporary file, such that an incomplete library is never used
        let temporary = library.with_extension("tmp");
        let input = BufReader::new(File::open(&compressed).unwrap());
        let mut output = BufWriter::new(File::create(&temporary).unwrap());
        std::io::copy(&mut lzma_rust2::XzReader::new(input, false), &mut output)
            .expect("the library is corrupted");
        output.flush().unwrap();
        drop(output);
        fs::rename(&temporary, &library).unwrap();
    } else {
        // An error is reported by mtkahypar-sys. Cargo doesn't reliably detect if the library is added
        // afterwards (with an old timestamp), but always repeats the build if a file does not exist.
        let _ = fs::remove_file(&library);
        println!("cargo::rerun-if-changed=lib/does-not-exist");
    }
}

//! Passes the directory of the library to the build script of mtkahypar-sys.

use std::env;
use std::path::Path;

fn main() {
    println!("cargo::rerun-if-changed=build.rs");
    // It is checked by mtkahypar-sys whether the library exists. Doing this here is not reliable,
    // since cargo doesn't detect if the library is added with an old timestamp.
    let lib_dir = Path::new(&env::var_os("CARGO_MANIFEST_DIR").unwrap()).join("lib");
    println!("cargo::metadata=libdir={}", lib_dir.display());
}

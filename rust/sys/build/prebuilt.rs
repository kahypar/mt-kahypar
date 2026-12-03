//! Statically links a prebuilt library, which is provided by a separate crate for each platform.

use std::path::Path;

use crate::{Result, env_var, link_system_libraries, required_env};

pub fn link() -> Result<()> {
    if !cfg!(feature = "prebuilt") {
        return Err(
            "MTKAHYPAR_SYS_MODE=prebuilt requires that the feature `prebuilt` is enabled".into(),
        );
    }

    let is_msvc = required_env("CARGO_CFG_TARGET_ENV")? == "msvc";
    let features = std::env::var("CARGO_CFG_TARGET_FEATURE").unwrap_or_default();
    if is_msvc && features.split(',').any(|feature| feature == "crt-static") {
        return Err(
            "the prebuilt library uses the dynamic C runtime, thus it is not compatible with `crt-static`. \
             Use the feature `source` to build Mt-KaHyPar from source"
                .into(),
        );
    }

    let os = required_env("CARGO_CFG_TARGET_OS")?;
    let arch = required_env("CARGO_CFG_TARGET_ARCH")?;
    // set by the build script of the crate mtkahypar-sys-<os>-<arch>
    let variable = format!("DEP_MTKAHYPAR_SYS_{os}_{arch}_LIBDIR").to_uppercase();
    let lib_dir = env_var(&variable)?.ok_or_else(|| {
        format!(
            "there is no prebuilt library available for {}. Use the feature `source` to build Mt-KaHyPar from \
             source, or the feature `system` to link an installed version",
            std::env::var("TARGET").unwrap_or_default()
        )
    })?;

    let library = Path::new(&lib_dir).join(if is_msvc {
        "mtkahypar_merged.lib"
    } else {
        "libmtkahypar_merged.a"
    });
    if !library.exists() {
        return Err(format!(
            "{} does not exist. When working in the repository, it must be created with the cmake \
             target `rust-prebuilt`. Alternatively, use the feature `source` or `system`",
            library.display()
        ));
    }

    println!("cargo::rerun-if-changed={}", library.display());
    println!("cargo::rustc-link-search=native={lib_dir}");
    println!("cargo::rustc-link-lib=static=mtkahypar_merged");
    // the C++ runtime of the toolchain that is used for building the library
    match os.as_str() {
        "linux" => println!("cargo::rustc-link-lib=dylib=stdc++"),
        "macos" => println!("cargo::rustc-link-lib=dylib=c++"),
        _ => {}
    }
    link_system_libraries()
}

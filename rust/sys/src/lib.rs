#![doc = include_str!("../README.md")]
#![no_std]
#![allow(non_camel_case_types, non_upper_case_globals, non_snake_case)]

mod bindings;

// The crates are only used by the build script. This avoids a warning about unused dependencies.
#[cfg(all(
    feature = "prebuilt",
    target_os = "linux",
    target_arch = "aarch64",
    target_env = "gnu"
))]
use mtkahypar_sys_linux_aarch64 as _;
#[cfg(all(
    feature = "prebuilt",
    target_os = "linux",
    target_arch = "x86_64",
    target_env = "gnu"
))]
use mtkahypar_sys_linux_x86_64 as _;
#[cfg(all(feature = "prebuilt", target_os = "macos", target_arch = "aarch64"))]
use mtkahypar_sys_macos_aarch64 as _;
#[cfg(all(feature = "prebuilt", target_os = "macos", target_arch = "x86_64"))]
use mtkahypar_sys_macos_x86_64 as _;
#[cfg(all(
    feature = "prebuilt",
    target_os = "windows",
    target_arch = "aarch64",
    target_env = "msvc"
))]
use mtkahypar_sys_windows_aarch64 as _;
#[cfg(all(
    feature = "prebuilt",
    target_os = "windows",
    target_arch = "x86_64",
    target_env = "msvc"
))]
use mtkahypar_sys_windows_x86_64 as _;

pub use bindings::*;

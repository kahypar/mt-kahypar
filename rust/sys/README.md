# mtkahypar-sys

Raw FFI bindings to the C interface of [Mt-KaHyPar](https://github.com/kahypar/mt-kahypar),
a multi-threaded graph and hypergraph partitioner.
The functions and types have the same names as in the C header `mtkahypar.h`.

C enums are represented as integer newtypes, e.g., `mt_kahypar_preset_type_t::DEFAULT`.

## Linking

| Feature | Linked library |
|---|---|
| `prebuilt` (default) | prebuilt static library |
| `source` | static library which is built from source |
| `system` | dynamically links an installed version of Mt-KaHyPar |

If multiple features are enabled, the precedence is `system` > `source` > `prebuilt`.
The environment variable `MTKAHYPAR_SYS_MODE` (`prebuilt`, `source` or `system`)
overrides the features. Note that `prebuilt` is only possible if the feature is enabled.

### `prebuilt`

Links a prebuilt static library that is provided by a separate crate, i.e., nothing is downloaded by the build script.
The library includes TBB (with hidden or renamed symbols) and does not use hwloc. On x86, a CPU with SSE4.2
and `cmpxchg16b` is required.

| Target | Requirements |
|---|---|
| `{x86_64,aarch64}-unknown-linux-gnu` | libstdc++ of GCC 11 or newer (e.g., Ubuntu 22.04, Debian 12 or RHEL 9) |
| `x86_64-apple-darwin` | macOS 10.13 or newer |
| `aarch64-apple-darwin` | macOS 11 or newer |
| `{x86_64,aarch64}-pc-windows-msvc` | not compatible with `crt-static` |

On Linux, the development files of libstdc++ are required for linking, which are part of the C++ compiler package
on most distributions (e.g., `g++` or `gcc-c++`).

### `source`

Requires cmake (>= 3.26) and a compiler with C++20 support. The source code of Mt-KaHyPar and its dependencies
is part of the crate, i.e., no network access is necessary. Note that compiling the library takes several minutes and needs a lot of memory.
The number of parallel jobs can be limited via `cargo build -j <N>` (or `CARGO_BUILD_JOBS`).
The library is always built in release mode, and cross-compilation is not supported.

The following features configure the build (and enable the `source` mode):

| Feature | Effect |
|---|---|
| `native` | optimizes for the CPU of this machine (`-march=native -mtune=native`) |
| `tbb-dynamic` | builds TBB as a dynamic library, see below |
| `tbb-system` | dynamically links an installed version of TBB (takes precedence over `tbb-dynamic`) |
| `hwloc` | uses hwloc, which must be installed on the system (improves performance on NUMA machines) |

Per default, TBB is built from source and linked statically. If other parts of your program also use TBB,
dynamic linking avoids that there are multiple instances of the TBB scheduler. On Linux and macOS, the symbols of the static
TBB library are hidden, such that there are no clashes with other versions of TBB. On Linux, this requires `objcopy` and
`ld.bfd` of binutils, otherwise the build fails. In this case, `MTKAHYPAR_SYS_CMAKE_ARGS=-DKAHYPAR_MERGE_STATIC_LIBRARIES=OFF`
links TBB statically without hiding its symbols.

Additionally, the build is affected by the following environment variables:

- `MTKAHYPAR_SYS_TBB`: `static`, `dynamic` or `system`, overrides the features
- `MTKAHYPAR_SYS_EXTENDED_INSTRUCTIONS`: per default, instructions are used which are not available on very old
  x86 CPUs (SSE4.2, `cmpxchg16b` and `crc32`). Can be disabled with `OFF`, which also disables a faster
  hash table for the Steiner tree metric.
- `MTKAHYPAR_SYS_CMAKE_ARGS`: additional arguments for cmake, separated by whitespace (quoting is not supported)
- variables that are used by cmake, such as `CC`, `CXX`, `CMAKE_GENERATOR` and `CMAKE_PREFIX_PATH`

With `tbb-dynamic`, the library is found automatically if the program is executed via `cargo run` or `cargo test`.
Otherwise, either the TBB library needs to be shipped with the program or an rpath must be set. The directory
is available to the build scripts of direct dependents:

```rust,ignore
println!("cargo::rustc-link-arg=-Wl,-rpath,{}", std::env::var("DEP_MTKAHYPAR_LIBDIR").unwrap());
```

### `system`

The library is located via `pkg-config`. Alternatively, `MTKAHYPAR_DIR` can be set to the
installation prefix, i.e., the directory which contains `lib/libmtkahypar.so`.
The installed library must have the same major version as this crate and at least the same minor
version. Some releases additionally require a specific patch version.

If the library is not installed in a default location, it is also necessary that the dynamic linker
finds it at runtime (e.g., via `LD_LIBRARY_PATH` or an rpath). The library directory is available
to the build scripts of direct dependents as `DEP_MTKAHYPAR_LIBDIR`.

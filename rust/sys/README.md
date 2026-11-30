# mtkahypar-sys

Raw FFI bindings to the C interface of [Mt-KaHyPar](https://github.com/kahypar/mt-kahypar),
a multi-threaded graph and hypergraph partitioner.
The functions and types have the same names as in the C header `mtkahypar.h`.

C enums are represented as integer newtypes, e.g., `mt_kahypar_preset_type_t::DEFAULT`.

## Linking

| Feature | Linked library |
|---|---|
| `prebuilt` (default) | prebuilt static library (*not implemented yet*) |
| `source` | static library which is built from source (*not implemented yet*) |
| `system` | dynamically links an installed version of Mt-KaHyPar |

If multiple features are enabled, the precedence is `system` > `source` > `prebuilt`.
The environment variable `MTKAHYPAR_SYS_MODE` (`prebuilt`, `source` or `system`)
overrides the features.

### `system`

The library is located via `pkg-config`. Alternatively, `MTKAHYPAR_DIR` can be set to the
installation prefix, i.e., the directory which contains `lib/libmtkahypar.so`.
The installed library must have the same major version as this crate and at least the same minor
version. Some releases additionally require a specific patch version.

If the library is not installed in a default location, it is also necessary that the dynamic linker
finds it at runtime (e.g., via `LD_LIBRARY_PATH` or an rpath). The library directory is available
to the build scripts of direct dependents as `DEP_MTKAHYPAR_LIBDIR`.

# Script that generates the Cargo.toml of the Rust bindings and creates targets for updating the bindings
# and for collecting the source code that is part of the published crate

# Cargo requires exactly three components. Further, MT_KAHYPAR_VERSION_SUFFIX is not included
# since cargo would interpret it as a pre-release (e.g., 1.7.0-1 is smaller than 1.7.0).
string(REPLACE "." ";" RUST_VERSION_COMPONENTS "${MT_KAHYPAR_VERSION}")
list(LENGTH RUST_VERSION_COMPONENTS RUST_VERSION_LENGTH)
while(RUST_VERSION_LENGTH LESS 3)
  list(APPEND RUST_VERSION_COMPONENTS 0)
  list(LENGTH RUST_VERSION_COMPONENTS RUST_VERSION_LENGTH)
endwhile()
list(JOIN RUST_VERSION_COMPONENTS "." MT_KAHYPAR_RUST_VERSION)

message(STATUS "Setting up Rust build; version = ${MT_KAHYPAR_RUST_VERSION}")
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/rust/Cargo.toml.in ${CMAKE_CURRENT_SOURCE_DIR}/rust/Cargo.toml @ONLY)

# custom target for updating the bindings (building the target also updates the Cargo.toml if necessary)
find_program(CARGO_COMMAND cargo HINTS "$ENV{HOME}/.cargo/bin")
if(CARGO_COMMAND)
  add_custom_target(rust-bindgen
    COMMAND ${CARGO_COMMAND} xtask bindgen
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/rust
    COMMENT "Generating Rust bindings"
    USES_TERMINAL
    VERBATIM)
  if(KAHYPAR_DOWNLOAD_TBB AND NOT KAHYPAR_DISABLE_PARLAY)
    FetchContent_GetProperties(TBB SOURCE_DIR tbb_SOURCE_DIR)
    add_custom_target(rust-vendor
      COMMAND ${CARGO_COMMAND} xtask vendor
        "${cli11_SOURCE_DIR}" "${kahypar-shared-resources_SOURCE_DIR}" "${whfc_SOURCE_DIR}"
        "${parlay_SOURCE_DIR}" "${tbb_SOURCE_DIR}"
      WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/rust
      COMMENT "Collecting sources for the Rust crate"
      USES_TERMINAL
      VERBATIM)
  else()
    message(STATUS "The target rust-vendor is not available, it requires -DKAHYPAR_DOWNLOAD_TBB=On and -DKAHYPAR_DISABLE_PARLAY=Off")
  endif()
else()
  message(WARNING "cargo not found, the targets rust-bindgen and rust-vendor are not available.")
endif()

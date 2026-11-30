# Script that generates the Cargo.toml of the Rust bindings and creates a target for updating the bindings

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
else()
  message(WARNING "cargo not found, the target rust-bindgen is not available.")
endif()

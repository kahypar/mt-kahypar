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

# generate the crates that contain the prebuilt library for the respective platform
set(RUST_TEMPLATE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/rust/prebuilt/template)
foreach(PLATFORM linux-x86_64 linux-aarch64
                 macos-x86_64 macos-aarch64
                 windows-x86_64 windows-aarch64)
  set(RUST_CRATE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/rust/prebuilt/${PLATFORM})
  string(REPLACE "-" "_" PLATFORM_IDENTIFIER ${PLATFORM})
  if(PLATFORM MATCHES "windows")
    # the uncompressed library would exceed the size limit of crates.io (10 MB)
    set(PLATFORM_DEPENDENCIES "\n[build-dependencies]\nlzma-rs = \"0.3\"\n")
    set(PLATFORM_BUILD_SCRIPT build_compressed.rs)
  else()
    set(PLATFORM_DEPENDENCIES "")
    set(PLATFORM_BUILD_SCRIPT build.rs)
  endif()
  configure_file(${RUST_TEMPLATE_DIR}/Cargo.toml.in ${RUST_CRATE_DIR}/Cargo.toml @ONLY)
  configure_file(${RUST_TEMPLATE_DIR}/README.md.in ${RUST_CRATE_DIR}/README.md @ONLY)
  configure_file(${RUST_TEMPLATE_DIR}/${PLATFORM_BUILD_SCRIPT} ${RUST_CRATE_DIR}/build.rs COPYONLY)
  configure_file(${RUST_TEMPLATE_DIR}/lib.rs ${RUST_CRATE_DIR}/src/lib.rs COPYONLY)
  configure_file(${CMAKE_CURRENT_SOURCE_DIR}/LICENSE ${RUST_CRATE_DIR}/LICENSE COPYONLY)
endforeach()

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
    set(RUST_DEPENDENCY_DIRS ${cli11_SOURCE_DIR} ${kahypar-shared-resources_SOURCE_DIR} ${whfc_SOURCE_DIR}
                             ${parlay_SOURCE_DIR} ${tbb_SOURCE_DIR})
    add_custom_target(rust-vendor
      COMMAND ${CARGO_COMMAND} xtask vendor ${RUST_DEPENDENCY_DIRS}
      WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/rust
      COMMENT "Collecting sources for the Rust crate"
      USES_TERMINAL
      VERBATIM)

    # custom target for creating the prebuilt library, which must be portable (see the preset rust-prebuilt)
    string(TOLOWER "${CMAKE_SYSTEM_NAME}-${CMAKE_SYSTEM_PROCESSOR}" RUST_PLATFORM)
    string(REPLACE "darwin" "macos" RUST_PLATFORM "${RUST_PLATFORM}")
    string(REPLACE "arm64" "aarch64" RUST_PLATFORM "${RUST_PLATFORM}")
    string(REPLACE "amd64" "x86_64" RUST_PLATFORM "${RUST_PLATFORM}")
    if(KAHYPAR_MERGED_LIBRARY AND KAHYPAR_DISABLE_HWLOC AND NOT KAHYPAR_ENABLE_ARCH_COMPILE_OPTIMIZATIONS
       AND CMAKE_BUILD_TYPE STREQUAL "Release" AND IS_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/rust/prebuilt/${RUST_PLATFORM})
      # symbols that are not necessary for linking (or their names) increase the size notably
      cmake_path(GET KAHYPAR_MERGED_LIBRARY FILENAME RUST_LIBRARY_NAME)
      set(RUST_LIBRARY ${CMAKE_CURRENT_BINARY_DIR}/prebuilt/${RUST_LIBRARY_NAME})
      if(APPLE)
        set(RUST_STRIP_COMMAND ${CMAKE_STRIP} -S -x ${RUST_LIBRARY})
      elseif(MSVC)
        set(RUST_STRIP_COMMAND ${CARGO_COMMAND} xtask shorten ${RUST_LIBRARY})
      else()
        set(RUST_STRIP_COMMAND ${CMAKE_STRIP} --strip-unneeded ${RUST_LIBRARY})
      endif()
      add_custom_target(rust-prebuilt
        COMMAND ${CMAKE_COMMAND} -E make_directory ${CMAKE_CURRENT_BINARY_DIR}/prebuilt
        COMMAND ${CMAKE_COMMAND} -E copy ${KAHYPAR_MERGED_LIBRARY} ${RUST_LIBRARY}
        COMMAND ${RUST_STRIP_COMMAND}
        COMMAND ${CARGO_COMMAND} xtask prebuilt ${RUST_PLATFORM} ${RUST_LIBRARY} ${RUST_DEPENDENCY_DIRS}
        WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/rust
        COMMENT "Creating prebuilt library for the Rust crate (${RUST_PLATFORM})"
        USES_TERMINAL
        VERBATIM)
      add_dependencies(rust-prebuilt mtkahypar_merged)
    else()
      message(STATUS "The target rust-prebuilt is not available with the current configuration (platform: ${RUST_PLATFORM})")
    endif()
  else()
    message(STATUS "The target rust-vendor is not available, it requires -DKAHYPAR_DOWNLOAD_TBB=On and -DKAHYPAR_DISABLE_PARLAY=Off")
  endif()
else()
  message(WARNING "cargo not found, the targets rust-bindgen and rust-vendor are not available.")
endif()

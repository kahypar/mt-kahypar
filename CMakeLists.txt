cmake_minimum_required(VERSION 3.26)
list(APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/cmake/modules)

# define the project version
set(MT_KAHYPAR_VERSION "1.7.1")
set(MT_KAHYPAR_VERSION_SUFFIX "")
string(SUBSTRING "${MT_KAHYPAR_VERSION}" 0 1 MT_KAHYPAR_SO_VERSION)
set(MTKAHYPAR_INCLUDE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/include")

project(MtKaHyPar
        VERSION ${MT_KAHYPAR_VERSION}
        DESCRIPTION "Mt-KaHyPar: Multi-Threaded Karlsruhe Hypergraph Partitioning"
        LANGUAGES CXX C)
set(PROJECT_URL "https://github.com/kahypar/mt-kahypar")


#################################################################
## Sanity checks and policies                                  ##
#################################################################

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug" "Release" "RelWithDebInfo")
  message(FATAL_ERROR "CMAKE_BUILD_TYPE must be set. Options are: Debug, Release, RelWithDebInfo")
endif()
if("${PROJECT_SOURCE_DIR}" STREQUAL "${PROJECT_BINARY_DIR}")
  message(FATAL_ERROR "Build directory must be different from source directory.")
endif()

if (POLICY CMP0135)  # download timestamps
  cmake_policy(SET CMP0135 NEW)
endif()
if (POLICY CMP0144)  # uppercase find_package variables
  cmake_policy(SET CMP0144 NEW)
endif()

if (NOT DEFINED BUILD_SHARED_LIBS)
  # since TBB does not support static linking, we build with dynamic linking by default (except on Windows)
  set(BUILD_SHARED_LIBS ON)
endif()


#################################################################
## Meta targets                                               ##
#################################################################

include(MtKaHyParHelpers)

# meta targets for flags
add_mtkahypar_library(MtKaHyPar-BuildFlags INTERFACE)
target_compile_features(MtKaHyPar-BuildFlags INTERFACE cxx_std_20)

# meta targets for includes and source files
add_mtkahypar_library(MtKaHyPar-Include INTERFACE)
target_include_directories(MtKaHyPar-Include INTERFACE
                           ${CMAKE_CURRENT_BINARY_DIR}/generated  # must come first
                           ${CMAKE_CURRENT_SOURCE_DIR})

add_mtkahypar_library(MtKaHyPar-Sources INTERFACE)

add_mtkahypar_library(MtKaHyPar-ToolsSources INTERFACE)

# meta target for CLI/test build
add_mtkahypar_library(MtKaHyPar-BuildSources OBJECT "")
target_link_libraries(MtKaHyPar-BuildSources PRIVATE MtKaHyPar-Sources)
target_link_libraries(MtKaHyPar-BuildSources PUBLIC MtKaHyPar-Include MtKaHyPar-BuildFlags)

# meta target for library build, which must be built with all features enabled
add_mtkahypar_library(MtKaHyPar-LibraryBuildSources OBJECT "")
target_link_libraries(MtKaHyPar-LibraryBuildSources PRIVATE MtKaHyPar-Sources)
target_link_libraries(MtKaHyPar-LibraryBuildSources PUBLIC MtKaHyPar-Include MtKaHyPar-BuildFlags)
target_compile_definitions(MtKaHyPar-LibraryBuildSources PUBLIC MT_KAHYPAR_LIBRARY_MODE
                           KAHYPAR_ENABLE_DETERMINISTIC_FEATURES
                           KAHYPAR_ENABLE_LARGE_K_PARTITIONING_FEATURES
                           KAHYPAR_ENABLE_QUALITY_FEATURES
                           KAHYPAR_ENABLE_HIGHEST_QUALITY_FEATURES
                           KAHYPAR_ENABLE_GRAPH_PARTITIONING_FEATURES
                           KAHYPAR_ENABLE_SOED_METRIC
                           KAHYPAR_ENABLE_STEINER_TREE_METRIC)
# building shared libraries requires position independent code
if(BUILD_SHARED_LIBS)
  set_target_properties(MtKaHyPar-LibraryBuildSources PROPERTIES POSITION_INDEPENDENT_CODE ON)
endif()


#################################################################
## Options                                                     ##
#################################################################

# general build options
option(KAHYPAR_PYTHON "Include the Python interface in the build." OFF)
option(KAHYPAR_ENABLE_TESTING "Enables tests, which requires dowloading googletest." OFF)
option(KAHYPAR_STATIC_LINK_DEPENDENCIES "In static build, also link dependencies (other than TBB) statically." OFF)
option(KAHYPAR_STATIC_LINK_TBB "In static build, also link TBB statically. Note that this is not officially supported!" OFF)
option(KAHYPAR_MERGE_STATIC_LIBRARIES "In static build with static TBB, provide a library that includes TBB and only exports the C interface." OFF)
option(KAHYPAR_INSTALL_CLI "Provide a target to install an executable binary `mtkahypar`." OFF)
option(KAHYPAR_BUILD_DEBIAN_PACKAGE "Provide a target to build a debian package." OFF)
option(KAHYPAR_SETUP_RUST "Generate the Cargo.toml for the Rust bindings and provide a target `rust-bindgen` to update them." OFF)

# dependencies
option(KAHYPAR_DOWNLOAD_TBB "Download TBB automatically." ${MSVC})
option(KAHYPAR_DISABLE_HWLOC "Exclude components requiring hwloc. Might impact running time on NUMA platforms." ${MSVC})
option(KAHYPAR_DISABLE_PARLAY "Remove the parlay dependency. Might impact running time of deterministic mode on some instances." OFF)

# specific compile features/build properties
option(KAHYPAR_USE_64_BIT_IDS "Enables 64-bit vertex and hyperedge IDs." OFF)
option(KAHYPAR_USE_ADDRESS_SANITIZER "Adds address sanitizer to debug compile options." OFF)
option(KAHYPAR_USE_THREAD_SANITIZER "Adds thread sanitizer to compile options (all build types). Disables address sanitizer if enabled." OFF)
option(KAHYPAR_ENABLE_EXTENDED_INSTRUCTIONS "Allows instructions that might not be fully portable: `-mcx16 -msse4.2 -mcrc32`" OFF)
option(KAHYPAR_ENABLE_ARCH_COMPILE_OPTIMIZATIONS "Adds the compile flags `-mtune=native -march=native`, or `/arch:AVX` for `MSVC`" OFF)
option(KAHYPAR_ENABLE_THREAD_PINNING "Enables thread pinning in Mt-KaHyPar." OFF)

# algorithm features for CLI build (note: the library always contains all non-experimental features)
option(KAHYPAR_ENABLE_GRAPH_PARTITIONING_FEATURES "Enables graph partitioning features. Can be turned off for faster compilation." OFF)
option(KAHYPAR_ENABLE_QUALITY_FEATURES "Enables (deterministic_)quality preset features. Can be turned off for faster compilation." OFF)
option(KAHYPAR_ENABLE_HIGHEST_QUALITY_FEATURES "Enables highest quality preset features. Can be turned off for faster compilation." OFF)
option(KAHYPAR_ENABLE_LARGE_K_PARTITIONING_FEATURES "Enables large k partitioning features. Can be turned off for faster compilation." OFF)
option(KAHYPAR_ENABLE_DETERMINISTIC_FEATURES "Enables deterministic partitioning features. Can be turned off for faster compilation." OFF)
option(KAHYPAR_ENABLE_SOED_METRIC "Enables the sum-of-external-degree metric. Can be turned off for faster compilation." OFF)
option(KAHYPAR_ENABLE_STEINER_TREE_METRIC "Enables the Steiner tree metric. Can be turned off for faster compilation." OFF)
option(KAHYPAR_ENABLE_EXPERIMENTAL_FEATURES "Enables some experimental features. Can be turned off for faster compilation." OFF)

# assertions
option(KAHYPAR_DISABLE_ASSERTIONS "Disable all internal assertions." OFF)
option(KAHYPAR_USE_STANDARD_ASSERTIONS "Use standard C++ asserts instead of custom assertions." OFF)
option(KAHYPAR_ENABLE_HEAVY_PREPROCESSING_ASSERTIONS "Enable heavy assertions in preprocessing phase." OFF)
option(KAHYPAR_ENABLE_HEAVY_COARSENING_ASSERTIONS "Enable heavy assertions in coarsening phase." OFF)
option(KAHYPAR_ENABLE_HEAVY_INITIAL_PARTITIONING_ASSERTIONS "Enable heavy assertions in initial partitioning phase." OFF)
option(KAHYPAR_ENABLE_HEAVY_REFINEMENT_ASSERTIONS "Enable heavy assertions in refinement phase." OFF)

# developer build options
option(KAHYPAR_CI_BUILD "Indicate that this build is executed on GitHub Actions." OFF)
option(KAHYPAR_USE_GCOV "Compile and run tests with gcov for coverage analysis." OFF)


if(KAHYPAR_ENABLE_STEINER_TREE_METRIC AND NOT KAHYPAR_ENABLE_GRAPH_PARTITIONING_FEATURES)
  message(FATAL_ERROR "Steiner tree metric requires graph features. Add -DKAHYPAR_ENABLE_GRAPH_PARTITIONING_FEATURES=On to your cmake command")
endif()


#################################################################
## Print header with most important infos                      ##
#################################################################

if(CMAKE_BUILD_TYPE)
  # normalize so that exactly the first letter is uppercase
  string(TOUPPER "${CMAKE_BUILD_TYPE}" BUILD_TYPE_UPPER)
  string(TOLOWER "${CMAKE_BUILD_TYPE}" BUILD_TYPE_LOWER)
  string(SUBSTRING "${BUILD_TYPE_UPPER}" 0 1 FIRST_LETTER)
  string(SUBSTRING "${BUILD_TYPE_LOWER}" 1 -1 REMAINDER)
  set(KAHYPAR_BUILD_DESCRIPTION "${FIRST_LETTER}${REMAINDER} Build")
  if (KAHYPAR_ENABLE_ARCH_COMPILE_OPTIMIZATIONS AND NOT BUILD_TYPE_UPPER MATCHES "DEBUG")
    set(KAHYPAR_BUILD_DESCRIPTION "${KAHYPAR_BUILD_DESCRIPTION} + march=native")
  endif()
  if(KAHYPAR_ENABLE_TESTING)
    set(KAHYPAR_TESTING_ENABLED "Enabled")
  else()
    set(KAHYPAR_TESTING_ENABLED "Disabled")
  endif()
  if(BUILD_SHARED_LIBS)
    set(KAHYPAR_LINKING_TYPE "Dynamic")
  else()
    set(KAHYPAR_LINKING_TYPE "Static")
  endif()
  message(STATUS "Mt-KaHyPar: ${KAHYPAR_BUILD_DESCRIPTION}, Tests ${KAHYPAR_TESTING_ENABLED}, ${KAHYPAR_LINKING_TYPE} Linking")
endif()


#################################################################
## Compatibility checks which interact with options            ##
#################################################################

if(KAHYPAR_ENABLE_THREAD_PINNING AND KAHYPAR_DISABLE_HWLOC)
  message(WARNING "Thread pinning disabled since hwloc library is disabled.")
  set(KAHYPAR_ENABLE_THREAD_PINNING FALSE CACHE STRING "" FORCE)
endif()
if(KAHYPAR_USE_THREAD_SANITIZER AND (KAHYPAR_CI_BUILD OR MSVC))
  message(WARNING "Disabling thread sanitizer: not supported when compiling with MSVC")
  set(KAHYPAR_USE_THREAD_SANITIZER FALSE CACHE STRING "" FORCE)
endif()
if(KAHYPAR_USE_ADDRESS_SANITIZER AND KAHYPAR_USE_THREAD_SANITIZER)
  message(WARNING "Disabling address sanitizer since thread sanitizer and address sanitizer can not be used together.")
  set(KAHYPAR_USE_ADDRESS_SANITIZER FALSE CACHE STRING "" FORCE)
endif()

if(UNIX)
  include(CheckIncludeFiles)
  set(CMAKE_REQUIRED_QUIET TRUE)
  set(KAHYPAR_REQUIRED_HEADERS "unistd.h" "sys/mman.h" "sys/ioctl.h")
  check_include_files("${KAHYPAR_REQUIRED_HEADERS}" KAHYPAR_HEADERS_AVAILABLE LANGUAGE CXX)
  if(NOT KAHYPAR_HEADERS_AVAILABLE)
    message(FATAL_ERROR "The following system headers are required, but some are not available: ${KAHYPAR_REQUIRED_HEADERS}")
  endif()

  include(CheckThreadPinning)
  if(KAHYPAR_ENABLE_THREAD_PINNING AND NOT THREAD_PINNING_WORKS)
    message(WARNING "Thread pinning disabled since required system APIs are not available.")
    set(KAHYPAR_ENABLE_THREAD_PINNING FALSE CACHE STRING "" FORCE)
  endif()
elseif(NOT WIN32)
  message(FATAL_ERROR "Only unix-based operating systems and windows are supported.")
endif()


#################################################################
## Options that translate into compile flags                   ##
#################################################################

if(KAHYPAR_DISABLE_ASSERTIONS)
  target_compile_definitions(MtKaHyPar-BuildFlags INTERFACE KAHYPAR_DISABLE_ASSERTIONS)
endif(KAHYPAR_DISABLE_ASSERTIONS)

if(KAHYPAR_USE_STANDARD_ASSERTIONS)
  target_compile_definitions(MtKaHyPar-BuildFlags INTERFACE KAHYPAR_USE_STANDARD_ASSERTIONS)
endif(KAHYPAR_USE_STANDARD_ASSERTIONS)

if(KAHYPAR_ENABLE_HEAVY_PREPROCESSING_ASSERTIONS)
  target_compile_definitions(MtKaHyPar-BuildFlags INTERFACE KAHYPAR_ENABLE_HEAVY_PREPROCESSING_ASSERTIONS)
endif(KAHYPAR_ENABLE_HEAVY_PREPROCESSING_ASSERTIONS)

if(KAHYPAR_ENABLE_HEAVY_COARSENING_ASSERTIONS)
  target_compile_definitions(MtKaHyPar-BuildFlags INTERFACE KAHYPAR_ENABLE_HEAVY_COARSENING_ASSERTIONS)
endif(KAHYPAR_ENABLE_HEAVY_COARSENING_ASSERTIONS)

if(KAHYPAR_ENABLE_HEAVY_INITIAL_PARTITIONING_ASSERTIONS)
  target_compile_definitions(MtKaHyPar-BuildFlags INTERFACE KAHYPAR_ENABLE_HEAVY_INITIAL_PARTITIONING_ASSERTIONS)
endif(KAHYPAR_ENABLE_HEAVY_INITIAL_PARTITIONING_ASSERTIONS)

if(KAHYPAR_ENABLE_HEAVY_REFINEMENT_ASSERTIONS)
  target_compile_definitions(MtKaHyPar-BuildFlags INTERFACE KAHYPAR_ENABLE_HEAVY_REFINEMENT_ASSERTIONS)
endif(KAHYPAR_ENABLE_HEAVY_REFINEMENT_ASSERTIONS)

if(KAHYPAR_USE_64_BIT_IDS)
  target_compile_definitions(MtKaHyPar-BuildFlags INTERFACE KAHYPAR_USE_64_BIT_IDS)
endif(KAHYPAR_USE_64_BIT_IDS)

if(KAHYPAR_ENABLE_THREAD_PINNING)
  target_compile_definitions(MtKaHyPar-BuildFlags INTERFACE KAHYPAR_ENABLE_THREAD_PINNING)
endif(KAHYPAR_ENABLE_THREAD_PINNING)

if(KAHYPAR_ENABLE_EXPERIMENTAL_FEATURES)
  target_compile_definitions(MtKaHyPar-BuildFlags INTERFACE KAHYPAR_ENABLE_EXPERIMENTAL_FEATURES)
endif(KAHYPAR_ENABLE_EXPERIMENTAL_FEATURES)

if(KAHYPAR_ENABLE_GRAPH_PARTITIONING_FEATURES)
  target_compile_definitions(MtKaHyPar-BuildFlags INTERFACE KAHYPAR_ENABLE_GRAPH_PARTITIONING_FEATURES)
endif(KAHYPAR_ENABLE_GRAPH_PARTITIONING_FEATURES)

if(KAHYPAR_ENABLE_QUALITY_FEATURES)
  target_compile_definitions(MtKaHyPar-BuildFlags INTERFACE KAHYPAR_ENABLE_QUALITY_FEATURES)
endif(KAHYPAR_ENABLE_QUALITY_FEATURES)

if(KAHYPAR_ENABLE_HIGHEST_QUALITY_FEATURES)
  if(NOT KAHYPAR_ENABLE_QUALITY_FEATURES)
    message(WARNING "Highest quality features enabled; but highest_quality preset also requires quality features. Consider adding -DKAHYPAR_ENABLE_QUALITY_FEATURES=On")
  endif()
  target_compile_definitions(MtKaHyPar-BuildFlags INTERFACE KAHYPAR_ENABLE_HIGHEST_QUALITY_FEATURES)
endif(KAHYPAR_ENABLE_HIGHEST_QUALITY_FEATURES)

if(KAHYPAR_ENABLE_LARGE_K_PARTITIONING_FEATURES)
  target_compile_definitions(MtKaHyPar-BuildFlags INTERFACE KAHYPAR_ENABLE_LARGE_K_PARTITIONING_FEATURES)
endif(KAHYPAR_ENABLE_LARGE_K_PARTITIONING_FEATURES)

if(KAHYPAR_ENABLE_DETERMINISTIC_FEATURES)
  target_compile_definitions(MtKaHyPar-BuildFlags INTERFACE KAHYPAR_ENABLE_DETERMINISTIC_FEATURES)
endif(KAHYPAR_ENABLE_DETERMINISTIC_FEATURES)

if(KAHYPAR_ENABLE_SOED_METRIC)
  target_compile_definitions(MtKaHyPar-BuildFlags INTERFACE KAHYPAR_ENABLE_SOED_METRIC)
endif(KAHYPAR_ENABLE_SOED_METRIC)

if(KAHYPAR_ENABLE_STEINER_TREE_METRIC)
  target_compile_definitions(MtKaHyPar-BuildFlags INTERFACE KAHYPAR_ENABLE_STEINER_TREE_METRIC)
endif(KAHYPAR_ENABLE_STEINER_TREE_METRIC)

if(KAHYPAR_DISABLE_HWLOC)
  target_compile_definitions(MtKaHyPar-BuildFlags INTERFACE KAHYPAR_DISABLE_HWLOC)
endif()

if(KAHYPAR_DISABLE_PARLAY)
  target_compile_definitions(MtKaHyPar-BuildFlags INTERFACE KAHYPAR_DISABLE_PARLAY)
endif()


#################################################################
## Compile options and specialized builds                      ##
#################################################################

if (CMAKE_SYSTEM_PROCESSOR MATCHES "(x86)|(X86)|(amd64)|(AMD64)")
    set(KAHYPAR_X86 TRUE)
else()
    set(KAHYPAR_X86 FALSE)
endif()

# Add compile flags that enable warnings
if(NOT MSVC)
  target_compile_options(MtKaHyPar-BuildFlags INTERFACE
      -W -Wall -Wextra -Wunused -Wuninitialized -Wfatal-errors -Wcast-qual
      -Woverloaded-virtual -Wredundant-decls -Wno-unused-function
      -Winit-self -pedantic -Wno-unused-function
  )
else()
  target_compile_options(MtKaHyPar-BuildFlags INTERFACE
      /W3
      /wd4267 /wd4244 # percision loss
      /wd4334 # result of 32-bit shift implicitly converted to 64 bits
      /wd4146 # unary minus operator applied to unsigned type
      /permissive-
  )
endif()

if(KAHYPAR_USE_GCOV AND NOT MSVC)
  # add coverage anaylsis compile and link flags
  target_compile_options(MtKaHyPar-BuildFlags INTERFACE -fprofile-arcs -ftest-coverage -fprofile-update=atomic)
  target_link_options(MtKaHyPar-BuildFlags INTERFACE -lgcov --coverage)
endif()

# lld is way faster than ld. If you have it, use it!
find_program(LLD_BIN lld)
if (LLD_BIN AND KAHYPAR_X86)
  message(STATUS "Found and will use LLVM linker " ${LLD_BIN})
  if(MSVC)
    target_link_options(MtKaHyPar-BuildFlags INTERFACE /LINKER:LLD)
  else()
    target_link_options(MtKaHyPar-BuildFlags INTERFACE -fuse-ld=lld)
  endif()
endif()

if(NOT MSVC)
  target_compile_options(MtKaHyPar-BuildFlags INTERFACE
      $<$<CONFIG:Release>:-O3>
      $<$<OR:$<CONFIG:Debug>,$<CONFIG:RelWithDebInfo>>:
          -g3
          -UNDEBUG # keep assertions activated
      >
      $<$<CONFIG:Debug>:-fno-omit-frame-pointer>
  )
else()
  target_compile_options(MtKaHyPar-BuildFlags INTERFACE
      /bigobj
      $<$<CONFIG:Release>:/O2>
      $<$<OR:$<CONFIG:Debug>,$<CONFIG:RelWithDebInfo>>:
          /Zi
          /UNDEBUG # keep assertions activated
      >
      $<$<CONFIG:Debug>:/Oy->
  )
endif()

if(WIN32)
  target_compile_definitions(MtKaHyPar-BuildFlags INTERFACE
      NOMINMAX # disable min/max macros as they clash with the standard library
      NOGDI # avoid pulling in the ERROR macro
      WIN32_LEAN_AND_MEAN # we only need process, thread, file and console support
      _CRT_SECURE_NO_WARNINGS # supress unsafe standard lib function usage warnings
  )
endif()

if(UNIX)
  target_compile_options(MtKaHyPar-BuildFlags INTERFACE $<$<CONFIG:DEBUG>:-fsanitize=undefined>)
  target_link_options(MtKaHyPar-BuildFlags INTERFACE $<$<CONFIG:DEBUG>:-fsanitize=undefined>)
endif()

if (KAHYPAR_X86 AND KAHYPAR_ENABLE_EXTENDED_INSTRUCTIONS)
  include(CheckCXXCompilerFlag)
  include(CheckISAExtensions)
  block()
    set(CMAKE_REQUIRED_QUIET TRUE)
    check_cxx_compiler_flag(-mcx16 KAHYPAR_HAS_MCX16)
  endblock()
  block()
    set(CMAKE_REQUIRED_QUIET TRUE)
    check_cxx_compiler_flag(-mcrc32 KAHYPAR_HAS_CRC32)
  endblock()

  if(KAHYPAR_HAS_MCX16)
    target_compile_options(MtKaHyPar-BuildFlags INTERFACE -mcx16)
  endif()
  if(KAHYPAR_HAS_CRC32)
    target_compile_options(MtKaHyPar-BuildFlags INTERFACE -mcrc32)
  endif()
  if(SUPPORTS_SSE4_2)
    if(NOT MSVC)
      target_compile_options(MtKaHyPar-BuildFlags INTERFACE -msse4.2)
    else()
      target_compile_options(MtKaHyPar-BuildFlags INTERFACE /arch:SSE4.2)
      if(NOT (KAHYPAR_ENABLE_ARCH_COMPILE_OPTIMIZATIONS AND SUPPORTS_AVX))
        # AVX enables unchecked use of popcnt within the STL already
        target_compile_definitions(MtKaHyPar-BuildFlags INTERFACE
            MT_KAHYPAR_MSVC_USE_POPCNT_INTRINSICS
        )
      endif()
    endif()
  endif()
endif()

# check this after include(CheckISAExtensions)
if (KAHYPAR_ENABLE_STEINER_TREE_METRIC AND KAHYPAR_X86
    AND KAHYPAR_ENABLE_EXTENDED_INSTRUCTIONS AND SUPPORTS_SSE4_2)
    # growt requires SSE instructions
    set(KAHYPAR_USE_GROWT TRUE)
else()
    set(KAHYPAR_USE_GROWT FALSE)
endif()
if (KAHYPAR_USE_GROWT AND NOT MSVC AND NOT KAHYPAR_HAS_MCX16)
    # without cmpxchg16b, the 16 byte CAS in growt is a call to libatomic
    set(KAHYPAR_REQUIRES_LIBATOMIC TRUE)
else()
    set(KAHYPAR_REQUIRES_LIBATOMIC FALSE)
endif()

if(KAHYPAR_ENABLE_ARCH_COMPILE_OPTIMIZATIONS)
  if(NOT MSVC)
    target_compile_options(MtKaHyPar-BuildFlags INTERFACE
        $<$<CONFIG:Release>:-march=native -mtune=native>
        $<$<CONFIG:RelWithDebInfo>:-march=native -mtune=native>
    )
  else()
    if(SUPPORTS_AVX)
      # MSVC marks popcnt as generally available only if AVX is supported
      target_compile_options(MtKaHyPar-BuildFlags INTERFACE /arch:AVX)
    endif()
  endif()
endif()

if(KAHYPAR_USE_ADDRESS_SANITIZER AND (NOT KAHYPAR_CI_BUILD))
  if(NOT MSVC)
    target_compile_options(MtKaHyPar-BuildFlags INTERFACE
        $<$<CONFIG:Debug>:-fsanitize=address>
    )
    target_link_options(MtKaHyPar-BuildFlags INTERFACE
        $<$<CONFIG:Debug>:-fsanitize=address>
    )
  else()
    target_compile_options(MtKaHyPar-BuildFlags INTERFACE
        $<$<CONFIG:Debug>:/fsanitize=address>
    )
    target_link_options(MtKaHyPar-BuildFlags INTERFACE
        $<$<CONFIG:Debug>:/fsanitize=address>
    )
  endif()
endif()

if(KAHYPAR_USE_THREAD_SANITIZER)
  target_compile_options(MtKaHyPar-BuildFlags INTERFACE -fsanitize=thread)
  target_link_options(MtKaHyPar-BuildFlags INTERFACE -fsanitize=thread)
endif()


#################################################################
## Setup of dependencies                                       ##
#################################################################

include(FetchContent)
set(KAHYPAR_SHARED_RESOURCES_TAG e01b552d49d9235fadb2dc4ca683e714694946c5)
set(KAHYPAR_WHFC_TAG             d53f175660c54deebc65cdc10ec63a298841fd4c)
set(KAHYPAR_PARLAY_TAG           e1f1dc0ccf930492a2723f7fbef8510d35bf57f5)
set(KAHYPAR_CLI11_VERSION        v2.7.2)
set(KAHYPAR_TBB_VERSION          v2023.1.0)
set(KAHYPAR_GOOGLETEST_VERSION   v1.18.0)
set(KAHYPAR_PYBIND11_VERSION     v3.0.4)

message(STATUS "Fetching dependencies...")

# For the following dependencies we only need the headers. Therefore, we use a non-existing SOURCE_SUBDIR so that
# their CMakeLists.txt is not included. Note that (in contrast to FetchContent_Populate) this allows to use already
# available sources via -DFETCHCONTENT_SOURCE_DIR_<NAME>.
FetchContent_Declare(
  cli11
  GIT_REPOSITORY https://github.com/CLIUtils/CLI11.git
  GIT_TAG        ${KAHYPAR_CLI11_VERSION}
  SOURCE_SUBDIR  do-not-include
)
FetchContent_Declare(
  kahypar-shared-resources
  GIT_REPOSITORY https://github.com/kahypar/kahypar-shared-resources.git
  GIT_TAG        ${KAHYPAR_SHARED_RESOURCES_TAG}
  SOURCE_DIR     ${CMAKE_CURRENT_BINARY_DIR}/external_tools/kahypar-shared-resources
  SOURCE_SUBDIR  do-not-include
)
FetchContent_Declare(
  WHFC
  GIT_REPOSITORY https://github.com/larsgottesbueren/WHFC.git
  GIT_TAG        ${KAHYPAR_WHFC_TAG}
  SOURCE_DIR     ${CMAKE_CURRENT_BINARY_DIR}/external_tools/WHFC
  SOURCE_SUBDIR  do-not-include
)
FetchContent_MakeAvailable(cli11 kahypar-shared-resources WHFC)
# includes of WHFC have the form "WHFC/...", thus the directory must be named WHFC
cmake_path(GET whfc_SOURCE_DIR PARENT_PATH KAHYPAR_WHFC_PARENT_DIR)
target_include_directories(MtKaHyPar-Include INTERFACE
                           ${kahypar-shared-resources_SOURCE_DIR}
                           ${KAHYPAR_WHFC_PARENT_DIR})
target_include_directories(MtKaHyPar-Include SYSTEM INTERFACE ${cli11_SOURCE_DIR}/include)

if(NOT KAHYPAR_DISABLE_PARLAY)
  FetchContent_Declare(
    parlay
    GIT_REPOSITORY https://github.com/cmuparlay/parlaylib.git
    GIT_TAG        ${KAHYPAR_PARLAY_TAG}
    SOURCE_DIR     ${CMAKE_CURRENT_BINARY_DIR}/external_tools/parlay
    SOURCE_SUBDIR  do-not-include
  )
  FetchContent_MakeAvailable(parlay)
  target_include_directories(MtKaHyPar-Include INTERFACE ${parlay_SOURCE_DIR}/include)
  target_compile_options(MtKaHyPar-BuildFlags INTERFACE -DPARLAY_TBB)
endif()


if (KAHYPAR_ENABLE_TESTING)
  FetchContent_Declare(
    googletest EXCLUDE_FROM_ALL SYSTEM
    GIT_REPOSITORY https://github.com/google/googletest.git
    GIT_TAG        ${KAHYPAR_GOOGLETEST_VERSION}
  )
  FetchContent_MakeAvailable(googletest)
  include(gmock)

  add_mtkahypar_library(MtKaHyPar-Test INTERFACE)
  target_link_libraries(MtKaHyPar-Test INTERFACE gmock gtest gtest_main)
endif()
if (KAHYPAR_ENABLE_TESTING OR KAHYPAR_PYTHON)
  enable_testing()
endif()


if(KAHYPAR_DOWNLOAD_TBB)
  # Download TBB library
  FetchContent_Declare(
    TBB EXCLUDE_FROM_ALL SYSTEM
    GIT_REPOSITORY https://github.com/uxlfoundation/oneTBB.git
    GIT_TAG        ${KAHYPAR_TBB_VERSION}
    GIT_SHALLOW    FALSE  # TBB seems to assume that a git repo is present
  )
  block()
    if(KAHYPAR_STATIC_LINK_TBB)
      set(BUILD_SHARED_LIBS OFF)
    else()
      set(BUILD_SHARED_LIBS ON)
    endif()
    set(TBB_TEST OFF CACHE BOOL "")
    if(KAHYPAR_USE_THREAD_SANITIZER)
      set(TBB_SANITIZE "thread" CACHE STRING "" FORCE)
    else()
      unset(TBB_SANITIZE CACHE)
    endif()
    FetchContent_MakeAvailable(TBB)
  endblock()
else()
  if(KAHYPAR_USE_THREAD_SANITIZER)
    message(FATAL_ERROR "Thread sanitizer requires that TBB is built from source. "
      "Add -DKAHYPAR_DOWNLOAD_TBB=On to the cmake build command.")
  endif()
  if(KAHYPAR_STATIC_LINK_TBB)
    message(WARNING "Static linking of TBB requires -DKAHYPAR_DOWNLOAD_TBB=On. Proceeding with dynamic linking.")
  endif()
  # Find system TBB library
  find_package(TBB 2021.5 COMPONENTS tbb tbbmalloc)
  if(NOT TBB_FOUND)
    message(FATAL_ERROR "
      TBB library not found or current TBB version is too old. Install TBB on your system
      or add -DKAHYPAR_DOWNLOAD_TBB=On to the cmake build command.")
  endif()
  get_target_property(KAHYPAR_TBB_INCLUDE_DIRS TBB::tbb INTERFACE_INCLUDE_DIRECTORIES)
  message(STATUS "TBB Version: ${TBB_VERSION_MAJOR}.${TBB_VERSION_MINOR}, TBB Include: ${KAHYPAR_TBB_INCLUDE_DIRS}")
endif()
target_link_libraries(MtKaHyPar-Include INTERFACE TBB::tbb TBB::tbbmalloc)


# Find HWLOC Library
if(NOT KAHYPAR_DISABLE_HWLOC)
  if(KAHYPAR_STATIC_LINK_DEPENDENCIES)
    message(WARNING "Static linking of hwloc is not supported. Consider using -DKAHYPAR_DISABLE_HWLOC=On to remove the dependency.")
  endif()
  include(DetectHwloc)
  if(NOT TARGET HWLOC::hwloc)
    message(FATAL_ERROR "Hwloc library not found. Install hwloc on your system.")
  endif()
  target_link_libraries(MtKaHyPar-Include INTERFACE HWLOC::hwloc)
endif()


#################################################################
## Include the source code and targets via subdirectories      ##
#################################################################

if(KAHYPAR_PYTHON)
  if (NOT BUILD_SHARED_LIBS)
    message(SEND_ERROR "Python interface must be built as shared library. To do so, add -DBUILD_SHARED_LIBS=On to your cmake command.")
  endif()
  add_subdirectory(python)
endif()
if (KAHYPAR_ENABLE_TESTING)
  add_subdirectory(tests)
endif()

add_subdirectory(mt-kahypar/application)
add_subdirectory(tools)
add_subdirectory(lib)
add_subdirectory(dependencies)
add_subdirectory(mt-kahypar)

# export target for C interface
add_mtkahypar_library(MtKaHyPar::mtkahypar ALIAS mtkahypar)

if(KAHYPAR_MERGE_STATIC_LIBRARIES)
  include(MergeStaticLibraries)
endif()


#################################################################
## Installation                                                ##
#################################################################

# only create installation targets if this is the top level project
if(${CMAKE_SOURCE_DIR} STREQUAL ${CMAKE_CURRENT_SOURCE_DIR})
  if(UNIX AND CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
    # set default installation prefix if not user-defined
    set(CMAKE_INSTALL_PREFIX "/usr/" CACHE STRING "" FORCE)
  endif()

  if(KAHYPAR_INSTALL_CLI)
    # CLI installation target
    include(GNUInstallDirs)
    set_target_properties(MtKaHyPar-CLI PROPERTIES OUTPUT_NAME mtkahypar)
    install(TARGETS MtKaHyPar-CLI
      RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
      RENAME mtkahypar
      COMPONENT MtKaHyPar_CLI)
    add_custom_target(install-mtkahypar-cli
      ${CMAKE_COMMAND}
      -DBUILD_TYPE=${CMAKE_BUILD_TYPE}
      -DCMAKE_INSTALL_COMPONENT=MtKaHyPar_CLI
      -P ${CMAKE_BINARY_DIR}/cmake_install.cmake
      DEPENDS MtKaHyPar-CLI)
  endif()

  if(NOT WIN32 AND BUILD_SHARED_LIBS)
    # library installation target
    include(SetupInstallation)
  endif()

  if(KAHYPAR_BUILD_DEBIAN_PACKAGE)
    # packaging via CPack
    include(SetupCPack)
  endif()

  if(DEFINED KAHYPAR_TBB_DIR)
    # remove "\" on windows builds
    cmake_path(CONVERT "${KAHYPAR_TBB_DIR}" TO_CMAKE_PATH_LIST KAHYPAR_TBB_DIR)
  endif()
  if(KAHYPAR_SETUP_PYTHON AND DEFINED KAHYPAR_TBB_DIR)
    # preparation for python wheel
    message(STATUS "Setting up Python build; version = ${PROJECT_VERSION}${MT_KAHYPAR_VERSION_SUFFIX}")
    configure_file(${CMAKE_CURRENT_SOURCE_DIR}/pyproject.toml.in ${CMAKE_CURRENT_SOURCE_DIR}/pyproject.toml @ONLY)
  endif()
  if(KAHYPAR_SETUP_RUST)
    # preparation for rust crate
    include(SetupRust)
  endif()
  if(DEFINED KAHYPAR_LINK_INFO_FILE)
    # used by the build script of the rust crate
    include(WriteLinkInfo)
  endif()
  if(KAHYPAR_PYTHON AND DEFINED SKBUILD_PROJECT_NAME)
    # build python wheel
    if(NOT KAHYPAR_DOWNLOAD_TBB OR NOT DEFINED KAHYPAR_TBB_DIR)
      message(FATAL_ERROR "TBB must be built from source for python wheel and KAHYPAR_TBB_DIR must be specified.")
    endif()
    message(STATUS "Python wheel build enabled, installing TBB to ${KAHYPAR_TBB_DIR}")

    install(TARGETS mtkahypar_python
      DESTINATION .
      COMPONENT MtKaHyPar_Python)
    install(TARGETS tbb tbbmalloc
      DESTINATION ${KAHYPAR_TBB_DIR}
      COMPONENT MtKaHyPar_Python)
  endif()
endif()

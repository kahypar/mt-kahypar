# Script that merges the static mtkahypar library with TBB into a single library (target mtkahypar_merged). On Linux
# and macOS, all symbols except for the C interface are hidden. Otherwise, the symbols (especially of TBB) might clash
# with other libraries that are part of the same program.
#
# Sets KAHYPAR_MERGED_LIBRARY to the path of the library, if this is supported.

unset(KAHYPAR_MERGED_LIBRARY)
if(BUILD_SHARED_LIBS OR NOT KAHYPAR_DOWNLOAD_TBB OR NOT KAHYPAR_STATIC_LINK_TBB)
  message(FATAL_ERROR "KAHYPAR_MERGE_STATIC_LIBRARIES requires that both Mt-KaHyPar and TBB are static libraries.")
endif()

set(MERGED_OBJECT "${CMAKE_CURRENT_BINARY_DIR}/mtkahypar_merged.o")
set(MERGED_LIBRARY "${CMAKE_CURRENT_BINARY_DIR}/lib/libmtkahypar_merged.a")
set(STATIC_LIBRARIES $<TARGET_FILE:mtkahypar> $<TARGET_FILE:tbb> $<TARGET_FILE:tbbmalloc>)
set(MERGE_COMMANDS "")

if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
  find_program(KAHYPAR_LD_BFD NAMES ld.bfd ld)
  if(KAHYPAR_LD_BFD)
    execute_process(COMMAND ${KAHYPAR_LD_BFD} --help OUTPUT_VARIABLE LD_HELP ERROR_QUIET)
  endif()
  if(CMAKE_OBJCOPY AND "${LD_HELP}" MATCHES "--force-group-allocation")
    # Symbols with unique binding can't be converted to local symbols. TBB is affected by this as well.
    target_compile_options(MtKaHyPar-BuildFlags INTERFACE $<$<CXX_COMPILER_ID:GNU>:-fno-gnu-unique>)
    target_compile_options(tbb PRIVATE $<$<CXX_COMPILER_ID:GNU>:-fno-gnu-unique>)
    target_compile_options(tbbmalloc PRIVATE $<$<CXX_COMPILER_ID:GNU>:-fno-gnu-unique>)

    # Resolving COMDAT groups is strictly necessary: if any other library contains the same group (e.g., due to using
    # the same template), the linker might discard our copy even though it is still referenced by local symbols.
    list(APPEND MERGE_COMMANDS
      COMMAND ${KAHYPAR_LD_BFD} -r --force-group-allocation -o ${MERGED_OBJECT}
              --whole-archive $<TARGET_FILE:mtkahypar> --no-whole-archive $<TARGET_FILE:tbb> $<TARGET_FILE:tbbmalloc>
      COMMAND ${CMAKE_OBJCOPY} --wildcard "--keep-global-symbol=mt_kahypar_*" ${MERGED_OBJECT})
  endif()
elseif(APPLE)
  list(APPEND MERGE_COMMANDS
    COMMAND ${CMAKE_CXX_COMPILER} -r -nostdlib -o ${MERGED_OBJECT}
            "$<$<BOOL:${CMAKE_OSX_DEPLOYMENT_TARGET}>:-mmacosx-version-min=${CMAKE_OSX_DEPLOYMENT_TARGET}>"
            "-Wl,-exported_symbol,_mt_kahypar_*" "-Wl,-force_load,$<TARGET_FILE:mtkahypar>"
            $<TARGET_FILE:tbb> $<TARGET_FILE:tbbmalloc>)
endif()

if(MSVC AND CMAKE_AR)
  # The TBB headers would add a dependency on tbb12.lib, which does not exist for the user of the merged library.
  target_compile_definitions(MtKaHyPar-BuildFlags INTERFACE
    __TBB_NO_IMPLICIT_LINKAGE=1 __TBBMALLOC_NO_IMPLICIT_LINKAGE=1)
  # Do not emit unreferenced inline functions, which more than halves the size of the library.
  target_compile_options(MtKaHyPar-BuildFlags INTERFACE /Zc:inline)
  set(MERGED_LIBRARY "${CMAKE_CURRENT_BINARY_DIR}/lib/mtkahypar_merged.lib")
  # hiding the symbols is not possible (but they are renamed for the prebuilt library, see rust/xtask/src/shorten.rs)
  set(MERGE_COMMANDS COMMAND ${CMAKE_AR} /NOLOGO /OUT:${MERGED_LIBRARY} ${STATIC_LIBRARIES})
elseif(MERGE_COMMANDS)
  list(APPEND MERGE_COMMANDS
    COMMAND ${CMAKE_COMMAND} -E rm -f ${MERGED_LIBRARY}
    COMMAND ${CMAKE_AR} crs ${MERGED_LIBRARY} ${MERGED_OBJECT}
    COMMAND ${CMAKE_COMMAND} -E rm -f ${MERGED_OBJECT})
else()
  message(WARNING "Merging the static libraries is not supported with this system or toolchain.")
endif()

if(MERGE_COMMANDS)
  set(KAHYPAR_MERGED_LIBRARY ${MERGED_LIBRARY})
  add_custom_command(
    OUTPUT ${KAHYPAR_MERGED_LIBRARY}
    COMMAND ${CMAKE_COMMAND} -E make_directory ${CMAKE_CURRENT_BINARY_DIR}/lib
    ${MERGE_COMMANDS}
    DEPENDS mtkahypar tbb tbbmalloc
    COMMENT "Merging static libraries"
    COMMAND_EXPAND_LISTS
    VERBATIM)
  add_custom_target(mtkahypar_merged DEPENDS ${KAHYPAR_MERGED_LIBRARY})
endif()

# Script that merges the static mtkahypar library with TBB into a single library (target mtkahypar_merged), where all
# symbols except for the C interface are hidden. Otherwise, the symbols (especially of TBB) might clash with other
# libraries that are part of the same program.
#
# Sets KAHYPAR_MERGED_LIBRARY to the path of the library, if this is supported.

unset(KAHYPAR_MERGED_LIBRARY)
find_program(KAHYPAR_LD_BFD NAMES ld.bfd ld)
if(KAHYPAR_LD_BFD)
  execute_process(COMMAND ${KAHYPAR_LD_BFD} --help OUTPUT_VARIABLE LD_HELP ERROR_QUIET)
endif()

if(BUILD_SHARED_LIBS OR NOT KAHYPAR_DOWNLOAD_TBB OR NOT KAHYPAR_STATIC_LINK_TBB)
  message(FATAL_ERROR "KAHYPAR_HIDE_STATIC_SYMBOLS requires that both Mt-KaHyPar and TBB are static libraries.")
elseif(NOT CMAKE_SYSTEM_NAME STREQUAL "Linux" OR NOT CMAKE_OBJCOPY OR NOT "${LD_HELP}" MATCHES "--force-group-allocation")
  message(WARNING "Hiding symbols of the static library is only supported on Linux with GNU binutils.")
else()
  # Symbols with unique binding can't be converted to local symbols. TBB is affected by this as well.
  foreach(TARGET_NAME MtKaHyPar-BuildFlags tbb tbbmalloc)
    get_target_property(TARGET_TYPE ${TARGET_NAME} TYPE)
    if(TARGET_TYPE STREQUAL "INTERFACE_LIBRARY")
      set(TARGET_SCOPE INTERFACE)
    else()
      set(TARGET_SCOPE PRIVATE)
    endif()
    target_compile_options(${TARGET_NAME} ${TARGET_SCOPE} $<$<CXX_COMPILER_ID:GNU>:-fno-gnu-unique>)
  endforeach()

  set(MERGED_OBJECT "${CMAKE_CURRENT_BINARY_DIR}/mtkahypar_merged.o")
  set(KAHYPAR_MERGED_LIBRARY "${CMAKE_CURRENT_BINARY_DIR}/lib/libmtkahypar_merged.a")
  add_custom_command(
    OUTPUT ${KAHYPAR_MERGED_LIBRARY}
    # Resolving COMDAT groups is strictly necessary: if any other library contains the same group (e.g., due to using
    # the same template), the linker might discard our copy even though it is still referenced by local symbols.
    COMMAND ${KAHYPAR_LD_BFD} -r --force-group-allocation -o ${MERGED_OBJECT}
            --whole-archive $<TARGET_FILE:mtkahypar> --no-whole-archive $<TARGET_FILE:tbb> $<TARGET_FILE:tbbmalloc>
    COMMAND ${CMAKE_OBJCOPY} --wildcard "--keep-global-symbol=mt_kahypar_*" ${MERGED_OBJECT}
    COMMAND ${CMAKE_COMMAND} -E rm -f ${KAHYPAR_MERGED_LIBRARY}
    COMMAND ${CMAKE_AR} crs ${KAHYPAR_MERGED_LIBRARY} ${MERGED_OBJECT}
    COMMAND ${CMAKE_COMMAND} -E rm -f ${MERGED_OBJECT}
    DEPENDS mtkahypar tbb tbbmalloc
    COMMENT "Merging static libraries"
    VERBATIM)
  add_custom_target(mtkahypar_merged DEPENDS ${KAHYPAR_MERGED_LIBRARY})
endif()

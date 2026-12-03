# Script that writes all libraries which are necessary to link the (static) mtkahypar library to a file, and creates
# a target mtkahypar_link_libraries for building them. This is used by the build script of the Rust bindings.
#
# Each line has the format <type>|<linker file>|<directory of the library file>. For the type SYSTEM_LIBRARY, only the
# name of the library is given, and for LINK_DIRECTORY only the directory.

if(NOT CMAKE_CONFIGURATION_TYPES AND NOT CMAKE_BUILD_TYPE)
  message(FATAL_ERROR "Writing the link info requires a build type.")
endif()

set(LINK_INFO "")
add_custom_target(mtkahypar_link_libraries DEPENDS mtkahypar)
if(KAHYPAR_MERGED_LIBRARY)
  # already contains TBB
  add_dependencies(mtkahypar_link_libraries mtkahypar_merged)
  cmake_path(GET KAHYPAR_MERGED_LIBRARY PARENT_PATH MERGED_LIBRARY_DIR)
  string(APPEND LINK_INFO "STATIC_LIBRARY|${KAHYPAR_MERGED_LIBRARY}|${MERGED_LIBRARY_DIR}\n")
else()
  foreach(LINK_TARGET mtkahypar TBB::tbb TBB::tbbmalloc)
    string(APPEND LINK_INFO
      "$<TARGET_PROPERTY:${LINK_TARGET},TYPE>|$<TARGET_LINKER_FILE:${LINK_TARGET}>|$<TARGET_FILE_DIR:${LINK_TARGET}>\n")
  endforeach()
endif()
if(NOT KAHYPAR_DISABLE_HWLOC)
  string(APPEND LINK_INFO "SYSTEM_LIBRARY|hwloc|\n")
endif()
if(KAHYPAR_USE_GROWT AND NOT MSVC AND NOT KAHYPAR_HAS_MCX16)
  string(APPEND LINK_INFO "SYSTEM_LIBRARY|atomic|\n")
endif()
# The C++ runtime (e.g., stdc++ or c++), since rustc links via the C compiler. Like cmake does for mixed languages, these
# are the libraries that the C++ compiler adds in addition to the C compiler.
set(CXX_RUNTIME_LIBRARIES ${CMAKE_CXX_IMPLICIT_LINK_LIBRARIES})
list(REMOVE_DUPLICATES CXX_RUNTIME_LIBRARIES)
if(CMAKE_C_IMPLICIT_LINK_LIBRARIES)
  list(REMOVE_ITEM CXX_RUNTIME_LIBRARIES ${CMAKE_C_IMPLICIT_LINK_LIBRARIES})
endif()
foreach(LIBRARY IN LISTS CXX_RUNTIME_LIBRARIES)
  string(APPEND LINK_INFO "SYSTEM_LIBRARY|${LIBRARY}|\n")
endforeach()
# All directories, since rustc might use another C compiler than cmake (default directories are skipped by the build
# script). Otherwise, an unrelated version of the runtime might be found, e.g., for a compiler in /opt.
foreach(DIRECTORY IN LISTS CMAKE_CXX_IMPLICIT_LINK_DIRECTORIES)
  string(APPEND LINK_INFO "LINK_DIRECTORY||${DIRECTORY}\n")
endforeach()
file(GENERATE OUTPUT "${KAHYPAR_LINK_INFO_FILE}" CONTENT "${LINK_INFO}" CONDITION $<CONFIG:Release>)

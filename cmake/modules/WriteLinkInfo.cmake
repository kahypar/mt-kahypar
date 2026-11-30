# Script that writes all libraries which are necessary to link the (static) mtkahypar library to a file, and creates
# a target mtkahypar_link_libraries for building them. This is used by the build script of the Rust bindings.
#
# Each line has the format <type>|<linker file>|<directory of the library file>.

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
file(GENERATE OUTPUT "${KAHYPAR_LINK_INFO_FILE}" CONTENT "${LINK_INFO}" CONDITION $<CONFIG:Release>)

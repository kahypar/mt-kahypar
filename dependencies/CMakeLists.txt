target_include_directories(MtKaHyPar-Include INTERFACE
  ${CMAKE_CURRENT_SOURCE_DIR}
)

if(KAHYPAR_USE_GROWT)
  target_compile_definitions(MtKaHyPar-BuildFlags INTERFACE KAHYPAR_USE_GROWT)
  if(NOT MSVC AND NOT KAHYPAR_HAS_MCX16)
    # without cmpxchg16b, the 16 byte CAS in growt is a call to libatomic
    target_link_libraries(MtKaHyPar-BuildFlags INTERFACE atomic)
  endif()
endif()

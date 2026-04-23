set(_sources     Prob.cpp Prob_error.cpp)
set(_input_files inputs inputs.summit inputs_gimlet_in_transit.dsc)
list(APPEND _input_files inputs_nohydro.rt inputs.rt inputs.rt.garuda)
list(APPEND _input_files 32.nyx 64sssss_20mpc.nyx TREECOOL_middle)
list(APPEND _input_files ascent_actions_nohydro.yaml ascent_actions.yaml ascent_actions_slicefile.yaml)

# setup_nyx_executable(_sources _input_files)
nyx_setup_executable(_sources _input_files)

if (Nyx_HENSON)
   set(_hx_name henson_nyx_LyA)

   add_library(${_hx_name} SHARED)
   target_sources(${_hx_name} PRIVATE ${_sources} ${NYX_DEFAULT_MAIN})
   target_link_libraries(${_hx_name} PRIVATE nyxcore)
   target_include_directories(${_hx_name} PRIVATE ${CMAKE_CURRENT_LIST_DIR})

   set_target_properties(${_hx_name}
      PROPERTIES
      PREFIX ""
      SUFFIX ".hx"
      LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

   set(_linker_flags "-Wl,--export-dynamic")
   set(_linker_flags "${_linker_flags} -Wl,-u,henson_set_contexts,-u,henson_set_namemap")
   set_target_properties(${_hx_name} PROPERTIES LINK_FLAGS ${_linker_flags})
endif ()

unset(_sources)
unset(_input_files)

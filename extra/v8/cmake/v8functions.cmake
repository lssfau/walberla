#######################################################################################################################
#
# Set the compilation language of source files to the current waLBerla GPU language,
# and modifies the compilation options of the given source files to accomodate the portable waLBerla runtime library.
#
#######################################################################################################################

function(walberla_set_gpu_language FILES)
    if(WALBERLA_BUILD_WITH_CUDA)
        set_source_files_properties (${FILES} PROPERTIES LANGUAGE CUDA)
    elseif(WALBERLA_BUILD_WITH_HIP)
        set_source_files_properties (${FILES} PROPERTIES LANGUAGE HIP)
    endif()
endfunction()

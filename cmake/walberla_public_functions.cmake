#######################################################################################################################
#
# Links all files in current source dir matching a globbing expression to the build directory
#
# first parameter is glob expression
#
# Typical usage: link all parameter files in same folder as the binary was produced
#                Assuming the parameter files end with prm, write this to your CMakeLists in the
#                app or test folder:
#                waLBerla_link_files_to_builddir( "*.prm" )
#
# Symlinking works only under linux, on windows the files are copied. For in-source builds this does nothing.
#
#######################################################################################################################

function(waLBerla_link_files_to_builddir globExpression)

    # don't need links for in-source builds
    if(CMAKE_CURRENT_SOURCE_DIR STREQUAL "${CMAKE_CURRENT_BINARY_DIR}")
        return ()
    endif()

    file (GLOB filesToLink
          RELATIVE ${CMAKE_CURRENT_SOURCE_DIR}
          ${globExpression}
    )

    foreach(f ${filesToLink})
        if(CMAKE_HOST_SYSTEM_NAME STREQUAL "Windows")
            configure_file (${f} ${f} COPYONLY)
        else()
            execute_process (COMMAND ${CMAKE_COMMAND} -E create_symlink ${CMAKE_CURRENT_SOURCE_DIR}/${f}
                                     ${CMAKE_CURRENT_BINARY_DIR}/${f}
            )
        endif()

    endforeach()

endfunction(waLBerla_link_files_to_builddir)
#######################################################################################################################
#
#######################################################################################################################

#######################################################################################################################
#
# Group Files for an IDE like VS
#
# Keywords:
#     FILES     all files which are in a certain group
# Example:
#     file        ( GLOB_RECURSE sourceFiles "*.h" "*.c" )
#     group_files ( "Source Files" FILES ${sourceFiles} )
#
#######################################################################################################################
function(group_files group)
    set (options)
    set (oneValueArgs)
    set (multiValueArgs FILES)
    cmake_parse_arguments (
        ARG
        "${options}"
        "${oneValueArgs}"
        "${multiValueArgs}"
        ${ARGN}
    )

    foreach(filename ${ARG_FILES})
        file (RELATIVE_PATH rel ${CMAKE_CURRENT_SOURCE_DIR} ${filename})
        if(rel MATCHES ".*/.*")
            # subdirectory found -> add to subdirectory
            get_filename_component (dir ${rel} PATH)
            # replace slashes by some underscores to use path as variable name
            # -> you are allowed to use at max two underscores in your folder name
            string (REGEX REPLACE "/" "___" subname ${dir})
            list (APPEND subfiles${subname} ${filename})
            list (APPEND subnames ${subname})
        else()
            # no subdirectory found -> add to normal group
            list (APPEND files ${filename})
        endif()
    endforeach()

    if(subnames)
        list (REMOVE_DUPLICATES subnames)
    endif()

    foreach(subname ${subnames})
        string (REGEX REPLACE "___" "\\\\" subgroup ${subname})
        #message( STATUS " Group: ${group}\\${subgroup} and files: ${subfiles${subname}}" )
        source_group ("${group}\\${subgroup}" FILES ${subfiles${subname}})
    endforeach()
    #message( STATUS " Group: ${group} and files: ${files}" )
    source_group ("${group}" FILES ${files})
endfunction(group_files)
#######################################################################################################################

#######################################################################################################################
#
# Sets version number of waLberla
#
# Example:
#
#######################################################################################################################
function(set_version VERSION_MAJOR VERSION_PATCH)
    set (WALBERLA_MAJOR_VERSION
         ${VERSION_MAJOR}
         CACHE STRING "waLBerla major version" FORCE
    )
    set (WALBERLA_PATCH_LEVEL
         ${VERSION_PATCH}
         CACHE STRING "waLBerla patch level" FORCE
    )
    set (WALBERLA_VERSION
         "${VERSION_MAJOR}.${VERSION_PATCH}"
         CACHE STRING "waLBerla version" FORCE
    )
    mark_as_advanced (WALBERLA_MAJOR_VERSION WALBERLA_PATCH_LEVEL)
endfunction()
#######################################################################################################################

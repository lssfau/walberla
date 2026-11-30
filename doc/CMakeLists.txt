#   SPDX-License-Identifier: GPL-3.0-or-later
#   SPDX-FileCopyrightText: 2026 Frederik Hennig <frederik.hennig@fau.de>

###################################################################################################
#
# waLBerla Documentation Pages
#
###################################################################################################


###################################################################################################
# Populate Doxygen Inputs
###################################################################################################

set(CACHE{_walberla_doxygen_inputs} TYPE INTERNAL VALUE "")

function(walberla_add_doxygen_inputs)
    set(_inputs $CACHE{_walberla_doxygen_inputs})
    foreach(_directory ${ARGV})
        file(REAL_PATH ${_directory} _abs_directory)
        list(APPEND _inputs ${_abs_directory})
    endforeach()
    set(CACHE{_walberla_doxygen_inputs} TYPE INTERNAL VALUE ${_inputs})
endfunction()

###################################################################################################
# Internal Utilities
###################################################################################################

function(_get_release_note result_var)
    # Find out if the current revision is a release or not
    execute_process (
        COMMAND git describe --tags --exact-match
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        OUTPUT_VARIABLE GIT_TAG
        OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET
        RESULT_VARIABLE TAG_RESULT
    )

    if(TAG_RESULT EQUAL 0 AND GIT_TAG STREQUAL "v${WALBERLA_VERSION}")
        set (${result_var} "\\include{doc} release.dox")
    else()
        set (${result_var} "\\include{doc} development.dox")
    endif()
    
    return(PROPAGATE ${result_var})
endfunction()

###################################################################################################
# Build Documentation
###################################################################################################

add_custom_target (walberla_doc)

#[[
    Set up Doxygen HTML target
#]]
function(walberla_prepare_doxygen_target)
    find_package (Doxygen 1.15)

    if(NOT DOXYGEN_FOUND)
        message(WARNING "Doxygen is not available - not building C++ documentation")
        return()
    endif()

    include (FetchContent)
    FetchContent_Declare (
        doxygen-awesome-css
        URL https://github.com/jothepro/doxygen-awesome-css/archive/refs/heads/main.zip
        DOWNLOAD_EXTRACT_TIMESTAMP TRUE
    )
    FetchContent_MakeAvailable (doxygen-awesome-css)
    FetchContent_GetProperties (doxygen-awesome-css SOURCE_DIR AWESOME_CSS_DIR)

    set (DOXYGEN_HTML_HEADER ${walberla_SOURCE_DIR}/doc/header.html)
    set (DOXYGEN_HTML_FOOTER ${walberla_SOURCE_DIR}/doc/footer.html)
    set (DOXYGEN_HTML_OUTPUT "html")

    _get_release_note(RELEASE_NOTE)
    configure_file (${walberla_SOURCE_DIR}/doc/Mainpage.dox.in ${walberla_BINARY_DIR}/doc/input/Mainpage.dox @ONLY)

    set(WALBERLA_DOXYGEN_INPUTS_LIST $CACHE{_walberla_doxygen_inputs})
    list(JOIN WALBERLA_DOXYGEN_INPUTS_LIST " " WALBERLA_DOXYGEN_INPUTS)

    configure_file (${walberla_SOURCE_DIR}/doc/doxygen.in ${walberla_BINARY_DIR}/doc/doxygen.cfg @ONLY)

    add_custom_target (
        walberla_doxygen
        ${DOXYGEN_EXECUTABLE} ${walberla_BINARY_DIR}/doc/doxygen.cfg
        COMMENT "Generating API documentation with Doxygen"
        VERBATIM
    )
    add_dependencies (walberla_doc walberla_doxygen)
endfunction()

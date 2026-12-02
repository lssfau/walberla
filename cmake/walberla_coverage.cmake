#   SPDX-License-Identifier: GPL-3.0-or-later
#   SPDX-FileCopyrightText: 2026 Frederik Hennig <frederik.hennig@fau.de>

###################################################################################################
#
# Code Coverage Analysis of waLBerla's Modules
#
#
#   - For each target for which coverage information should be collected,
#     link against `walberla::coverage` to set the corresponding compiler options
#   - Use `walberla_cover_directories` to register source directories whose contents should be
#     included in the coverage analysis
#   - To generate the coverage report, first compile and run the code to be analyzed.
#     Then, invoke the `walberla_coverage_report` target (e.g. `make walberla_coverage_report`) to
#     produce the HTML and XML reports. They will be placed at `<build>/coverage_report/index.html`
#     and `<build>/coverage_report/coverage.xml`.
#
###################################################################################################

add_library( walberla_coverage INTERFACE )
add_library( walberla::coverage ALIAS walberla_coverage )
install( TARGETS walberla_coverage EXPORT walberla-targets )

target_compile_options(
    walberla_coverage
    INTERFACE 
    # line coverage for gcov
    "$<$<AND:$<COMPILE_LANG_AND_ID:CXX,GNU>,$<BOOL:${WALBERLA_BUILD_WITH_GCOV}>>:--coverage>"
)
target_link_options(
    walberla_coverage
    INTERFACE
    # GCC: runtime of gcov
    "$<$<AND:$<LINK_LANG_AND_ID:CXX,GNU>,$<BOOL:${WALBERLA_BUILD_WITH_GCOV}>>:--coverage>"
)

set(CACHE{walberla_coverage_source_directories} TYPE INTERNAL VALUE "")

function(walberla_cover_directories)
    set(_directories $CACHE{walberla_coverage_source_directories})
    foreach(_directory ${ARGV})
        file(REAL_PATH ${_directory} _abs_directory)
        list(APPEND _directories ${_abs_directory})
    endforeach()
    set(CACHE{walberla_coverage_source_directories} TYPE INTERNAL VALUE ${_directories})
endfunction()

function(walberla_add_coverage_report_target)
    set(_directory_filters $CACHE{walberla_coverage_source_directories})
    list(TRANSFORM _directory_filters PREPEND "-f=")

    add_custom_target(
        walberla_coverage_report
        ${CMAKE_COMMAND} -E make_directory ${walberla_BINARY_DIR}/coverage_report
        COMMAND
        gcovr
        -r ${walberla_SOURCE_DIR}
        ${_directory_filters}
        --print-summary
        --html-details ${walberla_BINARY_DIR}/coverage_report/index.html
        --cobertura ${walberla_BINARY_DIR}/coverage_report/coverage.xml
        ${walberla_BINARY_DIR}
    )
endfunction()

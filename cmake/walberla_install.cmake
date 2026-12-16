#   SPDX-License-Identifier: GPL-3.0-or-later
#   SPDX-FileCopyrightText: 2026 Frederik Hennig <frederik.hennig@fau.de>

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

if( WALBERLA_BUILD_WITH_LIKWID_MARKERS )
    install(
        CODE
        "message(FATAL_ERROR \"waLBerla is built with likwid-markers enabled. Due to a bug in the likwid CMake package this build of waLBerla cannot be installed.\")"
    )
endif()

function(walberla_finalize_install)
    if( WALBERLA_BUILD_WITH_LIKWID_MARKERS )
        return()
    endif()

    set(INSTALL_INCLUDEDIR ${CMAKE_INSTALL_INCLUDEDIR})
    set(INSTALL_LIBDIR ${CMAKE_INSTALL_LIBDIR}/walberla)
    set(INSTALL_DATADIR ${CMAKE_INSTALL_DATADIR}/walberla)

    configure_package_config_file(
        ${walberla_SOURCE_DIR}/cmake/pkg/walberla-config.cmake.in
        ${walberla_BINARY_DIR}/pkg/walberla-config.cmake
        INSTALL_DESTINATION ${INSTALL_DATADIR}
        PATH_VARS
        INSTALL_INCLUDEDIR
        INSTALL_LIBDIR
        INSTALL_DATADIR
    )

    write_basic_package_version_file(
        ${walberla_BINARY_DIR}/pkg/walberla-config-version.cmake
        VERSION ${walberla_VERSION}
        COMPATIBILITY SameMinorVersion
    )

    #   Each library target must register itself with the `walberla-targets` export set
    #   Note: Targets should set their `EXPORT_NAME` property to their unqualified name
    #   (e.g. `gpu` instead of `walberla_gpu`)
    #   because this call adds the `walberla::` namespace prefix
    install(
        EXPORT walberla-targets
        NAMESPACE walberla::
        DESTINATION ${INSTALL_DATADIR}
    )

    install(
        FILES
        ${walberla_BINARY_DIR}/pkg/walberla-config.cmake
        ${walberla_BINARY_DIR}/pkg/walberla-config-version.cmake
        ${walberla_SOURCE_DIR}/cmake/walberla_dependencies.cmake
        ${walberla_SOURCE_DIR}/cmake/walberla_public_functions.cmake
        DESTINATION ${INSTALL_DATADIR}
    )

    if(WALBERLA_BUILD_WITH_CODEGEN)
        install(
            FILES
            ${walberla_SOURCE_DIR}/extra/legacy_codegen/cmake/codegen.cmake
            DESTINATION ${INSTALL_DATADIR}
        )

        install(
            DIRECTORY
            ${walberla_SOURCE_DIR}/extra/legacy_codegen/src
            DESTINATION
            ${INSTALL_DATADIR}/legacy_codegen
        )
    endif()

    if(WALBERLA_ENABLE_V8CORE)
        install(
            DIRECTORY
            ${walberla_SOURCE_DIR}/extra/v8/cmake
            DESTINATION
            ${INSTALL_DATADIR}/v8
        )
    endif()

    if(WALBERLA_ENABLE_SWEEPGEN)
        install(
            FILES
            ${walberla_SOURCE_DIR}/extra/sweepgen/pyproject.toml
            DESTINATION
            ${INSTALL_DATADIR}/sweepgen
        )

        install(
            DIRECTORY
            ${walberla_SOURCE_DIR}/extra/sweepgen/src/sweepgen
            DESTINATION
            ${INSTALL_DATADIR}/sweepgen/src/
        )

        install(
            DIRECTORY
            ${walberla_SOURCE_DIR}/extra/sweepgen/cmake
            DESTINATION
            ${INSTALL_DATADIR}/sweepgen/
        )
    endif()

    if( WALBERLA_USE_FETCHCONTENT )
        install(
            CODE
            "message(WARNING \"waLBerla was built with FetchContent enabled. Dependencies that were pulled using FetchContent will not be available after installation!\")"
        )
    endif()
endfunction()

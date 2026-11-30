walberla_link_files_to_builddir( *.prm )
waLBerla_link_geometry_to_builddir(cube.obj)

set( TestApp TestBoundaryLinks )

waLBerla_add_test_executable( ${TestApp} )
if( WALBERLA_BUILD_WITH_HIP) 
    walberla_set_gpu_language( ${TestApp}.cpp )
endif()
target_sources( ${TestApp} PRIVATE ${TestApp}.cpp )

walberla_generate_sources(
    ${TestApp}
    SCRIPTS ${TestApp}.py
    AUTO_LANGUAGE
)

target_link_libraries(
    ${TestApp}
    PRIVATE
    walberla::walberla
    walberla::v8
)

if( WALBERLA_BUILD_WITH_OPENMESH )
    target_link_libraries(
            ${TestApp}
            PRIVATE
            walberla::mesh
    )
endif()

waLBerla_execute_test(NAME ${TestApp} COMMAND ${TestApp})
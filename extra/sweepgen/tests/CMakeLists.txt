
set( TestApp TestSweepGeneration )

if( WALBERLA_BUILD_WITH_HIP) 
    walberla_set_gpu_language( ${TestApp}.cpp )
endif()
waLBerla_add_test_executable( ${TestApp} ${TestApp}.cpp )
walberla_generate_sources( ${TestApp} SCRIPTS ${TestApp}.py AUTO_LANGUAGE )
target_link_libraries( ${TestApp} PRIVATE walberla::walberla walberla::v8 )

walberla_v8_add_tests(
    ${TestApp}
    IDS
    test1DField
    test2DField
    testV8Fields
    testV8FieldSwaps
    test1DFieldV8
    test2DFieldV8
    testTensorFieldsAndConstraints
)

if(WALBERLA_DOUBLE_ACCURACY)
    #   FIXME broken in single precision
    set( TestApp TestBlockforestGeometry )

    if( WALBERLA_BUILD_WITH_HIP) 
        walberla_set_gpu_language( ${TestApp}.cpp )
    endif()
    waLBerla_add_test_executable( ${TestApp} ${TestApp}.cpp )
    walberla_generate_sources( ${TestApp} SCRIPTS GeometryKernels.py )
    target_link_libraries( ${TestApp} PRIVATE walberla::walberla walberla::v8 )

    add_dependencies( waLBerlaTestsuite ${TestApp} )

    waLBerla_execute_test( NAME ${TestApp} COMMAND TestBlockforestGeometry )
endif()

set( TestApp TestLinkwiseSweep )

if( WALBERLA_BUILD_WITH_HIP) 
    walberla_set_gpu_language( ${TestApp}.cpp )
endif()
waLBerla_add_test_executable( ${TestApp} ${TestApp}.cpp )
walberla_generate_sources( ${TestApp} SCRIPTS ${TestApp}.py AUTO_LANGUAGE )
target_link_libraries( ${TestApp} PRIVATE walberla::walberla walberla::v8 )

walberla_v8_add_tests(
    ${TestApp}
    IDS
    test2DOperator
    test3DOperator
)

add_subdirectory( LbmScenarios )
add_subdirectory( boundaries )


set( TestApp TestBoxes )

if( WALBERLA_BUILD_WITH_HIP) 
    walberla_set_gpu_language( ${TestApp}.cpp )
endif()
waLBerla_add_test_executable( ${TestApp} ${TestApp}.cpp )
target_link_libraries( ${TestApp} PRIVATE walberla::v8 )
walberla_v8_add_tests(
    ${TestApp}
    IDS
    testBoxesAPI
    testConstCorrectness
)


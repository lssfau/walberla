
set( TestApp TestLattice )

walberla_set_gpu_language( ${TestApp}.cpp )
waLBerla_add_test_executable( ${TestApp} ${TestApp}.cpp )

target_link_libraries( ${TestApp} PRIVATE walberla::v8 )
walberla_v8_add_tests(
    ${TestApp}
    IDS
    testLatticeAPI
)

walberla_v8_add_tests(
    ${TestApp}
    IDS
    testStreaming
    PROCESSES 1 2 4
)

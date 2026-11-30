
set( TestApp TestHaloExchange )

if( WALBERLA_BUILD_WITH_HIP) 
    walberla_set_gpu_language( ${TestApp}.cpp )
endif()

waLBerla_add_test_executable( ${TestApp} ${TestApp}.cpp )
target_link_libraries( ${TestApp} PRIVATE walberla::v8 )
walberla_v8_add_tests(
    ${TestApp}
    IDS
    testHaloExchangeInterfacesHost
    testHostFieldPackInfo
    testStreamPullPackInfo
    PROCESSES 1 2 4
)

if( $CACHE{WALBERLA_BUILD_WITH_GPU_SUPPORT} )
    walberla_set_gpu_language( ${TestApp}Device.cu )
    target_sources( ${TestApp} PRIVATE ${TestApp}Device.cu )
    
    walberla_v8_add_tests(
        ${TestApp}
        IDS
        testHaloExchangeInterfacesDevice
        testDeviceFieldPackInfo
        testDeviceStreamPullPackInfo
        PROCESSES 1 2 4
    )
endif()

#   FIXME Move to SweepGen testsuite
# if( WALBERLA_ENABLE_SWEEPGEN )
#     waLBerla_add_test_executable( TestCommunicationHiding TestCommunicationHiding.cpp )
#     walberla_set_gpu_language( TestCommunicationHiding.cpp )
#     walberla_generate_sources(
#             TestCommunicationHiding
#             SCRIPTS TestCommunicationHiding.py
#             AUTO_LANGUAGE
#     )
#     target_link_libraries( TestCommunicationHiding PRIVATE walberla::v8 )
#     walberla_v8_add_tests(
#             TestCommunicationHiding
#             IDS
#             testCommunicationHiding
#             PROCESSES 1 2 4
#     )
# endif()

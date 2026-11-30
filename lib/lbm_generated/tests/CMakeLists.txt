#############################################################################################################################
#
# Tests for generated walberla::lbm module
#
#############################################################################################################################
waLBerla_link_files_to_builddir( "*.prm" )
waLBerla_link_files_to_builddir( "*.py" )

if( WALBERLA_BUILD_WITH_CODEGEN )

waLBerla_generate_target_from_python(NAME ExampleGenerated
        FILE Example.py
        CODEGEN_CFG example_codegen
        OUT_FILES LBMStorageSpecification.h LBMStorageSpecification.cpp
        LBMSweepCollection.h LBMSweepCollection.cpp
        NoSlip.h NoSlip.cpp
        UBB.h UBB.cpp
        LBMBoundaryCollection.h
        Example_InfoHeader.h)
waLBerla_add_test_executable ( GeneratedLBMExample Example.cpp )
target_link_libraries ( GeneratedLBMExample PRIVATE ExampleGenerated walberla::walberla walberla::lbm_generated )

waLBerla_generate_target_from_python(NAME InterpolationNoSlipGenerated
        FILE InterpolationNoSlip.py
        CODEGEN_CFG interpolation_no_slip_codegen
        OUT_FILES InterpolationNoSlipStorageSpecification.h InterpolationNoSlipStorageSpecification.cpp
        InterpolationNoSlipSweepCollection.h InterpolationNoSlipSweepCollection.cpp
        NoSlip.h NoSlip.cpp
        NoSlipBouzidi.h NoSlipBouzidi.cpp
        NoSlipQuadraticBB.h NoSlipQuadraticBB.cpp
        UBB.h UBB.cpp
        InterpolationNoSlipBoundaryCollection.h
        InterpolationNoSlipHeader.h)

waLBerla_add_test_executable ( InterpolationNoSlip InterpolationNoSlip.cpp )
target_link_libraries ( InterpolationNoSlip PRIVATE InterpolationNoSlipGenerated walberla::walberla
        walberla::lbm_generated )
# waLBerla_execute_test( NAME InterpolationNoSlip1 COMMAND $<TARGET_FILE:InterpolationNoSlip> ${CMAKE_CURRENT_SOURCE_DIR}/InterpolationNoSlip.prm -Parameters.distanceWall=0.1 )
# waLBerla_execute_test( NAME InterpolationNoSlip2 COMMAND $<TARGET_FILE:InterpolationNoSlip> ${CMAKE_CURRENT_SOURCE_DIR}/InterpolationNoSlip.prm -Parameters.distanceWall=0.5 )
waLBerla_execute_test( NAME InterpolationNoSlip3 COMMAND $<TARGET_FILE:InterpolationNoSlip> ${CMAKE_CURRENT_SOURCE_DIR}/InterpolationNoSlip.prm )

waLBerla_generate_target_from_python(NAME FreeSlipRefinementGenerated
        FILE FreeSlipRefinement.py
        CODEGEN_CFG free_slip_refinement_codegen
        OUT_FILES FreeSlipRefinementStorageSpecification.h FreeSlipRefinementStorageSpecification.cpp
        FreeSlipRefinementSweepCollection.h FreeSlipRefinementSweepCollection.cpp
        FreeSlip.h FreeSlip.cpp
        UBB.h UBB.cpp
        Outflow.h Outflow.cpp
        FreeSlipRefinementBoundaryCollection.h
        FreeSlipRefinementInfoHeader.h)
waLBerla_add_test_executable ( FreeSlipRefinement FreeSlipRefinement.cpp )
target_link_libraries ( FreeSlipRefinement PRIVATE FreeSlipRefinementGenerated walberla::walberla
        walberla::lbm_generated )

waLBerla_generate_target_from_python(NAME AdaptiveRefinementGenerated
        FILE AdaptiveRefinement.py
        CODEGEN_CFG adaptive_refinement_codegen
        OUT_FILES AdaptiveRefinementStorageSpecification.h AdaptiveRefinementStorageSpecification.cpp
        AdaptiveRefinementSweepCollection.h AdaptiveRefinementSweepCollection.cpp
        NoSlip.h NoSlip.cpp
        AdaptiveRefinementBoundaryCollection.h
        AdaptiveRefinementInfoHeader.h)
waLBerla_add_test_executable ( AdaptiveRefinement AdaptiveRefinement.cpp )
target_link_libraries ( AdaptiveRefinement PRIVATE AdaptiveRefinementGenerated walberla::walberla
        walberla::lbm_generated )
waLBerla_execute_test( NAME AdaptiveRefinement1 COMMAND $<TARGET_FILE:AdaptiveRefinement> PROCESSES 1 )
waLBerla_execute_test( NAME AdaptiveRefinement4 COMMAND $<TARGET_FILE:AdaptiveRefinement> PROCESSES 4 )

if( WALBERLA_DOUBLE_ACCURACY )
   waLBerla_add_test_executable ( LDC LDC.cpp )
   target_link_libraries ( LDC PRIVATE walberla::walberla walberla::lbm_generated )
endif()

endif()

# Collect all lbm_generated test executables defined above in a dedicated target
get_directory_property( LBM_GENERATED_TEST_TARGETS BUILDSYSTEM_TARGETS )
add_custom_target( lbm_generated-testsuite )
add_dependencies( lbm_generated-testsuite ${LBM_GENERATED_TEST_TARGETS} )

waLBerla_link_files_to_builddir( *.prm )
waLBerla_link_files_to_builddir( *.png )

add_executable ( 01_BasicLBM 01_BasicLBM.cpp )
target_link_libraries ( 01_BasicLBM PRIVATE walberla::walberla walberla::lbm walberla::compiler_flags )

add_executable ( 02_BasicLBM_ExemplaryExtensions 02_BasicLBM_ExemplaryExtensions.cpp )
target_link_libraries ( 02_BasicLBM_ExemplaryExtensions PRIVATE walberla::walberla walberla::lbm
        walberla::compiler_flags )

add_executable ( 03_LBLidDrivenCavity 03_LBLidDrivenCavity.cpp )
target_link_libraries ( 03_LBLidDrivenCavity PRIVATE walberla::walberla walberla::lbm walberla::compiler_flags )

if ( WALBERLA_BUILD_WITH_OPENMESH )

waLBerla_link_geometry_to_builddir(*.obj)

add_executable ( 04_LBComplexGeometry 04_LBComplexGeometry.cpp )
target_link_libraries( 04_LBComplexGeometry PRIVATE walberla::walberla walberla::lbm walberla::mesh
        walberla::compiler_flags )

endif()

add_executable ( 05_BackwardFacingStep 05_BackwardFacingStep.cpp )
target_link_libraries ( 05_BackwardFacingStep PRIVATE walberla::walberla walberla::lbm walberla::compiler_flags )

add_executable ( 06_LBBoundaryCondition 06_LBBoundaryCondition.cpp )
target_link_libraries ( 06_LBBoundaryCondition PRIVATE walberla::walberla walberla::lbm walberla::compiler_flags )
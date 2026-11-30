if ( WALBERLA_BUILD_WITH_OPENMESH )

    waLBerla_link_geometry_to_builddir( "*.obj" )
    waLBerla_link_files_to_builddir( "*.conf" )

    add_executable ( ComplexGeometry ComplexGeometry.cpp )
    target_link_libraries ( ComplexGeometry PRIVATE walberla::walberla walberla::lbm walberla::mesh
            walberla::compiler_flags )

    ##############
    # Some tests #
    ##############

    waLBerla_execute_test( NO_MODULE_LABEL NAME ComplexGeometry LABELS longrun COMMAND $<TARGET_FILE:ComplexGeometry> test.conf DEPENDS_ON_TARGETS ComplexGeometry )
endif()


waLBerla_link_files_to_builddir( *.cfg )

if (WALBERLA_BUILD_WITH_OPENMESH AND WALBERLA_MESAPD_CONVEX_POLYHEDRON_AVAILABLE)
    add_executable ( MESA_PD_MESH_APP_PegIntoSphereBed PegIntoSphereBed.cpp )
    target_link_libraries ( MESA_PD_MESH_APP_PegIntoSphereBed PRIVATE walberla::mesh walberla::mesa_pd
            walberla::walberla walberla::compiler_flags )
endif()
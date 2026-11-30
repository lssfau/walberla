waLBerla_link_files_to_builddir( *.cfg )

if (WALBERLA_MESAPD_CONVEX_POLYHEDRON_AVAILABLE)
   add_executable ( ParticlePacking ParticlePacking.cpp )
   target_link_libraries( ParticlePacking PRIVATE walberla::walberla walberla::mesa_pd walberla::sqlite
           walberla::compiler_flags )
endif()


waLBerla_link_files_to_builddir( *.cfg )
waLBerla_link_files_to_builddir( *.py )

add_executable ( MESA_PD_LoadBalancing MESA_PD_LoadBalancing.cpp SQLProperties.cpp Parameters.cpp NodeTimings.cpp
        sortParticleStorage.cpp CreateParticles.cpp )
target_link_libraries ( MESA_PD_LoadBalancing PRIVATE walberla::walberla walberla::mesa_pd walberla::sqlite
        walberla::compiler_flags )

add_executable ( MESA_PD_GranularGas MESA_PD_GranularGas.cpp SQLProperties.cpp Parameters.cpp NodeTimings.cpp
        sortParticleStorage.cpp CreateParticles.cpp )
target_link_libraries ( MESA_PD_GranularGas PRIVATE walberla::walberla walberla::mesa_pd walberla::sqlite
        walberla::compiler_flags )

add_executable ( MESA_PD_KernelBenchmark MESA_PD_KernelBenchmark.cpp SQLProperties.cpp Parameters.cpp NodeTimings.cpp
        sortParticleStorage.cpp CreateParticles.cpp )
target_link_libraries ( MESA_PD_KernelBenchmark PRIVATE walberla::walberla walberla::mesa_pd walberla::sqlite
        walberla::compiler_flags )

add_executable ( MESA_PD_KernelLoadBalancing MESA_PD_KernelLoadBalancing.cpp SQLProperties.cpp Parameters.cpp
        NodeTimings.cpp sortParticleStorage.cpp CreateParticles.cpp )
target_link_libraries ( MESA_PD_KernelLoadBalancing PRIVATE walberla::walberla walberla::mesa_pd walberla::sqlite
        walberla::compiler_flags )

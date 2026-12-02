walberla_link_files_to_builddir (params)

set (AppName ParallelPlates)

add_executable (${AppName})
target_sources (${AppName} PRIVATE ${AppName}.cpp)
walberla_set_gpu_language (${AppName}.cpp)

walberla_generate_sources (${AppName} SCRIPTS ParallelPlatesSweeps.py AUTO_LANGUAGE)

target_link_libraries (
    ${AppName}
    PRIVATE walberla::v8 walberla::compiler_flags
)

if(TARGET waLBerlaTestsuite)
    add_dependencies (waLBerlaTestsuite ${AppName})
endif()

add_test(
    NAME "ParallelPlates - Couette"
    COMMAND $<TARGET_FILE:${AppName}> params/Couette.prm
)

add_test(
    NAME "ParallelPlates - Poiseuille"
    COMMAND $<TARGET_FILE:${AppName}> params/Poiseuille.prm
)

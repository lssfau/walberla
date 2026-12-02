walberla_link_files_to_builddir (*.prm)

set (AppName TimingPoolExample)

add_executable (${AppName})
target_sources (${AppName} PRIVATE ${AppName}.cpp)

target_link_libraries (
    ${AppName}
    PRIVATE walberla::walberla walberla::compiler_flags
)

if(TARGET waLBerlaTestsuite)
    add_dependencies (waLBerlaTestsuite ${AppName})
endif()

add_test(
    NAME "TimingPool - CPU - Serial"
    COMMAND $<TARGET_FILE:${AppName}> TimingPoolExample.prm
)

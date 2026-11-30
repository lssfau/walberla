
target_sources( walberla_walberla
    PUBLIC
    FILE_SET HEADERS
    FILES
    config.h
)

add_subdirectory(blockforest)
add_subdirectory(boundary)
add_subdirectory(communication)
add_subdirectory(core)
add_subdirectory(domain_decomposition)
add_subdirectory(field)
add_subdirectory(geometry)
add_subdirectory(postprocessing)
add_subdirectory(stencil)
add_subdirectory(timeloop)
add_subdirectory(vtk)

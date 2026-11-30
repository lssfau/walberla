
target_sources( walberla_mesa_pd
    PUBLIC
    FILE_SET HEADERS
    FILES
    MeshParticleVTKOutput.h
    Types.h
)

    add_subdirectory(tesselation)
add_subdirectory(data_sources)

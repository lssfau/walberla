
target_sources( walberla_mesa_pd
    PUBLIC
    FILE_SET HEADERS
    FILES
    OutputSelector.h
    ParticleVtkOutput.h
    TensorGlyph.h
    WriteOutput.h
)

    add_subdirectory(ConvexPolyhedron)

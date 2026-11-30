target_sources( walberla_pde
    PUBLIC
    FILE_SET HEADERS
    FILES
    ConditionalResidualNorm.h
    ResidualNorm.h
    ResidualNormStencilField.h
    all.h
)

add_subdirectory( boundary )

add_subdirectory( iterations )

add_subdirectory( sweeps )

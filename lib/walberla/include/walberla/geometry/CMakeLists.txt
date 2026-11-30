
target_sources( walberla_walberla
    PUBLIC
    FILE_SET HEADERS
    FILES
    GeometricalFunctions.h
    InitBoundaryHandling.h
    all.h
)

add_subdirectory(bodies)
add_subdirectory(containment_octree)
add_subdirectory(initializer)
add_subdirectory(mesh)
add_subdirectory(structured)

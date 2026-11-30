
target_sources( walberla_walberla
    PRIVATE
    GeometricalFunctions.cpp
)

add_subdirectory(bodies)
add_subdirectory(initializer)
add_subdirectory(mesh)
add_subdirectory(structured)

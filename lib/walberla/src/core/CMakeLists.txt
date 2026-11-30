
target_sources( walberla_walberla
    PRIVATE
    Abort.cpp
    Conversion.cpp
    DataTypes.cpp
    Environment.cpp
    Hostname.cpp
    MemoryUsage.cpp
    RandomUUID.cpp
)

add_subdirectory(cell)
add_subdirectory(config)
add_subdirectory(debug)
add_subdirectory(grid_generator)
add_subdirectory(load_balancing)
add_subdirectory(logging)
add_subdirectory(math)
add_subdirectory(mpi)
add_subdirectory(timing)

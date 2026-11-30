
target_sources( walberla_sweepgen
    INTERFACE
    FILE_SET HEADERS
    FILES
    Exceptions.hpp
    SweepParts.hpp
)

add_subdirectory(boundaries)
add_subdirectory(communication)

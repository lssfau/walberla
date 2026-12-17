
target_sources( walberla_v8
    INTERFACE
    FILE_SET HEADERS
    FILES
    Boltzmann.hpp
    Data.hpp
    Device.hpp
    Domain.hpp
    HaloExchange.hpp
    Memory.hpp
    Stdlib.hpp
    StencilRanges.hpp
    Sweep.hpp
    Testing.hpp
)

add_subdirectory(boltzmann)
add_subdirectory(data)
add_subdirectory(halo_exchange)
add_subdirectory(sweep)
add_subdirectory(domain)
add_subdirectory(memory)
add_subdirectory(testing)

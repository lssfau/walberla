
target_sources( walberla_v8
    INTERFACE
    FILE_SET HEADERS
    FILES
    AbstractCommScheme.hpp
    CommSchemeOptions.hpp
    CommSchemeTraits.hpp
    HaloExchange.hpp
    IPackInfo.hpp
    LegacyCpuScheme.hpp
    LegacyGpuScheme.hpp
)

add_subdirectory(fields)

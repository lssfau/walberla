
target_sources( walberla_walberla
    PUBLIC
    FILE_SET HEADERS
    FILES
    Abort.h
    AllSet.h
    ConcatIterator.h
    Conversion.h
    DataTypes.h
    DeviceSupport.h
    EndianIndependentSerialization.h
    Environment.h
    FunctionTraits.h
    Hostname.h
    Macros.h
    MemoryUsage.h
    OpenMP.h
    RandomUUID.h
    STLIO.h
    Sanitizer.h
    Set.h
    SharedFunctor.h
    StringUtility.h
    StringUtility.impl.h
    UniqueID.h
    VectorTrait.h
    all.h
    stringToNum.h
    typeToString.h
    waLBerlaBuildInfo.h
)

add_subdirectory(cell)
add_subdirectory(config)
add_subdirectory(debug)
add_subdirectory(extern)
add_subdirectory(grid_generator)
add_subdirectory(inplace_streaming)
add_subdirectory(load_balancing)
add_subdirectory(logging)
add_subdirectory(math)
add_subdirectory(mpi)
add_subdirectory(perf_analysis)
add_subdirectory(selectable)
add_subdirectory(singleton)
add_subdirectory(timing)
add_subdirectory(uid)


target_sources( walberla_walberla
    PUBLIC
    FILE_SET HEADERS
    FILES
    Broadcast.h
    BufferDataTypeExtensions.h
    BufferIO.h
    BufferSizeTrait.h
    BufferSystem.h
    BufferSystem.impl.h
    BufferSystemHelper.h
    BufferSystemHelper.impl.h
    Datatype.h
    Environment.h
    Gather.h
    Gatherv.h
    MPIHelper.h
    MPIManager.h
    MPIOperation.h
    MPITextFile.h
    MPIWrapper.h
    OpenMPBufferSystem.h
    OpenMPBufferSystem.impl.h
    Operation.h
    RecvBuffer.h
    Reduce.h
    SendBuffer.h
    SetReduction.h
    Tokenizing.h
    all.h
)

add_subdirectory(growPolicies)

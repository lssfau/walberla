
target_sources( walberla_python_coupling
    PUBLIC
    FILE_SET HEADERS
    FILES
    BasicExport.h
    BlockForestCommunicationExport.h
    BlockForestCommunicationExport.impl.h
    BlockForestExport.h
    FieldCommunicationExport.h
    FieldCommunicationExport.impl.h
    FieldExport.impl.h
    FieldExports.h
    GPUExport.h
    GPUExport.impl.h
    GatherExport.impl.h
    MPIExport.h
    VTKExport.h
)


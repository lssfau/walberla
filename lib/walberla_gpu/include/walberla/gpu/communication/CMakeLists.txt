
target_sources( walberla_gpu
    PUBLIC
    FILE_SET HEADERS
    FILES
    CustomMemoryBuffer.h
    CustomMemoryBuffer.impl.h
    GPUPackInfo.h
    GeneratedGPUPackInfo.h
    GeneratedNonUniformGPUFieldPackInfo.h
    GeneratedNonUniformGPUFieldPackInfo.impl.h
    GeneratedNonUniformGPUPackInfo.h
    MemcpyPackInfo.h
    MemcpyPackInfo.impl.h
    NonUniformGPUScheme.h
    UniformGPUScheme.h
    UniformGPUScheme.impl.h
)


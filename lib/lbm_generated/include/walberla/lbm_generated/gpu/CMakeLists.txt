
target_sources( walberla_lbm_generated
    PUBLIC
    FILE_SET HEADERS
    FILES
    AddToStorage.h
    BasicRecursiveTimeStepGPU.h
    BasicRecursiveTimeStepGPU.impl.h
    GPUPdfField.h
    NonuniformGPUCommData.h
    NonuniformGPUCommData.impl.h
    NonuniformGeneratedGPUPdfPackInfo.h
    NonuniformGeneratedGPUPdfPackInfo.impl.h
    UniformGeneratedGPUPdfPackInfo.h
)


target_sources( walberla_gpu
    PUBLIC
    FILE_SET HEADERS
    FILES
    AddGPUFieldToStorage.h
    AddGPUFieldToStorage.impl.h
    AlignedAllocation.h
    DeviceSelectMPI.h
    DeviceWrapper.h
    ErrorChecking.h
    FieldAccessor.h
    FieldAccessor3D.h
    FieldAccessorXYZ.h
    FieldCopy.h
    FieldIndexing.h
    FieldIndexing.impl.h
    FieldIndexing3D.h
    FieldIndexing3D.impl.h
    FieldIndexingXYZ.h
    FieldIndexingXYZ.impl.h
    GPUCopy.h
    GPUField.h
    GPUField.impl.h
    GPURAII.h
    GPUWrapper.h
    HostFieldAllocator.h
    Kernel.h
    ParallelStreams.h
    ShiftedPeriodicity.h
)

if(WALBERLA_BUILD_WITH_CUDA)
    target_sources( walberla_gpu
        PUBLIC
        FILE_SET HEADERS
        FILES NVTX.h
    )
endif()

add_subdirectory(timeloop)
add_subdirectory(communication)
add_subdirectory(lbm)
add_subdirectory(sweeps)
add_subdirectory(timing)


target_sources( walberla_gpu
    PRIVATE
    AlignedAllocation.cpp
    DeviceSelectMPI.cpp
    GPUCopy.cpp
    ParallelStreams.cpp
    ShiftedPeriodicity.cu
)

add_subdirectory(timing)


target_sources( walberla_lbm_mesapd_coupling
    PUBLIC
    FILE_SET HEADERS
    FILES
    AddVirtualForceTorqueKernel.h
    InitializeVirtualMassKernel.h
    ParticleAccessorWithShapeVirtualMassWrapper.h
)

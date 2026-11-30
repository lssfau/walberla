
target_sources( walberla_lbm_mesapd_coupling
    PUBLIC
    FILE_SET HEADERS
    FILES
    AddAccelerationOnParticlesKernel.h
    AddForceOnParticlesKernel.h
    AddHydrodynamicInteractionKernel.h
    AverageHydrodynamicForceTorqueKernel.h
    InitializeHydrodynamicForceTorqueForAveragingKernel.h
    InspectionProbe.h
    LubricationCorrectionKernel.h
    OmegaBulkAdaption.h
    ParticleFunctions.h
    ParticleSelector.h
    ResetHydrodynamicForceTorqueKernel.h
    SubCyclingManager.h
)

add_subdirectory( virtualmass )

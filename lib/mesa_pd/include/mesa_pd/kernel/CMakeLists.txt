
target_sources( walberla_mesa_pd
    PUBLIC
    FILE_SET HEADERS
    FILES
    AssocToBlock.h
    DetectAndStoreContacts.h
    DoubleCast.h
    ExplicitEuler.h
    ExplicitEulerWithShape.h
    ForceLJ.h
    HCSITSRelaxationStep.h
    HeatConduction.h
    InitContactsForHCSITS.h
    InitParticlesForHCSITS.h
    InsertParticleIntoLinkedCells.h
    InsertParticleIntoSparseLinkedCells.h
    IntegrateParticlesHCSITS.h
    LinearSpringDashpot.h
    NonLinearSpringDashpot.h
    PFCDamping.h
    ParticleSelector.h
    SemiImplicitEuler.h
    SingleCast.h
    SpringDashpot.h
    SpringDashpotSpring.h
    TemperatureIntegration.h
    VelocityVerlet.h
)

    add_subdirectory(cnt)

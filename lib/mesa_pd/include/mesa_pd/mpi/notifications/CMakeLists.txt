
target_sources( walberla_mesa_pd
    PUBLIC
    FILE_SET HEADERS
    FILES
    ContactHistoryNotification.h
    ElectrostaticForceNotification.h
    ForceTorqueNotification.h
    HeatFluxNotification.h
    HydrodynamicForceTorqueNotification.h
    NewGhostParticleNotification.h
    NotificationType.h
    NumContactNotification.h
    PackNotification.h
    ParseMessage.h
    ParticleCopyNotification.h
    ParticleGhostCopyNotification.h
    ParticleMigrationNotification.h
    ParticleRemoteMigrationNotification.h
    ParticleRemovalInformationNotification.h
    ParticleRemovalNotification.h
    ParticleUpdateNotification.h
    VelocityCorrectionNotification.h
    VelocityUpdateNotification.h
    reset.h
)

    
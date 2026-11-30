
target_sources( walberla_lbm
    PUBLIC
    FILE_SET HEADERS
    FILES
    Bubble.h
    BubbleDefinitions.h
    BubbleDistanceAdaptor.h
    BubbleIDFieldPackInfo.h
    BubbleModel.h
    BubbleModel.impl.h
    BubbleModelFromConfig.h
    BubbleModelFromConfig.impl.h
    DisjoiningPressureBubbleModel.h
    DisjoiningPressureBubbleModel.impl.h
    DistanceInfo.h
    FloodFill.h
    FloodFill.impl.h
    Geometry.h
    Geometry.impl.h
    MergeInformation.h
    NewBubbleCommunication.h
    RegionalFloodFill.h
)

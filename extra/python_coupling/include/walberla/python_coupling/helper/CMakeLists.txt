
target_sources( walberla_python_coupling
    PUBLIC
    FILE_SET HEADERS
    FILES
    BlockStorageExportHelpers.h
    ConfigFromDict.h
    ModuleInit.h
    MplHelpers.h
    OwningIterator.h
    PybindHelper.h
    PythonIterableToStdVector.h
    SliceToCellInterval.h
)


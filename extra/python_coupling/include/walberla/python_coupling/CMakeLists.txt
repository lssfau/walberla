
target_sources( walberla_python_coupling
    PUBLIC
    FILE_SET HEADERS
    FILES
    CreateConfig.h
    DictWrapper.h
    DictWrapper.impl.h
    Manager.h
    PythonCallback.h
    PythonWrapper.h
)

add_subdirectory(export)
add_subdirectory(helper)

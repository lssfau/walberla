
target_sources( walberla_python_coupling
    PRIVATE
    CreateConfig.cpp
    Manager.cpp
    PythonCallback.cpp
)

add_subdirectory(export)
add_subdirectory(helper)

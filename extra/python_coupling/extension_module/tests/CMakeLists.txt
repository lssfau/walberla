add_dependencies( waLBerlaTestsuite pythonModule )
add_test( NAME PythonWalberlaTest
        COMMAND ${Python_EXECUTABLE} -m unittest discover ${CMAKE_CURRENT_SOURCE_DIR} WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
SET_TESTS_PROPERTIES(PythonWalberlaTest
        PROPERTIES ENVIRONMENT "PYTHONPATH=${pythonModuleOutputPath}/src:$PYTHONPATH")
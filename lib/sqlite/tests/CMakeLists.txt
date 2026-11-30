###################################################################################################
#
# Tests for walberla::sqlite module
#
###################################################################################################

waLBerla_add_test_executable ( SQLiteTest SQLiteTest.cpp )
target_link_libraries ( SQLiteTest PRIVATE walberla::sqlite )
waLBerla_execute_test( NAME SQLiteTest )

# Collect all sqlite test executables defined above in a dedicated target
get_directory_property( SQLITE_TEST_TARGETS BUILDSYSTEM_TARGETS )
add_custom_target( sqlite-testsuite )
add_dependencies( sqlite-testsuite ${SQLITE_TEST_TARGETS} )

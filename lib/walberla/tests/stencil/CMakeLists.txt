###################################################################################################
#
# Tests for walberla::stencil module
#
###################################################################################################


waLBerla_add_test_executable ( StencilTest StencilTest.cpp )
target_link_libraries ( StencilTest PRIVATE walberla::walberla )
waLBerla_execute_test( NAME StencilTest )

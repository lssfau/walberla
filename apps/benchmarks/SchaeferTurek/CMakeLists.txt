
waLBerla_link_files_to_builddir( "*.dat" )   

add_executable( SchaeferTurek SchaeferTurek.cpp )
target_link_libraries ( SchaeferTurek PRIVATE walberla::walberla walberla::lbm walberla::sqlite
        walberla::compiler_flags )

waLBerla_execute_test ( NO_MODULE_LABEL NAME SchaeferTurekTest
        COMMAND $<TARGET_FILE:SchaeferTurek> Test2D.dat
        PROCESSES 4 CONFIGURATIONS Release RelWithDbgInfo DEPENDS_ON_TARGETS SchaeferTurek )
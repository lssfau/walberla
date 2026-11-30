add_executable ( PackPerformance PackPerformance.cpp )
target_link_libraries( PackPerformance PRIVATE walberla::walberla walberla::compiler_flags )

add_executable ( ProbeVsExtraMessage ProbeVsExtraMessage.cpp )
target_link_libraries ( ProbeVsExtraMessage PRIVATE walberla::walberla walberla::sqlite walberla::compiler_flags )


OPTION ( WALBERLA_FIELD_MONITORED_ACCESS "Enable (slow) monitoring mechanism for Fields" )
OPTION( WALBERLA_THREAD_SAFE_FIELD_ALLOCATION "Enables/Disables thread-safe walberla::field allocation (do NOT disable if you are not absolutely sure what you are doing!)" ON )
mark_as_advanced( WALBERLA_THREAD_SAFE_FIELD_ALLOCATION )

configure_file ( cmake/FieldDefinitions.in.h include/walberla/field/CMakeDefs.h )
target_sources(
   walberla_walberla
   PUBLIC
   FILE_SET "generated_headers"
   FILES ${CMAKE_CURRENT_BINARY_DIR}/include/walberla/field/CMakeDefs.h
)

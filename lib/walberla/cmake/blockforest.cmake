OPTION( WALBERLA_BLOCKFOREST_PRIMITIVE_BLOCKID "BlockForest: enables/disables BlockID implementation as a primitive data type (uint_t)" ON )

mark_as_advanced( WALBERLA_BLOCKFOREST_PRIMITIVE_BLOCKID )

configure_file ( cmake/BlockforestDefinitions.in.h include/walberla/blockforest/CMakeDefs.h )
target_sources(
   walberla_walberla
   PUBLIC
   FILE_SET "generated_headers"
   FILES ${CMAKE_CURRENT_BINARY_DIR}/include/walberla/blockforest/CMakeDefs.h
)

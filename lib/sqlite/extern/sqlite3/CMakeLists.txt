add_library (walberla_extern_sqlite3 EXCLUDE_FROM_ALL)
target_sources(walberla_extern_sqlite3 PRIVATE sqlite3.c)
target_sources(walberla_extern_sqlite3 PUBLIC FILE_SET HEADERS BASE_DIRS include FILES include/walberla/extern/sqlite3.h)
target_include_directories(walberla_extern_sqlite3 PRIVATE include/walberla/extern)

target_compile_definitions (walberla_extern_sqlite3 PRIVATE SQLITE_OMIT_LOAD_EXTENSION)
set_target_properties (walberla_extern_sqlite3 PROPERTIES CXX_CLANG_TIDY "")
target_compile_options ( walberla_extern_sqlite3 PRIVATE -w )

install(
    TARGETS walberla_extern_sqlite3
    EXPORT walberla-targets
    FILE_SET HEADERS
)

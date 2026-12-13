add_library(STL_SRC OBJECT formula.cpp predicate.cpp signal.cpp monitor.cpp)
target_include_directories(STL_SRC PRIVATE "${PROJECT_SOURCE_DIR}/include/stl")

if(NOT WIN32 AND CMAKE_CXX_COMPILER_ID MATCHES "^(GNU|Clang|AppleClang)$")
    # Keep -Wswitch diagnostics for new formula kinds in exhaustive switches.
    set_property(SOURCE formula.cpp APPEND PROPERTY COMPILE_OPTIONS -Wno-switch-default)
endif()

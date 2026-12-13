add_library(STL_SRC OBJECT formula.cpp predicate.cpp signal.cpp monitor.cpp continuous_monitor.cpp smooth_monitor.cpp)
target_include_directories(STL_SRC PRIVATE "${PROJECT_SOURCE_DIR}/include/stl")

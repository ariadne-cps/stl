include(CTest)
set(UNIT_TESTS test_time_interval test_predicate test_formula test_signal test_monitor test_continuous_monitor test_smooth_monitor test_smooth_gradient)
foreach(TEST ${UNIT_TESTS})
    add_executable(${TEST} ${TEST}.cpp)
    target_link_libraries(${TEST} PRIVATE ariadne-stl stl ariadne-testing)
    add_test(NAME ${TEST} COMMAND $<TARGET_FILE:${TEST}> --concise)
    set_property(TEST ${TEST} PROPERTY LABELS "stl")
endforeach()
add_custom_target(tests)
add_dependencies(tests ${UNIT_TESTS})

# Compiled with the normal tests target, but never registered with CTest.
# Timing is a local Release activity on the maintainer's machine.
add_executable(benchmark_stl_precision benchmark_stl_precision.cpp)
target_link_libraries(benchmark_stl_precision PRIVATE ariadne-stl stl)
add_dependencies(tests benchmark_stl_precision)

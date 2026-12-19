include_directories(${Python3_INCLUDE_DIRS})
get_target_property(PYTHON_COMMON_SOURCE_DIR pyariadne-python-common SOURCE_DIR)

add_library(pyariadne-stl-submodule-obj OBJECT stl_submodule.cpp stl_family_submodule.cpp)
target_include_directories(pyariadne-stl-submodule-obj PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}"
    "${PYTHON_COMMON_SOURCE_DIR}/include"
    $<TARGET_PROPERTY:pyariadne-symbolic,INTERFACE_INCLUDE_DIRECTORIES>
)
target_link_libraries(pyariadne-stl-submodule-obj PRIVATE pyariadne-python-common pybind11::module stl)
set_target_properties(pyariadne-stl-submodule-obj PROPERTIES POSITION_INDEPENDENT_CODE ON)

add_library(pyariadne-stl INTERFACE)
target_sources(pyariadne-stl INTERFACE $<TARGET_OBJECTS:pyariadne-stl-submodule-obj>)
target_include_directories(pyariadne-stl INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<TARGET_PROPERTY:pyariadne-symbolic,INTERFACE_INCLUDE_DIRECTORIES>
)
target_link_libraries(pyariadne-stl INTERFACE pyariadne-symbolic)

ariadne_add_python_module(NAME stl
    MODULE_IMPORT_NAME pyariadne_stl MODULE_SOURCE stl_module.cpp)

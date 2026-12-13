find_library(ARIADNE_STL_LIBRARY NAMES ariadne-stl)
find_path(ARIADNE_STL_INCLUDE_DIR ariadne-stl.hpp
          PATH_SUFFIXES ariadne-stl)

find_package(Threads REQUIRED)

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(AriadneSTL DEFAULT_MSG
    ARIADNE_STL_LIBRARY
    ARIADNE_STL_INCLUDE_DIR
)

if(AriadneSTL_FOUND)
    get_filename_component(ARIADNE_STL_INCLUDE_PARENT_DIR
        "${ARIADNE_STL_INCLUDE_DIR}" DIRECTORY)
    if(NOT TARGET AriadneSTL::ariadne-stl)
        add_library(AriadneSTL::ariadne-stl UNKNOWN IMPORTED)
        set_target_properties(AriadneSTL::ariadne-stl PROPERTIES
            IMPORTED_LOCATION "${ARIADNE_STL_LIBRARY}"
            INTERFACE_INCLUDE_DIRECTORIES
                "${ARIADNE_STL_INCLUDE_PARENT_DIR};${ARIADNE_STL_INCLUDE_DIR}"
            INTERFACE_LINK_LIBRARIES "Threads::Threads"
        )
    endif()
endif()

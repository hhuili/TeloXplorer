cmake_minimum_required(VERSION 3.15...4.2)
project(teloxplorer LANGUAGES CXX)

include(GNUInstallDirs)

# Help standalone pip builds discover libraries from an activated Conda
# environment. Conda-build already provides the target host prefix itself.
if(DEFINED ENV{CONDA_PREFIX}
   AND NOT "$ENV{CONDA_BUILD_STATE}" STREQUAL "BUILD")
    list(PREPEND CMAKE_PREFIX_PATH "$ENV{CONDA_PREFIX}")
endif()

find_package(ZLIB REQUIRED)
find_package(OpenMP COMPONENTS CXX)
find_package(pybind11 CONFIG REQUIRED)
find_package(re2 CONFIG REQUIRED)

function(telox_add_python_module target source)
    pybind11_add_module(${target} MODULE ${source})
    target_compile_features(${target} PRIVATE cxx_std_17)
    install(TARGETS ${target}
        LIBRARY DESTINATION telox
        RUNTIME DESTINATION telox
    )
endfunction()

telox_add_python_module(bloom_core src/mnode.cpp)
telox_add_python_module(telohmm src/telohmm.cpp)
telox_add_python_module(motiflev src/motiflev.cpp)

if(NOT MSVC)
    target_compile_options(telohmm PRIVATE -ffast-math -fno-strict-aliasing)
    target_compile_options(motiflev PRIVATE -ffast-math -fno-strict-aliasing)
endif()

add_executable(telogrep src/telogrep.cpp)
target_compile_features(telogrep PRIVATE cxx_std_17)
target_link_libraries(telogrep PRIVATE ZLIB::ZLIB re2::re2)
if(OpenMP_CXX_FOUND)
    target_link_libraries(telogrep PRIVATE OpenMP::OpenMP_CXX)
endif()

# A pip editable install puts telogrep in <prefix>/bin while Conda libraries
# remain in <prefix>/lib.  Preserve that relationship at runtime on macOS.
if(APPLE)
    set_target_properties(telogrep PROPERTIES
        INSTALL_RPATH "@loader_path/../${CMAKE_INSTALL_LIBDIR}"
    )
endif()

if(SKBUILD)
    set(TELOX_BINDIR "${SKBUILD_SCRIPTS_DIR}")
else()
    set(TELOX_BINDIR "${CMAKE_INSTALL_BINDIR}")
endif()

install(TARGETS telogrep RUNTIME DESTINATION "${TELOX_BINDIR}")

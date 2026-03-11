cmake_minimum_required(VERSION 3.15)
project(mdmc_core LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

find_package(pybind11 REQUIRED)

pybind11_add_module(mdmc_core
    src/bindings.cpp
    src/system_1D.cpp
    src/mc_simulation.cpp
    src/observables.cpp
)
# Que el .pyd se genere directamente en python/mdmc/ (no hace falta copiarlo a mano)
set_target_properties(mdmc_core PROPERTIES
    LIBRARY_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/../python_jupyter/mdmc"
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/../python_jupyter/mdmc"
)
# Tanto para Release, Debug, etc. en generadores multi-config (Visual Studio)
foreach(config DEBUG RELEASE MINSIZEREL RELWITHDEBINFO)
    set_target_properties(mdmc_core PROPERTIES
        LIBRARY_OUTPUT_DIRECTORY_${config} "${CMAKE_CURRENT_SOURCE_DIR}/../python_jupyter/mdmc"
        RUNTIME_OUTPUT_DIRECTORY_${config} "${CMAKE_CURRENT_SOURCE_DIR}/../python_jupyter/mdmc"
    )
endforeach()

target_include_directories(mdmc_core PRIVATE include)

# MSVC no define ssize_t (es POSIX). pybind11 3.x lo necesita.
if(MSVC)
    target_compile_definitions(mdmc_core PRIVATE ssize_t=ptrdiff_t)
    target_compile_options(mdmc_core PRIVATE 
        $<$<CONFIG:Release>:/O2 /arch:AVX2>
        $<$<CONFIG:Debug>:/Od>
    )
endif()

message(STATUS "Build type: ${CMAKE_BUILD_TYPE}")
message(STATUS "CXX flags: ${CMAKE_CXX_FLAGS}")

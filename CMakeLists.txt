cmake_minimum_required(VERSION 3.16)

project(airplane_aerodynamics LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

option(AERO_WERROR "Treat compiler warnings as errors" OFF)

add_library(aero_warnings INTERFACE)
if(MSVC)
    target_compile_options(aero_warnings INTERFACE /W4)
    if(AERO_WERROR)
        target_compile_options(aero_warnings INTERFACE /WX)
    endif()
else()
    target_compile_options(aero_warnings INTERFACE
        -Wall -Wextra -Wpedantic -Wshadow -Wconversion
    )
    if(AERO_WERROR)
        target_compile_options(aero_warnings INTERFACE -Werror)
    endif()
endif()

add_library(aero_core STATIC
    src/atmosphere.cpp
    src/aero.cpp
    src/dynamics.cpp
    src/trim.cpp
    src/linearize.cpp
)

target_include_directories(aero_core PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include
)
target_link_libraries(aero_core PRIVATE aero_warnings)

add_executable(airplane_sim
    src/main.cpp
)
target_link_libraries(airplane_sim PRIVATE aero_core aero_warnings)

include(CTest)
if(BUILD_TESTING)
    add_executable(aero_tests tests/test_aero.cpp)
    target_link_libraries(aero_tests PRIVATE aero_core aero_warnings)
    add_test(NAME aero_unit_tests COMMAND aero_tests)
endif()

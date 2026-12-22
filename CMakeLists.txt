cmake_minimum_required(VERSION 3.16)

project(airplane_aerodynamics LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

add_library(aero_core STATIC
    src/atmosphere.cpp
    src/aero.cpp
    src/dynamics.cpp
    src/trim.cpp
)

target_include_directories(aero_core PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include
)

add_executable(airplane_sim
    src/main.cpp
)

target_link_libraries(airplane_sim PRIVATE aero_core)

if(MSVC)
    target_compile_options(aero_core PRIVATE /W4)
    target_compile_options(airplane_sim PRIVATE /W4)
else()
    target_compile_options(aero_core PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(airplane_sim PRIVATE -Wall -Wextra -Wpedantic)
endif()

include(CTest)
if(BUILD_TESTING)
    add_executable(aero_tests tests/test_aero.cpp)
    target_link_libraries(aero_tests PRIVATE aero_core)
    if(MSVC)
        target_compile_options(aero_tests PRIVATE /W4)
    else()
        target_compile_options(aero_tests PRIVATE -Wall -Wextra -Wpedantic)
    endif()
    add_test(NAME aero_unit_tests COMMAND aero_tests)
endif()

cmake_minimum_required(VERSION 3.15)
project(Louvain CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Single-config generators (Makefiles on a cluster) build without optimisation unless a type is given,
# which would make every timing meaningless
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall -Wextra")
endif()

# Sources are UTF-8: make MSVC read them as UTF-8 instead of the system code page
if(MSVC)
    add_compile_options(/utf-8)
endif()

file(GLOB SOURCES CONFIGURE_DEPENDS "src/*.cpp")

add_executable(louvain_app main.cpp ${SOURCES})

target_include_directories(louvain_app PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)

# OpenMP: MSVC gets /openmp (OpenMP 2.0), GCC/Clang get -fopenmp
find_package(OpenMP REQUIRED)
target_link_libraries(louvain_app PRIVATE OpenMP::OpenMP_CXX)

# Absolute path to the data folder, so the program works from any working directory
target_compile_definitions(louvain_app PRIVATE DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data")



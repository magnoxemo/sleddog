cmake_minimum_required(VERSION 3.26)
project(sleddog VERSION 0.0.1 LANGUAGES CXX)

set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${CMAKE_CURRENT_SOURCE_DIR}/cmake")


set(CMAKE_CXX_STANDARD 23)

find_package(MPI REQUIRED COMPONENTS CXX)
find_package(Eigen3 REQUIRED)
find_package(LibMesh REQUIRED)

include_directories(${EIGEN3_INCLUDE_DIR})
include_directories(${LIBMESH_INCLUDE_DIRS})
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/include)

file(GLOB SNITCH_SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp)

if(CMAKE_BUILD_TYPE STREQUAL "Debug")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -g")
endif()

add_subdirectory(contrib/pugixml)
add_subdirectory(src)
add_subdirectory(examples)
enable_testing()
add_subdirectory(tests)
add_subdirectory(benchmark)
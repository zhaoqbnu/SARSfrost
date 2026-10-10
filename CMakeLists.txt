cmake_minimum_required(VERSION 2.8.12)

project(SARSfrost)

#NOTE: If Bifrost is compiled with a different maximum k-mer size, please also adjust this parameter here:
add_definitions(-DMAX_KMER_SIZE=1024)
set(MAX_KMER_SIZE "1024")



#set(CMAKE_C_FLAGS ${CMAKE_C_FLAGS} "-std=c99 -march=native -Wall -Wextra")
#set(CMAKE_CXX_FLAGS ${CMAKE_CXX_FLAGS} "-std=c++14 -march=native -Wall -Wextra")

set(CMAKE_THREAD_LIBS_INIT "-lpthread")
set(CMAKE_HAVE_THREADS_LIBRARY 1)
set(CMAKE_USE_WIN32_THREADS_INIT 0)
set(CMAKE_USE_PTHREADS_INIT 1)
set(THREADS_PREFER_PTHREAD_FLAG ON)


set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -std=c99 -march=native")
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -std=c++11 -march=native")


if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE "Release")
  add_compile_options(-O3)
endif(NOT CMAKE_BUILD_TYPE)


if(CMAKE_BUILD_TYPE MATCHES Debug)
  message("Debug mode")
  add_compile_options(-g)
endif(CMAKE_BUILD_TYPE MATCHES Debug)


#find_library(pthread REQUIRED)
#find_library(z REQUIRED)
#find_library(bifrost REQUIRED)
#find_library(gsl REQUIRED)
#find_library(gslcblas REQUIRED)

file(GLOB SOURCES "src/*.cpp")

#file(GLOB sources *.cpp)
file(GLOB headers *.h *.hpp *.hh *.tcc)


# Bifrost library
include(ExternalProject)

# Bifrost: the ./bifrost git submodule is pinned to the upstream tag v1.0.6.1. The build stages a
# copy of that source in the build tree and applies three modifications to the copy (the checkout
# itself is left untouched):
#   1. patches/move_color_names_public.py  -- DataStorage::color_names private -> public
#   2. patches/fix_sz_link_typo.py         -- upstream v1.0.6/v1.0.6.1 copy-constructor typo
#   3. patches/bifrost-sarsfrost-compat.patch -- UnitigMapHash friend; bounds/format checks when
#      reading color files
# A failing patch step stops the build: it never falls back to unpatched sources.
# To build against a different local Bifrost source tree:
#   cmake -DBIFROST_SOURCE_DIR=/path/to/another/bifrost ..
set(BIFROST_SOURCE_DIR "${PROJECT_SOURCE_DIR}/bifrost" CACHE PATH
    "Path to a local Bifrost source checkout to build SARSfrost against")

message("Building against Bifrost source: ${BIFROST_SOURCE_DIR}")

set(BIFROST_STAGE_DIR "${CMAKE_BINARY_DIR}/bifrost-src")

ExternalProject_Add(
  bifrost_lib
  BUILD_IN_SOURCE 1
  SOURCE_DIR ${BIFROST_STAGE_DIR}
  PREFIX ${CMAKE_BINARY_DIR}/bifrost
  DOWNLOAD_COMMAND ${CMAKE_COMMAND} -E copy_directory ${BIFROST_SOURCE_DIR} ${BIFROST_STAGE_DIR}
  PATCH_COMMAND python3 ${PROJECT_SOURCE_DIR}/patches/move_color_names_public.py ${BIFROST_STAGE_DIR}/src/DataStorage.hpp
    COMMAND python3 ${PROJECT_SOURCE_DIR}/patches/fix_sz_link_typo.py ${BIFROST_STAGE_DIR}/src/DataStorage.tcc
    COMMAND patch -p1 -N -d ${BIFROST_STAGE_DIR} -i ${PROJECT_SOURCE_DIR}/patches/bifrost-sarsfrost-compat.patch
  CMAKE_ARGS -DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER} -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER} -DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE} -DMAX_KMER_SIZE=${MAX_KMER_SIZE} -DCOMPILATION_ARCH=OFF -DENABLE_AVX2=OFF -DCMAKE_OSX_ARCHITECTURES=${CMAKE_OSX_ARCHITECTURES}
  UPDATE_COMMAND ""
  INSTALL_COMMAND "")

set(BIFROST_INCLUDE_DIR "${BIFROST_STAGE_DIR}/src")
set(BIFROST_LIBRARY_DIR "${BIFROST_STAGE_DIR}/src")


ExternalProject_Get_property(bifrost_lib INSTALL_DIR)

add_library(bifrost STATIC IMPORTED)

include_directories(SYSTEM ${BIFROST_INCLUDE_DIR})

set_property(TARGET bifrost PROPERTY IMPORTED_LOCATION "${BIFROST_LIBRARY_DIR}/libbifrost.a")

add_dependencies(bifrost bifrost_lib)

find_library(PTHREAD
NAMES libpthread
PATHS "/usr/lib/" 
NO_DEFAULT_PATH)

find_library(Z
NAMES libz
PATHS "/usr/lib/" 
NO_DEFAULT_PATH)

#find_library(pthread REQUIRED)
#find_library(z REQUIRED)


#file(GLOB SOURCES "src/*.cpp")
add_executable(SARSfrost ${SOURCES})


target_link_libraries(SARSfrost pthread z bifrost)
#target_link_libraries(SARSfrost PTHREAD Z  bifrost)

cmake_minimum_required(VERSION "3.18.0")
project(bioinformtics_tools)

set(CMAKE_CXX_STANDARD 14)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)

add_definitions(-w)

include_directories("${PROJECT_SOURCE_DIR}/lib")
include_directories("${PROJECT_SOURCE_DIR}/ext/bamtools/src")
add_subdirectory(${PROJECT_SOURCE_DIR}/ext/bamtools/src/api)

add_executable(bamtofastq src/bamtofastq.cpp src/utils.cpp)
set_target_properties(bamtofastq PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")

add_executable(fastqtofasta src/fastqtofasta.cpp src/utils.cpp)
set_target_properties(fastqtofasta PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")

add_executable(flatfasta src/flatfasta.cpp src/utils.cpp)
set_target_properties(flatfasta PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")

add_executable(gtfget src/gtfget.cpp src/utils.cpp)
set_target_properties(gtfget PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")

add_executable(nw_align src/nw_align.cpp src/utils.cpp src/AlignmentClass.cpp)
set_target_properties(nw_align PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")

add_executable(revcomp src/revcomp.cpp src/utils.cpp)
set_target_properties(revcomp PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")

add_executable(sw_align src/sw_align.cpp src/utils.cpp src/AlignmentClass.cpp)
set_target_properties(sw_align PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")

add_executable(transcribe src/transcribe.cpp src/utils.cpp)
set_target_properties(transcribe PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")

add_executable(translate src/translate.cpp src/utils.cpp)
set_target_properties(translate PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")

add_executable(qdist src/qdist.cpp src/utils.cpp)
set_target_properties(qdist PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")

add_executable(qbycycle src/qbycycle.cpp src/utils.cpp)
set_target_properties(qbycycle PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")

target_link_libraries(bamtofastq BamTools)


#################################################################
# GPU tools: built only when a CUDA compiler (nvcc) is available.
#   Disable explicitly with -DBUILD_CUDA_TOOLS=OFF.
#   Point at a specific compiler with -DCMAKE_CUDA_COMPILER=/path/to/nvcc
#   (or the CUDACXX environment variable) if nvcc isn't on PATH.
option(BUILD_CUDA_TOOLS "Build the GPU tools when a CUDA compiler is available" ON)

set(CUDA_TOOLS cuda_PCA cuda_lmFit)
list(JOIN CUDA_TOOLS ", " CUDA_TOOLS_STR)

if(BUILD_CUDA_TOOLS)
  include(CheckLanguage)
  check_language(CUDA)
endif()

if(BUILD_CUDA_TOOLS AND CMAKE_CUDA_COMPILER)
  enable_language(CUDA)
  set(CMAKE_CUDA_STANDARD 14)
  set(CMAKE_CUDA_STANDARD_REQUIRED ON)
  find_package(CUDAToolkit REQUIRED)   # CUDA::cublas, CUDA::cusolver
  message(STATUS "CUDA compiler found (${CMAKE_CUDA_COMPILER}, CUDA ${CUDAToolkit_VERSION}): building ${CUDA_TOOLS_STR}")

  foreach(tool ${CUDA_TOOLS})
    add_executable(${tool} src/cuda/${tool}.cpp)
    set_source_files_properties(src/cuda/${tool}.cpp PROPERTIES LANGUAGE CUDA)   # compile with nvcc
    target_include_directories(${tool} PRIVATE "${PROJECT_SOURCE_DIR}/lib/cuda")
    target_link_libraries(${tool} PRIVATE CUDA::cublas CUDA::cusolver)
    set_target_properties(${tool} PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")
  endforeach()
elseif(BUILD_CUDA_TOOLS)
  message(STATUS "No CUDA compiler found: skipping GPU tools (${CUDA_TOOLS_STR})")
else()
  message(STATUS "BUILD_CUDA_TOOLS=OFF: skipping GPU tools (${CUDA_TOOLS_STR})")
endif()

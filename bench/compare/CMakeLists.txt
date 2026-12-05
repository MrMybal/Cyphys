cmake_minimum_required(VERSION 3.24)
project(CyphysCompare LANGUAGES CXX)

# Cross-engine benchmark: the same scenes run on Cyphys and on other physics engines.
# It is a separate project: building it never changes how the Cyphys library is built or installed.
#
#   cmake --preset windows-x64          (from bench/compare)
#   cmake --build --preset windows-x64
#   build/windows-x64/Release/cyphys_compare.exe --help

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_CONFIGURATION_TYPES AND NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

option(COMPARE_WITH_JOLT "Build the Jolt Physics backend (fetched at COMPARE_JOLT_TAG)" ON)
option(COMPARE_JOLT_DOUBLE_PRECISION "Build Jolt with JPH_DOUBLE_PRECISION (large worlds)" OFF)
option(COMPARE_JOLT_AVX2 "Build Jolt with AVX2/FMA/F16C like its default CMake does (OFF: SSE4.2 only)" ON)
set(COMPARE_JOLT_TAG "v5.7.0" CACHE STRING "Jolt Physics git tag")
set(COMPARE_EXTRA_BACKENDS "" CACHE STRING "CMake files of local backends kept outside this repository (;-separated)")
option(COMPARE_TRACE "Build Cyphys with CYPHYS_TRACE=ON and enable --profile (time per Cyphys phase)" OFF)

# ---------------------------------------------------------------------------------------------
# Cyphys, built from this checkout with its usual options (CySkalyr / CySokl found as usual).
# ---------------------------------------------------------------------------------------------
set(CYPHYS_BUILD_CLI OFF CACHE BOOL "" FORCE)
set(CYPHYS_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(CYPHYS_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
set(CYPHYS_BUILD_MEASUREMENTS OFF CACHE BOOL "" FORCE)
# --profile reads Cyphys' own CyInsightLib scopes; the timings of a traced build are not the
# reference timings (each scope costs a little).
set(CYPHYS_TRACE ${COMPARE_TRACE} CACHE BOOL "" FORCE)
add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/../.." cyphys EXCLUDE_FROM_ALL)

add_executable(cyphys_compare
    src/main.cpp
    src/Scenes.cpp
    src/SceneJson.cpp
    src/Metrics.cpp
    src/System.cpp
    src/Profile.cpp
    src/CyphysBackend.cpp
)
target_include_directories(cyphys_compare PRIVATE src)
target_link_libraries(cyphys_compare PRIVATE Cyphys::Runtime Cyphys::Cook)
if(COMPARE_TRACE)
    target_link_libraries(cyphys_compare PRIVATE CyInsightLib::CyInsightLib)
    target_compile_definitions(cyphys_compare PRIVATE COMPARE_TRACE=1)
    cyphys_copy_trace_runtime(cyphys_compare)
endif()
if(MSVC)
    target_compile_options(cyphys_compare PRIVATE /W4 /permissive- /utf-8 /wd4324)
else()
    target_compile_options(cyphys_compare PRIVATE -Wall -Wextra)
endif()

# ---------------------------------------------------------------------------------------------
# Jolt Physics
# ---------------------------------------------------------------------------------------------
if(COMPARE_WITH_JOLT)
    include(FetchContent)
    FetchContent_Declare(JoltPhysics
        GIT_REPOSITORY https://github.com/jrouwe/JoltPhysics.git
        GIT_TAG ${COMPARE_JOLT_TAG}
        GIT_SHALLOW TRUE
        SOURCE_SUBDIR Build)
    # Same C runtime as Cyphys and CySkalyr (/MD): Jolt defaults to the static one.
    set(USE_STATIC_MSVC_RUNTIME_LIBRARY OFF CACHE BOOL "" FORCE)
    set(DOUBLE_PRECISION ${COMPARE_JOLT_DOUBLE_PRECISION} CACHE BOOL "" FORCE)
    set(USE_AVX2 ${COMPARE_JOLT_AVX2} CACHE BOOL "" FORCE)
    set(USE_FMADD ${COMPARE_JOLT_AVX2} CACHE BOOL "" FORCE)
    set(USE_F16C ${COMPARE_JOLT_AVX2} CACHE BOOL "" FORCE)
    set(USE_AVX512 OFF CACHE BOOL "" FORCE)
    set(TARGET_UNIT_TESTS OFF CACHE BOOL "" FORCE)
    set(TARGET_HELLO_WORLD OFF CACHE BOOL "" FORCE)
    set(TARGET_PERFORMANCE_TEST OFF CACHE BOOL "" FORCE)
    set(TARGET_SAMPLES OFF CACHE BOOL "" FORCE)
    set(TARGET_VIEWER OFF CACHE BOOL "" FORCE)
    set(ENABLE_ALL_WARNINGS OFF CACHE BOOL "" FORCE)
    # What Jolt's own "Distribution" configuration leaves out of Release: no profiler, no debug
    # renderer, no floating-point exception checks. Its other Release flags (/fp:fast, LTO) stay.
    set(PROFILER_IN_DEBUG_AND_RELEASE OFF CACHE BOOL "" FORCE)
    set(DEBUG_RENDERER_IN_DEBUG_AND_RELEASE OFF CACHE BOOL "" FORCE)
    set(FLOATING_POINT_EXCEPTIONS_ENABLED OFF CACHE BOOL "" FORCE)
    set(GENERATE_DEBUG_SYMBOLS OFF CACHE BOOL "" FORCE)
    set(ENABLE_INSTALL OFF CACHE BOOL "" FORCE)
    # No GPU compute (it would need shader compilers and SDKs).
    set(JPH_USE_DX12 OFF CACHE BOOL "" FORCE)
    set(JPH_USE_VK OFF CACHE BOOL "" FORCE)
    set(JPH_USE_MTL OFF CACHE BOOL "" FORCE)
    set(JPH_USE_CPU_COMPUTE OFF CACHE BOOL "" FORCE)
    FetchContent_MakeAvailable(JoltPhysics)

    target_sources(cyphys_compare PRIVATE src/JoltBackend.cpp)
    target_link_libraries(cyphys_compare PRIVATE Jolt)
    target_compile_definitions(cyphys_compare PRIVATE
        COMPARE_WITH_JOLT=1
        COMPARE_JOLT_TAG="${COMPARE_JOLT_TAG}"
        COMPARE_JOLT_AVX2=$<BOOL:${COMPARE_JOLT_AVX2}>)
endif()

# ---------------------------------------------------------------------------------------------
# Local backends (optional): engines that cannot be part of this repository. Each CMake file adds
# its sources to cyphys_compare; a backend registers itself with a static cmp::BackendRegistrar.
# ---------------------------------------------------------------------------------------------
foreach(_extra IN LISTS COMPARE_EXTRA_BACKENDS)
    if(NOT EXISTS "${_extra}")
        message(FATAL_ERROR "COMPARE_EXTRA_BACKENDS: ${_extra} does not exist")
    endif()
    include("${_extra}")
endforeach()

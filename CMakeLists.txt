cmake_minimum_required(VERSION 3.24)
project(Cyphys VERSION 0.1.0 LANGUAGES CXX)

if(CMAKE_GENERATOR_PLATFORM STREQUAL "ARM64EC" OR CMAKE_CXX_COMPILER_ARCHITECTURE_ID STREQUAL "ARM64EC")
    message(FATAL_ERROR "ARM64EC requires a dedicated Cyphys ABI/dispatch implementation")
endif()

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
include(cmake/SimdTargets.cmake)

option(CYPHYS_DETERMINISTIC "Enforce strict IEEE-754 deterministic floating-point behavior" ON)
option(CYPHYS_ENABLE_SIMD "Build architecture-specific SIMD kernels" ON)
option(CYPHYS_ENABLE_AVX512 "Build optional x64 AVX-512 kernels" ON)
option(CYPHYS_BUILD_CLI "Build cyphys_cli command-line tool" ON)
option(CYPHYS_BUILD_EXAMPLES "Build standalone Cyphys example executables" OFF)
option(CYPHYS_BUILD_CYPRISME_BRIDGE "Build optional Cyphys::CyprismeBridge linking Cyprisme::Runtime" OFF)
option(CYPHYS_BUILD_TESTS "Build Cyphys contract and regression tests" OFF)
option(CYPHYS_BUILD_MEASUREMENTS "Build Cyphys benchmark measurements" OFF)
option(CYPHYS_SANITIZE_ADDRESS "Enable AddressSanitizer/UBSan for validation builds" OFF)

function(cyphys_apply_compiler_flags target_name)
    if(MSVC)
        target_compile_options(${target_name} PRIVATE /W4 /wd4324 /permissive- /utf-8)
        if(CYPHYS_DETERMINISTIC)
            target_compile_options(${target_name} PRIVATE /fp:strict)
        endif()
    else()
        target_compile_options(${target_name} PRIVATE -Wall -Wextra -Wpedantic)
        if(CYPHYS_DETERMINISTIC)
            target_compile_options(${target_name} PRIVATE -fno-fast-math -ffp-contract=off)
        endif()
    endif()
    if(CYPHYS_DETERMINISTIC)
        target_compile_definitions(${target_name} PUBLIC CYPHYS_DETERMINISTIC=1)
    else()
        target_compile_definitions(${target_name} PUBLIC CYPHYS_DETERMINISTIC=0)
    endif()
endfunction()

function(cyphys_apply_sanitizer target_name)
    if(CYPHYS_SANITIZE_ADDRESS AND TARGET ${target_name})
        if(MSVC)
            target_compile_options(${target_name} PRIVATE /fsanitize=address /Zi)
            target_link_options(${target_name} PRIVATE /DEBUG /INCREMENTAL:NO)
        else()
            target_compile_options(${target_name} PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer)
            target_link_options(${target_name} PRIVATE -fsanitize=address,undefined)
        endif()
    endif()
endfunction()

# ---------------------------------------------------------------------------
# Cyphys::Runtime — Standalone 3D Physics Runtime (STL C++20 only)
# ---------------------------------------------------------------------------
add_library(CyphysRuntime STATIC
    src/core/Cpu.cpp
    src/core/Hash.cpp
    src/core/FrameAllocator.cpp
    src/core/JobSystem.cpp
    src/math/DeterminismMath.cpp
    src/collision/Primitives.cpp
    src/collision/ConvexHullShape.cpp
    src/collision/CompoundShape.cpp
    src/collision/TriangleMeshShape.cpp
    src/collision/HeightFieldShape.cpp
    src/collision/BroadPhase.cpp
    src/collision/SceneQueries.cpp
    src/collision/NarrowPhase.cpp
    src/dynamics/BodyStorage.cpp
    src/dynamics/IslandBuilder.cpp
    src/dynamics/Solver.cpp
    src/dynamics/Ccd.cpp
    src/dynamics/LocalPhysicsGrid.cpp
    src/constraints/Joints.cpp
    src/systems/CharacterController.cpp
    src/systems/Ragdoll.cpp
    src/systems/SkeletalPhysics.cpp
    src/systems/Vehicle.cpp
    src/systems/XpbdSoftBody.cpp
    src/systems/Destruction.cpp
    src/world/PhysicsWorld.cpp
)
add_library(Cyphys::Runtime ALIAS CyphysRuntime)
set_target_properties(CyphysRuntime PROPERTIES
    EXPORT_NAME Runtime
    CXX_EXTENSIONS OFF
    POSITION_INDEPENDENT_CODE ON
)
target_compile_features(CyphysRuntime PUBLIC cxx_std_20)
target_include_directories(CyphysRuntime
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/src
)
cyphys_configure_simd(CyphysRuntime)
cyphys_apply_compiler_flags(CyphysRuntime)
cyphys_apply_sanitizer(CyphysRuntime)

# ---------------------------------------------------------------------------
# Cyphys::Cook — Collision Shape Cooking & .cyphys Codec
# ---------------------------------------------------------------------------
add_library(CyphysCook STATIC
    src/cook/ConvexCooker.cpp
    src/cook/BvhCooker.cpp
    src/cook/BinaryCodec.cpp
)
add_library(Cyphys::Cook ALIAS CyphysCook)
set_target_properties(CyphysCook PROPERTIES
    EXPORT_NAME Cook
    CXX_EXTENSIONS OFF
    POSITION_INDEPENDENT_CODE ON
)
target_compile_features(CyphysCook PUBLIC cxx_std_20)
target_link_libraries(CyphysCook PUBLIC Cyphys::Runtime)
target_include_directories(CyphysCook
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/src
)
cyphys_apply_compiler_flags(CyphysCook)
cyphys_apply_sanitizer(CyphysCook)

# ---------------------------------------------------------------------------
# Cyphys::CyprismeBridge — Optional bridge to Cyprisme::Runtime (opt-in)
# ---------------------------------------------------------------------------
if(CYPHYS_BUILD_CYPRISME_BRIDGE)
    find_package(Cyprisme CONFIG REQUIRED)
    add_library(CyphysCyprismeBridge STATIC
        src/bridge/CyprismeBridge.cpp
    )
    add_library(Cyphys::CyprismeBridge ALIAS CyphysCyprismeBridge)
    set_target_properties(CyphysCyprismeBridge PROPERTIES
        EXPORT_NAME CyprismeBridge
        CXX_EXTENSIONS OFF
        POSITION_INDEPENDENT_CODE ON
        DEBUG_POSTFIX "d"
    )
    target_compile_features(CyphysCyprismeBridge PUBLIC cxx_std_20)
    target_link_libraries(CyphysCyprismeBridge PUBLIC Cyphys::Cook Cyprisme::Runtime)
    target_include_directories(CyphysCyprismeBridge PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
    cyphys_apply_compiler_flags(CyphysCyprismeBridge)
    cyphys_apply_sanitizer(CyphysCyprismeBridge)
endif()

# ---------------------------------------------------------------------------
# Cyphys::Cyphys — Umbrella interface target (Runtime + Cook)
# ---------------------------------------------------------------------------
add_library(Cyphys INTERFACE)
add_library(Cyphys::Cyphys ALIAS Cyphys)
target_link_libraries(Cyphys INTERFACE Cyphys::Runtime Cyphys::Cook)

# ---------------------------------------------------------------------------
# cyphys_cli — Standalone CLI tool (cook, inspect, bench, verify-determinism)
# ---------------------------------------------------------------------------
if(CYPHYS_BUILD_CLI)
    add_executable(cyphys_cli cli/main.cpp)
    target_link_libraries(cyphys_cli PRIVATE Cyphys::Cyphys)
    cyphys_apply_compiler_flags(cyphys_cli)
    cyphys_apply_sanitizer(cyphys_cli)
endif()

# ---------------------------------------------------------------------------
# Install & Package Export
# ---------------------------------------------------------------------------
set_target_properties(CyphysRuntime CyphysCook PROPERTIES DEBUG_POSTFIX "d")

set(CYPHYS_EXPORT_TARGETS CyphysRuntime CyphysCook Cyphys)
if(CYPHYS_BUILD_CYPRISME_BRIDGE)
    list(APPEND CYPHYS_EXPORT_TARGETS CyphysCyprismeBridge)
endif()

install(TARGETS ${CYPHYS_EXPORT_TARGETS}
    EXPORT CyphysTargets
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)
if(CYPHYS_BUILD_CLI)
    install(TARGETS cyphys_cli RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
endif()
install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(EXPORT CyphysTargets
    NAMESPACE Cyphys::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/Cyphys
)
configure_package_config_file(
    cmake/CyphysConfig.cmake.in
    ${CMAKE_CURRENT_BINARY_DIR}/CyphysConfig.cmake
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/Cyphys
)
write_basic_package_version_file(
    ${CMAKE_CURRENT_BINARY_DIR}/CyphysConfigVersion.cmake
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMinorVersion
)
install(FILES
    ${CMAKE_CURRENT_BINARY_DIR}/CyphysConfig.cmake
    ${CMAKE_CURRENT_BINARY_DIR}/CyphysConfigVersion.cmake
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/Cyphys
)
install(FILES LICENSE third_party/manifest.json
    DESTINATION ${CMAKE_INSTALL_DATADIR}/Cyphys
)
install(DIRECTORY Documentation/
    DESTINATION ${CMAKE_INSTALL_DOCDIR}/Documentation
)

# ---------------------------------------------------------------------------
# Validation Tests (opt-in)
# ---------------------------------------------------------------------------
if(CYPHYS_BUILD_TESTS)
    enable_testing()

    function(cyphys_add_test test_name test_source)
        add_executable(${test_name} ${test_source})
        target_link_libraries(${test_name} PRIVATE Cyphys::Cyphys)
        target_include_directories(${test_name} PRIVATE src)
        cyphys_apply_compiler_flags(${test_name})
        cyphys_apply_sanitizer(${test_name})
        add_test(NAME ${test_name} COMMAND ${test_name})
    endfunction()

    cyphys_add_test(cyphys_contracts tests/Contracts.cpp)
    cyphys_add_test(cyphys_math_lwc_regression tests/MathAndLwcRegression.cpp)
    cyphys_add_test(cyphys_queries_visibility_regression tests/QueriesVisibilityRegression.cpp)
    cyphys_add_test(cyphys_collision_regression tests/CollisionRegression.cpp)
    cyphys_add_test(cyphys_stability_regression tests/StabilityRegression.cpp)
    cyphys_add_test(cyphys_determinism_regression tests/DeterminismRegression.cpp)
    cyphys_add_test(cyphys_jalon3_regression tests/Jalon3Regression.cpp)
    cyphys_add_test(cyphys_systems_regression tests/SystemsRegression.cpp)
    cyphys_add_test(cyphys_skeletal_convex_regression tests/SkeletalAndConvexRegression.cpp)
    cyphys_add_test(cyphys_softbody_deformable_regression tests/SoftBodyDeformableRegression.cpp)
    cyphys_add_test(cyphys_audit_collision_regression tests/AuditCollisionRegression.cpp)
    cyphys_add_test(cyphys_audit_dynamics_regression tests/AuditDynamicsRegression.cpp)
    cyphys_add_test(cyphys_audit_systems_regression tests/AuditSystemsRegression.cpp)
    cyphys_add_test(cyphys_audit_cook_regression tests/AuditCookRegression.cpp)
    cyphys_add_test(cyphys_audit_core_regression tests/AuditCoreRegression.cpp)
    if(NOT CYPHYS_SANITIZE_ADDRESS)
        cyphys_add_test(cyphys_zero_alloc_audit tests/ZeroAllocAudit.cpp)
    endif()

    if(CYPHYS_BUILD_CYPRISME_BRIDGE)
        add_executable(cyphys_cyprisme_bridge_regression tests/CyprismeBridgeRegression.cpp)
        target_link_libraries(cyphys_cyprisme_bridge_regression PRIVATE Cyphys::CyprismeBridge Cyprisme::Cook)
        cyphys_apply_compiler_flags(cyphys_cyprisme_bridge_regression)
        cyphys_apply_sanitizer(cyphys_cyprisme_bridge_regression)
        add_test(NAME cyphys_cyprisme_bridge_regression COMMAND cyphys_cyprisme_bridge_regression)
    endif()
endif()

if(CYPHYS_BUILD_MEASUREMENTS)
    add_executable(cyphys_measurements tests/Measurements.cpp)
    target_link_libraries(cyphys_measurements PRIVATE Cyphys::Cyphys)
    cyphys_apply_compiler_flags(cyphys_measurements)
    cyphys_apply_sanitizer(cyphys_measurements)
endif()

if(CYPHYS_BUILD_EXAMPLES)
    function(cyphys_add_example ex_name ex_source)
        add_executable(${ex_name} ${ex_source})
        target_link_libraries(${ex_name} PRIVATE Cyphys::Cyphys)
        cyphys_apply_compiler_flags(${ex_name})
        cyphys_apply_sanitizer(${ex_name})
    endfunction()

    cyphys_add_example(cyphys_ex_stacking examples/StackingAndDeterminism.cpp)
    cyphys_add_example(cyphys_ex_lwc_ship examples/LargeWorldSpaceShipGrid.cpp)
    cyphys_add_example(cyphys_ex_queries examples/SimpleComplexVisibilityQueries.cpp)
    cyphys_add_example(cyphys_ex_ragdoll_vehicle examples/RagdollAndVehicleDemo.cpp)
endif()

cmake_minimum_required(VERSION 3.24)
project(Cyphys VERSION 0.5.0 LANGUAGES CXX)

if(CMAKE_GENERATOR_PLATFORM STREQUAL "ARM64EC" OR CMAKE_CXX_COMPILER_ARCHITECTURE_ID STREQUAL "ARM64EC")
    message(FATAL_ERROR "ARM64EC requires a dedicated Cyphys ABI/dispatch implementation")
endif()

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
include(cmake/SimdTargets.cmake)
include(cmake/CyphysTrace.cmake)

option(CYPHYS_DETERMINISTIC "Bit-exact results (ON) or the hot paths on CySkalyr's cyskalyr::fast functions (OFF)" ON)
option(CYPHYS_ENABLE_SIMD "Build architecture-specific SIMD kernels" ON)
option(CYPHYS_ENABLE_AVX512 "Build optional x64 AVX-512 kernels" ON)
option(CYPHYS_BUILD_CLI "Build cyphys_cli command-line tool" ON)
option(CYPHYS_BUILD_EXAMPLES "Build standalone Cyphys example executables" OFF)
option(CYPHYS_BUILD_CYPRISME_BRIDGE "Build optional Cyphys::CyprismeBridge linking Cyprisme::Runtime" OFF)
option(CYPHYS_BUILD_TESTS "Build Cyphys contract and regression tests" OFF)
option(CYPHYS_BUILD_MEASUREMENTS "Build Cyphys benchmark measurements" OFF)
option(CYPHYS_SANITIZE_ADDRESS "Enable AddressSanitizer/UBSan for validation builds" OFF)
option(CYPHYS_CYSKALYR_SHARED "Link the shared CySkalyr and CySokl libraries instead of the static ones" OFF)

# ---------------------------------------------------------------------------
# CySkalyr (Cyngine's maths) and CySokl (its foundation library)
# ---------------------------------------------------------------------------
# Located, in this order, by:
#   1. CYPHYS_CYSKALYR_PREFIX: one prefix holding both packages (what scripts/build_deps.py
#      writes for MSVC Debug and ASan builds);
#   2. CySkalyr_DIR / CySokl_DIR, or CMAKE_PREFIX_PATH naming CySkalyr;
#   3. otherwise a Cyngine checkout is assumed: the install prefixes of the sibling CySkalyr and
#      CySokl repositories, picked by platform and by CYPHYS_CYSKALYR_SHARED (named as CySkalyr's
#      scripts name them). They hold Release libraries.
set(CYPHYS_CYSKALYR_PREFIX "" CACHE PATH "Install prefix holding both CySkalyr and CySokl (optional)")
cmake_path(GET CMAKE_CURRENT_SOURCE_DIR PARENT_PATH _cyphys_parent_dir)
set(CYPHYS_CYNGINE_ROOT "${_cyphys_parent_dir}" CACHE PATH
    "Directory holding the CySkalyr and CySokl checkouts (used when they are not located otherwise)")
if(CYPHYS_CYSKALYR_PREFIX)
    set(_cyphys_dir_pattern "${CYPHYS_CYSKALYR_PREFIX}/lib/cmake/<lib>")
else()
    if(ANDROID)
        set(_cyphys_prefix_name "install-android-${CMAKE_ANDROID_ARCH_ABI}")
    elseif(WIN32)
        set(_cyphys_prefix_name "install")
    else()
        set(_cyphys_prefix_name "install-linux")
    endif()
    if(CYPHYS_CYSKALYR_SHARED)
        string(APPEND _cyphys_prefix_name "-shared")
    endif()
    set(_cyphys_dir_pattern "${CYPHYS_CYNGINE_ROOT}/<lib>/build/${_cyphys_prefix_name}/lib/cmake/<lib>")
endif()
if(DEFINED CYPHYS_PREFIX_PATTERN_USED AND NOT CYPHYS_PREFIX_PATTERN_USED STREQUAL _cyphys_dir_pattern)
    # The prefix or the flavour changed since the last configure: forget what was found before.
    unset(CySkalyr_DIR CACHE)
    unset(CySokl_DIR CACHE)
    unset(CYPHYS_PREFIX_PATTERN_USED CACHE)
endif()
if(CYPHYS_CYSKALYR_PREFIX OR (NOT CySkalyr_DIR AND NOT CMAKE_PREFIX_PATH MATCHES "CySkalyr"))
    foreach(_cyphys_lib IN ITEMS CySkalyr CySokl)
        string(REPLACE "<lib>" "${_cyphys_lib}" _cyphys_dir "${_cyphys_dir_pattern}")
        if(EXISTS "${_cyphys_dir}/${_cyphys_lib}Config.cmake")
            set(${_cyphys_lib}_DIR "${_cyphys_dir}" CACHE PATH "Directory containing ${_cyphys_lib}Config.cmake" FORCE)
            set(CYPHYS_PREFIX_PATTERN_USED "${_cyphys_dir_pattern}" CACHE INTERNAL "")
        elseif(CYPHYS_CYSKALYR_PREFIX)
            message(FATAL_ERROR "CYPHYS_CYSKALYR_PREFIX=${CYPHYS_CYSKALYR_PREFIX} has no ${_cyphys_lib} package")
        endif()
    endforeach()
endif()
find_package(CySkalyr 0.12.0 CONFIG REQUIRED)
get_target_property(_cyphys_cyskalyr_type CySkalyr::CySkalyr TYPE)
if(CYPHYS_CYSKALYR_SHARED AND NOT _cyphys_cyskalyr_type STREQUAL "SHARED_LIBRARY")
    message(FATAL_ERROR "CYPHYS_CYSKALYR_SHARED is ON but ${CySkalyr_DIR} holds a ${_cyphys_cyskalyr_type} "
                        "CySkalyr: point CySkalyr_DIR and CySokl_DIR at a shared install prefix.")
elseif(NOT CYPHYS_CYSKALYR_SHARED AND _cyphys_cyskalyr_type STREQUAL "SHARED_LIBRARY")
    message(FATAL_ERROR "CYPHYS_CYSKALYR_SHARED is OFF but ${CySkalyr_DIR} holds a shared CySkalyr: "
                        "turn the option ON or point CySkalyr_DIR and CySokl_DIR at a static install prefix.")
endif()
message(STATUS "Cyphys: CySkalyr ${CySkalyr_VERSION} (${_cyphys_cyskalyr_type}) from ${CySkalyr_DIR}, "
               "CySokl ${CySokl_VERSION} from ${CySokl_DIR}")
get_target_property(_cyphys_cyskalyr_configs CySkalyr::CySkalyr IMPORTED_CONFIGURATIONS)
if(MSVC AND NOT "DEBUG" IN_LIST _cyphys_cyskalyr_configs)
    message(STATUS "Cyphys: this CySkalyr has no Debug build; MSVC Debug and ASan builds of Cyphys need "
                   "-DCYPHYS_CYSKALYR_PREFIX=<prefix printed by scripts/build_deps.py>")
endif()

# Executables linked to the shared CySkalyr on Windows need its DLL and CySokl's next to them.
function(cyphys_copy_runtime_dlls target_name)
    cyphys_copy_trace_runtime(${target_name})
    if(WIN32 AND CYPHYS_CYSKALYR_SHARED)
        add_custom_command(TARGET ${target_name} POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                    $<TARGET_RUNTIME_DLLS:${target_name}> $<TARGET_FILE_DIR:${target_name}>
            COMMAND_EXPAND_LISTS)
    endif()
endfunction()

# Floating-point options, the same in both modes: IEEE operations in source order, never contracted (MSVC
# /fp:strict; Clang and GCC -fno-fast-math -ffp-contract=off, which is also what CySkalyr asks; clang-cl takes them
# through /clang:, since its /fp:strict would also make every operation honour the floating-point environment,
# which determinism does not need and which costs a lot under Clang). CYPHYS_DETERMINISTIC=OFF changes no compiler
# option: it routes the hot paths to CySkalyr's cyskalyr::fast functions (src/core/FpMode.h). Cyphys sets no
# instruction set: wider SIMD is chosen at run time; the baseline is the one of the project that builds it.
function(cyphys_apply_compiler_flags target_name)
    cyphys_instrument_target(${target_name})
    if(CMAKE_CXX_COMPILER_ID STREQUAL "Clang" AND CMAKE_CXX_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
        set(_cyphys_fp_prefix "/clang:")
    else()
        set(_cyphys_fp_prefix "")
    endif()
    if(MSVC)
        target_compile_options(${target_name} PRIVATE /W4 /wd4324 /permissive- /utf-8)
    else()
        target_compile_options(${target_name} PRIVATE -Wall -Wextra -Wpedantic)
    endif()
    if(MSVC AND NOT _cyphys_fp_prefix)
        target_compile_options(${target_name} PRIVATE /fp:strict)
    else()
        target_compile_options(${target_name} PRIVATE ${_cyphys_fp_prefix}-fno-fast-math ${_cyphys_fp_prefix}-ffp-contract=off)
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
    src/dynamics/SolverLargeIsland.cpp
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
    src/world/SavedState.cpp
)
add_library(Cyphys::Runtime ALIAS CyphysRuntime)
set_target_properties(CyphysRuntime PROPERTIES
    EXPORT_NAME Runtime
    CXX_EXTENSIONS OFF
    POSITION_INDEPENDENT_CODE ON
)
target_compile_features(CyphysRuntime PUBLIC cxx_std_20)
# CySkalyr propagates -ffp-contract=off to GCC and Clang; MSVC gets /fp:strict below.
target_link_libraries(CyphysRuntime PUBLIC CySkalyr::CySkalyr)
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
    cyphys_copy_runtime_dlls(cyphys_cli)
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
    if(CYPHYS_TRACE)
        if(WIN32)
            install(FILES $<TARGET_FILE:CyInsightLib::CyInsightLib> DESTINATION ${CMAKE_INSTALL_BINDIR})
        else()
            set_target_properties(cyphys_cli PROPERTIES INSTALL_RPATH_USE_LINK_PATH ON)
            if(TARGET CyInsightLib)
                set_property(TARGET cyphys_cli APPEND PROPERTY INSTALL_RPATH "$<TARGET_FILE_DIR:CyInsightLib::CyInsightLib>")
            endif()
        endif()
    endif()
    if(CYPHYS_CYSKALYR_SHARED)
        if(WIN32)
            # Windows has no run path: an .exe loads its DLLs from its own folder or from the PATH. The installed
            # tool gets copies of CySkalyr's and CySokl's DLLs next to it. They are refreshed by reinstalling Cyphys
            # with each CySkalyr version, and this bin/ must never be on an application's PATH (an outdated copy
            # could be loaded instead of CySkalyr's own).
            install(IMPORTED_RUNTIME_ARTIFACTS CySkalyr::CySkalyr CySokl::CySokl
                RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
        else()
            # The installed tool finds libcyskalyr and libcysokl in their own prefixes through its run path: no copy.
            set_target_properties(cyphys_cli PROPERTIES INSTALL_RPATH_USE_LINK_PATH ON)
        endif()
    endif()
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
install(FILES third_party/licenses/CyInsightLib.txt
    DESTINATION ${CMAKE_INSTALL_DATADIR}/Cyphys/licenses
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
        cyphys_copy_runtime_dlls(${test_name})
        add_test(NAME ${test_name} COMMAND ${test_name})
    endfunction()

    # CySkalyr is wired in: headers and linked library agree, the float environment is strict.
    cyphys_add_test(cyphys_cyskalyr_link tests/CySkalyrLink.cpp)
    target_compile_definitions(cyphys_cyskalyr_link PRIVATE
        CYPHYS_EXPECT_CYSKALYR_SHARED=$<BOOL:${CYPHYS_CYSKALYR_SHARED}>)

    cyphys_add_test(cyphys_trace_integration tests/TraceIntegration.cpp)
    set_tests_properties(cyphys_trace_integration PROPERTIES TIMEOUT 30)
    if(CYPHYS_TRACE)
        target_link_libraries(cyphys_trace_integration PRIVATE CyInsightLib::Trace)
    endif()
    cyphys_add_test(cyphys_contracts tests/Contracts.cpp)
    cyphys_add_test(cyphys_math_lwc_regression tests/MathAndLwcRegression.cpp)
    cyphys_add_test(cyphys_queries_visibility_regression tests/QueriesVisibilityRegression.cpp)
    cyphys_add_test(cyphys_collision_regression tests/CollisionRegression.cpp)
    cyphys_add_test(cyphys_stability_regression tests/StabilityRegression.cpp)
    cyphys_add_test(cyphys_contact_manifold_regression tests/ContactManifoldRegression.cpp)
    # Ordinary game situations played through the whole world.
    cyphys_add_test(cyphys_scenario_regression tests/ScenarioRegression.cpp)
    cyphys_add_test(cyphys_query_regression tests/QueryRegression.cpp)
    cyphys_add_test(cyphys_saved_state_regression tests/SavedStateRegression.cpp)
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
    # Same trajectories as before the move to Cyngine's frame and unit (references recorded at 9255bd1).
    cyphys_add_test(cyphys_frame_unit_invariance tests/FrameUnitInvariance.cpp)
    cyphys_add_test(cyphys_frame_paths_regression tests/FramePathsRegression.cpp)
    if(NOT CYPHYS_SANITIZE_ADDRESS)
        cyphys_add_test(cyphys_zero_alloc_audit tests/ZeroAllocAudit.cpp)
    endif()

    if(CYPHYS_BUILD_CYPRISME_BRIDGE)
        add_executable(cyphys_cyprisme_bridge_regression tests/CyprismeBridgeRegression.cpp)
        target_link_libraries(cyphys_cyprisme_bridge_regression PRIVATE Cyphys::CyprismeBridge Cyprisme::Cook)
        cyphys_apply_compiler_flags(cyphys_cyprisme_bridge_regression)
        cyphys_apply_sanitizer(cyphys_cyprisme_bridge_regression)
        cyphys_copy_runtime_dlls(cyphys_cyprisme_bridge_regression)
        add_test(NAME cyphys_cyprisme_bridge_regression COMMAND cyphys_cyprisme_bridge_regression)
    endif()
endif()

if(CYPHYS_BUILD_MEASUREMENTS)
    add_executable(cyphys_measurements tests/Measurements.cpp)
    target_link_libraries(cyphys_measurements PRIVATE Cyphys::Cyphys)
    cyphys_apply_compiler_flags(cyphys_measurements)
    cyphys_apply_sanitizer(cyphys_measurements)
    cyphys_copy_runtime_dlls(cyphys_measurements)
endif()

if(CYPHYS_BUILD_EXAMPLES)
    function(cyphys_add_example ex_name ex_source)
        add_executable(${ex_name} ${ex_source})
        target_link_libraries(${ex_name} PRIVATE Cyphys::Cyphys)
        cyphys_apply_compiler_flags(${ex_name})
        cyphys_apply_sanitizer(${ex_name})
        cyphys_copy_runtime_dlls(${ex_name})
    endfunction()

    cyphys_add_example(cyphys_ex_stacking examples/StackingAndDeterminism.cpp)
    cyphys_add_example(cyphys_ex_lwc_ship examples/LargeWorldSpaceShipGrid.cpp)
    cyphys_add_example(cyphys_ex_queries examples/SimpleComplexVisibilityQueries.cpp)
    cyphys_add_example(cyphys_ex_ragdoll_vehicle examples/RagdollAndVehicleDemo.cpp)
endif()

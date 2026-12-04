# One CyInsightLib runtime shared with the host application; never instrument dependencies here.
option(CYPHYS_TRACE "Compile Cyphys instrumentation and enable CLI trace capture" OFF)

if(NOT TARGET CyInsightLib::Headers OR (CYPHYS_TRACE AND NOT TARGET CyInsightLib::CyInsightLib))
    find_package(CyInsightLib 0.1.1 CONFIG QUIET)
endif()
if(NOT TARGET CyInsightLib::Headers)
    include(FetchContent)
    FetchContent_Declare(CyInsightLib
        GIT_REPOSITORY https://github.com/MrMybal/CyInsightLib.git
        GIT_TAG bc844721f2c1be0d037cc506be4f7d0d921329a4  # v0.1.1
        GIT_SUBMODULES "")
    function(cyphys_provide_trace_runtime)
        set(BUILD_SHARED_LIBS ON)
        set(CYINSIGHTLIB_ENABLED ON)
        set(CYINSIGHTLIB_BUILD_TESTS OFF)
        set(CYINSIGHTLIB_BUILD_EXAMPLE OFF)
        set(CYINSIGHTLIB_BUILD_BENCHMARK OFF)
        set(CYINSIGHTLIB_INSTALL OFF)
        FetchContent_MakeAvailable(CyInsightLib)
    endfunction()
    cyphys_provide_trace_runtime()
endif()

add_library(CyphysTrace INTERFACE)
target_link_libraries(CyphysTrace INTERFACE CyInsightLib::Headers)
if(CYPHYS_TRACE)
    if(NOT TARGET CyInsightLib::CyInsightLib)
        message(FATAL_ERROR "CYPHYS_TRACE requires the host's shared CyInsightLib runtime")
    endif()
    get_target_property(_cyphys_trace_type CyInsightLib::CyInsightLib TYPE)
    if(NOT _cyphys_trace_type STREQUAL "SHARED_LIBRARY")
        message(FATAL_ERROR "CYPHYS_TRACE requires one shared CyInsightLib runtime per process")
    endif()
    target_link_libraries(CyphysTrace INTERFACE CyInsightLib::CyInsightLib)
else()
    target_compile_definitions(CyphysTrace INTERFACE CYINSIGHTLIB_ENABLED=0)
endif()

function(cyphys_instrument_target target_name)
    # Instrumentation is implementation-only. OFF exports need neither SDK headers nor runtime.
    target_link_libraries(${target_name} PRIVATE "$<BUILD_INTERFACE:CyphysTrace>")
    # The installed package attaches the common runtime after importing its own targets.
    # This also permits a parent application to FetchContent the SDK with installation disabled.
endfunction()

function(cyphys_copy_trace_runtime target_name)
    if(WIN32 AND CYPHYS_TRACE)
        add_custom_command(TARGET ${target_name} POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:CyInsightLib::CyInsightLib> $<TARGET_FILE_DIR:${target_name}>)
    endif()
endfunction()

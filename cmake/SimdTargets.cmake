# Cyphys SIMD per-source-file configuration (never global -march=native)

function(cyphys_configure_simd target_name)
    if(MSVC AND CMAKE_CXX_COMPILER_ARCHITECTURE_ID)
        string(TOLOWER "${CMAKE_CXX_COMPILER_ARCHITECTURE_ID}" cyphys_processor)
    else()
        string(TOLOWER "${CMAKE_SYSTEM_PROCESSOR}" cyphys_processor)
    endif()

    set(cyphys_sse2 0)
    set(cyphys_avx2 0)
    set(cyphys_avx512 0)
    set(cyphys_neon 0)
    set(cyphys_sve 0)

    target_sources(${target_name} PRIVATE
        src/simd/Scalar.cpp
        src/simd/SimdDispatch.cpp
    )

    if(CYPHYS_ENABLE_SIMD)
        if(cyphys_processor MATCHES "^(amd64|x86_64|x64|x86|i[3-6]86)$")
            set(cyphys_sse2 1)
            set(cyphys_avx2 1)
            target_sources(${target_name} PRIVATE
                src/simd/Sse2.cpp
                src/simd/Avx2.cpp
            )
            if(CYPHYS_ENABLE_AVX512 AND CMAKE_SIZEOF_VOID_P EQUAL 8)
                set(cyphys_avx512 1)
                target_sources(${target_name} PRIVATE src/simd/Avx512.cpp)
                # No -mno-fma here: AVX-512F implies FMA in LLVM/GCC, so -mno-fma would also disable AVX-512.
                # Contraction is already forbidden target-wide by -ffp-contract=off (deterministic builds).
                if(MSVC)
                    set_source_files_properties(src/simd/Avx512.cpp PROPERTIES COMPILE_OPTIONS "/arch:AVX512")
                else()
                    set_source_files_properties(src/simd/Avx512.cpp PROPERTIES COMPILE_OPTIONS "-mavx512f;-mavx512dq;-mavx512cd;-mavx512bw;-mavx512vl")
                endif()
            endif()
            if(MSVC)
                set_source_files_properties(src/simd/Avx2.cpp PROPERTIES COMPILE_OPTIONS "/arch:AVX2")
                if(CMAKE_SIZEOF_VOID_P EQUAL 4)
                    set_source_files_properties(src/simd/Sse2.cpp PROPERTIES COMPILE_OPTIONS "/arch:SSE2")
                endif()
            else()
                set_source_files_properties(src/simd/Sse2.cpp PROPERTIES COMPILE_OPTIONS "-msse2")
                set_source_files_properties(src/simd/Avx2.cpp PROPERTIES COMPILE_OPTIONS "-mavx2;-mno-fma")
            endif()
        elseif(cyphys_processor MATCHES "^(arm64|aarch64|armv[7-8].*|arm)$")
            set(cyphys_neon 1)
            target_sources(${target_name} PRIVATE src/simd/Neon.cpp)
            if(NOT MSVC AND NOT cyphys_processor MATCHES "^(arm64|aarch64)$")
                set_source_files_properties(src/simd/Neon.cpp PROPERTIES COMPILE_OPTIONS "-mfpu=neon")
            endif()
        endif()
    endif()

    target_compile_definitions(${target_name} PRIVATE
        CYPHYS_HAS_SSE2=${cyphys_sse2}
        CYPHYS_HAS_AVX2=${cyphys_avx2}
        CYPHYS_HAS_AVX512=${cyphys_avx512}
        CYPHYS_HAS_NEON=${cyphys_neon}
        CYPHYS_HAS_SVE=${cyphys_sve}
    )

    set(CYPHYS_COMPILED_SSE2 ${cyphys_sse2} PARENT_SCOPE)
    set(CYPHYS_COMPILED_AVX2 ${cyphys_avx2} PARENT_SCOPE)
    set(CYPHYS_COMPILED_AVX512 ${cyphys_avx512} PARENT_SCOPE)
    set(CYPHYS_COMPILED_NEON ${cyphys_neon} PARENT_SCOPE)
    set(CYPHYS_COMPILED_SVE ${cyphys_sve} PARENT_SCOPE)
endfunction()

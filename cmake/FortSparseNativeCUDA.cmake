# Included after creating the fortsparse target, only when CUDA is requested.
# Ordinary CPU builds never need CUDA. Architectures follow the caller's
# CMAKE_CUDA_ARCHITECTURES, so installed binaries can target declared runners.
# CUDA is enabled in the root before creating src/ so that directory inherits
# the language's compile rules. The optional target is configured here.
target_sources(fortsparse PRIVATE
    ${PROJECT_SOURCE_DIR}/src/native/fsparse_spd_cuda.cu
    ${PROJECT_SOURCE_DIR}/src/native/fsparse_spd_solve_op.cu)
target_compile_definitions(fortsparse PRIVATE FORTSPARSE_HAVE_NATIVE_CUDA)
target_include_directories(fortsparse PRIVATE ${PROJECT_SOURCE_DIR}/src/generated)
target_link_libraries(fortsparse PUBLIC CUDA::cudart CUDA::cublas)
set_target_properties(fortsparse PROPERTIES CUDA_STANDARD 14 CUDA_STANDARD_REQUIRED ON)

function(fortsparse_add_cuda_tests)
    add_test(NAME test_fortsparse_native_cuda_contract
        COMMAND test_fortsparse_native --cuda)
    set_tests_properties(test_fortsparse_native_cuda_contract PROPERTIES
        LABELS "native;cuda;fast" TIMEOUT 60)
    add_test(NAME test_fortsparse_native_supernodes_cuda
        COMMAND test_fortsparse_native_supernodes --cuda)
    set_tests_properties(test_fortsparse_native_supernodes_cuda PROPERTIES
        LABELS "native;cuda;fast" TIMEOUT 60)
    add_test(NAME test_fortsparse_native_supernodes_cuda_levels
        COMMAND test_fortsparse_native_supernodes --cuda-levels)
    set_tests_properties(test_fortsparse_native_supernodes_cuda_levels PROPERTIES
        LABELS "native;cuda;fast" TIMEOUT 60)
    foreach(test IN ITEMS test_fortsparse_spd_cuda_leaves test_fortsparse_spd_cuda
            test_fortsparse_spd_cuda_thin_panel test_fortsparse_spd_cuda_levels
            test_fortsparse_spd_cuda_solve test_fortsparse_spd_solve_op)
        add_executable(${test} ${PROJECT_SOURCE_DIR}/test-cmake/cuda/${test}.cu)
        target_link_libraries(${test} PRIVATE fortsparse)
        target_include_directories(${test} PRIVATE
            ${PROJECT_SOURCE_DIR}/include ${PROJECT_SOURCE_DIR}/src/generated)
        set_target_properties(${test} PROPERTIES
            CUDA_STANDARD 14 CUDA_STANDARD_REQUIRED ON)
        add_test(NAME ${test} COMMAND ${test})
        set_tests_properties(${test} PROPERTIES LABELS "native;cuda;fast" TIMEOUT 60)
    endforeach()
    # Independent allocation oracle observes only this static library's explicit
    # CUDA calls; runtime/vendor internal pools are outside the payload contract.
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
        add_executable(test_fortsparse_spd_cuda_memory
            ${PROJECT_SOURCE_DIR}/test-cmake/cuda/test_fortsparse_spd_cuda_memory.cu)
        target_link_libraries(test_fortsparse_spd_cuda_memory PRIVATE fortsparse)
        set_target_properties(test_fortsparse_spd_cuda_memory PROPERTIES
            CUDA_STANDARD 14 CUDA_STANDARD_REQUIRED ON)
        target_link_options(test_fortsparse_spd_cuda_memory PRIVATE
            "LINKER:--wrap=cudaMalloc" "LINKER:--wrap=cudaFree")
        add_test(NAME test_fortsparse_spd_cuda_memory
            COMMAND test_fortsparse_spd_cuda_memory)
        set_tests_properties(test_fortsparse_spd_cuda_memory PROPERTIES
            LABELS "native;cuda;memory;fast" TIMEOUT 60)
    endif()
    add_executable(test_fortsparse_native_cuda_memory
        ${PROJECT_SOURCE_DIR}/test-cmake/cuda/test_fortsparse_native_cuda_memory.f90)
    target_link_libraries(test_fortsparse_native_cuda_memory PRIVATE fortsparse)
    add_test(NAME test_fortsparse_native_cuda_memory
        COMMAND test_fortsparse_native_cuda_memory)
    set_tests_properties(test_fortsparse_native_cuda_memory PROPERTIES
        LABELS "native;cuda;fast" TIMEOUT 60)
    add_executable(test_fortsparse_native_cuda_binding
        ${PROJECT_SOURCE_DIR}/test-cmake/cuda/test_fortsparse_native_cuda_binding.f90)
    target_link_libraries(test_fortsparse_native_cuda_binding PRIVATE fortsparse)
    add_test(NAME test_fortsparse_native_cuda_binding
        COMMAND test_fortsparse_native_cuda_binding)
    set_tests_properties(test_fortsparse_native_cuda_binding PROPERTIES
        LABELS "native;cuda;fast" TIMEOUT 60)
    # The CUDA tests share one device and its memory: `ctest -j` runs them one
    # at a time, beside the CPU tests.
    get_property(defined DIRECTORY ${PROJECT_SOURCE_DIR} PROPERTY TESTS)
    foreach(test IN LISTS defined)
        get_test_property(${test} LABELS labels)
        if("cuda" IN_LIST labels)
            set_property(TEST ${test} APPEND PROPERTY RESOURCE_LOCK cuda_device)
        endif()
    endforeach()
endfunction()

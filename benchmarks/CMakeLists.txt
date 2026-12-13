add_executable(sparse_bdf_benchmark sparse_bdf_benchmark.f90)
target_link_libraries(sparse_bdf_benchmark diffeq)
add_executable(parallel_jacobian_benchmark parallel_jacobian_benchmark.f90)
target_link_libraries(parallel_jacobian_benchmark diffeq)

if (BUILD_SHARED_LIBS AND WIN32)
    add_custom_command(
        TARGET sparse_bdf_benchmark POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
        $<TARGET_RUNTIME_DLLS:sparse_bdf_benchmark>
        $<TARGET_FILE_DIR:sparse_bdf_benchmark>
        COMMAND_EXPAND_LISTS
    )
    add_custom_command(
        TARGET parallel_jacobian_benchmark POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
        $<TARGET_RUNTIME_DLLS:parallel_jacobian_benchmark>
        $<TARGET_FILE_DIR:parallel_jacobian_benchmark>
        COMMAND_EXPAND_LISTS
    )
endif()

if (BUILD_TESTING)
    add_test(NAME sparse_bdf_benchmark_smoke COMMAND $<TARGET_FILE:sparse_bdf_benchmark> 20)
    set_tests_properties(sparse_bdf_benchmark_smoke PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")
    add_test(NAME sparse_bdf_benchmark_tuned COMMAND $<TARGET_FILE:sparse_bdf_benchmark>
        20 20 0.3 0 0.01 0.0001)
    set_tests_properties(sparse_bdf_benchmark_tuned PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")
    add_test(NAME sparse_bdf_benchmark_adaptive_reuse COMMAND $<TARGET_FILE:sparse_bdf_benchmark>
        20 20 0.3 262144 0.01 0.0001 1 1)
    set_tests_properties(sparse_bdf_benchmark_adaptive_reuse PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")
    add_test(NAME parallel_jacobian_benchmark_serial COMMAND $<TARGET_FILE:parallel_jacobian_benchmark> 32 1 1)
    add_test(NAME parallel_jacobian_benchmark_parallel COMMAND $<TARGET_FILE:parallel_jacobian_benchmark> 32 2 1)
    add_test(NAME parallel_jacobian_benchmark_ad_serial COMMAND $<TARGET_FILE:parallel_jacobian_benchmark> 32 1 1 ad)
    add_test(NAME parallel_jacobian_benchmark_ad_parallel COMMAND $<TARGET_FILE:parallel_jacobian_benchmark> 32 2 1 ad)
    set_tests_properties(parallel_jacobian_benchmark_serial parallel_jacobian_benchmark_parallel
        parallel_jacobian_benchmark_ad_serial parallel_jacobian_benchmark_ad_parallel
        PROPERTIES ENVIRONMENT "OMP_DYNAMIC=FALSE;OMP_NUM_THREADS=1;MKL_NUM_THREADS=1")
endif()

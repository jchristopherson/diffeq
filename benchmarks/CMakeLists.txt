find_package(OpenMP REQUIRED COMPONENTS Fortran)

add_library(benchmark_clock STATIC benchmark_clock.f90)
set_target_properties(benchmark_clock PROPERTIES
    Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/benchmark_clock_mod)
target_include_directories(benchmark_clock PUBLIC ${CMAKE_CURRENT_BINARY_DIR}/benchmark_clock_mod)
target_link_libraries(benchmark_clock PUBLIC OpenMP::OpenMP_Fortran)

add_executable(sparse_bdf_benchmark sparse_bdf_benchmark.f90)
target_link_libraries(sparse_bdf_benchmark diffeq benchmark_clock)
add_executable(sparse_rosenbrock_benchmark sparse_rosenbrock_benchmark.f90)
target_link_libraries(sparse_rosenbrock_benchmark diffeq benchmark_clock)
add_executable(parallel_jacobian_benchmark parallel_jacobian_benchmark.f90)
target_link_libraries(parallel_jacobian_benchmark diffeq benchmark_clock)
add_executable(dense_solver_benchmark dense_solver_benchmark.f90)
target_link_libraries(dense_solver_benchmark diffeq benchmark_clock)
add_executable(rosenbrock_order_benchmark rosenbrock_order_benchmark.f90)
target_link_libraries(rosenbrock_order_benchmark diffeq)

if (BUILD_SHARED_LIBS AND WIN32)
    add_custom_command(
        TARGET sparse_bdf_benchmark POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
        $<TARGET_RUNTIME_DLLS:sparse_bdf_benchmark>
        $<TARGET_FILE_DIR:sparse_bdf_benchmark>
        COMMAND_EXPAND_LISTS
    )
    add_custom_command(
        TARGET sparse_rosenbrock_benchmark POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
        $<TARGET_RUNTIME_DLLS:sparse_rosenbrock_benchmark>
        $<TARGET_FILE_DIR:sparse_rosenbrock_benchmark>
        COMMAND_EXPAND_LISTS
    )
    add_custom_command(
        TARGET parallel_jacobian_benchmark POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
        $<TARGET_RUNTIME_DLLS:parallel_jacobian_benchmark>
        $<TARGET_FILE_DIR:parallel_jacobian_benchmark>
        COMMAND_EXPAND_LISTS
    )
    add_custom_command(
        TARGET dense_solver_benchmark POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
        $<TARGET_RUNTIME_DLLS:dense_solver_benchmark>
        $<TARGET_FILE_DIR:dense_solver_benchmark>
        COMMAND_EXPAND_LISTS
    )
    add_custom_command(
        TARGET rosenbrock_order_benchmark POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
        $<TARGET_RUNTIME_DLLS:rosenbrock_order_benchmark>
        $<TARGET_FILE_DIR:rosenbrock_order_benchmark>
        COMMAND_EXPAND_LISTS
    )
endif()

if (BUILD_TESTING)
    add_test(NAME rosenbrock_order_benchmark COMMAND $<TARGET_FILE:rosenbrock_order_benchmark>)
    set_tests_properties(rosenbrock_order_benchmark PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
    foreach(solver adams bdf-full bdf-modified bdf-quasi rk23 rk45 rk853 tsit54 rosenbrock kc4 kc5)
        foreach(problem stiff nonstiff)
            add_test(NAME dense_solver_${solver}_${problem}
                COMMAND $<TARGET_FILE:dense_solver_benchmark> ${solver} ${problem} 8 2)
            set_tests_properties(dense_solver_${solver}_${problem} PROPERTIES
                ENVIRONMENT "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
        endforeach()
    endforeach()
    add_test(NAME dense_solver_invalid_solver COMMAND $<TARGET_FILE:dense_solver_benchmark> invalid)
    add_test(NAME dense_solver_invalid_problem COMMAND $<TARGET_FILE:dense_solver_benchmark> rk45 invalid)
    add_test(NAME dense_solver_invalid_size COMMAND $<TARGET_FILE:dense_solver_benchmark> rk45 stiff 3)
    add_test(NAME dense_solver_invalid_repetitions COMMAND $<TARGET_FILE:dense_solver_benchmark> rk45 stiff 8 0)
    foreach(solver adams bdf-full bdf-modified bdf-quasi rk23 rk45 rk853 tsit54 rosenbrock kc4 kc5)
        add_test(NAME dense_solver_${solver}_transient
            COMMAND $<TARGET_FILE:dense_solver_benchmark> ${solver} transient 16 2)
        set_tests_properties(dense_solver_${solver}_transient PROPERTIES
            ENVIRONMENT "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
    endforeach()
    foreach(solver kc4 kc5)
        foreach(problem stiff-fd strong strong-fd)
            add_test(NAME dense_solver_${solver}_${problem}
                COMMAND $<TARGET_FILE:dense_solver_benchmark> ${solver} ${problem} 16 2)
            set_tests_properties(dense_solver_${solver}_${problem} PROPERTIES
                ENVIRONMENT "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
        endforeach()
    endforeach()
    add_test(NAME dense_solver_kc5_midpoint_transient
        COMMAND $<TARGET_FILE:dense_solver_benchmark> kc5-midpoint transient 128 1)
    set_tests_properties(dense_solver_kc5_midpoint_transient PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
    foreach(problem linear linear-fd)
        add_test(NAME dense_solver_rosenbrock_${problem}
            COMMAND $<TARGET_FILE:dense_solver_benchmark> rosenbrock ${problem} 16 2)
        set_tests_properties(dense_solver_rosenbrock_${problem} PROPERTIES
            ENVIRONMENT "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
    endforeach()
    add_test(NAME dense_solver_bdf_no_reuse
        COMMAND $<TARGET_FILE:dense_solver_benchmark> bdf-modified transient 16 2 0 0)
    set_tests_properties(dense_solver_bdf_no_reuse PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
    add_test(NAME dense_solver_invalid_reuse COMMAND $<TARGET_FILE:dense_solver_benchmark> bdf-modified stiff 8 1 -1)
    add_test(NAME dense_solver_invalid_band COMMAND $<TARGET_FILE:dense_solver_benchmark> bdf-modified stiff 8 1 1 NaN)
    add_test(NAME dense_solver_negative_band COMMAND $<TARGET_FILE:dense_solver_benchmark> bdf-modified stiff 8 1 1 -0.1)
    add_test(NAME dense_solver_invalid_reuse_solver COMMAND $<TARGET_FILE:dense_solver_benchmark> rk45 stiff 8 1 1)
    set_tests_properties(dense_solver_invalid_solver dense_solver_invalid_problem dense_solver_invalid_size
        dense_solver_invalid_repetitions dense_solver_invalid_reuse dense_solver_invalid_band dense_solver_negative_band
        dense_solver_invalid_reuse_solver PROPERTIES WILL_FAIL TRUE)
    add_test(NAME sparse_bdf_benchmark_smoke COMMAND $<TARGET_FILE:sparse_bdf_benchmark> 20)
    set_tests_properties(sparse_bdf_benchmark_smoke PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")
    add_test(NAME sparse_rosenbrock_benchmark_smoke
        COMMAND $<TARGET_FILE:sparse_rosenbrock_benchmark> 20)
    set_tests_properties(sparse_rosenbrock_benchmark_smoke PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")
    add_test(NAME sparse_rosenbrock_benchmark_reuse
        COMMAND $<TARGET_FILE:sparse_rosenbrock_benchmark> 20 0.01 0.0001 1)
    set_tests_properties(sparse_rosenbrock_benchmark_reuse PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")
    foreach(method direct amg)
        add_test(NAME sparse_rosenbrock_benchmark_${method}
            COMMAND $<TARGET_FILE:sparse_rosenbrock_benchmark> 8 0.01 0.0001 0 ${method})
        add_test(NAME sparse_bdf_benchmark_${method}
            COMMAND $<TARGET_FILE:sparse_bdf_benchmark> 8 20 0.3 262144 0.01 0.0001 0 0 ${method})
        set_tests_properties(sparse_rosenbrock_benchmark_${method} sparse_bdf_benchmark_${method}
            PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
    endforeach()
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

module fortsparse
    !! Public interface of fortsparse. `use fortsparse` reaches everything below.
    !!
    !! | Module | Content |
    !! | --- | --- |
    !! | [[fortsparse_kinds]] | real and integer kinds `dp`, `sp`, `i4`, `i8` |
    !! | [[fortsparse_status]] | `fortsparse_status_t` and status codes |
    !! | [[fortsparse_csc]] | `csc_t`, `csc_z_t`, assembly from triplets, matrix-vector product |
    !! | [[fortsparse_solver]] | `sparse_solver_t`, factor, solve, refactor, derivatives |
    !! | [[fortsparse_backend]] | `sparse_options_t`, `sparse_factor_stats_t` and option constants |
    !! | [[fortsparse_memory]] | `sparse_memory_plan_t` |
    !! | [[fortsparse_inertia]] | inertia reliability codes |
    !! | [[fortsparse_mixed_lu]] | LU with single-precision factor storage |
    !! | [[fortsparse_ilutp]] | incomplete LU with thresholds and pivoting |
    !! | [[fortsparse_csr]] | `csr_t` |
    !! | [[fortsparse_pcg]] | preconditioned conjugate gradients |
    !! | [[fortsparse_amg]], [[fortsparse_smoothers]] | algebraic multigrid and smoothers |
    !! | [[fortsparse_ams]] | auxiliary-space Maxwell preconditioner |
    use fortsparse_kinds, only: dp, sp, i4, i8
    use fortsparse_status, only: fortsparse_status_t, status_ok, status_set, &
        FORTSPARSE_OK, FORTSPARSE_SINGULAR, FORTSPARSE_INVALID_MATRIX, &
        FORTSPARSE_BACKEND_UNAVAILABLE, FORTSPARSE_NOT_FACTORED, &
        FORTSPARSE_INTERNAL_ERROR, FORTSPARSE_OUT_OF_MEMORY, &
        FORTSPARSE_INDEX_OVERFLOW, FORTSPARSE_NOT_POSITIVE_DEFINITE, &
        FORTSPARSE_RESOURCE_LIMIT, FORTSPARSE_NOT_CONVERGED
    use fortsparse_backend, only: FORTSPARSE_MEMORY_AUTO, FORTSPARSE_MEMORY_LOW, &
        FORTSPARSE_OP_NORMAL, FORTSPARSE_OP_TRANSPOSE, FORTSPARSE_OP_ADJOINT, &
        FORTSPARSE_LU_AUTO, FORTSPARSE_LU_SCALAR, FORTSPARSE_LU_SUPERNODAL, &
        FORTSPARSE_MATCHING_NONE, FORTSPARSE_MATCHING_STRUCTURAL, &
        FORTSPARSE_MATCHING_WEIGHTED, FORTSPARSE_TRIANGLE_FULL, &
        FORTSPARSE_TRIANGLE_LOWER, FORTSPARSE_TRIANGLE_UPPER
    use fortsparse_inertia, only: FORTSPARSE_INERTIA_UNAVAILABLE, &
        FORTSPARSE_INERTIA_RELIABLE, FORTSPARSE_INERTIA_UNCERTAIN, &
        FORTSPARSE_INERTIA_SINGULAR
    use fortsparse_memory, only: MEMORY_PLAN_EXACT_LAYOUT, MEMORY_PLAN_BOUND, &
        MEMORY_PLAN_ESTIMATE
    use fortsparse_version, only: fortsparse_version_string
    use fortsparse_mixed_lu, only: mixed_lu_t, mixed_lu_z_t, &
        mixed_solve_report_t, mixed_solve_batch, mixed_factor_batch, block_jacobi_apply
    use fortsparse_ilutp, only: sparse_ilutp_t, sparse_ilutp_stats_t
    use fortsparse_csc_sum, only: csc_sum_t
    use fortsparse_csc, only: csc_t, csc_z_t, csc_from_triplet, csc_is_valid, &
        csc_conjugate_transpose, csc_matmul, csc_matvec, csc_transpose, &
        csc_normalize_symmetric_raw, csc_triplet_plan_t, &
        csc_triplet_plan_build, csc_triplet_plan_apply
    use fortsparse_solver, only: sparse_solver_t, sparse_factor, sparse_refactor, &
        sparse_solve, sparse_solve_op, sparse_solve_block_op, sparse_analyze, sparse_memory_plan_t, &
        sparse_free, sparse_destroy, sparse_copy, sparse_solve_once, sparse_vector, &
        sparse_solve_jvp, sparse_solve_vjp, sparse_solve_block, &
        sparse_factor_stats, sparse_options_t, sparse_factor_stats_t, &
        sparse_inertia, &
        FORTSPARSE_BACKEND_SUPERLU, FORTSPARSE_BACKEND_SUPERLU_ILU, &
        FORTSPARSE_BACKEND_UMFPACK_IPC, &
        FORTSPARSE_BACKEND_MUMPS, FORTSPARSE_BACKEND_DEFAULT, &
        FORTSPARSE_BACKEND_AUTO, FORTSPARSE_BACKEND_NATIVE, &
        FORTSPARSE_BACKEND_NATIVE_REFERENCE, sparse_auto_backend, &
        FORTSPARSE_SYM_GENERAL, FORTSPARSE_SYM_SPD, &
        FORTSPARSE_SYM_INDEFINITE, FORTSPARSE_SYM_HERMITIAN, &
        FORTSPARSE_ORDER_DEFAULT, FORTSPARSE_ORDER_AMD, FORTSPARSE_ORDER_ND, &
        FORTSPARSE_ORDER_NATURAL
    use fortsparse_csr, only: csr_t, csr_matvec
    use fortsparse_smoothers, only: csr_smoother_t, smoother_setup, smoother_apply, &
        smoother_destroy, SMOOTHER_L1_JACOBI, SMOOTHER_CHEBYSHEV
    use fortsparse_amg, only: amg_params_t, amg_handle_t, amg_setup, amg_setup_csr, &
        amg_apply, amg_destroy
    use fortsparse_pcg, only: pcg_params_t, pcg_handle_t, pcg_setup, pcg_setup_csr, &
        pcg_solve, pcg_destroy, pcg_setup_ams, PCG_NONE, PCG_JACOBI, PCG_IC0, PCG_AMG, &
        PCG_AMS
    use fortsparse_ams, only: ams_params_t, ams_handle_t, ams_setup, ams_setup_csr, &
        ams_apply, ams_destroy, ams_uses_gradient, AMS_MULTIPLICATIVE, AMS_ADDITIVE
    implicit none
    private
    public :: csr_t, csr_matvec, csr_smoother_t, smoother_setup, smoother_apply
    public :: smoother_destroy, SMOOTHER_L1_JACOBI, SMOOTHER_CHEBYSHEV
    public :: amg_params_t, amg_handle_t, amg_setup, amg_setup_csr, amg_apply, amg_destroy
    public :: pcg_params_t, pcg_handle_t, pcg_setup, pcg_setup_csr, pcg_solve, &
        pcg_destroy, pcg_setup_ams, PCG_NONE, PCG_JACOBI, PCG_IC0, PCG_AMG, PCG_AMS
    public :: ams_params_t, ams_handle_t, ams_setup, ams_setup_csr, ams_apply, &
        ams_destroy, ams_uses_gradient, AMS_MULTIPLICATIVE, AMS_ADDITIVE

    ! Kinds
    public :: dp, sp, i4, i8

    ! Status
    public :: fortsparse_status_t, status_ok, status_set
    public :: FORTSPARSE_OK, FORTSPARSE_SINGULAR, FORTSPARSE_INVALID_MATRIX
    public :: FORTSPARSE_BACKEND_UNAVAILABLE, FORTSPARSE_NOT_FACTORED
    public :: FORTSPARSE_INTERNAL_ERROR
    public :: FORTSPARSE_OUT_OF_MEMORY, FORTSPARSE_INDEX_OVERFLOW
    public :: FORTSPARSE_NOT_POSITIVE_DEFINITE, &
        FORTSPARSE_RESOURCE_LIMIT, FORTSPARSE_NOT_CONVERGED

    ! Version
    public :: fortsparse_version_string

    ! Storage
    public :: csc_t, csc_z_t, csc_from_triplet, csc_is_valid, csc_matmul
    public :: csc_matvec, csc_transpose
    public :: csc_conjugate_transpose, csc_normalize_symmetric_raw
    public :: csc_sum_t
    public :: csc_triplet_plan_t, csc_triplet_plan_build, csc_triplet_plan_apply

    ! Solver
    public :: mixed_lu_t, mixed_lu_z_t, mixed_solve_report_t
    public :: mixed_solve_batch, mixed_factor_batch, block_jacobi_apply
    public :: sparse_ilutp_t, sparse_ilutp_stats_t
    public :: sparse_solver_t, sparse_factor, sparse_refactor, sparse_solve, &
        sparse_free
    public :: sparse_destroy, sparse_copy, sparse_solve_once, sparse_vector
    public :: sparse_solve_jvp, sparse_solve_vjp
    public :: FORTSPARSE_BACKEND_SUPERLU, FORTSPARSE_BACKEND_SUPERLU_ILU
    public :: FORTSPARSE_BACKEND_UMFPACK_IPC, FORTSPARSE_BACKEND_MUMPS
    public :: FORTSPARSE_BACKEND_DEFAULT, FORTSPARSE_BACKEND_AUTO
    public :: FORTSPARSE_BACKEND_NATIVE, FORTSPARSE_BACKEND_NATIVE_REFERENCE
    public :: sparse_auto_backend
    public :: sparse_solve_block, sparse_factor_stats
    public :: sparse_inertia, FORTSPARSE_INERTIA_UNAVAILABLE
    public :: FORTSPARSE_INERTIA_RELIABLE, FORTSPARSE_INERTIA_UNCERTAIN
    public :: FORTSPARSE_INERTIA_SINGULAR
    public :: FORTSPARSE_MEMORY_AUTO, FORTSPARSE_MEMORY_LOW
    public :: FORTSPARSE_LU_AUTO, FORTSPARSE_LU_SCALAR, FORTSPARSE_LU_SUPERNODAL
    public :: FORTSPARSE_MATCHING_NONE, FORTSPARSE_MATCHING_STRUCTURAL, &
        FORTSPARSE_MATCHING_WEIGHTED
    public :: FORTSPARSE_TRIANGLE_FULL, FORTSPARSE_TRIANGLE_LOWER, &
        FORTSPARSE_TRIANGLE_UPPER
    public :: sparse_solve_op, sparse_solve_block_op
    public :: FORTSPARSE_OP_NORMAL, FORTSPARSE_OP_TRANSPOSE, FORTSPARSE_OP_ADJOINT
    public :: sparse_analyze, sparse_memory_plan_t
    public :: MEMORY_PLAN_EXACT_LAYOUT, MEMORY_PLAN_BOUND, MEMORY_PLAN_ESTIMATE
    public :: sparse_options_t, sparse_factor_stats_t
    public :: FORTSPARSE_SYM_GENERAL, FORTSPARSE_SYM_SPD
    public :: FORTSPARSE_SYM_INDEFINITE, FORTSPARSE_SYM_HERMITIAN
    public :: FORTSPARSE_ORDER_DEFAULT, FORTSPARSE_ORDER_AMD, FORTSPARSE_ORDER_ND, &
        FORTSPARSE_ORDER_NATURAL
    public :: native_ordering_available

contains

    logical function native_ordering_available(ordering) result(available)
        ! Built native graph capability only; matrix class, device and memory
        ! policy are still checked by factorization. No graph is allocated here.
        use, intrinsic :: iso_c_binding, only: c_int
        integer, intent(in) :: ordering
        interface
            integer(c_int) function amd_available() &
                    bind(C, name='fsparse_native_order_amd_available')
                import c_int
            end function
            integer(c_int) function nd_available() &
                    bind(C, name='fsparse_native_order_available')
                import c_int
            end function
        end interface
        select case(ordering)
        case(FORTSPARSE_ORDER_DEFAULT, FORTSPARSE_ORDER_NATURAL)
            available = .true.
        case(FORTSPARSE_ORDER_AMD)
            available = amd_available() == 1
        case(FORTSPARSE_ORDER_ND)
            available = nd_available() == 1
        case default
            available = .false.
        end select
    end function native_ordering_available

end module fortsparse

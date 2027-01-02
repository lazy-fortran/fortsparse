# fortsparse core library (MIT). Links only permissive code: SuperLU (BSD) and
# the MIT C shims. UMFPACK (GPL) is never linked here; it is reached through a
# separate helper executable. Module sources are kept alphabetical and one per
# line to minimise merge conflicts when backends are appended.
add_library(fortsparse STATIC)

target_sources(fortsparse PRIVATE
    # Fortran module sources (alphabetical, one per line; append here)
    fortsparse_csr.f90
    fortsparse_smoothers.f90
    fortsparse_amg.f90
    fortsparse_ams.f90
    fortsparse_pcg.f90
    fortsparse_precision_csr.f90
    fortsparse.f90
    fortsparse_backend.f90
    fortsparse_compiler.f90
    fortsparse_csc.f90
    fortsparse_csc_sum.f90
    fortsparse_inertia.f90
    fortsparse_kinds.f90
    fortsparse_memory.f90
    fortsparse_native_c_api.f90
    fortsparse_solver.F90
    fortsparse_csc_rule.f90
    fortsparse_status.f90
    fortsparse_triangle.f90
    fortsparse_version.f90
    generated/fortsparse_hpd_leaves.f90
    generated/fortsparse_ldlt_leaves.f90
    generated/fortsparse_ldlt_z_leaves.f90
    generated/fortsparse_lu_leaves.f90
    generated/fortsparse_slu_leaves.f90
    generated/fortsparse_slu_z_leaves.f90
    generated/fortsparse_spd_leaves.f90
    native/fortsparse_amd.f90
    native/fortsparse_native_amd.f90
    native/fortsparse_nd_util.f90
    native/fortsparse_nd_graph.f90
    native/fortsparse_nd_refine.f90
    native/fortsparse_nd.f90
    native/fortsparse_native_nd.f90
    native/fortsparse_native_residual.f90
    native/fortsparse_native.f90
    native/fortsparse_native_matching.f90
    native/fortsparse_native_mpm.f90
    native/fortsparse_native_general.f90
    native/fortsparse_native_hpd.f90
    native/fortsparse_native_hermitian_embedding.f90
    native/fortsparse_native_ldlt.f90
    native/fortsparse_native_multifrontal.f90
    native/fortsparse_native_ldlt_z.f90
    native/fortsparse_mixed_lu.f90
    native/fortsparse_native_lu.f90
    native/fortsparse_ilutp_selection.f90
    native/fortsparse_ilutp.f90
    native/fsparse_native_lu_memory.c
    native/fsparse_native_symbolic.c
    native/fortsparse_native_cuda.F90
    native/fortsparse_native_supernode_schedule.F90
    native/fortsparse_native_supernodes.F90
    native/fortsparse_spd_solve_op.F90
    native/fortsparse_native_slu.F90
    native/fortsparse_native_slu_team.F90
    native/fortsparse_native_slu_z_factor.F90
    native/fortsparse_native_slu_z_solve.F90
    ipc/fortsparse_ipc_proto.f90
    ipc/fortsparse_umfpack_ipc.f90
    # MIT C shims
    ipc/fsparse_ipc.c
)

# Generated schedules call their own pure mathematical leaves. With PIC,
# GNU's default semantic interposition prevents their inlining/vectorization;
# these internal calls have no supported symbol-interposition contract.
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    set_source_files_properties(generated/fortsparse_spd_leaves.f90
        generated/fortsparse_slu_leaves.f90
        generated/fortsparse_slu_z_leaves.f90 PROPERTIES
        COMPILE_OPTIONS "-fno-semantic-interposition")
    # Compensated LU sums depend on staged IEEE rounding. Preserve those stages
    # while allowing calls inside this generated module to inline.
    set_source_files_properties(generated/fortsparse_lu_leaves.f90 PROPERTIES
        COMPILE_OPTIONS "-fno-semantic-interposition;-fno-associative-math;-ffp-contract=off")
endif()

# The SuperLU backend is an optional component. When enabled, compile its
# Fortran binding and C shim, define FORTSPARSE_HAVE_SUPERLU so the solver
# factory references the backend, and link SuperLU. When disabled, none of
# this is compiled or linked and the library needs no SuperLU at all.
if(FORTSPARSE_ENABLE_SUPERLU)
    target_sources(fortsparse PRIVATE
        superlu/fortsparse_superlu.f90
        superlu/fsparse_superlu.c)
    target_compile_definitions(fortsparse PRIVATE FORTSPARSE_HAVE_SUPERLU)
endif()

# Consumers find .mod files in the module output directory; the C shims include
# the shared protocol and IPC headers from the project include/ directory.
target_include_directories(fortsparse
    PUBLIC ${CMAKE_Fortran_MODULE_DIRECTORY} ${PROJECT_SOURCE_DIR}/include)

# Threads are always needed; SuperLU (BSD) only when its backend is enabled.
# The SuperLU target differs by provisioning: the system FindSuperLU module
# exports SuperLU::SuperLU, the fetched in-tree build exports superlu.
target_link_libraries(fortsparse PUBLIC Threads::Threads)
if(FORTSPARSE_ENABLE_SUPERLU)
    if(FORTSPARSE_USE_SYSTEM_DEPS)
        target_link_libraries(fortsparse PUBLIC SuperLU::SuperLU)
    else()
        target_link_libraries(fortsparse PUBLIC superlu)
    endif()
endif()

# The MUMPS backend (CeCILL-C library, MIT binding). Optional; see the top-level
# FORTSPARSE_ENABLE_MUMPS. The module is compiled with OpenMP when available so
# the refinement residual runs threaded.
if(FORTSPARSE_ENABLE_MUMPS)
    target_sources(fortsparse PRIVATE
        ../backends/mumps/fortsparse_mumps.f90
        ../backends/mumps/fsparse_mumps.c)
    target_compile_definitions(fortsparse PRIVATE FORTSPARSE_HAVE_MUMPS)
    target_link_libraries(fortsparse PUBLIC MUMPS::DMUMPS)
    if(MUMPS_parallel)
        target_compile_definitions(fortsparse PRIVATE FORTSPARSE_MUMPS_MPI)
        target_link_libraries(fortsparse PUBLIC MPI::MPI_C)
    endif()
    if(TARGET MUMPS::ZMUMPS)
        target_sources(fortsparse PRIVATE ../backends/mumps/fsparse_zmumps.c)
        target_link_libraries(fortsparse PUBLIC MUMPS::ZMUMPS)
        target_compile_definitions(fortsparse PRIVATE FORTSPARSE_HAVE_ZMUMPS)
        set(FORTSPARSE_MUMPS_COMPLEX ON PARENT_SCOPE)
    else()
        target_sources(fortsparse PRIVATE
            ../backends/mumps/fsparse_zmumps_stub.c)
    endif()
    # Add GKlib only for a static METIS selected by a find module that omits
    # that dependency. Exporting a different GKlib next to shared METIS can
    # preempt its allocator symbols and corrupt its memory pool.
    foreach(_metis_target METIS::METIS METIS::metis)
        if(TARGET ${_metis_target})
            get_target_property(_metis_location ${_metis_target} IMPORTED_LOCATION)
            if(NOT _metis_location)
                get_target_property(_metis_location ${_metis_target}
                    IMPORTED_LOCATION_RELEASE)
            endif()
            if(NOT _metis_location)
                get_target_property(_metis_location ${_metis_target}
                    INTERFACE_LINK_LIBRARIES)
            endif()
            if(_metis_location MATCHES "[.]a(;|$)")
                find_library(FORTSPARSE_GKLIB NAMES GKlib
                    HINTS "${MUMPS_DIR}/.." "${MUMPS_DIR}/../lib")
                if(FORTSPARSE_GKLIB)
                    set_property(TARGET ${_metis_target} APPEND PROPERTY
                        INTERFACE_LINK_LIBRARIES ${FORTSPARSE_GKLIB})
                endif()
            endif()
            break()
        endif()
    endforeach()
endif()
if((FORTSPARSE_ENABLE_OPENMP OR FORTSPARSE_ENABLE_MUMPS) AND OpenMP_Fortran_FOUND)
    target_link_libraries(fortsparse PUBLIC OpenMP::OpenMP_Fortran)
    include(${PROJECT_SOURCE_DIR}/cmake/FortSparseOpenMPTasks.cmake)
endif()

target_link_libraries(fortsparse PUBLIC fortnum)

# The refinement callbacks follow FortNum's qualified non-executable-stack route.
if(FORTNUM_HAVE_HEAP_TRAMPOLINES)
    set_source_files_properties(fortsparse_precision_csr.f90 PROPERTIES
        COMPILE_OPTIONS "-ftrampoline-impl=heap")
endif()

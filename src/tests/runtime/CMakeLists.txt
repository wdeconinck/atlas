# (C) Copyright 2013 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation nor
# does it submit to any jurisdiction.

ecbuild_add_test( TARGET atlas_test_trace
  SOURCES     test_trace.cc
  LIBS        atlas ${OMP_CXX}
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT} ATLAS_TRACE_REPORT=1 
  OMP         2
)

if( TARGET atlas_f AND TARGET atlas_test_trace )
  target_link_libraries( atlas_test_trace atlas_f )
  target_compile_definitions( atlas_test_trace PRIVATE ATLAS_TEST_FORTRAN_TRACE )
endif()

ecbuild_add_test( TARGET atlas_test_debug_logging
  SOURCES     test_debug_logging.cc
  LIBS        atlas
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT} ATLAS_MPI_BARRIER_TIMEOUT=3
)

ecbuild_add_test( TARGET atlas_test_debug_logging_mpi
  COMMAND     atlas_test_debug_logging
  MPI        3
  CONDITION  eckit_HAVE_MPI AND MPI_SLOTS GREATER_EQUAL 3
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT} ATLAS_MPI_BARRIER_TIMEOUT=3
)

foreach( test test_library test_library_noargs test_library_init_nofinal test_library_noinit_final )
  ecbuild_add_test( TARGET atlas_${test}
    SOURCES     ${test}.cc
    LIBS        atlas
    ENVIRONMENT ATLAS_TRACE_REPORT=1 ATLAS_DEBUG=1
  )
endforeach()

if( HAVE_FCTEST )

# Poison allocations with glibc (Linux) or libmalloc (macOS).
add_fctest( TARGET atlas_fctest_trace
  SOURCES     fctest_trace.fypp trace_stack_size.cc
  LINKER_LANGUAGE Fortran
  LIBS        atlas_f atlas ${OMP_Fortran}
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT} ATLAS_TRACE_REPORT=1 MALLOC_PERTURB_=165 MallocScribble=1
  OMP         2
)

endif()

if( TARGET atlas_f AND HAVE_OMP_Fortran )
ecbuild_add_test( TARGET atlas_test_trace_openmp_private_array
  SOURCES     test_trace_openmp_private_array.F90
  LINKER_LANGUAGE Fortran
  LIBS        atlas_f ${OMP_Fortran}
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT} ATLAS_TRACE_REPORT=1 OMP_DYNAMIC=FALSE
  OMP         2
)
endif()

if( TARGET atlas_f )
ecbuild_add_test( TARGET atlas_test_time_fortran
  SOURCES     test_time_fortran.F90 test_time_reference.cc
  LINKER_LANGUAGE Fortran
  LIBS        atlas_f
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT}
)
endif()

if( TARGET atlas-benchmark-trace-fortran )
ecbuild_add_test( TARGET atlas_test_benchmark_trace_fortran
  COMMAND     atlas-benchmark-trace-fortran
  ARGS        --iterations=100000 --max-threads 1
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT} OMP_NUM_THREADS=1
    AUTO_LOAD_PLUGINS=1 ATLAS_TRACE=1 ATLAS_TRACE_BARRIERS=1 ATLAS_TRACE_REPORT=1
  TEST_PROPERTIES TIMEOUT 60
    PASS_REGULAR_EXPRESSION "threads +case +seconds +ns/op +net-ns/op +thread-ns/op +scaling-slowdown +vs-no-trace"
    FAIL_REGULAR_EXPRESSION "copy/final|retain/release|ATLAS_TRACE|Timers"
)

ecbuild_add_test( TARGET atlas_test_benchmark_trace_fortran_advanced
  COMMAND     atlas-benchmark-trace-fortran
  ARGS        --advanced --iterations 10000 --max-threads 1
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT}
  TEST_PROPERTIES TIMEOUT 60 PASS_REGULAR_EXPRESSION "retain/release"
)

ecbuild_add_test( TARGET atlas_test_benchmark_trace_fortran_help
  COMMAND     atlas-benchmark-trace-fortran
  ARGS        --help
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT} ATLAS_TRACE=1
  TEST_PROPERTIES TIMEOUT 60 PASS_REGULAR_EXPRESSION "Usage: atlas-benchmark-trace-fortran"
)

ecbuild_add_test( TARGET atlas_test_benchmark_trace_fortran_positional
  COMMAND     atlas-benchmark-trace-fortran
  ARGS        1000 1
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT}
  TEST_PROPERTIES TIMEOUT 60
)

if( HAVE_OMP_Fortran )
ecbuild_add_test( TARGET atlas_test_benchmark_trace_fortran_openmp
  COMMAND     atlas-benchmark-trace-fortran
  ARGS        --advanced -n 100000 -t 3
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT}
  OMP         3
  TEST_PROPERTIES TIMEOUT 60 PASS_REGULAR_EXPRESSION "retain/release"
)
else()
ecbuild_add_test( TARGET atlas_test_benchmark_trace_fortran_no_openmp
  COMMAND     atlas-benchmark-trace-fortran
  ARGS        -n 1000 -t 1
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT}
  TEST_PROPERTIES TIMEOUT 60
)
endif()
endif()

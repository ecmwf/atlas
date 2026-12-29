# (C) Copyright 2013 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation nor
# does it submit to any jurisdiction.

if( HAVE_FCTEST )

  if( atlas_HAVE_ECTRANS )
      
    add_fctest( TARGET atlas_fctest_trans
      LINKER_LANGUAGE Fortran
      SOURCES         fctest_trans.F90
      LIBS            atlas_f
      CONDITION       eckit_HAVE_MPI AND ( transi_HAVE_MPI OR ectrans_HAVE_MPI ) AND MPI_SLOTS GREATER_EQUAL 4
      MPI             4
      ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT}
    )
  endif()

  if( atlas_HAVE_ECTRANS )
    add_fctest( TARGET atlas_fctest_trans_invtrans_grad
      LINKER_LANGUAGE Fortran
      SOURCES         fctest_trans_invtrans_grad.F90
      LIBS            atlas_f
      ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT}
    )
  endif()

  add_fctest( TARGET atlas_fctest_trans_unstructured
    LINKER_LANGUAGE Fortran
    SOURCES         fctest_trans_unstructured.F90
    LIBS            atlas_f
  )

endif()

ecbuild_add_test( TARGET atlas_test_trans
  MPI      4
  SOURCES   test_trans.cc
  CONDITION atlas_HAVE_ECTRANS AND eckit_HAVE_MPI AND ( transi_HAVE_MPI OR ectrans_HAVE_MPI ) AND MPI_SLOTS GREATER_EQUAL 4
  LIBS      atlas transi
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT}
)

ecbuild_add_test( TARGET atlas_test_trans_split_comm
  SOURCES      test_trans_split_comm.cc
  LIBS         atlas transi
  ENVIRONMENT  ${ATLAS_TEST_ENVIRONMENT} ATLAS_FPE=FE_OVERFLOW,FE_DIVBYZERO
  CONDITION    atlas_HAVE_ECTRANS AND eckit_HAVE_MPI AND
               ectrans_HAVE_MPI AND
               ectrans_VERSION GREATER_EQUAL 1.8 AND
               MPI_SLOTS GREATER_EQUAL 4
  MPI          4
)

ecbuild_add_test( TARGET atlas_test_trans_serial
  SOURCES   test_trans.cc
  CONDITION atlas_HAVE_ECTRANS
  LIBS      atlas transi
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT}
)

ecbuild_add_test( TARGET atlas_test_trans_invtrans_grad
  SOURCES   test_trans_invtrans_grad.cc
  CONDITION atlas_HAVE_ECTRANS
  LIBS      atlas transi
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT}
)

ecbuild_add_test( TARGET atlas_test_trans_adjoints
  SOURCES   test_trans_adjoints.cc
  CONDITION atlas_HAVE_ECTRANS
  LIBS      atlas transi
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT}
)

# Note: This duplication is needed because transi is a private library of atlas,
#       and this tests needs access to the transi include directories.
# ToDo: Fix this inside the test code so that we don't directly need to include transi headers.
if( atlas_HAVE_ECTRANS )
  set( atlas_test_transgeneral_extra_libs transi )
endif()
ecbuild_add_test( TARGET atlas_test_transgeneral_fftw
  SOURCES   test_transgeneral.cc
  LIBS      atlas ${atlas_test_transgeneral_extra_libs}
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT} ATLAS_TRACE_REPORT=1
  CONDITION atlas_HAVE_FFTW
)
ecbuild_add_test( TARGET atlas_test_transgeneral_pocketfft
  SOURCES   test_transgeneral.cc
  LIBS      atlas ${atlas_test_transgeneral_extra_libs}
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT} ATLAS_TRACE_REPORT=1 ATLAS_LINALG_FFT_BACKEND=pocketfft
  CONDITION atlas_HAVE_POCKETFFT
)

ecbuild_add_test( TARGET atlas_test_trans_localcache
  SOURCES   test_trans_localcache.cc
  LIBS      atlas
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT} ATLAS_TRACE_REPORT=1
  CONDITION atlas_HAVE_ATLAS_TRANS
)

# the general tests (against the formulation, and of the caches) with the "mp" backend: on the fly (its default), and
# tables. test_transgeneral.cc includes the transi headers when atlas has ectrans (for its "ifs" cases), so these
# targets link transi as the other test_transgeneral targets do (see above); "mp" itself does not use transi
ecbuild_add_test( TARGET atlas_test_transgeneral_mp
  SOURCES   test_transgeneral.cc
  LIBS      atlas ${atlas_test_transgeneral_extra_libs}
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT} ATLAS_TEST_TRANS_BACKEND=mp
  CONDITION atlas_HAVE_ATLAS_TRANS
)

ecbuild_add_test( TARGET atlas_test_transgeneral_mp_tables
  SOURCES   test_transgeneral.cc
  LIBS      atlas ${atlas_test_transgeneral_extra_libs}
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT} ATLAS_TEST_TRANS_BACKEND=mp ATLAS_TRANS_MP_LEGENDRE=table
  CONDITION atlas_HAVE_ATLAS_TRANS
)

# (with tables: on the fly, its default, "mp" has nothing to cache and writes no cache files)
ecbuild_add_test( TARGET atlas_test_trans_localcache_mp
  SOURCES   test_trans_localcache.cc
  LIBS      atlas
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT} ATLAS_TEST_TRANS_BACKEND=mp ATLAS_TRANS_MP_LEGENDRE=table
  CONDITION atlas_HAVE_ATLAS_TRANS
)


ecbuild_add_test( TARGET atlas_test_trans_mp
  SOURCES   test_trans_mp.cc
  LIBS      atlas
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT}
  CONDITION atlas_HAVE_ATLAS_TRANS
)

ecbuild_add_test( TARGET atlas_test_trans_mp_cache
  SOURCES   test_trans_mp_cache.cc
  LIBS      atlas
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT}
  CONDITION atlas_HAVE_ATLAS_TRANS
)

# (the same, with measured FFTW plans as the library's FFT backend: "mp" then caches FFTW wisdom by default)
ecbuild_add_test( TARGET atlas_test_trans_mp_cache_fftw_measure
  SOURCES   test_trans_mp_cache.cc
  LIBS      atlas
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT} ATLAS_LINALG_FFT_BACKEND=fftw-measure
  CONDITION atlas_HAVE_ATLAS_TRANS AND atlas_HAVE_FFTW_THREADS
)

ecbuild_add_test( TARGET atlas_test_trans_mp_dirtrans
  SOURCES   test_trans_mp_dirtrans.cc
  LIBS      atlas
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT}
  CONDITION atlas_HAVE_ATLAS_TRANS
)

ecbuild_add_test( TARGET atlas_test_trans_mp_tables
  SOURCES   test_trans_mp_tables.cc
  LIBS      atlas
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT}
  CONDITION atlas_HAVE_ATLAS_TRANS
)

ecbuild_add_test( TARGET atlas_test_trans_mp_legendre
  SOURCES   test_trans_mp_legendre.cc
  LIBS      atlas
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT}
  CONDITION atlas_HAVE_ATLAS_TRANS
)

ecbuild_add_test( TARGET atlas_test_trans_mp_formulation
  SOURCES   test_trans_mp_formulation.cc
  LIBS      atlas
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT}
  CONDITION atlas_HAVE_ATLAS_TRANS
)

ecbuild_add_test( TARGET atlas_test_trans_mp_interface
  SOURCES   test_trans_mp_interface.cc
  LIBS      atlas
  ENVIRONMENT ${ATLAS_TEST_ENVIRONMENT}
  CONDITION atlas_HAVE_ATLAS_TRANS
)

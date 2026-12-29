### MKL's FFTs, by MKL's own interface (DFTI, mkl_dfti.h): the FFT backend "mkl" (see atlas/linalg/fft/Backend.h),
### next to FFTW's if the build has FFTW itself (see features/FFTW.cmake).
### MKL also defines BLAS: where BLAS is MKL its libraries are those already linked. MKL's FFTs with another BLAS are
### currently impossible: atlas would link two libraries defining the same BLAS functions. There is then no "mkl"
### backend, and requesting it (ENABLE_MKL_FFT=ON, or ATLAS_FFT_BACKEND_DEFAULT=mkl) is an error

if( atlas_HAVE_ATLAS_TRANS )

set( _atlas_blas_is_mkl FALSE )
if( HAVE_BLAS AND "${BLAS_LIBRARIES}" MATCHES "mkl" )
    set( _atlas_blas_is_mkl TRUE )
endif()

set( _atlas_mkl_fft_compatible TRUE )
if( HAVE_BLAS AND NOT _atlas_blas_is_mkl )
    set( _atlas_mkl_fft_compatible FALSE )
endif()

if( ENABLE_MKL_FFT AND NOT _atlas_mkl_fft_compatible )
    ecbuild_critical( "ENABLE_MKL_FFT=ON requires MKL as BLAS too, which is ${BLAS_LIBRARIES}: use -DBLA_VENDOR=Intel10_64lp_seq (or another of MKL's), or another FFT backend" )
endif()

ecbuild_add_option( FEATURE MKL_FFT
                    DESCRIPTION "FFT backend mkl: the FFTs of Intel MKL (DFTI)"
                    CONDITION _atlas_mkl_fft_compatible
                    REQUIRED_PACKAGES "MKL QUIET" )

set( ATLAS_MKL_FFT_INCLUDE_DIRS "" )
set( ATLAS_MKL_FFT_LIBRARIES "" )
if( HAVE_MKL_FFT )
    set( ATLAS_MKL_FFT_INCLUDE_DIRS ${MKL_INCLUDE_DIRS} )
    if( NOT _atlas_blas_is_mkl )
        set( ATLAS_MKL_FFT_LIBRARIES ${MKL_LIBRARIES} )
    endif()
endif()

endif()

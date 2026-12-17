### The FFT backends of the build (see atlas/linalg/fft/Backend.h), and which of them is the default

foreach( _feature FFTW FFTW_THREADS MKL_FFT POCKETFFT )
    if( NOT atlas_HAVE_${_feature} )
        set( atlas_HAVE_${_feature} 0 )
    endif()
endforeach()

set( atlas_FFT_BACKENDS "" )
if( atlas_HAVE_FFTW )
    list( APPEND atlas_FFT_BACKENDS fftw-estimate )
endif()
if( atlas_HAVE_FFTW_THREADS )
    list( APPEND atlas_FFT_BACKENDS fftw-measure )
endif()
if( atlas_HAVE_MKL_FFT )
    list( APPEND atlas_FFT_BACKENDS mkl )
endif()
if( atlas_HAVE_POCKETFFT )
    list( APPEND atlas_FFT_BACKENDS pocketfft )
endif()

### "auto": FFTW (estimated plans) if the build has it, else pocketfft (which atlas builds unless disabled), else
### what there is. FFTW is licensed under the GPL, pocketfft under a BSD licence

set( ATLAS_FFT_BACKEND_DEFAULT "auto" CACHE STRING
     "Default FFT backend: auto, fftw-estimate, fftw-measure, mkl or pocketfft" )
set_property( CACHE ATLAS_FFT_BACKEND_DEFAULT PROPERTY STRINGS auto fftw-estimate fftw-measure mkl pocketfft )

set( atlas_FFT_BACKEND_DEFAULT "${ATLAS_FFT_BACKEND_DEFAULT}" )
if( atlas_FFT_BACKEND_DEFAULT STREQUAL "auto" )
    set( atlas_FFT_BACKEND_DEFAULT "" )
    foreach( _backend fftw-estimate pocketfft ${atlas_FFT_BACKENDS} )
        if( _backend IN_LIST atlas_FFT_BACKENDS )
            set( atlas_FFT_BACKEND_DEFAULT ${_backend} )
            break()
        endif()
    endforeach()
elseif( NOT atlas_FFT_BACKEND_DEFAULT IN_LIST atlas_FFT_BACKENDS )
    string( REPLACE ";" ", " _available "${atlas_FFT_BACKENDS}" )
    set( _why "" )
    if( atlas_FFT_BACKEND_DEFAULT STREQUAL "fftw-measure" AND atlas_HAVE_FFTW AND NOT FFTW_double_LIB )
        set( _why ". FFTW is here the FFTW interface of a vendor library (e.g. MKL), which has no measured plans: FFTW itself is found with -DFFTW_ENABLE_MKL=OFF -DFFTW_ROOT=<path>" )
    elseif( atlas_FFT_BACKEND_DEFAULT STREQUAL "mkl" )
        set( _why ". MKL's FFTs require MKL as BLAS too (see features/MKL_FFT.cmake)" )
    endif()
    ecbuild_critical( "ATLAS_FFT_BACKEND_DEFAULT=${ATLAS_FFT_BACKEND_DEFAULT} is not an FFT backend of this build (available: ${_available}), or auto${_why}" )
endif()

### "fftw-estimate" of a vendor library is not FFTW: said, as it was not asked for

if( atlas_FFT_BACKEND_DEFAULT STREQUAL "fftw-estimate" AND NOT FFTW_double_LIB )
    ecbuild_warn( "The default FFT backend, fftw-estimate, is the FFTW interface of a vendor library (${FFTW_LIBRARIES}), not FFTW: fftw-measure is not available. FFTW itself is found with -DFFTW_ENABLE_MKL=OFF -DFFTW_ROOT=<path>" )
endif()

### FFTW ...

if( atlas_HAVE_ATLAS_TRANS )

### FFTW itself, or the FFTW interface of a vendor library (MKL, ArmPL, NVPL), which FindFFTW prefers where it finds
### one: the FFT backend "fftw-estimate" (see atlas/linalg/fft/Backend.h).
### -DFFTW_ENABLE_MKL=OFF -DFFTW_ROOT=<path> gives FFTW itself next to MKL (as BLAS, and as the FFT backend "mkl",
### see features/MKL_FFT.cmake): libfftw3 is then linked before MKL, whose libraries also define FFTW's functions

ecbuild_add_option( FEATURE FFTW
                    DESCRIPTION "Support for fftw"
                    REQUIRED_PACKAGES "FFTW COMPONENTS double QUIET" )

if( NOT HAVE_FFTW )
    unset( FFTW_LIBRARIES )
    unset( FFTW_INCLUDES )
endif()

### FFTW's threads library, for fftw_make_planner_thread_safe: the FFT backend "fftw-measure" (measured plans, with
### FFTW wisdom of them). Only of FFTW itself (the library found by FindFFTW, with wisdom), not of the FFTW interfaces
### of MKL, ArmPL or NVPL

set( _fftw_threads_found FALSE )
unset( FFTW_THREADS_LIBRARIES )
if( HAVE_FFTW AND FFTW_double_LIB )
    get_filename_component( _fftw_lib_dir ${FFTW_double_LIB} DIRECTORY )
    find_library( FFTW_double_threads_LIB NAMES fftw3_threads HINTS ${_fftw_lib_dir} NO_DEFAULT_PATH )
    if( FFTW_double_threads_LIB )
        include( CheckSymbolExists )
        include( CMakePushCheckState )
        cmake_push_check_state( RESET )
        set( CMAKE_REQUIRED_INCLUDES ${FFTW_INCLUDES} )
        set( CMAKE_REQUIRED_LIBRARIES ${FFTW_double_threads_LIB} ${FFTW_double_LIB} )
        set( CMAKE_REQUIRED_QUIET TRUE )
        check_symbol_exists( fftw_make_planner_thread_safe "fftw3.h" FFTW_HAVE_MAKE_PLANNER_THREAD_SAFE )
        check_symbol_exists( fftw_export_wisdom_to_string "fftw3.h" FFTW_HAVE_EXPORT_WISDOM_TO_STRING )
        check_symbol_exists( fftw_alignment_of "fftw3.h" FFTW_HAVE_ALIGNMENT_OF )
        cmake_pop_check_state()
        if( FFTW_HAVE_MAKE_PLANNER_THREAD_SAFE AND FFTW_HAVE_EXPORT_WISDOM_TO_STRING AND FFTW_HAVE_ALIGNMENT_OF )
            set( _fftw_threads_found TRUE )
        endif()
    endif()
endif()

ecbuild_add_option( FEATURE FFTW_THREADS
                    DESCRIPTION "FFT backend fftw-measure: measured FFTW plans (thread-safe FFTW planner)"
                    CONDITION _fftw_threads_found )

if( HAVE_FFTW_THREADS )
    set( FFTW_THREADS_LIBRARIES ${FFTW_double_threads_LIB} )
endif()

endif()
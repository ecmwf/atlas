### FFTW ...

if( atlas_HAVE_ATLAS_TRANS )

### The FFT backend "fftw-estimate" (see atlas/linalg/fft/Backend.h): FFTW itself if it is found, else the FFTW
### interface of a vendor library (MKL, ArmPL, NVPL). FindFFTW alone prefers the vendor libraries, which ignore how
### plans are made and have no wisdom; MKL is an FFT backend of its own, "mkl" (see features/MKL_FFT.cmake).
### A vendor library is requested by FFTW_ENABLE_MKL=ON (or _ARMPL, _NVPL).
### Next to MKL, libfftw3 is linked first: MKL's libraries also define FFTW's functions

set( _fftw_vendors MKL ARMPL NVPL )
set( _fftw_vendor_requested FALSE )
foreach( _vendor ${_fftw_vendors} )
    if( DEFINED FFTW_ENABLE_${_vendor} OR DEFINED ENABLE_${_vendor} )
        set( _fftw_vendor_requested TRUE )
    endif()
endforeach()

if( NOT _fftw_vendor_requested AND NOT FFTW_LIBRARIES )
    foreach( _vendor ${_fftw_vendors} )
        set( FFTW_ENABLE_${_vendor} OFF )
    endforeach()
    find_package( FFTW COMPONENTS double QUIET )
    if( NOT FFTW_FOUND )
        foreach( _vendor ${_fftw_vendors} )
            unset( FFTW_ENABLE_${_vendor} )
        endforeach()
    endif()
endif()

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

### FFTW in single precision: libfftw3f next to libfftw3 (a vendor library has both), and its threads library for
### "fftw-measure". Without them, the backends have double precision only

set( atlas_HAVE_FFTW_SINGLE 0 )
set( atlas_HAVE_FFTW_SINGLE_THREADS 0 )
set( atlas_FFTW_IS_VENDOR 0 )
unset( FFTW_SINGLE_LIBRARIES )
if( HAVE_FFTW AND NOT FFTW_double_LIB )
    set( atlas_FFTW_IS_VENDOR 1 )
endif()
if( HAVE_FFTW )
    if( FFTW_double_LIB )
        find_library( FFTW_single_LIB NAMES fftw3f HINTS ${_fftw_lib_dir} NO_DEFAULT_PATH )
        find_library( FFTW_single_threads_LIB NAMES fftw3f_threads HINTS ${_fftw_lib_dir} NO_DEFAULT_PATH )
        if( FFTW_single_LIB )
            set( atlas_HAVE_FFTW_SINGLE 1 )
            set( FFTW_SINGLE_LIBRARIES ${FFTW_single_LIB} )
            if( HAVE_FFTW_THREADS AND FFTW_single_threads_LIB )
                set( atlas_HAVE_FFTW_SINGLE_THREADS 1 )
                list( APPEND FFTW_SINGLE_LIBRARIES ${FFTW_single_threads_LIB} )
            endif()
        endif()
    else()
        include( CheckSymbolExists )
        include( CMakePushCheckState )
        cmake_push_check_state( RESET )
        set( CMAKE_REQUIRED_INCLUDES ${FFTW_INCLUDES} )
        set( CMAKE_REQUIRED_LIBRARIES ${FFTW_LIBRARIES} )
        set( CMAKE_REQUIRED_QUIET TRUE )
        check_symbol_exists( fftwf_plan_many_dft_c2r "fftw3.h" FFTW_VENDOR_HAVE_SINGLE )
        cmake_pop_check_state()
        if( FFTW_VENDOR_HAVE_SINGLE )
            set( atlas_HAVE_FFTW_SINGLE 1 )
        endif()
    endif()
endif()

endif()
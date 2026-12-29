### BLAS

# Matrix multiplications (dgemm/sgemm) of the "mp" spectral transforms; without, its built-in kernel or (fp64) eckit_linalg
ecbuild_add_option( FEATURE BLAS
                    DESCRIPTION "BLAS for matrix multiplications (trans \"mp\")"
                    REQUIRED_PACKAGES BLAS )

set( ATLAS_BLAS_LIBRARIES "" )
if( HAVE_BLAS )
    set( ATLAS_BLAS_LIBRARIES ${BLAS_LIBRARIES} )
endif()

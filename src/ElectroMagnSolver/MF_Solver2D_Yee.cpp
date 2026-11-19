
#include "MF_Solver2D_Yee.h"

#include "ElectroMagn.h"
#include "Field2D.h"

MF_Solver2D_Yee::MF_Solver2D_Yee( Params &params )
    : Solver2D( params )
{
    isEFilterApplied = params.Friedman_filter;
}

MF_Solver2D_Yee::~MF_Solver2D_Yee()
{
    // EMPTY
}

void MF_Solver2D_Yee::operator()( ElectroMagn *fields )
{

    // const unsigned int nx_p = fields->dimPrim[0];
    const unsigned int nx_d = fields->dimDual[0];
    const unsigned int ny_p = fields->dimPrim[1];
    const unsigned int ny_d = fields->dimDual[1];

    /*const double *const __restrict__ Ex2D = isEFilterApplied ? fields->filter_->Ex_[0]->data() :
                                                               fields->Ex_->data(); // [x * ny_p + y] : dual in x   primal in y,z
    const double *const __restrict__ Ey2D = isEFilterApplied ? fields->filter_->Ey_[0]->data() :
                                                               fields->Ey_->data(); // [x * ny_d + y] : dual in y   primal in x,z
    const double *const __restrict__ Ez2D = isEFilterApplied ? fields->filter_->Ez_[0]->data() :
                                                               fields->Ez_->data(); // [x * ny_p + y] : dual in z   primal in x,y
    double *const __restrict__ Bx2D       = fields->Bx_->data();                    // [x * ny_d + y] : dual in y,z primal in x
    double *const __restrict__ By2D       = fields->By_->data();                    // [x * ny_p + y] : dual in x,z primal in y
    double *const __restrict__ Bz2D       = fields->Bz_->data();                    // [x * ny_d + y] : dual in x,y primal in z*/
    
    const bool is_on_device = fields->Bx_->data_device_ != nullptr;

    const double *const __restrict__ Ex2D = isEFilterApplied
        ? ( is_on_device ? fields->filter_->Ex_[0]->data_device_ : fields->filter_->Ex_[0]->data() )
        : ( is_on_device ? fields->Ex_->data_device_             : fields->Ex_->data() );

    const double *const __restrict__ Ey2D = isEFilterApplied
        ? ( is_on_device ? fields->filter_->Ey_[0]->data_device_ : fields->filter_->Ey_[0]->data() )
        : ( is_on_device ? fields->Ey_->data_device_             : fields->Ey_->data() );

    const double *const __restrict__ Ez2D = is_on_device ? fields->Ez_->data_device_ : fields->Ez_->data();
    double *const __restrict__ Bx2D       = is_on_device ? fields->Bx_->data_device_ : fields->Bx_->data();
    double *const __restrict__ By2D       = is_on_device ? fields->By_->data_device_ : fields->By_->data();
    double *const __restrict__ Bz2D       = is_on_device ? fields->Bz_->data_device_ : fields->Bz_->data();

    // Magnetic field Bx^(p,d)

#if defined( SMILEI_ACCELERATOR_GPU_OACC )
    #pragma acc parallel deviceptr(Bx2D, Ez2D) if( is_on_device )
    #pragma acc loop gang
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
    #pragma omp target if( is_on_device ) is_device_ptr(Bx2D, Ez2D)
    #pragma omp teams distribute parallel for collapse( 2 )
#endif
    for( unsigned int x = 0; x < nx_d - 1; ++x ) {
#if !defined( SMILEI_ACCELERATOR_GPU )
        #pragma omp simd
#endif
#ifdef SMILEI_ACCELERATOR_GPU_OACC                                                                                                             
            #pragma acc loop vector                                                                                                    
#endif  
        for( unsigned int y = 1; y < ny_d - 1; ++y ) {
            Bx2D[x * ny_d + y] -= dt_ov_dy * ( Ez2D[x * ny_p + y] - Ez2D[x * ny_p + y - 1] );
        }
    }
    // Magnetic field By^(d,p)
#if defined( SMILEI_ACCELERATOR_GPU_OACC )
    #pragma acc parallel deviceptr(By2D, Ez2D) if( is_on_device )
    #pragma acc loop gang
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
    #pragma omp target if( is_on_device ) is_device_ptr(By2D, Ez2D)
    #pragma omp teams distribute parallel for collapse( 2 )
#endif
    for( unsigned int x = 1; x < nx_d - 1; ++x ) {
#if !defined( SMILEI_ACCELERATOR_GPU )
        #pragma omp simd
#endif
#ifdef SMILEI_ACCELERATOR_GPU_OACC                                                                                                             
            #pragma acc loop vector                                                                                                    
#endif  
        for( unsigned int y = 0; y < ny_p; ++y ) {
            By2D[x * ny_p + y] += dt_ov_dx * ( Ez2D[x * ny_p + y] - Ez2D[( x - 1 ) * ny_p + y] );
        }
    }

    // Magnetic field Bz^(d,d)
#if defined( SMILEI_ACCELERATOR_GPU_OACC )
    #pragma acc parallel deviceptr(Bz2D, Ex2D, Ey2D) if( is_on_device )
    #pragma acc loop gang
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
    #pragma omp target if( is_on_device ) is_device_ptr(Bz2D, Ex2D, Ey2D)
    #pragma omp teams distribute parallel for collapse( 2 )
#endif
    for( unsigned int x = 1; x < nx_d - 1; ++x ) {
#if !defined( SMILEI_ACCELERATOR_GPU )
        #pragma omp simd
#endif
#ifdef SMILEI_ACCELERATOR_GPU_OACC                                                                                                             
            #pragma acc loop vector                                                                                                    
#endif  
        for( unsigned int y = 1; y < ny_d - 1; ++y ) {
            Bz2D[x * ny_d + y] += dt_ov_dy * ( Ex2D[x * ny_p + y] - Ex2D[x * ny_p + y - 1] ) -
                                  dt_ov_dx * ( Ey2D[x * ny_d + y] - Ey2D[( x - 1 ) * ny_d + y] );
        }
    }

    // fusing kernels -> worsen the preformance
/*
#if defined( SMILEI_ACCELERATOR_GPU_OACC )
    #pragma acc parallel deviceptr( Bx2D, By2D, Bz2D, Ex2D, Ey2D, Ez2D ) if( is_on_device )
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
    #pragma omp target if( is_on_device ) is_device_ptr( Bx2D, By2D, Bz2D, Ex2D, Ey2D, Ez2D )
#endif
    {
        // Magnetic field Bx^(p,d)
#if defined( SMILEI_ACCELERATOR_GPU_OACC )
        #pragma acc loop gang
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
        #pragma omp teams distribute parallel for collapse( 2 )
#endif
        for( unsigned int x = 0; x < nx_d - 1; ++x ) {
#if !defined( SMILEI_ACCELERATOR_GPU )
            #pragma omp simd
#endif
#ifdef SMILEI_ACCELERATOR_GPU_OACC
            #pragma acc loop vector
#endif
            for( unsigned int y = 1; y < ny_d - 1; ++y ) {
                Bx2D[x * ny_d + y] -= dt_ov_dy * ( Ez2D[x * ny_p + y] - Ez2D[x * ny_p + y - 1] );
            }
        }

        // Magnetic field By^(d,p)
#if defined( SMILEI_ACCELERATOR_GPU_OACC )
        #pragma acc loop gang
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
        #pragma omp teams distribute parallel for collapse( 2 )
#endif
        for( unsigned int x = 1; x < nx_d - 1; ++x ) {
#if !defined( SMILEI_ACCELERATOR_GPU )
            #pragma omp simd
#endif
#ifdef SMILEI_ACCELERATOR_GPU_OACC
            #pragma acc loop vector
#endif
            for( unsigned int y = 0; y < ny_p; ++y ) {
                By2D[x * ny_p + y] += dt_ov_dx * ( Ez2D[x * ny_p + y] - Ez2D[( x - 1 ) * ny_p + y] );
            }
        }

        // Magnetic field Bz^(d,d)
#if defined( SMILEI_ACCELERATOR_GPU_OACC )
        #pragma acc loop gang
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
        #pragma omp teams distribute parallel for collapse( 2 )
#endif
        for( unsigned int x = 1; x < nx_d - 1; ++x ) {
#if !defined( SMILEI_ACCELERATOR_GPU )
            #pragma omp simd
#endif
#ifdef SMILEI_ACCELERATOR_GPU_OACC
            #pragma acc loop vector
#endif
            for( unsigned int y = 1; y < ny_d - 1; ++y ) {
                Bz2D[x * ny_d + y] += dt_ov_dy * ( Ex2D[x * ny_p + y] - Ex2D[x * ny_p + y - 1] ) -
                                      dt_ov_dx * ( Ey2D[x * ny_d + y] - Ey2D[( x - 1 ) * ny_d + y] );
            }
        }
    }

*/

    // in depth kernel fusion : only slightly better results 

    // --- Boundary strips: x == 0 (Bx only) and y == 0, x in [1,nx_d-2] (By only).
    // Both are O(n) work, so they're launched together in a single kernel to
    // amortize launch overhead; neither touches Bz.

    /*
#if defined( SMILEI_ACCELERATOR_GPU_OACC )
    #pragma acc parallel deviceptr( Bx2D, By2D, Ez2D ) if( is_on_device )
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
    #pragma omp target if( is_on_device ) is_device_ptr( Bx2D, By2D, Ez2D )
#endif
    {
        // x == 0 column: Bx^(p,d)
#if defined( SMILEI_ACCELERATOR_GPU_OACC )
        #pragma acc loop gang vector
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
        #pragma omp teams distribute parallel for
#endif
#if !defined( SMILEI_ACCELERATOR_GPU )
        #pragma omp simd
#endif
        for( unsigned int y = 1; y < ny_d - 1; ++y ) {
            Bx2D[y] -= dt_ov_dy * ( Ez2D[y] - Ez2D[y - 1] );
        }

        // y == 0 row: By^(d,p)
#if defined( SMILEI_ACCELERATOR_GPU_OACC )
        #pragma acc loop gang vector
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
        #pragma omp teams distribute parallel for
#endif
#if !defined( SMILEI_ACCELERATOR_GPU )
        #pragma omp simd
#endif
        for( unsigned int x = 1; x < nx_d - 1; ++x ) {
            By2D[x * ny_p] += dt_ov_dx * ( Ez2D[x * ny_p] - Ez2D[( x - 1 ) * ny_p] );
        }
    }

    // --- Interior: x in [1, nx_d-2], y in [1, ny_p-1]: Bx, By and Bz updated
    // together, branch-free. Ez2D[x*ny_p+y] is loaded once and reused for
    // both the Bx and By updates, instead of being fetched twice as it was
    // when the kernels ran separately.
#if defined( SMILEI_ACCELERATOR_GPU_OACC )
    #pragma acc parallel deviceptr( Bx2D, By2D, Bz2D, Ex2D, Ey2D, Ez2D ) if( is_on_device )
    #pragma acc loop gang
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
    #pragma omp target if( is_on_device ) is_device_ptr( Bx2D, By2D, Bz2D, Ex2D, Ey2D, Ez2D )
    #pragma omp teams distribute parallel for collapse( 2 )
#endif
    for( unsigned int x = 1; x < nx_d - 1; ++x ) {
#if !defined( SMILEI_ACCELERATOR_GPU )
        #pragma omp simd
#endif
#ifdef SMILEI_ACCELERATOR_GPU_OACC
        #pragma acc loop vector
#endif
        for( unsigned int y = 1; y < ny_p; ++y ) {
            const double ez = Ez2D[x * ny_p + y];

            Bx2D[x * ny_d + y] -= dt_ov_dy * ( ez - Ez2D[x * ny_p + y - 1] );
            By2D[x * ny_p + y] += dt_ov_dx * ( ez - Ez2D[( x - 1 ) * ny_p + y] );
            Bz2D[x * ny_d + y] += dt_ov_dy * ( Ex2D[x * ny_p + y] - Ex2D[x * ny_p + y - 1] )
                                 - dt_ov_dx * ( Ey2D[x * ny_d + y] - Ey2D[( x - 1 ) * ny_d + y] );
        }
    }*/

}

// furthermore exploration: loop/team-size tuning (vector_length/num_workers for OpenACC ;  explicit num_teams/thread_limit for OMP)
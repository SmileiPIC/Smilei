
#include "MA_Solver2D_norm.h"

#include "ElectroMagn.h"
#include "Field2D.h"

MA_Solver2D_norm::MA_Solver2D_norm( Params &params )
    : Solver2D( params )
{
    // EMPTY
}

MA_Solver2D_norm::~MA_Solver2D_norm()
{
    // EMPTY
}

void MA_Solver2D_norm::operator()( ElectroMagn *fields )
{
    const bool is_on_device = fields->Ex_->data_device_ != nullptr;
    double *const __restrict__ Ex2D = is_on_device ? fields->Ex_->data_device_ : fields->Ex_->data();
    double *const __restrict__ Ey2D = is_on_device ? fields->Ey_->data_device_ : fields->Ey_->data();
    double *const __restrict__ Ez2D = is_on_device ? fields->Ez_->data_device_ : fields->Ez_->data();
    const double *const __restrict__ Bx2D = is_on_device ? fields->Bx_->data_device_ : fields->Bx_->data();
    const double *const __restrict__ By2D = is_on_device ? fields->By_->data_device_ : fields->By_->data();
    const double *const __restrict__ Bz2D = is_on_device ? fields->Bz_->data_device_ : fields->Bz_->data();
    const double *const __restrict__ Jx2D = is_on_device ? fields->Jx_->data_device_ : fields->Jx_->data();
    const double *const __restrict__ Jy2D = is_on_device ? fields->Jy_->data_device_ : fields->Jy_->data();
    const double *const __restrict__ Jz2D = is_on_device ? fields->Jz_->data_device_ : fields->Jz_->data();

    const unsigned int nx_p = fields->dimPrim[0];
    const unsigned int nx_d = fields->dimDual[0];
    const unsigned int ny_p = fields->dimPrim[1];
    const unsigned int ny_d = fields->dimDual[1];
 
    // Electric field Ex^(d,p)
#if defined( SMILEI_ACCELERATOR_GPU_OACC )
    #pragma acc parallel deviceptr(Ex2D, Jx2D, Bz2D) if( is_on_device )
    #pragma acc loop gang
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
    #pragma omp target if( is_on_device ) is_device_ptr(Ex2D, Jx2D, Bz2D)
    #pragma omp teams distribute parallel for collapse( 2 )
#endif
    for( unsigned int x = 0; x < nx_d; ++x ) {
#ifdef SMILEI_ACCELERATOR_GPU_OACC
        #pragma acc loop worker
#endif
#if !defined( SMILEI_ACCELERATOR_GPU )
        #pragma omp simd
#endif
        for( unsigned int y = 0; y < ny_p; ++y ) {
            Ex2D[x * ny_p + y] += -dt * Jx2D[x * ny_p + y] + dt_ov_dy * ( Bz2D[x * ny_d + y + 1] - Bz2D[x * ny_d + y] );
        }
    }

    // Electric field Ey^(p,d)
#if defined( SMILEI_ACCELERATOR_GPU_OACC )
    #pragma acc parallel deviceptr(Ey2D, Jy2D, Bz2D) if( is_on_device )
    #pragma acc loop gang
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
    #pragma omp target if( is_on_device ) is_device_ptr(Ey2D, Jy2D, Bz2D)
    #pragma omp teams distribute parallel for collapse( 2 )
#endif
    for( unsigned int x = 0; x < nx_p; ++x ) {
#ifdef SMILEI_ACCELERATOR_GPU_OACC
        #pragma acc loop worker
#endif
#if !defined( SMILEI_ACCELERATOR_GPU )
        #pragma omp simd
#endif
        for( unsigned int y = 0; y < ny_d; ++y ) {
            Ey2D[x * ny_d + y] += -dt * Jy2D[x * ny_d + y] - dt_ov_dx * ( Bz2D[( x + 1 ) * ny_d + y] - Bz2D[x * ny_d + y] );
        }
    }

    // Electric field Ez^(p,p)
#if defined( SMILEI_ACCELERATOR_GPU_OACC )
    #pragma acc parallel deviceptr(Ez2D, Jz2D, Bx2D, By2D) if( is_on_device )
    #pragma acc loop gang
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
    #pragma omp target if( is_on_device ) is_device_ptr(Ez2D, Jz2D, Bx2D, By2D)
    #pragma omp teams distribute parallel for collapse( 2 )
#endif
    for( unsigned int x = 0; x < nx_p; ++x ) {
#ifdef SMILEI_ACCELERATOR_GPU_OACC
        #pragma acc loop worker
#endif
#if !defined( SMILEI_ACCELERATOR_GPU )
        #pragma omp simd
#endif
        for( unsigned int y = 0; y < ny_p; ++y ) {
            Ez2D[x * ny_p + y] += -dt * Jz2D[x * ny_p + y] +
                                  dt_ov_dx * ( By2D[( x + 1 ) * ny_p + y] - By2D[x * ny_p + y] ) -
                                  dt_ov_dy * ( Bx2D[x * ny_d + y + 1] - Bx2D[x * ny_d + y] );
        }
    }
}

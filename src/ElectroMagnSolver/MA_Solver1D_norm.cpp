
#include "MA_Solver1D_norm.h"

#include "ElectroMagn.h"
#include "Field1D.h"

MA_Solver1D_norm::MA_Solver1D_norm( Params &params )
    : Solver1D( params )
{
}

MA_Solver1D_norm::~MA_Solver1D_norm()
{
}

void MA_Solver1D_norm::operator()( ElectroMagn *fields )
{
    const unsigned int nx_p = fields->dimPrim[0];
    const unsigned int nx_d = fields->dimDual[0];

    const bool is_on_device = fields->Ex_->data_device_ != nullptr;

    double *const __restrict__ Ex1D = is_on_device ? fields->Ex_->data_device_ : fields->Ex_->data();
    double *const __restrict__ Ey1D = is_on_device ? fields->Ey_->data_device_ : fields->Ey_->data();
    double *const __restrict__ Ez1D = is_on_device ? fields->Ez_->data_device_ : fields->Ez_->data();
    const double *const __restrict__ By1D = is_on_device ? fields->By_->data_device_ : fields->By_->data();
    const double *const __restrict__ Bz1D = is_on_device ? fields->Bz_->data_device_ : fields->Bz_->data();
    const double *const __restrict__ Jx1D = is_on_device ? fields->Jx_->data_device_ : fields->Jx_->data();
    const double *const __restrict__ Jy1D = is_on_device ? fields->Jy_->data_device_ : fields->Jy_->data();
    const double *const __restrict__ Jz1D = is_on_device ? fields->Jz_->data_device_ : fields->Jz_->data();

    // --------------------
    // Solve Maxwell-Ampere
    // --------------------
    // Calculate the electrostatic field ex on the dual grid
#if defined( SMILEI_ACCELERATOR_GPU_OACC )
    #pragma acc parallel deviceptr(Ex1D, Jx1D) if( is_on_device )
    #pragma acc loop gang worker vector
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
    #pragma omp target is_device_ptr(Ex1D, Jx1D)
    #pragma omp teams distribute parallel for
#endif
#if !defined( SMILEI_ACCELERATOR_GPU )
    #pragma omp simd
#endif
    for( unsigned int ix=0 ; ix<nx_d ; ++ix ) {
        //( *Ex1D )( ix )= ( *Ex1D )( ix ) - dt * ( *Jx1D )( ix ) ;
        Ex1D[ix] -= dt * Jx1D[ix];
    }
    // Transverse fields ey, ez  are defined on the primal grid
#if defined( SMILEI_ACCELERATOR_GPU_OACC )
    #pragma acc parallel deviceptr(Ey1D, Jy1D, By1D, Ez1D, Jz1D, Bz1D) if( is_on_device )
    #pragma acc loop gang worker vector
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
    #pragma omp target is_device_ptr(Ey1D, Jy1D, By1D, Ez1D, Jz1D, Bz1D)
    #pragma omp teams distribute parallel for
#endif
#if !defined( SMILEI_ACCELERATOR_GPU )
    #pragma omp simd
#endif
    for( unsigned int ix=0 ; ix<nx_p ; ++ix ) {
        Ey1D[ix] += -dt_ov_dx * ( Bz1D[ix+1] - Bz1D[ix] ) - dt * Jy1D[ix];
        Ez1D[ix] +=  dt_ov_dx * ( By1D[ix+1] - By1D[ix] ) - dt * Jz1D[ix];
    }
}


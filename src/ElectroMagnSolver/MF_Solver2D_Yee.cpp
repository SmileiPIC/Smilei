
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
    const double *const __restrict__ Ez2D = fields->Ez_->data();                    // [x * ny_p + y] : dual in z   primal in x,y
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
/*#if defined( SMILEI_ACCELERATOR_GPU_OACC )                                                                                                     
    const int sizeofEx = fields->Ex_->number_of_points_;                                                                               
    const int sizeofEy = fields->Ey_->number_of_points_;                                                                               
    const int sizeofEz = fields->Ez_->number_of_points_;                                                                               
    const int sizeofBx = fields->Bx_->number_of_points_;
    const int sizeofBy = fields->By_->number_of_points_;                                                                               
    const int sizeofBz = fields->Bz_->number_of_points_;                                                                               

    #pragma acc parallel present( Bx2D[0:sizeofBx], Ez2D[0:sizeofEz] )                                               
    #pragma acc loop gang                
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
    #pragma omp target
    #pragma omp teams distribute parallel for collapse( 2 )
#endif*/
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
/*#if defined( SMILEI_ACCELERATOR_GPU_OACC )
    #pragma acc parallel present( By2D[0:sizeofBy], Ez2D[0:sizeofEz] )
    #pragma acc loop gang
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
    #pragma omp target
    #pragma omp teams distribute parallel for collapse( 2 )
#endif*/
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
/*#if defined( SMILEI_ACCELERATOR_GPU_OACC )
    #pragma acc parallel present( Bz2D[0:sizeofBy], Ex2D[0:sizeofEx], Ey2D[0:sizeofEz] )
    #pragma acc loop gang
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
    #pragma omp target
    #pragma omp teams distribute parallel for collapse( 2 )
#endif*/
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
}

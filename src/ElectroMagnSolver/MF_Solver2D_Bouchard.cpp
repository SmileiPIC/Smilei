#include "MF_Solver2D_Bouchard.h"

#include "ElectroMagn.h"
#include "Field2D.h"

#include <algorithm>

MF_Solver2D_Bouchard::MF_Solver2D_Bouchard(Params &params)
    : Solver2D(params)
{
    //ERROR("Under development, not yet working");
    double dt = params.timestep;
    dx = params.cell_length[0];
    dy = params.cell_length[1];
    double dx_ov_dt  = dx/dt;
    //double dy_ov_dt  = dy/dt;
    //double dt_ov_dx  = dt/dx;
    //double dt_ov_dy  = dt/dy;
    if( dx!=dy ) {
        WARNING( "Bouchard solver works best with identical cell-lengths in all directions" );
    }
    if( dx_ov_dt!=2 ) {
        WARNING( "Bouchard solver requires dx/dt = 2 (Magical Timestep)" );
    }
    
    // On the axes v_phi^max = 1.01c and is below c @ 0.54 kxdx/pi
    // So there could existe a numerical cherenkov emission at this point
    // On the diagonal v_phi^max = 1.01c and is below c @ 0.85 sqrt((kxdx)^2+(kydy)^2)
    double delta = -0.09165000000000001;//0.1222*(1-pow (2.,2))/4. ;
    double beta  =  0.0273470450;//-0.1727*(1-0.5*pow (2.,2)-4.*delta)/4. ;
    double alpha =  1.22025591; //1-2.*beta-3.*delta;
 
    beta_xy = beta;
    beta_yx = beta;
    delta_y = delta;
    delta_x = delta;
   
    alpha_y =  alpha;
    alpha_x =  alpha;
   
    Ax    = alpha_x*dt/dx;
    Ay    = alpha_y*dt/dy;
    Bx    = beta_xy*dt/dx;
    By    = beta_yx*dt/dy;
    Dx    = delta_x*dt/dy;
    Dy    = delta_y*dt/dy;

    isEFilterApplied = params.Friedman_filter;
}

MF_Solver2D_Bouchard::~MF_Solver2D_Bouchard()
{
}

void MF_Solver2D_Bouchard::operator() ( ElectroMagn* fields )
{
    const unsigned int nx_p = fields->dimPrim[0];
    const unsigned int nx_d = fields->dimDual[0];
    const unsigned int ny_p = fields->dimPrim[1];
    const unsigned int ny_d = fields->dimDual[1];
    // Static-cast of the fields
    // Field2D* Ex2D = static_cast<Field2D*>(fields->Ex_);
    // Field2D* Ey2D = static_cast<Field2D*>(fields->Ey_);
    // Field2D* Ez2D = static_cast<Field2D*>(fields->Ez_);
    // Field2D* Bx2D = static_cast<Field2D*>(fields->Bx_);
    // Field2D* By2D = static_cast<Field2D*>(fields->By_);
    // Field2D* Bz2D = static_cast<Field2D*>(fields->Bz_);

    // Static-cast of the fields
    // ! LEGACY !
    // Field2D* Ex2D;
    // Field2D* Ey2D;
    // Field2D* Ez2D;
    // if (isEFilterApplied) {
    //     Ex2D = static_cast<Field2D*>(fields->filter_->Ex_[0]);
    //     Ey2D = static_cast<Field2D*>(fields->filter_->Ey_[0]);
    //     Ez2D = static_cast<Field2D*>(fields->filter_->Ez_[0]);
    // } else {
    //     Ex2D = static_cast<Field2D*>(fields->Ex_);
    //     Ey2D = static_cast<Field2D*>(fields->Ey_);
    //     Ez2D = static_cast<Field2D*>(fields->Ez_);
    // }
    // Field2D* Bx2D = static_cast<Field2D*>(fields->Bx_);
    // Field2D* By2D = static_cast<Field2D*>(fields->By_);
    // Field2D* Bz2D = static_cast<Field2D*>(fields->Bz_);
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

#if defined( SMILEI_ACCELERATOR_GPU_OACC )
    /*const int sizeofEx = fields->Ex_->number_of_points_;
    const int sizeofEy = fields->Ey_->number_of_points_;
    const int sizeofEz = fields->Ez_->number_of_points_;
    const int sizeofBx = fields->Bx_->number_of_points_;
    const int sizeofBy = fields->By_->number_of_points_;
    const int sizeofBz = fields->Bz_->number_of_points_;*/
    
    // Magnetic field Bx^(p,d)
    //#pragma acc parallel present( Bx2D[0:sizeofBx], Ez2D[0:sizeofEz] )    
    #pragma acc parallel deviceptr(Bx2D, Ez2D) if( is_on_device )                                           
    #pragma acc loop gang                
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
    #pragma omp target if( is_on_device ) is_device_ptr(Bx2D, Ez2D)
    #pragma omp teams distribute parallel for collapse( 2 )
#endif
    for (unsigned int i=1 ; i<nx_p-1;  i++) {
#if !defined( SMILEI_ACCELERATOR_GPU )
        #pragma omp simd
#endif
#ifdef SMILEI_ACCELERATOR_GPU_OACC                                                                                                             
        #pragma acc loop vector                                                                                                    
#endif
        for (unsigned int j=2 ; j<ny_d-2 ; j++) {
            //(*Bx2D)(i,j) += Ay * ((*Ez2D)(i,j-1)-(*Ez2D)(i,j))
            //              + By * ((*Ez2D)(i+1,j-1)-(*Ez2D)(i+1,j) + (*Ez2D)(i-1,j-1)-(*Ez2D)(i-1,j))
            //              + Dy * ((*Ez2D)(i,j-2)-(*Ez2D)(i,j+1));
            Bx2D[i*ny_d+j] += Ay * ( Ez2D[i * ny_p + j - 1] - Ez2D[i * ny_p + j] )
                            + By * ( Ez2D[(i+1) * ny_p + j - 1]-Ez2D[(i+1) * ny_p + j] + Ez2D[(i-1) * ny_p + j - 1]-Ez2D[(i-1) * ny_p + j] )
                            + Dy * ( Ez2D[i * ny_p + j - 2]-Ez2D[i * ny_p + j + 1] );
        }
    }
    
    // Magnetic field By^(d,p)
#if defined( SMILEI_ACCELERATOR_GPU_OACC )
    //#pragma acc parallel present( By2D[0:sizeofBy], Ez2D[0:sizeofEz] )
    #pragma acc parallel deviceptr(By2D, Ez2D) if( is_on_device )
    #pragma acc loop gang
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
    #pragma omp target if( is_on_device ) is_device_ptr(By2D, Ez2D)
    #pragma omp teams distribute parallel for collapse( 2 )
#endif
    for (unsigned int i=2 ; i<nx_d-2 ; i++) {
#if !defined( SMILEI_ACCELERATOR_GPU )
        #pragma omp simd
#endif
#ifdef SMILEI_ACCELERATOR_GPU_OACC                                                                                                             
        #pragma acc loop vector                                                                                                    
#endif
        for (unsigned int j=1 ; j<ny_p-1 ; j++) {
            //(*By2D)(i,j) += Ax * ((*Ez2D)(i,j) - (*Ez2D)(i-1,j))
            //              + Bx * ((*Ez2D)(i,j+1)-(*Ez2D)(i-1,j+1) + (*Ez2D)(i,j-1)-(*Ez2D)(i-1,j-1))
            //              + Dx * ((*Ez2D)(i+1,j) - (*Ez2D)(i-2,j));
            By2D[i * ny_p + j] += Ax * ( Ez2D[i * ny_p + j] - Ez2D[( i - 1 ) * ny_p + j] )
                                + Bx * ( Ez2D[i * ny_p + j+1] - Ez2D[( i - 1 ) * ny_p + j+1] + Ez2D[i * ny_p + j-1] - Ez2D[( i - 1 ) * ny_p + j-1] )
                                + Dx * ( Ez2D[(i+1) * ny_p + j] - Ez2D[( i - 2 ) * ny_p + j] );
        }
    }
       
    // Magnetic field Bz^(d,d)
#if defined( SMILEI_ACCELERATOR_GPU_OACC )
    //#pragma acc parallel present( Bz2D[0:sizeofBz], Ex2D[0:sizeofEx], Ey2D[0:sizeofEy] )
    #pragma acc parallel deviceptr(Bz2D, Ex2D, Ey2D) if( is_on_device )
    #pragma acc loop gang
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
    #pragma omp target if( is_on_device ) is_device_ptr(Bz2D, Ex2D, Ey2D)
    #pragma omp teams distribute parallel for collapse( 2 )
#endif
    for (unsigned int i=2 ; i<nx_d-2 ; i++) {
#if !defined( SMILEI_ACCELERATOR_GPU )
        #pragma omp simd
#endif
#ifdef SMILEI_ACCELERATOR_GPU_OACC                                                                                                             
        #pragma acc loop vector                                                                                                    
#endif
        for (unsigned int j=2 ; j<ny_d-2 ; j++) {
            //(*Bz2D)(i,j) += Ay * ((*Ex2D)(i,j)-(*Ex2D)(i,j-1))
            //              + By * ((*Ex2D)(i+1,j)-(*Ex2D)(i+1,j-1) + (*Ex2D)(i-1,j)-(*Ex2D)(i-1,j-1))
            //              + Dy * ((*Ex2D)(i,j+1)-(*Ex2D)(i,j-2))
            //              + Ax * ((*Ey2D)(i-1,j)-(*Ey2D)(i,j))
            //              + Bx * ((*Ey2D)(i-1,j+1)-(*Ey2D)(i,j+1) + (*Ey2D)(i-1,j-1)-(*Ey2D)(i,j-1))
            //              + Dx * ((*Ey2D)(i-2,j)-(*Ey2D)(i+1,j));
            Bz2D[i * ny_d + j] += Ay * (Ex2D[i * ny_p + j] - Ex2D[i * ny_p + j - 1])
                                 + By * (Ex2D[( i + 1 ) * ny_p + j] - Ex2D[( i + 1 ) * ny_p + j - 1] + Ex2D[( i - 1 ) * ny_p + j] - Ex2D[( i - 1 )  * ny_p + j - 1])
                                 + Dy * (Ex2D[i * ny_p + j+1] - Ex2D[i * ny_p + j - 2])
                                 + Ax * (Ey2D[( i - 1 ) * ny_d + j] - Ey2D[i * ny_d + j])
                                 + Bx * (Ey2D[( i - 1 ) * ny_d + j+1] - Ey2D[i * ny_d + j+1] + Ey2D[( i - 1 ) * ny_d + j-1] - Ey2D[i * ny_d + j-1])
                                 + Dx * (Ey2D[( i - 2 ) * ny_d + j] - Ey2D[(i+1) * ny_d + j]);
        }
    }

    // at Xmin+dx - treat using simple discretization of the curl (will be overwritten if not at the xmin-border)
    //for (unsigned int j=0 ; j<ny_p ; j++) {
    //    (*By2D)(1,j) += dt_ov_dx * ( (*Ez2D)(1,j) - (*Ez2D)(0,j) );
    //}
    //// at Xmax-dx - treat using simple discretization of the curl (will be overwritten if not at the xmax-border)
    //for (unsigned int j=0 ; j<ny_p ; j++) {
    //    (*By2D)(nx_d-2,j) += dt_ov_dx * ( (*Ez2D)(nx_d-2,j) - (*Ez2D)(nx_d-3,j) );
    //}

#if defined( SMILEI_ACCELERATOR_GPU_OACC )
    //#pragma acc parallel present( By2D[0:sizeofBy], Ez2D[0:sizeofEz] )
    #pragma acc parallel deviceptr(By2D, Ez2D) if( is_on_device )
    #pragma acc loop gang
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
    #pragma omp target if( is_on_device ) is_device_ptr(By2D, Ez2D)
    #pragma omp teams distribute parallel for
#endif
    for (unsigned int j=0 ; j<ny_p ; j++) {
        // at Xmin+dx - treat using simple discretization of the curl (will be overwritten if not at the xmin-border)
        By2D[1 * ny_p + j] += dt_ov_dx * ( Ez2D[1 * ny_p + j] - Ez2D[( 0 ) * ny_p + j] );
        // at Xmax-dx - treat using simple discretization of the curl (will be overwritten if not at the xmax-border)
	By2D[(nx_d-2) * ny_p + j] += dt_ov_dx * ( Ez2D[(nx_d-2) * ny_p + j] - Ez2D[( (nx_d-3) ) * ny_p + j] );
    }
    
    // // at Xmin+dx - treat using simple discretization of the curl (will be overwritten if not at the xmin-border)
    // for (unsigned int j=2 ; j<ny_d-2 ; j++) {
    //     (*Bz2D)(1,j) += dt_ov_dx * ( (*Ey2D)(0,j) - (*Ey2D)(1,j)   )
    //     +               dt_ov_dy * ( (*Ex2D)(1,j) - (*Ex2D)(1,j-1) );
    // }
    // // at Xmax-dx - treat using simple discretization of the curl (will be overwritten if not at the xmax-border)
    // for (unsigned int j=2 ; j<ny_d-2 ; j++) {
    //     (*Bz2D)(nx_d-2,j) += dt_ov_dx * ( (*Ey2D)(nx_d-3,j) - (*Ey2D)(nx_d-2,j)   )
    //     +                    dt_ov_dy * ( (*Ex2D)(nx_d-2,j) - (*Ex2D)(nx_d-2,j-1) );
    // }

#if defined( SMILEI_ACCELERATOR_GPU_OACC )
    //#pragma acc parallel present( Bz2D[0:sizeofBz], Ex2D[0:sizeofEx], Ey2D[0:sizeofEy] )
    #pragma acc parallel deviceptr(Bz2D, Ex2D, Ey2D) if( is_on_device )
    #pragma acc loop gang
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
    #pragma omp target if( is_on_device ) is_device_ptr(Bz2D, Ex2D, Ey2D)
    #pragma omp teams distribute parallel for
#endif
    for (unsigned int j=2 ; j<ny_d-2 ; j++) {
	// at Xmin+dx - treat using simple discretization of the curl (will be overwritten if not at the xmin-border)
        Bz2D[1 * ny_d + j] += dt_ov_dx * (Ey2D[( 0 ) * ny_d + j] - Ey2D[1 * ny_d + j])
	+	              dt_ov_dy * (Ex2D[( 1 ) * ny_p + j] - Ex2D[1 * ny_p + j - 1]);
	// at Xmax-dx - treat using simple discretization of the curl (will be overwritten if not at the xmax-border)
	Bz2D[(nx_d-2) * ny_d + j] += dt_ov_dx * (Ey2D[(nx_d-3) * ny_d + j] - Ey2D[(nx_d-2) * ny_d + j])
        +                            dt_ov_dy * (Ex2D[(nx_d-2) * ny_p + j] - Ex2D[(nx_d-2) * ny_p + j - 1]);
    }

    //// at Ymin+dy - treat using simple discretization of the curl (will be overwritten if not at the ymin-border)
    //for (unsigned int i=0 ; i<nx_p ; i++) {
    //    (*Bx2D)(i,1) += dt_ov_dy * ( (*Ez2D)(i,0) - (*Ez2D)(i,1) );
    //}
    //// at Ymax-dy - treat using simple discretization of the curl (will be overwritten if not at the ymax-border)
    //for (unsigned int i=0 ; i<nx_p ; i++) {
    //    (*Bx2D)(i,ny_d-2) += dt_ov_dy * ( (*Ez2D)(i,ny_d-3) - (*Ez2D)(i,ny_d-2) );
    //}

#if defined( SMILEI_ACCELERATOR_GPU_OACC )
    //#pragma acc parallel present( Bx2D[0:sizeofBx], Ez2D[0:sizeofEz] )   
    #pragma acc parallel deviceptr(Bx2D, Ez2D) if( is_on_device )                                                       
    #pragma acc loop gang vector
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
    #pragma omp target if( is_on_device ) is_device_ptr(Bx2D, Ez2D)
    #pragma omp teams distribute parallel for
#endif
    for (unsigned int i=0 ; i<nx_p ; i++) {
        // at Ymin+dy - treat using simple discretization of the curl (will be overwritten if not at the ymin-border)
        Bx2D[i*ny_d+1] += dt_ov_dy * ( Ez2D[i * ny_p + 0] - Ez2D[i * ny_p + 1] );
        // at Ymax-dy - treat using simple discretization of the curl (will be overwritten if not at the ymax-border)
        Bx2D[i*ny_d+ny_d-2] += dt_ov_dy * ( Ez2D[i * ny_p + ny_d-3] - Ez2D[i * ny_p + ny_d-2] );
    }

    //// at Ymin+dy - treat using simple discretization of the curl (will be overwritten if not at the ymin-border)
    //for (unsigned int i=2 ; i<nx_d-2 ; i++) {
    //    (*Bz2D)(i,1) += dt_ov_dx * ( (*Ey2D)(i-1,1) - (*Ey2D)(i,1)   )
    //    +               dt_ov_dy * ( (*Ex2D)(i,1) - (*Ex2D)(i,0) );
    //}
    //// at Ymax-dy - treat using simple discretization of the curl (will be overwritten if not at the ymax-border)
    //for (unsigned int i=2 ; i<nx_d-2 ; i++) {
    //    (*Bz2D)(i,ny_d-2) += dt_ov_dx * ( (*Ey2D)(i-1,ny_d-2) - (*Ey2D)(i,ny_d-2)   )
    //    +                    dt_ov_dy * ( (*Ex2D)(i,ny_d-2) - (*Ex2D)(i,ny_d-3) );
    //}

#if defined( SMILEI_ACCELERATOR_GPU_OACC )
    //#pragma acc parallel present( Bz2D[0:sizeofBz], Ex2D[0:sizeofEx], Ey2D[0:sizeofEy] )
    #pragma acc parallel deviceptr(Bz2D, Ex2D, Ey2D) if( is_on_device )
    #pragma acc loop gang
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
    #pragma omp target if( is_on_device ) is_device_ptr(Bz2D, Ex2D, Ey2D)
    #pragma omp teams distribute parallel for 
#endif
// #if !defined( SMILEI_ACCELERATOR_GPU )
//         #pragma omp simd
// #endif
// #ifdef SMILEI_ACCELERATOR_GPU_OACC                                                                                                             
//             #pragma acc loop vector                                                                                                    
// #endif
    for (unsigned int i=2 ; i<nx_d-2 ; i++) {
        // at Ymin+dy - treat using simple discretization of the curl (will be overwritten if not at the ymin-border)
        Bz2D[i * ny_d + 1] += dt_ov_dx * (Ey2D[( i - 1 ) * ny_d + 1] - Ey2D[i * ny_d + 1])
        +                     dt_ov_dy * (Ex2D[i * ny_p + 1] - Ex2D[i * ny_p + 0]);
        // at Ymax-dy - treat using simple discretization of the curl (will be overwritten if not at the ymax-border)
        Bz2D[i * ny_d + (ny_d-2)] += dt_ov_dx * (Ey2D[( i - 1 ) * ny_d + (ny_d-2)] - Ey2D[i * ny_d + (ny_d-2)])
        +                            dt_ov_dy * (Ex2D[i * ny_p + (ny_d-2)] - Ex2D[i * ny_p + (ny_d-3)]);
    }

//}// end parallel
}//END solveMaxwellFaraday

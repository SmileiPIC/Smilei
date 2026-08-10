/*! @file PusherHigueraCary.cpp

  @brief PusherHigueraCary.cpp  generic class for the particle pusher of A.V. Higuera and J.R. Cari.

  @details See article https://arxiv.org/abs/1701.05605

  @date 2017-03-31
*/

#include "PusherHigueraCary.h"

#include <iostream>
#include <cmath>

#include "Species.h"

#include "Particles.h"

PusherHigueraCary::PusherHigueraCary( Params &params, Species *species )
    : Pusher( params, species )
{
}

PusherHigueraCary::~PusherHigueraCary()
{
}

/***********************************************************************
  Lorentz Force -- leap-frog (HigueraCary) scheme
 ***********************************************************************/

void PusherHigueraCary::operator()( Particles &particles, SmileiMPI *smpi, int istart, int iend, int ithread, int ipart_buffer_offset )
{
    const bool is_on_device = smpi->dynamics_Epart_device[ithread] != nullptr;
    std::vector<double> *Epart = &( smpi->dynamics_Epart[ithread] );
    std::vector<double> *Bpart = &( smpi->dynamics_Bpart[ithread] );
    
    const int nparts = smpi->getBufferSize(ithread);
    /*const double *const __restrict__ Ex = &( ( *Epart )[0*nparts] );
    const double *const __restrict__ Ey = &( ( *Epart )[1*nparts] );
    const double *const __restrict__ Ez = &( ( *Epart )[2*nparts] );
    const double *const __restrict__ Bx = &( ( *Bpart )[0*nparts] );
    const double *const __restrict__ By = &( ( *Bpart )[1*nparts] );
    const double *const __restrict__ Bz = &( ( *Bpart )[2*nparts] );

    double * __restrict__ invgf = &( smpi->dynamics_invgf[ithread][0] );*/

    double *const __restrict__ Ex = is_on_device ? &( (smpi->dynamics_Epart_device[ithread] )[0*nparts] ) : &( ( smpi->dynamics_Epart[ithread] )[0*nparts] );
    double *const __restrict__ Ey = is_on_device ? &( (smpi->dynamics_Epart_device[ithread] )[1*nparts] ) : &( ( smpi->dynamics_Epart[ithread] )[1*nparts] );
    double *const __restrict__ Ez = is_on_device ? &( (smpi->dynamics_Epart_device[ithread] )[2*nparts] ) : &( ( smpi->dynamics_Epart[ithread] )[2*nparts] );

    double *const __restrict__ Bx = is_on_device ? &( (smpi->dynamics_Bpart_device[ithread] )[0*nparts] ) : &( ( smpi->dynamics_Bpart[ithread] )[0*nparts] );
    double *const __restrict__ By = is_on_device ? &( (smpi->dynamics_Bpart_device[ithread] )[1*nparts] ) : &( ( smpi->dynamics_Bpart[ithread] )[1*nparts] );
    double *const __restrict__ Bz = is_on_device ? &( (smpi->dynamics_Bpart_device[ithread] )[2*nparts] ) : &( ( smpi->dynamics_Bpart[ithread] )[2*nparts] );

    double *const __restrict__ invgf    = is_on_device ? smpi->dynamics_invgf_device[ithread] : &( smpi->dynamics_invgf[ithread][0] );

    double *const __restrict__ position_x = particles.getPtrPosition( 0 );
    double *const __restrict__ position_y = nDim_ > 1 ? particles.getPtrPosition( 1 ) : nullptr;
    double *const __restrict__ position_z = nDim_ > 2 ? particles.getPtrPosition( 2 ) : nullptr;
    
    double *const __restrict__ momentum_x = particles.getPtrMomentum(0);
    double *const __restrict__ momentum_y = particles.getPtrMomentum(1);
    double *const __restrict__ momentum_z = particles.getPtrMomentum(2);

    short *const __restrict__ charge = particles.getPtrCharge();
    
#if defined( SMILEI_ACCELERATOR_GPU_OMP )
    //const int istart_offset   = istart - ipart_buffer_offset;
    //const int particle_number = iend - istart;

    #pragma omp target if( is_on_device )     \
                       is_device_ptr( charge, momentum_x, momentum_y, momentum_z, position_x, position_y, position_z, Ex, Ey, Ez, Bx, By, Bz, invgf ) 
    #pragma omp teams distribute parallel for
#elif defined(SMILEI_ACCELERATOR_GPU_OACC)
    //const int istart_offset   = istart - ipart_buffer_offset;
    //const int particle_number = iend - istart;

    #pragma acc parallel  if( is_on_device )  \
        deviceptr( position_x, position_y, position_z, momentum_x, momentum_y, momentum_z, charge, Ex, Ey, Ez, Bx, By, Bz, invgf) 
    #pragma acc loop gang worker vector
#else
    #pragma omp simd
#endif
    for( int ipart=istart ; ipart<iend; ipart++ ) {
        
        const int ipart2 = ipart - ipart_buffer_offset;
        
        const double charge_over_mass_dts2 = ( double )( charge[ipart] )*one_over_mass_*dts2;

        // init Half-acceleration in the electric field
        double pxsm = charge_over_mass_dts2*( Ex[ipart2] );
        double pysm = charge_over_mass_dts2*( Ey[ipart2] );
        double pzsm = charge_over_mass_dts2*( Ez[ipart2] );

        //(*this)(particles, ipart, (*Epart)[ipart], (*Bpart)[ipart] , (*invgf)[ipart]);
        const double umx = momentum_x[ipart] + pxsm;
        const double umy = momentum_y[ipart] + pysm;
        const double umz = momentum_z[ipart] + pzsm;

        // Intermediate gamma factor: only this part differs from the Boris scheme
        // Square Gamma factor from um
        const double gfm2 = ( 1.0 + umx*umx + umy*umy + umz*umz );

        // Equivalent of betax,betay,betaz in the paper
        double Tx    = charge_over_mass_dts2 * ( Bx[ipart2] );
        double Ty    = charge_over_mass_dts2 * ( By[ipart2] );
        double Tz    = charge_over_mass_dts2 * ( Bz[ipart2] );

        // beta**2
        const double beta2 = Tx*Tx + Ty*Ty + Tz*Tz;
        const double Tum = Tx*umx + Ty*umy + Tz*umz;

        // Equivalent of 1/\gamma_{new} in the paper
        const double local_invgf = 1./std::sqrt( 0.5*( gfm2 - beta2 +
                                     std::sqrt( (gfm2 - beta2)*(gfm2 - beta2) + 4.0*( beta2 + Tum * Tum ) ) ) );

        // Rotation in the magnetic field
        Tx    *= local_invgf;
        Ty    *= local_invgf;
        Tz    *= local_invgf;
        
        const double Tx2   = Tx*Tx;
        const double Ty2   = Ty*Ty;
        const double Tz2   = Tz*Tz;
        
        const double TxTy  = Tx*Ty;
        const double TyTz  = Ty*Tz;
        const double TzTx  = Tz*Tx;
        
        const double inv_det_T = 1.0/( 1.0+Tx2+Ty2+Tz2 );

        const double upx = ( ( 1.0+Tx2-Ty2-Tz2 )* umx  +      2.0*( TxTy+Tz )* umy  +      2.0*( TzTx-Ty )* umz )*inv_det_T;
        const double upy = ( 2.0*( TxTy-Tz )* umx  + ( 1.0-Tx2+Ty2-Tz2 )* umy  +      2.0*( TyTz+Tx )* umz )*inv_det_T;
        const double upz = ( 2.0*( TzTx+Ty )* umx  +      2.0*( TyTz-Tx )* umy  + ( 1.0-Tx2-Ty2+Tz2 )* umz )*inv_det_T;

        // finalize Half-acceleration in the electric field
        pxsm += upx;
        pysm += upy;
        pzsm += upz;

        // final gamma factor
        invgf[ipart2] = 1. / std::sqrt( 1.0 + pxsm*pxsm + pysm*pysm + pzsm*pzsm );

        momentum_x[ipart] = pxsm;
        momentum_y[ipart] = pysm;
        momentum_z[ipart] = pzsm;

        // Move the particle
        // local_invgf *= dt;
        position_x[ipart] += dt*momentum_x[ipart]*invgf[ipart2];
        if (nDim_>1) {
            position_y[ipart] += dt*momentum_y[ipart]*invgf[ipart2];
            if (nDim_>2) {
                position_z[ipart] += dt*momentum_z[ipart]*invgf[ipart2];
            }
        }
    } // end ipart

    // if (nDim_>1) {
    //     #pragma omp simd
    //     for( int ipart=istart ; ipart<iend; ipart++ ) {
    //         position_y[ipart] += momentum_y[ipart]*invgf[ipart-ipart_buffer_offset]*dt;
    //     }
    // }
    // 
    // if (nDim_>2) {
    //     #pragma omp simd
    //     for( int ipart=istart ; ipart<iend; ipart++ ) {
    //         position_z[ipart] += momentum_z[ipart]*invgf[ipart-ipart_buffer_offset]*dt;
    //     }
    // }

    // if( vecto ) {
    //     int *cell_keys;
    //     particles.cell_keys.resize( iend-istart );
    //     cell_keys = &( particles.cell_keys[0] );
    //
    //     #pragma omp simd
    //     for( int ipart=istart ; ipart<iend; ipart++ ) {
    //
    //         for( int i = 0 ; i<nDim_ ; i++ ) {
    //             cell_keys[ipart] *= nspace[i];
    //             cell_keys[ipart] += round( ( position[i][ipart]-min_loc_vec[i] ) * dx_inv_[i] );
    //         }
    //
    //     }
    // }

}

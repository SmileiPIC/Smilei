/*! @file PusherVay.cpp

 @brief PusherVay.cpp  generic class for the particle pusher of J.L. Vay.

 #details The description of the J.L. Vay pusher can be found in this reference:
          http://dx.doi.org/10.1063/1.2837054

 @date 2017-04-10
*/
#include "PusherVay.h"

#include <iostream>
#include <cmath>

#include "Species.h"

#include "Particles.h"

PusherVay::PusherVay( Params &params, Species *species )
    : Pusher( params, species )
{
}

PusherVay::~PusherVay()
{
}

/***********************************************************************
    Lorentz Force -- leap-frog (Vay) scheme
***********************************************************************/

void PusherVay::operator()( Particles &particles, SmileiMPI *smpi, int istart, int iend, int ithread, int ipart_buffer_offset )
{
    const bool is_on_device = smpi->dynamics_Epart_device[ithread] != nullptr;
    std::vector<double> *Epart = &( smpi->dynamics_Epart[ithread] );
    std::vector<double> *Bpart = &( smpi->dynamics_Bpart[ithread] );
    //double *const invgf = &( smpi->dynamics_invgf[ithread][0] );

    double *const __restrict__ position_x = particles.getPtrPosition( 0 );
    double *const __restrict__ position_y = nDim_ > 1 ? particles.getPtrPosition( 1 ) : nullptr;
    double *const __restrict__ position_z = nDim_ > 2 ? particles.getPtrPosition( 2 ) : nullptr;
    
    double *const __restrict__ momentum_x = particles.getPtrMomentum(0);
    double *const __restrict__ momentum_y = particles.getPtrMomentum(1);
    double *const __restrict__ momentum_z = particles.getPtrMomentum(2);

    const short *const charge = particles.getPtrCharge();

    const int nparts = smpi->getBufferSize(ithread);
    /*const double *const __restrict__ Ex = &( ( *Epart )[0*nparts] );
    const double *const __restrict__ Ey = &( ( *Epart )[1*nparts] );
    const double *const __restrict__ Ez = &( ( *Epart )[2*nparts] );
    const double *const __restrict__ Bx = &( ( *Bpart )[0*nparts] );
    const double *const __restrict__ By = &( ( *Bpart )[1*nparts] );
    const double *const __restrict__ Bz = &( ( *Bpart )[2*nparts] );*/

    double *const __restrict__ Ex = is_on_device ? &( (smpi->dynamics_Epart_device[ithread] )[0*nparts] ) : &( ( smpi->dynamics_Epart[ithread] )[0*nparts] );
    double *const __restrict__ Ey = is_on_device ? &( (smpi->dynamics_Epart_device[ithread] )[1*nparts] ) : &( ( smpi->dynamics_Epart[ithread] )[1*nparts] );
    double *const __restrict__ Ez = is_on_device ? &( (smpi->dynamics_Epart_device[ithread] )[2*nparts] ) : &( ( smpi->dynamics_Epart[ithread] )[2*nparts] );

    double *const __restrict__ Bx = is_on_device ? &( (smpi->dynamics_Bpart_device[ithread] )[0*nparts] ) : &( ( smpi->dynamics_Bpart[ithread] )[0*nparts] );
    double *const __restrict__ By = is_on_device ? &( (smpi->dynamics_Bpart_device[ithread] )[1*nparts] ) : &( ( smpi->dynamics_Bpart[ithread] )[1*nparts] );
    double *const __restrict__ Bz = is_on_device ? &( (smpi->dynamics_Bpart_device[ithread] )[2*nparts] ) : &( ( smpi->dynamics_Bpart[ithread] )[2*nparts] );

    double *const __restrict__ invgf    = is_on_device ? smpi->dynamics_invgf_device[ithread] : &( smpi->dynamics_invgf[ithread][0] );
    
#if defined( SMILEI_ACCELERATOR_GPU_OMP )
    //const int istart_offset   = istart - ipart_buffer_offset;
    //const int particle_number = iend - istart;

    #pragma omp target if( is_on_device )     \
                       is_device_ptr( charge, momentum_x, momentum_y, momentum_z, position_x, position_y, position_z, Ex, Ey, Ez, Bx, By, Bz, invgf )  
    #pragma omp teams distribute parallel for
#elif defined(SMILEI_ACCELERATOR_GPU_OACC)
    //const int istart_offset   = istart - ipart_buffer_offset;
    //const int particle_number = iend - istart;

    #pragma acc parallel if( is_on_device )  \
        deviceptr( position_x, position_y, position_z, momentum_x, momentum_y, momentum_z, charge, Ex, Ey, Ez, Bx, By, Bz, invgf) 
    #pragma acc loop gang worker vector
#else
    #pragma omp simd
#endif
    for( int ipart=istart ; ipart<iend; ipart++ ) {
        
        const double charge_over_mass_dts2 = ( double )( charge[ipart] )*one_over_mass_*dts2;

        // ____________________________________________
        // Part I: Computation of uprime

        // For unknown reason, this has to be computed again
        invgf[ipart-ipart_buffer_offset] = 1./std::sqrt( 1.0 + momentum_x[ipart]*momentum_x[ipart]
                                     + momentum_y[ipart]*momentum_y[ipart]
                                     + momentum_z[ipart]*momentum_z[ipart] );

        // Add Electric field
        double upx = momentum_x[ipart] + 2.*charge_over_mass_dts2*( Ex[ipart-ipart_buffer_offset] );
        double upy = momentum_y[ipart] + 2.*charge_over_mass_dts2*( Ey[ipart-ipart_buffer_offset] );
        double upz = momentum_z[ipart] + 2.*charge_over_mass_dts2*( Ez[ipart-ipart_buffer_offset] );

        // Add magnetic field
        double Tx  = charge_over_mass_dts2* ( Bx[ipart-ipart_buffer_offset] );
        double Ty  = charge_over_mass_dts2* ( By[ipart-ipart_buffer_offset] );
        double Tz  = charge_over_mass_dts2* ( Bz[ipart-ipart_buffer_offset] );

        upx += invgf[ipart-ipart_buffer_offset]*( momentum_y[ipart]*Tz - momentum_z[ipart]*Ty );
        upy += invgf[ipart-ipart_buffer_offset]*( momentum_z[ipart]*Tx - momentum_x[ipart]*Tz );
        upz += invgf[ipart-ipart_buffer_offset]*( momentum_x[ipart]*Ty - momentum_y[ipart]*Tx );

        // alpha is gamma^2
        double alpha = 1.0 + upx*upx + upy*upy + upz*upz;
        const double T2    = Tx*Tx + Ty*Ty + Tz*Tz;

        // ___________________________________________
        // Part II: Computation of Gamma^{i+1}

        // s is sigma
        double s     = alpha - T2;
        double us2   = upx*Tx + upy*Ty + upz*Tz;
        us2   = us2*us2;

        // alpha becomes 1/gamma^{i+1}
        alpha = 1.0/std::sqrt( 0.5*( s + std::sqrt( s*s + 4.0*( T2 + us2 ) ) ) );

        Tx *= alpha;
        Ty *= alpha;
        Tz *= alpha;

        s = 1.0/( 1.0+Tx*Tx+Ty*Ty+Tz*Tz );
        alpha   = upx*Tx + upy*Ty + upz*Tz;

        const double pxsm = s*( upx + alpha*Tx + Tz*upy - Ty*upz );
        const double pysm = s*( upy + alpha*Ty + Tx*upz - Tz*upx );
        const double pzsm = s*( upz + alpha*Tz + Ty*upx - Tx*upy );

        // Second way of doing it like in the Boris pusher
        //Tx2   = Tx*Tx;
        //Ty2   = Ty*Ty;
        //Tz2   = Tz*Tz;

        //TxTy  = Tx*Ty;
        //TyTz  = Ty*Tz;
        //TzTx  = Tz*Tx;

        //pxsm = ((1.0+Tx2)* upx  + (TxTy+Tz)* upy + (TzTx-Ty)* upz)*s;
        //pysm = ((TxTy-Tz)* upx  + (1.0+Ty2)* upy + (TyTz+Tx)* upz)*s;
        //pzsm = ((TzTx+Ty)* upx  + (TyTz-Tx)* upy + (1.0+Tz2)* upz)*s;

        // Inverse Gamma factor
        invgf[ipart-ipart_buffer_offset] = 1.0 / std::sqrt( 1.0 + pxsm*pxsm + pysm*pysm + pzsm*pzsm );

        momentum_x[ipart] = pxsm;
        momentum_y[ipart] = pysm;
        momentum_z[ipart] = pzsm;

        // Move the particle
        position_x[ipart] += dt*momentum_x[ipart]*invgf[ipart-ipart_buffer_offset];
        if (nDim_>1) {
            position_y[ipart] += dt*momentum_y[ipart]*invgf[ipart-ipart_buffer_offset];
            if (nDim_>2) {
                position_z[ipart] += dt*momentum_z[ipart]*invgf[ipart-ipart_buffer_offset];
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
    //
    //     particles.cell_keys.resize( nparts );
    //     cell_keys = &( particles.cell_keys[0] );
    //     #pragma omp simd
    //     for( int ipart=0 ; ipart<nparts; ipart++ ) {
    //
    //         for( int i = 0 ; i<nDim_ ; i++ ) {
    //             cell_keys[ipart] *= nspace[i];
    //             cell_keys[ipart] += round( ( position[i][ipart]-min_loc_vec[i] ) * dx_inv_[i] );
    //         }
    //     }
    // }

}

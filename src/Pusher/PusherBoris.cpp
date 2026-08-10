#include "PusherBoris.h"

#include <cmath>
#include <iostream>

#include "Particles.h"
#include "Species.h"


PusherBoris::PusherBoris( Params &params, Species *species )
    : Pusher( params, species )
{
}

PusherBoris::~PusherBoris()
{
}

/***********************************************************************
    Lorentz Force -- leap-frog (Boris) scheme
***********************************************************************/

void PusherBoris::operator()( Particles &particles, SmileiMPI *smpi, int istart, int iend, int ithread, int ipart_buffer_offset )
{
    const bool is_on_device = smpi->dynamics_Epart_device[ithread] != nullptr;
    const int istart_offset   = istart - ipart_buffer_offset;
    const int particle_number = iend - istart;
    const int nparts          = particles.last_index.back();
    double *const __restrict__ position_x = particles.getPtrPosition( 0 );
    double *const __restrict__ position_y = nDim_ > 1 ? particles.getPtrPosition( 1 ) : nullptr;
    double *const __restrict__ position_z = nDim_ > 2 ? particles.getPtrPosition( 2 ) : nullptr;

    double *const __restrict__ momentum_x = particles.getPtrMomentum( 0 );
    double *const __restrict__ momentum_y = particles.getPtrMomentum( 1 );
    double *const __restrict__ momentum_z = particles.getPtrMomentum( 2 );

    const short *const __restrict__ charge = particles.getPtrCharge();

    //double *const __restrict__ invgf = &( smpi->dynamics_invgf[ithread][0] );

    /*const double *const __restrict__ Ex = &( ( smpi->dynamics_Epart[ithread] )[0*nparts] );
    const double *const __restrict__ Ey = &( ( smpi->dynamics_Epart[ithread] )[1*nparts] );
    const double *const __restrict__ Ez = &( ( smpi->dynamics_Epart[ithread] )[2*nparts] );
    const double *const __restrict__ Bx = &( ( smpi->dynamics_Bpart[ithread] )[0*nparts] );
    const double *const __restrict__ By = &( ( smpi->dynamics_Bpart[ithread] )[1*nparts] );
    const double *const __restrict__ Bz = &( ( smpi->dynamics_Bpart[ithread] )[2*nparts] );*/

    double *const __restrict__ Ex = is_on_device ? &( (smpi->dynamics_Epart_device[ithread] )[0*nparts] ) : &( ( smpi->dynamics_Epart[ithread] )[0*nparts] );
    double *const __restrict__ Ey = is_on_device ? &( (smpi->dynamics_Epart_device[ithread] )[1*nparts] ) : &( ( smpi->dynamics_Epart[ithread] )[1*nparts] );
    double *const __restrict__ Ez = is_on_device ? &( (smpi->dynamics_Epart_device[ithread] )[2*nparts] ) : &( ( smpi->dynamics_Epart[ithread] )[2*nparts] );

    double *const __restrict__ Bx = is_on_device ? &( (smpi->dynamics_Bpart_device[ithread] )[0*nparts] ) : &( ( smpi->dynamics_Bpart[ithread] )[0*nparts] );
    double *const __restrict__ By = is_on_device ? &( (smpi->dynamics_Bpart_device[ithread] )[1*nparts] ) : &( ( smpi->dynamics_Bpart[ithread] )[1*nparts] );
    double *const __restrict__ Bz = is_on_device ? &( (smpi->dynamics_Bpart_device[ithread] )[2*nparts] ) : &( ( smpi->dynamics_Bpart[ithread] )[2*nparts] );

    double *const __restrict__ invgf    = is_on_device ? smpi->dynamics_invgf_device[ithread] : &( smpi->dynamics_invgf[ithread][0] );

#if defined( SMILEI_ACCELERATOR_GPU_OMP )
    #pragma omp target if( is_on_device )     \
                       is_device_ptr( charge, momentum_x, momentum_y, momentum_z, position_x, position_y, position_z, Ex, Ey, Ez, Bx, By, Bz, invgf )  
    #pragma omp teams distribute parallel for
#elif defined(SMILEI_ACCELERATOR_GPU_OACC)
    #pragma acc parallel if( is_on_device )  \
        deviceptr( position_x, position_y, position_z, momentum_x, momentum_y, momentum_z, charge, Ex, Ey, Ez, Bx, By, Bz, invgf) 
                        /*present(Ex [0:nparts],    \
                                 Ey [0:nparts],    \
                                 Ez [0:nparts],    \
                                 Bx [0:nparts],    \
                                 By [0:nparts],    \
                                 Bz [0:nparts],    \
                                 invgf [0:nparts]) \*/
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

        // Rotation in the magnetic field
        double local_invgf     = charge_over_mass_dts2 / std::sqrt( 1.0 + umx*umx + umy*umy + umz*umz );
        const double Tx        = local_invgf * ( Bx[ipart2] );
        const double Ty        = local_invgf * ( By[ipart2] );
        const double Tz        = local_invgf * ( Bz[ipart2] );
        const double inv_det_T = 1.0/( 1.0+Tx*Tx+Ty*Ty+Tz*Tz );

        pxsm += ( ( 1.0+Tx*Tx-Ty*Ty-Tz*Tz )* umx  +      2.0*( Tx*Ty+Tz )* umy  +      2.0*( Tz*Tx-Ty )* umz )*inv_det_T;
        pysm += ( 2.0*( Tx*Ty-Tz )* umx  + ( 1.0-Tx*Tx+Ty*Ty-Tz*Tz )* umy  +      2.0*( Ty*Tz+Tx )* umz )*inv_det_T;
        pzsm += ( 2.0*( Tz*Tx+Ty )* umx  +      2.0*( Ty*Tz-Tx )* umy  + ( 1.0-Tx*Tx-Ty*Ty+Tz*Tz )* umz )*inv_det_T;

        // finalize Half-acceleration in the electric field
        local_invgf = 1. / std::sqrt( 1.0 + pxsm*pxsm + pysm*pysm + pzsm*pzsm );
        invgf[ipart2] = local_invgf; //1. / std::sqrt( 1.0 + pxsm*pxsm + pysm*pysm + pzsm*pzsm );

        momentum_x[ipart] = pxsm;
        momentum_y[ipart] = pysm;
        momentum_z[ipart] = pzsm;

        // Move the particle
        local_invgf *= dt;
        // position_x[ipart] += dt*momentum_x[ipart]*invgf[ipart2];
        position_x[ipart] += pxsm*local_invgf;
        if( nDim_ > 1 ) {
            position_y[ipart] += pysm*local_invgf;
            if( nDim_ > 2 ) {
                position_z[ipart] += pzsm*local_invgf;
            }
        }
    }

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
}

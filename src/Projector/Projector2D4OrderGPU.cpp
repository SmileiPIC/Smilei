#include "Projector2D4OrderGPU.h"

#include "ElectroMagn.h"
#include "Patch.h"
#include "gpu.h"

Projector2D4OrderGPU::Projector2D4OrderGPU( Params &parameters, Patch *a_patch )
    : Projector2D{ parameters, a_patch }
{
    // Shouldn't Projector2D's state initialization be done in Projector2D's
    // constructor ?
    Projector2D::dx_inv_         = 1.0 / parameters.cell_length[0];
    Projector2D::dy_inv_         = 1.0 / parameters.cell_length[1];
    Projector2D::dx_ov_dt_       = parameters.cell_length[0] / parameters.timestep;
    Projector2D::dy_ov_dt_       = parameters.cell_length[1] / parameters.timestep;
    Projector2D::i_domain_begin_ = a_patch->getCellStartingGlobalIndex( 0 );
    Projector2D::j_domain_begin_ = a_patch->getCellStartingGlobalIndex( 1 );
    Projector2D::nprimy          = parameters.patch_size_[1] + 2 * parameters.oversize[1] + 1;

    // Due to the initialization order (Projector2D's constructor does not
    // initialize it's member variable) we better initialize
    // Projector2D2OrderGPU's member variable after explicitly initializing
    // Projector2D.
    not_spectral_  = !parameters.is_pxr;
    cell_sorting_ = parameters.cell_sorting_;
    dt   = parameters.timestep;

#if defined( SMILEI_ACCELERATOR_GPU_OMP ) || defined ( SMILEI_ACCELERATOR_GPU_OACC ) 
    // When sorting is disabled, these values are invalid (-1) and the HIP
    // implementation can't be used.
    x_dimension_bin_count_ = parameters.getGPUBinCount( 1 );
    y_dimension_bin_count_ = parameters.getGPUBinCount( 2 );
#else
    ERROR( "Only usable in GPU mode! " );
#endif
}

Projector2D4OrderGPU::~Projector2D4OrderGPU()
{
    // EMPTY
}

#if defined( SMILEI_ACCELERATOR_GPU )    //SMILEI_ACCELERATOR_GPU_OMP )

extern "C" void
currentDepositionKernel2D4OrderOnDevice( double *__restrict__ Jx,
                         double *__restrict__ Jy,
                         double *__restrict__ Jz,
                         int Jx_size,
                         int Jy_size,
                         int Jz_size,
                         const double *__restrict__ particle_position_x,
                         const double *__restrict__ particle_position_y,
                         const double *__restrict__ particle_momentum_z,
                         const short *__restrict__ particle_charge,
                         const double *__restrict__ particle_weight,
                         const int *__restrict__ device_bin_index,
                         unsigned int x_dimension_bin_count,
                         unsigned int y_dimension_bin_count,
                         const double *__restrict__ invgf_,
                         const int *__restrict__ iold_,
                         const double *__restrict__ deltaold_,
                         double inv_cell_volume,
                         double dx_inv,
                         double dy_inv,
                         double dx_ov_dt,
                         double dy_ov_dt,
                         int    i_domain_begin,
                         int    j_domain_begin,
                         int    nprimy,
                         int    not_spectral,
                         bool   cell_sorting );

extern "C" void
currentAndDensityDepositionKernel2D4OrderOnDevice( double *__restrict__ Jx,
                                   double *__restrict__ Jy,
                                   double *__restrict__ Jz,
                                   double *__restrict__ rho,
                                   int Jx_size,
                                   int Jy_size,
                                   int Jz_size,
                                   int rho_size,
                                   const double *__restrict__ particle_position_x,
                                   const double *__restrict__ particle_position_y,
                                   const double *__restrict__ particle_momentum_z,
                                   const short *__restrict__ particle_charge,
                                   const double *__restrict__ particle_weight,
                                   const int *__restrict__ device_bin_index,
                                   unsigned int x_dimension_bin_count,
                                   unsigned int y_dimension_bin_count,
                                   const double *__restrict__ invgf_,
                                   const int *__restrict__ iold_,
                                   const double *__restrict__ deltaold_,
                                   double inv_cell_volume,
                                   double dx_inv,
                                   double dy_inv,
                                   double dx_ov_dt,
                                   double dy_ov_dt,
                                   int    i_domain_begin,
                                   int    j_domain_begin,
                                   int    nprimy,
                                   int    not_spectral,
                                   bool   cell_sorting );


#endif

namespace { // Unnamed namespace == static == internal linkage == no exported symbols

    /// Project global current densities (EMfields->Jx_/Jy_/Jz_)
    ///
    /* inline */ void
#if defined( SMILEI_ACCELERATOR_GPU )//SMILEI_ACCELERATOR_GPU_OMP )
    currents( double *__restrict__ Jx,
              double *__restrict__ Jy,
              double *__restrict__ Jz,
              int          Jx_size,
              int          Jy_size,
              int          Jz_size,
              Particles   &particles,
              unsigned int x_dimension_bin_count,
              unsigned int y_dimension_bin_count,
              const double *__restrict__ invgf_,
              const int *__restrict__ iold_,
              const double *__restrict__ deltaold_,
              double inv_cell_volume,
              double dx_inv,
              double dy_inv,
              double dx_ov_dt,
              double dy_ov_dt,
              int    i_domain_begin,
              int    j_domain_begin,
              int    nprimy,
              double,
              int not_spectral,
              bool cell_sorting )
    {
        currentDepositionKernel2D4OrderOnDevice( Jx,
                                 Jy,
                                 Jz,
                                 Jx_size,
                                 Jy_size,
                                 Jz_size,
                                 particles.getPtrPosition( 0 ),
                                 particles.getPtrPosition( 1 ),
                                 particles.getPtrMomentum( 2 ),
                                 particles.getPtrCharge(),
                                 particles.getPtrWeight(),
                                 particles.last_index_device_, //.data(),
                                 x_dimension_bin_count,
                                 y_dimension_bin_count,
                                 invgf_,
                                 iold_,
                                 deltaold_,
                                 inv_cell_volume,
                                 dx_inv,
                                 dy_inv,
                                 dx_ov_dt,
                                 dy_ov_dt,
                                 i_domain_begin,
                                 j_domain_begin,
                                 nprimy,
                                 not_spectral,
                                 cell_sorting );
    }
#else
    currents( double *__restrict__ , double *__restrict__ , double *__restrict__ , int, int, int,
              Particles   &, unsigned int , unsigned int ,const double *__restrict__ ,
              const int    *__restrict__ , const double *__restrict__ , double , double , double ,
              double , double , int    , int    , int    , double, int, bool )
    {
        SMILEI_ASSERT( false );
    }
#endif

    /// Like currents(), project the particle current on the grid (Jx_/Jy_/Jz_)
    /// but also compute global current densities rho used for diagFields timestep
    ///
    /* inline */ void
#if defined( SMILEI_ACCELERATOR_GPU )//SMILEI_ACCELERATOR_GPU_OMP )
    currentsAndDensity( double *__restrict__ Jx,
                        double *__restrict__ Jy,
                        double *__restrict__ Jz,
                        double *__restrict__ rho,
                        int          Jx_size,
                        int          Jy_size,
                        int          Jz_size,
                        int          rho_size,
                        Particles   &particles,
                        unsigned int x_dimension_bin_count,
                        unsigned int y_dimension_bin_count,
                        const double *__restrict__ invgf_,
                        const int *__restrict__ iold_,
                        const double *__restrict__ deltaold_,
                        double inv_cell_volume,
                        double dx_inv,
                        double dy_inv,
                        double dx_ov_dt,
                        double dy_ov_dt,
                        int    i_domain_begin,
                        int    j_domain_begin,
                        int    nprimy,
                        double,
                        int not_spectral,
                        bool cell_sorting )
    {
        currentAndDensityDepositionKernel2D4OrderOnDevice( Jx,
                                           Jy,
                                           Jz,
                                           rho,
                                           Jx_size,
                                           Jy_size,
                                           Jz_size,
                                           rho_size,
                                           particles.getPtrPosition( 0 ),
                                           particles.getPtrPosition( 1 ),
                                           particles.getPtrMomentum( 2 ),
                                           particles.getPtrCharge(),
                                           particles.getPtrWeight(),
                                           particles.last_index_device_, //last_index.data(),
                                           x_dimension_bin_count,
                                           y_dimension_bin_count,
                                           invgf_,
                                           iold_,
                                           deltaold_,
                                           inv_cell_volume,
                                           dx_inv,
                                           dy_inv,
                                           dx_ov_dt,
                                           dy_ov_dt,
                                           i_domain_begin,
                                           j_domain_begin,
                                           nprimy,
                                           not_spectral,
                                           cell_sorting );
    }
#else
    currentsAndDensity( double *__restrict__ , double *__restrict__ , double *__restrict__ , double *__restrict__ ,
                        int , int , int , int , Particles   &, unsigned int , unsigned int ,
                        const double *__restrict__ , const int *__restrict__ , const double *__restrict__ ,
                        double , double , double , double , double , int    , int    , int    , double, int, bool )
    {
        SMILEI_ASSERT( false );
    }
#endif

} // namespace

void Projector2D4OrderGPU::basic( double      *rhoj,
                                  Particles   &particles,
                                  unsigned int ipart,
                                  unsigned int type,
                                  int          /*bin_shift*/ )
{
    // Warning : this function is used for frozen species only. It is assumed that position = position_old !!!

    // -------------------------------------
    // Variable declaration & initialization
    // -------------------------------------

    int iloc, ny( nprimy );
    // (x,y,z) components of the current density for the macro-particle
    double charge_weight = inv_cell_volume * ( double )( particles.charge( ipart ) )*particles.weight( ipart );

    if( type > 0 ) {
        charge_weight *= 1./std::sqrt( 1.0 + particles.momentum( 0, ipart )*particles.momentum( 0, ipart )
                                  + particles.momentum( 1, ipart )*particles.momentum( 1, ipart )
                                  + particles.momentum( 2, ipart )*particles.momentum( 2, ipart ) );
                                  
        if( type == 1 ) {
            charge_weight *= particles.momentum( 0, ipart );
        } else if( type == 2 ) {
            charge_weight *= particles.momentum( 1, ipart );
            ny++;
        } else {
            charge_weight *= particles.momentum( 2, ipart );
        }
    }

    // variable declaration
    double xpn, ypn;
    double delta, delta2, delta3, delta4;
    double Sx1[7], Sy1[7]; // arrays used for the Esirkepov projection method

    // Initialize all current-related arrays to zero
    for( unsigned int i=0; i<7; i++ ) {
        Sx1[i] = 0.;
        Sy1[i] = 0.;
    }

    // --------------------------------------------------------
    // Locate particles & Calculate Esirkepov coef. S, DS and W
    // --------------------------------------------------------

    // locate the particle on the primal grid at current time-step & calculate coeff. S1
    xpn = particles.position( 0, ipart ) * dx_inv_;
    int ip        = std::round( xpn + 0.5 * ( type==1 ) ); // index of the central node
    delta  = xpn - ( double )ip;
    delta2 = delta*delta;
    delta3 = delta2*delta;
    delta4 = delta3*delta;

    Sx1[1] = dble_1_ov_384   - dble_1_ov_48  * delta  + dble_1_ov_16 * delta2 - dble_1_ov_12 * delta3 + dble_1_ov_24 * delta4;
    Sx1[2] = dble_19_ov_96   - dble_11_ov_24 * delta  + dble_1_ov_4  * delta2 + dble_1_ov_6  * delta3 - dble_1_ov_6  * delta4;
    Sx1[3] = dble_115_ov_192 - dble_5_ov_8   * delta2 + dble_1_ov_4  * delta4;
    Sx1[4] = dble_19_ov_96   + dble_11_ov_24 * delta  + dble_1_ov_4  * delta2 - dble_1_ov_6  * delta3 - dble_1_ov_6  * delta4;
    Sx1[5] = dble_1_ov_384   + dble_1_ov_48  * delta  + dble_1_ov_16 * delta2 + dble_1_ov_12 * delta3 + dble_1_ov_24 * delta4;

    ypn = particles.position( 1, ipart ) * dy_inv_;
    int jp = std::round( ypn + 0.5*( type==2 ) );
    delta  = ypn - ( double )jp;
    delta2 = delta*delta;
    delta3 = delta2*delta;
    delta4 = delta3*delta;

    Sy1[1] = dble_1_ov_384   - dble_1_ov_48  * delta  + dble_1_ov_16 * delta2 - dble_1_ov_12 * delta3 + dble_1_ov_24 * delta4;
    Sy1[2] = dble_19_ov_96   - dble_11_ov_24 * delta  + dble_1_ov_4  * delta2 + dble_1_ov_6  * delta3 - dble_1_ov_6  * delta4;
    Sy1[3] = dble_115_ov_192 - dble_5_ov_8   * delta2 + dble_1_ov_4  * delta4;
    Sy1[4] = dble_19_ov_96   + dble_11_ov_24 * delta  + dble_1_ov_4  * delta2 - dble_1_ov_6  * delta3 - dble_1_ov_6  * delta4;
    Sy1[5] = dble_1_ov_384   + dble_1_ov_48  * delta  + dble_1_ov_16 * delta2 + dble_1_ov_12 * delta3 + dble_1_ov_24 * delta4;

    // ---------------------------
    // Calculate the total current
    // ---------------------------
    ip -= i_domain_begin_ + 3;
    jp -= j_domain_begin_ + 3;

    for( unsigned int i=0 ; i<7 ; i++ ) {
        iloc = ( i+ip )*ny+jp;
        for( unsigned int j=0 ; j<7 ; j++ ) {
            rhoj[iloc+j] += charge_weight * Sx1[i]*Sy1[j];
        }
    }
}

void Projector2D4OrderGPU::ionizationCurrents( Field      */*Jx*/,
                                               Field      */*Jy*/,
                                               Field      */*Jz*/,
                                               Particles  &/*particles*/,
                                               int         /*ipart*/,
                                               LocalFields /*Jion */)
{
    ERROR( "Projector2D4OrderGPU::ionizationCurrents(): Not implemented !" );
}

void Projector2D4OrderGPU::currentsAndDensityWrapper( ElectroMagn *EMfields,
                                                      Particles   &particles,
                                                      SmileiMPI   *smpi,
                                                      int,
                                                      int,
                                                      int  ithread,
                                                      bool diag_flag,
                                                      bool is_spectral,
                                                      int  ispec,
                                                      int  /*icell*/,
                                                      int  /*ipart_ref */)
{
    /*std::vector<int>    &iold  = smpi->dynamics_iold[ithread];
    std::vector<double> &delta = smpi->dynamics_deltaold[ithread];
    std::vector<double> &invgf = smpi->dynamics_invgf[ithread];*/
    int *iold  = smpi->dynamics_iold_device[ithread];
    double *delta = smpi->dynamics_deltaold_device[ithread];
    double *invgf = smpi->dynamics_invgf_device[ithread];

    if( diag_flag ) {
        // TODO(Etienne M): DIAGS. Find a way to get rho. We could:
        // - Pull everything we need from the GPU and compute on the host
        // - Implement currentsAndDensity on GPU which means:
        //      - The J<x>_s/Rho_s, if required by the diags must be on the GPU
        //          -
        //      - Rho_ must be on the GPU if species specific charge/current densities are not diagnosed
        //

        // double *const b_Jx  = EMfields->Jx_s[ispec] ? &( *EMfields->Jx_s[ispec] )( 0 ) : Jx_;
        // double *const b_Jy  = EMfields->Jy_s[ispec] ? &( *EMfields->Jy_s[ispec] )( 0 ) : Jy_;
        // double *const b_Jz  = EMfields->Jz_s[ispec] ? &( *EMfields->Jz_s[ispec] )( 0 ) : Jz_;
        // double *const b_rho = EMfields->rho_s[ispec] ? &( *EMfields->rho_s[ispec] )( 0 ) : rho_;

        double *const __restrict__ b_Jx = EMfields->Jx_s[ispec] ? EMfields->Jx_s[ispec]->data_device() : EMfields->Jx_->data_device();
        unsigned int Jx_size            = EMfields->Jx_s[ispec] ? EMfields->Jx_s[ispec]->size() : EMfields->Jx_->size();

        double *const __restrict__ b_Jy = EMfields->Jy_s[ispec] ? EMfields->Jy_s[ispec]->data_device() : EMfields->Jy_->data_device();
        unsigned int Jy_size            = EMfields->Jy_s[ispec] ? EMfields->Jy_s[ispec]->size() : EMfields->Jy_->size();

        double *const __restrict__ b_Jz = EMfields->Jz_s[ispec] ? EMfields->Jz_s[ispec]->data_device() : EMfields->Jz_->data_device();
        unsigned int Jz_size            = EMfields->Jz_s[ispec] ? EMfields->Jz_s[ispec]->size() : EMfields->Jz_->size();

        double *const __restrict__ b_rho = EMfields->rho_s[ispec] ? EMfields->rho_s[ispec]->data_device() : EMfields->rho_->data_device();
        unsigned int rho_size            = EMfields->rho_s[ispec] ? EMfields->rho_s[ispec]->size() : EMfields->rho_->size();

        // for( int ipart = istart; ipart < iend; ipart++ ) {
        //     currentsAndDensity( b_Jx, b_Jy, b_Jz, b_rho,
        //                         particles, ipart,
        //                         invgf[ipart], &iold[ipart], &delta[ipart],
        //                         inv_cell_volume,
        //                         dx_inv_, dy_inv_,
        //                         dx_ov_dt_, dy_ov_dt_,
        //                         i_domain_begin_, j_domain_begin_,
        //                         nprimy,
        //                         one_third,
        //                         not_spectral_ );
        // }

        // Does not compute Rho !

        // need to check what is going on here compared to the 3D version

        currentsAndDensity( b_Jx, b_Jy, b_Jz, b_rho,
                            Jx_size, Jy_size, Jz_size, rho_size,
                            particles, x_dimension_bin_count_, y_dimension_bin_count_,
                            invgf, iold, delta,
                            inv_cell_volume,
                            dx_inv_, dy_inv_,
                            dx_ov_dt_, dy_ov_dt_,
                            i_domain_begin_, j_domain_begin_,
                            nprimy,
                            one_third,
                            not_spectral_,
                            cell_sorting_ );

    } else {
        // If no field diagnostics this timestep, then the projection is done directly on the total arrays
        if( is_spectral ) {
            ERROR( "Not implemented on GPU" );
            // for( int ipart = istart; ipart < iend; ipart++ ) {
            //     currentsAndDensity( Jx_, Jy_, Jz_, rho_,
            //                         particles, ipart,
            //                         invgf[ipart], &iold[ipart], &delta[ipart],
            //                         inv_cell_volume,
            //                         dx_inv_, dy_inv_,
            //                         dx_ov_dt_, dy_ov_dt_,
            //                         i_domain_begin_, j_domain_begin_,
            //                         nprimy,
            //                         one_third,
            //                         not_spectral_ );
            // }
        } else {

            Jx_                        = EMfields->Jx_->data_device();
            Jy_                        = EMfields->Jy_->data_device();
            Jz_                        = EMfields->Jz_->data_device();
            rho_                       = EMfields->rho_->data_device();

            currents( Jx_, Jy_, Jz_,
                      EMfields->Jx_->size(), EMfields->Jy_->size(), EMfields->Jz_->size(),
                      particles, x_dimension_bin_count_, y_dimension_bin_count_,
                      invgf, iold, delta,
                      inv_cell_volume,
                      dx_inv_, dy_inv_,
                      dx_ov_dt_, dy_ov_dt_,
                      i_domain_begin_, j_domain_begin_,
                      nprimy,
                      one_third,
                      not_spectral_,
                      cell_sorting_ );
        }
    }
}

void Projector2D4OrderGPU::susceptibility( ElectroMagn */*EMfields*/,
                                           Particles   &/*particles*/,
                                           double       /*species_mass*/,
                                           SmileiMPI   */*smpi*/,
                                           int          /*istart*/,
                                           int          /*iend*/,
                                           int          /*ithread*/,
                                           int          /*icell*/,
                                           int          /*ipart_ref */)
{
    ERROR( "Projector2D4OrderGPU::susceptibility(): Not implemented !" );
}

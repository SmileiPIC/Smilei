
#include "LaserEnvelope.h"

#include "Params.h"
#include "Patch.h"
#include "cField3D.h"
#include "Field3D.h"
#include "ElectroMagn.h"
#include "Profile.h"
#include "ElectroMagnFactory.h"
#include "EnvelopeBC.h"
#include "EnvelopeBC_Factory.h"
#include <complex>
#include "SimWindow.h"


using namespace std;

LaserEnvelope::LaserEnvelope( Params &params, Patch *patch ) :
    profile_( NULL ),
    cell_length( params.cell_length ),
    timestep( params.timestep )
    
{

    // Read initialization method for the laser envelope
    PyTools::extract( "box_side", box_side, "LaserEnvelope" );
    if ( (box_side != "xmin") && (box_side != "inside") ){
        ERROR("Unknown box_side - only 'inside_window' and 'from_xmin' are available. ");
    }
    if (box_side=="xmin"){
        keep_injecting_laser_envelope = true;
    }
  
    // Read envelope profile
    PyObject *profile = NULL;
    if( !PyTools::extract_pyProfile( "envelope_profile", profile, "LaserEnvelope" ) ) {
        MESSAGE( "No envelope profile set !" );
    }
    
    bool try_numpy=false;
    if( params.geometry == "3Dcartesian" ) {
        try_numpy = true; // use numpy for quicker initialisation in 3D
    }
    
    if (box_side=="inside"){
        profile_ = new Profile( profile, params.nDim_field+1, "envelope", params, try_numpy );
    } else { // box_side=="xmin"
        profile_ = new Profile( profile, params.nDim_field  , "envelope", params, try_numpy );
    }
    // params.Laser_Envelope_model = true;
    
    ostringstream name( "" );
    name << "Laser Envelope " << endl;
    
    // Read laser frequency
    PyTools::extract( "omega", omega, "LaserEnvelope" );

    // Read solver for envelope equation 
    PyTools::extract( "envelope_solver", envelope_solver, "LaserEnvelope" );

    if ( (envelope_solver != "explicit") && (envelope_solver != "explicit_reduced_dispersion") ){
        ERROR("Unknown envelope_solver - only 'explicit' and 'explicit_reduced_dispersion' are available. ");
    }
    
    WARNING("CFL: no general CFL condition is available for the envelope solvers. The maximum stable timestep may be lower than the CFL limit of the electromagnetic solver.");
    if (envelope_solver == "explicit"){
        WARNING("Envelope solver: more accurate results (albeit at a slightly higher computational cost), expecially at longer distances, require the 'explicit_reduced_dispersion' envelope solver.")
    }
    if (envelope_solver == "explicit_reduced_dispersion"){
        WARNING("CFL: The maximum stable timestep of the 'explicit_reduced_dispersion' envelope solver may be lower than the one of the 'explicit' solver.")
    }

    // Read laser ellipticity
    PyTools::extract( "polarization_phi", polarization_phi, "LaserEnvelope" );
    PyTools::extract( "ellipticity", ellipticity, "LaserEnvelope" );
    if ((ellipticity != 0.) and (ellipticity != 1.)){
        ERROR("For the moment, only ellipticity = 0 (linear polarization) or ellipticity = 1 (circular polarization) are available");
    }
    params.envelope_ellipticity = ellipticity;

    if (ellipticity == 0){ // linear polarization
        ellipticity_factor = 1.;
    } else if (ellipticity == 1.){ // circular polarization
        ellipticity_factor = 2.;
    }

    // Laser polarization angle, used for the longitudinal laser field envelope
    // and for the momentum initialization of electrons born from ionization
    params.envelope_polarization_phi = polarization_phi;

    // Coefficients of dA/dy and dA/dz in the longitudinal laser field envelope Ex
    Ex_coefficient_of_dA_dy = std::complex<double>( cos( polarization_phi ), -ellipticity*sin( polarization_phi ) );
    Ex_coefficient_of_dA_dz = std::complex<double>( sin( polarization_phi ),  ellipticity*cos( polarization_phi ) );
  
    // auxiliary quantities used in the envelope solver
    std::complex<double>     i1 = std::complex<double>( 0., 1 ); // imaginary unit
    double k0 = omega; // normalized laser wavenumber
    i1_2k0_over_2dx = i1*2.*k0/2./cell_length[0];
    i1_2k0_over_2dl = i1_2k0_over_2dx;
    one_plus_ik0dt  = 1.+i1*k0*timestep;
    one_plus_ik0dt_ov_one_plus_k0sq_dtsq = ( 1.+i1*k0*timestep )/( 1.+k0*k0*timestep*timestep );
    one_ov_2dt      = 1./2./timestep;
    dt_sq           = timestep*timestep;
    one_ov_dx_sq    = 1./cell_length[0]/cell_length[0];
    one_ov_2dx      = 1./2./cell_length[0];

    
    delta = ( 1.-pow((timestep/cell_length[0]),2)) / 3. ;
    
    EnvBoundCond = EnvelopeBC_Factory::create( params, patch );

    GradPhix_  = NULL;
    GradPhix_m = NULL;
    GradPhiy_  = NULL;
    GradPhiy_m = NULL;
    GradPhiz_  = NULL;
    GradPhiz_m = NULL;
    GradPhil_  = NULL;
    GradPhil_m = NULL;
    GradPhir_  = NULL;
    GradPhir_m = NULL;
}

// Cloning constructor
LaserEnvelope::LaserEnvelope( LaserEnvelope *envelope, Patch *patch, Params &params, unsigned int n_moved ) :
    profile_( NULL ),
    cell_length( envelope->cell_length ),
    timestep( envelope->timestep ),
    omega(envelope->omega),
    polarization_phi(envelope->polarization_phi),
    ellipticity(envelope->ellipticity),
    ellipticity_factor(envelope->ellipticity_factor),
    Ex_coefficient_of_dA_dy(envelope->Ex_coefficient_of_dA_dy),
    Ex_coefficient_of_dA_dz(envelope->Ex_coefficient_of_dA_dz),
    envelope_solver(envelope->envelope_solver),
    box_side(envelope->box_side),
    one_ov_2dt(envelope->one_ov_2dt),
    dt_sq(envelope->dt_sq),
    one_ov_dx_sq(envelope->one_ov_dx_sq),
    one_ov_2dx(envelope->one_ov_2dx),
    one_ov_dy_sq(envelope->one_ov_dy_sq),
    one_ov_2dy(envelope->one_ov_2dy),
    one_ov_dz_sq(envelope->one_ov_dz_sq),
    one_ov_2dz(envelope->one_ov_2dz),
    one_ov_dl_sq(envelope->one_ov_dl_sq),
    one_ov_2dl(envelope->one_ov_2dl),
    one_ov_dr_sq(envelope->one_ov_dr_sq),
    one_ov_2dr(envelope->one_ov_2dr),
    dr(envelope->dr),
    i1(envelope->i1),
    i1_2k0_over_2dx( envelope->i1_2k0_over_2dx ),
    i1_2k0_over_2dl( envelope->i1_2k0_over_2dl ),
    one_plus_ik0dt( envelope->one_plus_ik0dt ),
    one_plus_ik0dt_ov_one_plus_k0sq_dtsq( envelope->one_plus_ik0dt_ov_one_plus_k0sq_dtsq ),
    delta(envelope->delta),
    keep_injecting_laser_envelope(envelope->keep_injecting_laser_envelope)
{
    if( n_moved ==0 ) {
        profile_ = new Profile( envelope->profile_ );
    }
    EnvBoundCond = EnvelopeBC_Factory::create( params, patch );

    GradPhix_  = NULL;
    GradPhix_m = NULL;
    GradPhiy_  = NULL;
    GradPhiy_m = NULL;
    GradPhiz_  = NULL;
    GradPhiz_m = NULL;
    GradPhil_  = NULL;
    GradPhil_m = NULL;
    GradPhir_  = NULL;
    GradPhir_m = NULL;

}


LaserEnvelope::~LaserEnvelope()
{
    // Pb wih clones, know problem
    //if (profile_ != NULL) {
    //    delete profile_;
    //    profile_ = NULL;
    //}
    
    if( A0_ ) {
        delete A0_;
    }
    if( A_ ) {
        delete A_;
    }
    
    if( Phi_ ) {
        delete Phi_;
    }
    if( Phi_m ) {
        delete Phi_m;
    }
    
    if( GradPhix_ ) {
        delete GradPhix_;
    }
    if( GradPhix_m ) {
        delete GradPhix_m;
    }
    
    if( GradPhiy_ ) {
        delete GradPhiy_;
    }
    if( GradPhiy_m ) {
        delete GradPhiy_m;
    }
    if( GradPhiz_ ) {
        delete GradPhiz_;
    }
    if( GradPhiz_m ) {
        delete GradPhiz_m;
    }
    if( GradPhil_ ) {
        delete GradPhil_;
    }
    if( GradPhil_m ) {
        delete GradPhil_m;
    }
    if( GradPhir_ ) {
        delete GradPhir_;
    }
    if( GradPhir_m ) {
        delete GradPhir_m;
    }
    
    
    int nBC = EnvBoundCond.size();
    for( int i=0 ; i<nBC ; i++ )
        if( EnvBoundCond[i]!=NULL ) {
            delete EnvBoundCond[i];
        }
}



void LaserEnvelope::boundaryConditions( double time_dual, Patch *patch, SimWindow *simWindow, ElectroMagn *EMfields )
{
    // Compute Envelope Bcs
    if( !( simWindow && simWindow->isMoving( time_dual ) ) ) {
        if( EnvBoundCond[0]!=NULL ) {
            EnvBoundCond[0]->apply( this, EMfields, patch );
            EnvBoundCond[1]->apply( this, EMfields, patch );
        }
    }
    if( EnvBoundCond.size()>2 ) {
        if( EnvBoundCond[2]!=NULL ) {
            EnvBoundCond[2]->apply( this, EMfields, patch );
            EnvBoundCond[3]->apply( this, EMfields, patch );
        }
    }
    if( EnvBoundCond.size()>4 ) {
        if( EnvBoundCond[4]!=NULL ) {
            EnvBoundCond[4]->apply( this, EMfields, patch );
            EnvBoundCond[5]->apply( this, EMfields, patch );
        }
    }
    
} // end LaserEnvelope::boundaryConditions

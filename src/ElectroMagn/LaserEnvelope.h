
#ifndef LaserENVELOPE_H
#define LaserENVELOPE_H

#include <vector>
#include <complex>

#include "Params.h"
#include "Patch.h"

class Field;
class ElectroMagn;
class Profile;
class EnvelopeBC;
class SimWindow;

// Class for envelope
class LaserEnvelope
{
public:
    LaserEnvelope( Params &params, Patch *patch ); // Main constructor
    LaserEnvelope( LaserEnvelope *envelope, Patch *patch, Params &params, unsigned int n_moved ); // Cloning constructor
    virtual void initEnvelopeInsideTheWindow( Patch *patch, ElectroMagn *EMfields ) = 0;
    virtual void injectEnvelopeFromXmin( Patch *patch, Params &params, double time_dual ) = 0;
    virtual ~LaserEnvelope();
    virtual void updateEnvelope( Patch *patch ) = 0;
    virtual void updateEnvelopeReducedDispersion( Patch *patch ) = 0;
    virtual void computePhiEnvAEnvE( ElectroMagn *EMfields ) = 0;
    virtual void computeGradientPhi( ElectroMagn *EMfields ) = 0;
    void boundaryConditions( double time_dual, Patch *patch, SimWindow *simWindow, ElectroMagn *EMfields );
    virtual void savePhiAndGradPhi() = 0;
    virtual void centerPhiAndGradPhi() = 0;
    
    Profile *profile_;
    const std::vector<double> cell_length;
    const double timestep;

    double omega;                                         // frequency of the laser
    double polarization_phi;                              // polarization angle
    double ellipticity;                                   // 0 for linear polarization, 1 for circular polarization
    // This coefficient is used for the ponderomotive potential Phi = ellipticity_factor*|A|^2/2.
    double ellipticity_factor;                            // 1 for linear polarization, 2 for circular polarization.
    // Coefficients of dA/dy and dA/dz in the envelope of the longitudinal laser field,
    // Ex = -( Ex_coefficient_of_dA_dy*dA/dy + Ex_coefficient_of_dA_dz*dA/dz ),
    // obtained at lowest order from div A = 0, with the vector envelope A*( e_1 + i*ellipticity*e_2 ),
    // e_1 = ( cos(polarization_phi), sin(polarization_phi) ), e_2 = ( -sin(polarization_phi), cos(polarization_phi) )
    std::complex<double> Ex_coefficient_of_dA_dy;
    std::complex<double> Ex_coefficient_of_dA_dz;

    std:: string envelope_solver       = "explicit";      // default value for the solver for the envelope equation 
    
    std:: string box_side              = "inside";        // default value; accepted values: "inside", "xmin"
    bool keep_injecting_laser_envelope = false;           // true only if box_side="xmin" and window is not yet moving
    
    Field *A_;         // envelope value at timestep n
    Field *A0_;        // envelope value at timestep n-1
    
    Field *Phi_;       // ponderomotive potential Phi=|A|^2/2 value at timestep n
    Field *GradPhix_;  // x component of the gradient of Phi at timestep n
    Field *GradPhiy_;  // y component of the gradient of Phi at timestep n
    Field *GradPhiz_;  // z component of the gradient of Phi at timestep n
    Field *GradPhil_;  // l component of the gradient of Phi at timestep n
    Field *GradPhir_;  // r component of the gradient of Phi at timestep n
    
    // Correspondent time-centered quantities
    Field *Phi_m;
    Field *GradPhix_m;
    Field *GradPhiy_m;
    Field *GradPhiz_m;
    Field *GradPhil_m;
    Field *GradPhir_m;
    
    //! Vector of boundary-condition per side for the envelope field
    std::vector<EnvelopeBC *> EnvBoundCond;
    //EnvBoundCond = EnvelopeBC_Factory::create(params, patch);

    ////// auxiliary quantities for the solver, computation of gradients etc
    double one_ov_2dt,dt_sq;         // 1/(2dt), dt^2
    double one_ov_dx_sq,one_ov_2dx;  // 1/(2dx), 1/(dx^2)     // for all geometries
    double one_ov_dy_sq,one_ov_2dy;  // 1/(2dy), 1/(dy^2)     // for 2D, 3D geometries
    double one_ov_dz_sq,one_ov_2dz;  // 1/(2dz), 1/(dz^2)     // for 3D geometry
    double one_ov_dl_sq,one_ov_2dl;  // 1/(2dl), 1/(dl^2)     // for AMcylindrical geometry
    double one_ov_dr_sq,one_ov_2dr;  // 1/(2dr), 1/(dr^2), dr // for AMcylindrical geometry
    double dr;

    // imaginary unit and quantities using it
    std::complex<double> i1 = std::complex<double>( 0., 1 );
    std::complex<double> i1_2k0_over_2dx;
    std::complex<double> i1_2k0_over_2dl;
    std::complex<double> one_plus_ik0dt;
    std::complex<double> one_plus_ik0dt_ov_one_plus_k0sq_dtsq;

    // coefficient necessary for the reduced dispersion envelope solver
    double delta;
};

// Class for envelope
class LaserEnvelope1D : public LaserEnvelope
{
public:
    LaserEnvelope1D( Params &params, Patch *patchs );
    LaserEnvelope1D( LaserEnvelope *envelope, Patch *patch, Params &params, unsigned int n_moved );
    void initEnvelopeInsideTheWindow( Patch *patch, ElectroMagn *EMfields ) override final;
    void injectEnvelopeFromXmin( Patch *patch, Params &params, double time_dual ) override final;
    ~LaserEnvelope1D();
    void updateEnvelope( Patch *patch ) override final;
    void updateEnvelopeReducedDispersion( Patch *patch ) override final;
    void computePhiEnvAEnvE( ElectroMagn *EMfields ) override final;
    void computeGradientPhi( ElectroMagn *EMfields ) override final;
    void savePhiAndGradPhi() override final;
    void centerPhiAndGradPhi() override final;
};

// Class for envelope
class LaserEnvelope2D : public LaserEnvelope
{
public:
    LaserEnvelope2D( Params &params, Patch *patch );
    LaserEnvelope2D( LaserEnvelope *envelope, Patch *patch, Params &params, unsigned int n_moved );
    void initEnvelopeInsideTheWindow( Patch *patch, ElectroMagn *EMfields ) override final;
    void injectEnvelopeFromXmin( Patch *patch, Params &params, double time_dual ) override final;
    ~LaserEnvelope2D();
    void updateEnvelope( Patch *patch ) override final;
    void updateEnvelopeReducedDispersion( Patch *patch ) override final;
    void computePhiEnvAEnvE( ElectroMagn *EMfields ) override final;
    void computeGradientPhi( ElectroMagn *EMfields ) override final;
    void savePhiAndGradPhi() override final;
    void centerPhiAndGradPhi() override final;
};

// Class for envelope
class LaserEnvelope3D : public LaserEnvelope
{
public:
    LaserEnvelope3D( Params &params, Patch *patch );
    LaserEnvelope3D( LaserEnvelope *envelope, Patch *patch, Params &params, unsigned int n_moved );
    void initEnvelopeInsideTheWindow( Patch *patch, ElectroMagn *EMfields ) override final;
    void injectEnvelopeFromXmin( Patch *patch, Params &params, double time_dual ) override final;
    ~LaserEnvelope3D();
    void updateEnvelope( Patch *patch ) override final;
    void updateEnvelopeReducedDispersion( Patch *patch ) override final;
    void computePhiEnvAEnvE( ElectroMagn *EMfields ) override final;
    void computeGradientPhi( ElectroMagn *EMfields ) override final;
    void savePhiAndGradPhi() override final;
    void centerPhiAndGradPhi() override final;
};

// Class for envelope with cylindrical symmetry
class LaserEnvelopeAM : public LaserEnvelope
{
public:
    LaserEnvelopeAM( Params &params, Patch *patch );
    LaserEnvelopeAM( LaserEnvelope *envelope, Patch *patch, Params &params, unsigned int n_moved );
    void initEnvelopeInsideTheWindow( Patch *patch, ElectroMagn *EMfields ) override final;
    void injectEnvelopeFromXmin( Patch *patch, Params &params, double time_dual ) override final;
    ~LaserEnvelopeAM();
    void updateEnvelope( Patch *patch ) override final;
    void updateEnvelopeReducedDispersion( Patch *patch ) override final;
    void computePhiEnvAEnvE( ElectroMagn *EMfields ) override final;
    void computeGradientPhi( ElectroMagn *EMfields ) override final;
    void savePhiAndGradPhi() override final;
    void centerPhiAndGradPhi() override final;
};



#endif

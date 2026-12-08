#ifndef InterpolatorAM1OrderRuytenV_H
#define InterpolatorAM1OrderRuytenV_H


#include "InterpolatorAM.h"
#include "cField2D.h"
#include "Field2D.h"
#include "Pragma.h"


//  --------------------------------------------------------------------------------------------------------------------
//! Class for 2nd order interpolator for AM spectral simulations
//  --------------------------------------------------------------------------------------------------------------------
class InterpolatorAM1OrderRuytenV final : public InterpolatorAM
{

public:
    InterpolatorAM1OrderRuytenV( Params &, Patch * );
    ~InterpolatorAM1OrderRuytenV() override final {};
    
    void fieldsAndCurrents( ElectroMagn *, Particles &, SmileiMPI *, int *, int *, int, LocalFields *, double * ) override final {};
    void fieldsWrapper( ElectroMagn *EMfields, Particles &particles, SmileiMPI *smpi, int *istart, int *iend, int ithread, unsigned int scell, int ipart_ref = 0 ) override final ;
    void fieldsSelection( ElectroMagn *, Particles &, double *, int, std::vector<unsigned int> * ) override final {};
    void oneField( Field **, Particles &, int *, int *, double *, double * = NULL, double * = NULL, double * = NULL ) override final {};
    
    void fieldsAndEnvelope( ElectroMagn *, Particles &, SmileiMPI *, int *, int *, int, int = 0 ) override final {};
    void timeCenteredEnvelope( ElectroMagn *, Particles &, SmileiMPI *, int *, int *, int, int = 0 ) override final {};
    void envelopeAndSusceptibility( ElectroMagn *, Particles &, int , double *, double *, double *, double * ) override final {};
    void envelopeFieldForIonization( ElectroMagn *, Particles &, SmileiMPI *, int *, int *, int , int = 0 ) override final {};    


private:
    
    //! 1/(4*x_n + 2), x_n radius of the lower dual node of the particle cell (in units of dr), 0 in the axis cell;
    //! indexed with the patch-local dual radial index (see InterpolatorAM1OrderRuyten)
    std::vector<double> one_ov_4x_n_plus_2_;

    //! Number of modes;
    unsigned int nmodes_;
    
    
};//END class

#endif

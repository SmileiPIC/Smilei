#include "ElectroMagnBC1D_refl.h"

#include <cstdlib>

#include <iostream>
#include <string>

#include "Params.h"
#include "Patch.h"
#include "ElectroMagn.h"
#include "Field1D.h"
#include "Tools.h"

using namespace std;

// ---------------------------------------------------------------------------------------------------------------------
// Reflective boundary conditions
// The ghost cells behave as a Perfect Condutor:
//      - electric fields are put to zero in the ghost cells
//      - magnetic fields are constant in the ghost cells
// ---------------------------------------------------------------------------------------------------------------------
ElectroMagnBC1D_refl::ElectroMagnBC1D_refl( Params &params, Patch *patch, unsigned int i_boundary )
    : ElectroMagnBC1D( params, patch, i_boundary )
{

    // oversize
    oversize_ = params.oversize[0];
    
}

// ---------------------------------------------------------------------------------------------------------------------
// Apply Reflective Boundary Conditions
// ---------------------------------------------------------------------------------------------------------------------
void ElectroMagnBC1D_refl::apply( ElectroMagn *EMfields, double, Patch *patch )
{

    const Field  *B[3]{ EMfields->Bx_, EMfields->By_, EMfields->Bz_ };
    
    double *const __restrict__ By1D = EMfields->By_->data_device_ != nullptr  ? EMfields->By_->data_device_ : B[1]->data_;
    double *const __restrict__ Bz1D = EMfields->Bz_->data_device_ != nullptr  ? EMfields->Bz_->data_device_ : B[2]->data_;
    if( i_boundary_ == 0 ) {
        if( patch->isXmin() ) {
            // Application over the full-ghost cell
            // force constant magnetic fields in the ghost cells
#ifdef SMILEI_ACCELERATOR_GPU_OACC
            #pragma acc parallel deviceptr(By1D,Bz1D)
            #pragma acc loop gang worker vector
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
            #pragma omp target is_device_ptr(By1D,Bz1D)
            #pragma omp teams distribute parallel for 
#endif
            for( unsigned int i=oversize_; i>0; i-- ) {
                By1D[i-1] = By1D[i];
                Bz1D[i-1] = Bz1D[i];
            }
            
        }//if Xmin
    } else {
        if( patch->isXmax() ) {
            const unsigned int nxd   = n_d[0]; 
#ifdef SMILEI_ACCELERATOR_GPU_OACC
            #pragma acc parallel deviceptr(By1D,Bz1D)
            #pragma acc loop gang worker vector
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
            #pragma omp target is_device_ptr(By1D,Bz1D)
            #pragma omp teams distribute parallel for 
#endif
            for( unsigned int i=nxd-oversize_; i<nxd; i++ ) {
                By1D[i] = By1D[i-1];
                Bz1D[i] = Bz1D[i-1];
            }
            
        }//if Xmax
        
    }
}


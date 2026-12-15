#include "ElectroMagnAM.h"

#include <cmath>

#include <iostream>
#include <sstream>
#include <complex>
#include "dcomplex.h"
#include "Params.h"
#include "Field2D.h"
#include "cField2D.h"
#include "FieldFactory.h"

#include "Patch.h"
#include "PatchAM.h"
#include <cstring>

#include "Profile.h"

#include "ElectroMagnBC.h"
#include "LaserEnvelope.h"

using namespace std;

// ---------------------------------------------------------------------------------------------------------------------
// Constructor for ElectromagnAM
// ---------------------------------------------------------------------------------------------------------------------
ElectroMagnAM::ElectroMagnAM( Params &params, vector<Species *> &vecSpecies, Patch *patch ) :
    ElectroMagn( params, vecSpecies, patch ),
    isYmin( patch->isYmin() ),
    isYmax( patch->isYmax() )
{

    initElectroMagnAMQuantities( params, patch );

    // Charge currents currents and density for each species
    for( unsigned int imode=0; imode<nmodes; imode++ ) {
        for( unsigned int ispec=0; ispec<n_species; ispec++ ) {
            ostringstream species_mode_name( "" );
            species_mode_name << vecSpecies[ispec]->name_ << "_mode_" << imode;
            Jl_s    [imode*n_species+ispec] = new cField2D( Tools::merge( "Jl_" , species_mode_name.str() ).c_str(), dimPrim );
            Jr_s    [imode*n_species+ispec] = new cField2D( Tools::merge( "Jr_" , species_mode_name.str() ).c_str(), dimPrim );
            Jt_s    [imode*n_species+ispec] = new cField2D( Tools::merge( "Jt_" , species_mode_name.str() ).c_str(), dimPrim );
            rho_AM_s[imode*n_species+ispec] = new cField2D( Tools::merge( "Rho_", species_mode_name.str() ).c_str(), dimPrim );
            if( (imode == 0) && params.Laser_Envelope_model ){
                Env_Chi_s[ispec] = new Field2D( Tools::merge( "Env_Chi_" , species_mode_name.str() ).c_str(), dimPrim );
            }
        }
    }
}//END constructor Electromagn3D


ElectroMagnAM::ElectroMagnAM( ElectroMagnAM *emFields, Params &params, Patch *patch ) :
    ElectroMagn( emFields, params, patch ),
    isYmin( patch->isYmin() ),
    isYmax( patch->isYmax() )
{

    initElectroMagnAMQuantities( params, patch );

    // Charge currents currents and density for each species
    for( unsigned int imode=0; imode<nmodes; imode++ ) {
        for( unsigned int ispec=0; ispec<n_species; ispec++ ) {

            int ifield = imode*n_species+ispec;

            if( emFields->Jl_s[ifield] ) {
                Jl_s[ifield] = FieldFactory::createAM( dimPrim, 0, false, emFields->Jl_s[ifield]->name, params, emFields->Jl_s[ifield]->cdata_ != NULL );
            }
            if( emFields->Jr_s[ifield] ) {
                Jr_s[ifield] = FieldFactory::createAM( dimPrim, 1, false, emFields->Jr_s[ifield]->name, params, emFields->Jr_s[ifield]->cdata_ != NULL );
            }
            if( emFields->Jt_s[ifield] ) {
                Jt_s[ifield] = FieldFactory::createAM( dimPrim, 2, false, emFields->Jt_s[ifield]->name, params, emFields->Jt_s[ifield]->cdata_ != NULL );
            }
            if( emFields->rho_AM_s[ifield] ) {
                rho_AM_s[ifield] = FieldFactory::createAM( dimPrim, emFields->rho_AM_s[ifield]->name, emFields->rho_AM_s[ifield]->cdata_ != NULL );
            }
            if( (imode==0) && params.Laser_Envelope_model && emFields->Env_Chi_s[ifield] ) {
                Env_Chi_s[ifield] = FieldFactory::create2D( dimPrim, emFields->Env_Chi_s[ifield]->name, emFields->Env_Chi_s[ifield]->data_ != NULL );
            }
        }

    }


}

// ---------------------------------------------------------------------------------------------------------------------
// Initialize quantities used in ElectroMagn3D
// ---------------------------------------------------------------------------------------------------------------------
void ElectroMagnAM::initElectroMagnAMQuantities( Params &params, Patch *patch )
{

    nmodes = params.nmodes;
    use_BTIS3 = params.use_BTIS3;

    PatchAM *patchAM = static_cast<PatchAM *>( patch );
    invR = &(patchAM->invR[0]);
    invRd = &(patchAM->invRd[0]);

    // Species charge currents and density
    Jl_s.resize( n_species*nmodes );
    Jr_s.resize( n_species*nmodes );
    Jt_s.resize( n_species*nmodes );
    rho_AM_s.resize( n_species*nmodes );
    for( unsigned int ispec=0; ispec<n_species*nmodes; ispec++ ) {
        Jl_s[ispec]  = NULL;
        Jr_s[ispec]  = NULL;
        Jt_s[ispec]  = NULL;
        rho_AM_s[ispec] = NULL;
    }

    if (params.Laser_Envelope_model){
        Env_Chi_s.resize( n_species );
        for( unsigned int ispec=0; ispec<n_species; ispec++ ) {
        Env_Chi_s[ispec]  = NULL;
        }
    }

    // --------------------------------------------------
    // Calculate quantities related to the simulation box
    // --------------------------------------------------

    // spatial-step and ratios time-step by spatial-step & spatial-step by time-step (in the x-direction)
    dl       = cell_length[0];
    dt_ov_dl = timestep/dl;
    dl_ov_dt = 1.0/dt_ov_dl;

    // spatial-step and ratios time-step by spatial-step & spatial-step by time-step (in the y-direction)
    dr       = cell_length[1];
    dt_ov_dr = timestep/dr;
    dr_ov_dt = 1.0/dt_ov_dr;
    j_glob_ = patch->getCellStartingGlobalIndex( 1 );


    // ----------------------
    // Electromagnetic fields
    // ----------------------

    dimPrim.resize( nDim_field );
    dimDual.resize( nDim_field );

    // Dimension of the primal and dual grids
    for( size_t i=0 ; i<nDim_field ; i++ ) {
        // Standard scheme
        dimPrim[i] = size_[i]+1;
        dimDual[i] = size_[i]+2-(params.is_pxr);
        // + Ghost domain
        dimPrim[i] += 2*oversize[i];
        dimDual[i] += 2*oversize[i];
    }

    // Allocation of the EM fields

    El_.resize( nmodes );
    Er_.resize( nmodes );
    Et_.resize( nmodes );
    Bl_.resize( nmodes );
    Br_.resize( nmodes );
    Bt_.resize( nmodes );
    Bl_m.resize( nmodes );
    Br_m.resize( nmodes );
    Bt_m.resize( nmodes );
    if(use_BTIS3){
        Br_mBTIS3.resize( nmodes );
        Bt_mBTIS3.resize( nmodes );
    }
    
    // Total charge currents and densities
    Jl_.resize( nmodes );
    Jr_.resize( nmodes );
    Jt_.resize( nmodes );
    rho_AM_.resize( nmodes );
    rho_old_AM_.resize( nmodes );

    for( unsigned int imode=0 ; imode<nmodes ; imode++ ) {
        ostringstream mode_id( "" );
        mode_id << "_mode_" << imode;

        El_[imode]  = FieldFactory::createAM( dimPrim, 0, false, ( "El"+mode_id.str() ).c_str(), params );
        Er_[imode]  = FieldFactory::createAM( dimPrim, 1, false, ( "Er"+mode_id.str() ).c_str(), params );
        Et_[imode]  = FieldFactory::createAM( dimPrim, 2, false, ( "Et"+mode_id.str() ).c_str(), params );
        Bl_[imode]  = FieldFactory::createAM( dimPrim, 0, true, ( "Bl"+mode_id.str() ).c_str(), params );
        Br_[imode]  = FieldFactory::createAM( dimPrim, 1, true, ( "Br"+mode_id.str() ).c_str(), params );
        Bt_[imode]  = FieldFactory::createAM( dimPrim, 2, true, ( "Bt"+mode_id.str() ).c_str(), params );
        Bl_m[imode] = FieldFactory::createAM( dimPrim, 0, true, ( "Bl_m"+mode_id.str() ).c_str(), params );
        Br_m[imode] = FieldFactory::createAM( dimPrim, 1, true, ( "Br_m"+mode_id.str() ).c_str(), params );
        Bt_m[imode] = FieldFactory::createAM( dimPrim, 2, true, ( "Bt_m"+mode_id.str() ).c_str(), params );
        if(use_BTIS3){
            // BTIS fields must be centered as E in the x direction: Br as Ez, Bt as Er 
            Br_mBTIS3[imode] = FieldFactory::createAM( dimPrim, 2, false, ( "Br_mBTIS3"+mode_id.str() ).c_str(), params );
            Bt_mBTIS3[imode] = FieldFactory::createAM( dimPrim, 1, false, ( "Bt_mBTIS3"+mode_id.str() ).c_str(), params );
        }
        
        // Total charge currents and densities
        Jl_[imode]   = FieldFactory::createAM( dimPrim, 0, false, ( "Jl"+mode_id.str() ).c_str(), params );
        Jr_[imode]   = FieldFactory::createAM( dimPrim, 1, false, ( "Jr"+mode_id.str() ).c_str(), params );
        Jt_[imode]   = FieldFactory::createAM( dimPrim, 2, false, ( "Jt"+mode_id.str() ).c_str(), params );
        rho_AM_[imode]  = new cField2D( dimPrim, ( "Rho"+mode_id.str() ).c_str() );
        if(params.is_pxr == true) {
            rho_old_AM_[imode]  = new cField2D( dimPrim, ( "RhoOld"+mode_id.str() ).c_str() );
        } else {
            rho_old_AM_[imode] = NULL;
        }
    }

    // Allocation of filtered fields when Friedman filtering is required
    if( params.Friedman_filter ) {
        filter_ = new FriedmanFields();
        filter_->El_.resize( nmodes );
        filter_->Er_.resize( nmodes );
        filter_->Et_.resize( nmodes );
        for( unsigned int imode=0 ; imode<nmodes ; imode++ ) {
            filter_->El_[imode].resize( 3 );
            filter_->Er_[imode].resize( 3 );
            filter_->Et_[imode].resize( 3 );

            filter_->El_[imode][0] = new cField2D( dimPrim, 0, false, "El_f" );
            filter_->El_[imode][1] = new cField2D( dimPrim, 0, false, "El_m1" );
            filter_->El_[imode][2] = new cField2D( dimPrim, 0, false, "El_m2" );
            filter_->Er_[imode][0] = new cField2D( dimPrim, 1, false, "Er_f" );
            filter_->Er_[imode][1] = new cField2D( dimPrim, 1, false, "Er_m1" );
            filter_->Er_[imode][2] = new cField2D( dimPrim, 1, false, "Er_m2" );
            filter_->Et_[imode][0] = new cField2D( dimPrim, 2, false, "Et_f" );
            filter_->Et_[imode][1] = new cField2D( dimPrim, 2, false, "Et_m1" );
            filter_->Et_[imode][2] = new cField2D( dimPrim, 2, false, "Et_m2" );
        } // end imode
    } // end if Friedman filter

    if( params.Laser_Envelope_model ) {
        Env_A_abs_  = new Field2D( dimPrim, "Env_A_abs_mode_0" );
        Env_Chi_    = new Field2D( dimPrim, "Env_Chi_mode_0" );
        Env_E_abs_  = new Field2D( dimPrim, "Env_E_abs_mode_0" );
        Env_Ex_abs_ = new Field2D( dimPrim, "Env_Ex_abs_mode_0" );
    }

    // ----------------------------------------------------------------
    // Definition of the min and max index according to chosen oversize
    // ----------------------------------------------------------------
    index_bc_min.resize( nDim_field, 0 );
    index_bc_max.resize( nDim_field, 0 );
    for( unsigned int i=0 ; i<nDim_field ; i++ ) {
        index_bc_min[i] = oversize[i];
        index_bc_max[i] = dimDual[i]-oversize[i]-1;
    }
    /*
     MESSAGE("index_bc_min / index_bc_max / nl_p / nl_d" << index_bc_min[0]
     << " " << index_bc_max[0] << " " << nl_p<< " " << nl_d);
     */


    // Define limits of non duplicated elements
    // (by construction 1 (prim) or 2 (dual) elements shared between per MPI process)
    // istart
    for( unsigned int i=0 ; i<3 ; i++ )
        for( unsigned int isDual=0 ; isDual<2 ; isDual++ ) {
            istart[i][isDual] = 0;
        }
    for( unsigned int i=0 ; i<nDim_field ; i++ ) {
        for( unsigned int isDual=0 ; isDual<2 ; isDual++ ) {
            istart[i][isDual] = oversize[i];
            if( patch->Pcoordinates[i]!=0 ) {
                istart[i][isDual]+=1;
            }
        }
    }

    // bufsize = nelements
    for( unsigned int i=0 ; i<3 ; i++ )
        for( unsigned int isDual=0 ; isDual<2 ; isDual++ ) {
            bufsize[i][isDual] = 1;
        }

    for( unsigned int i=0 ; i<nDim_field ; i++ ) {
        for( int isDual=0 ; isDual<2 ; isDual++ ) {
            bufsize[i][isDual] = size_[i] + 1;
        }

        for( int isDual=0 ; isDual<2 ; isDual++ ) {
            bufsize[i][isDual] += isDual;
            if( params.number_of_patches[i]!=1 ) {

                if( ( !isDual ) && ( patch->Pcoordinates[i]!=0 ) ) {
                    bufsize[i][isDual]--;
                } else if( isDual ) {
                    bufsize[i][isDual]--;
                    if( ( patch->Pcoordinates[i]!=0 ) && ( patch->Pcoordinates[i]!=params.number_of_patches[i]-1 ) ) {
                        bufsize[i][isDual]--;
                    }
                }

            } // if ( params.number_of_patches[i]!=1 )
        } // for (int isDual=0 ; isDual
    } // for (unsigned int i=0 ; i<nDim_field
}


void ElectroMagnAM::finishInitialization( int nspecies, Patch * )
{
    // Fill allfields
    for( unsigned int imode=0 ; imode<nmodes ; imode++ ) {
        allFields.push_back( El_[imode] );
        allFields.push_back( Er_[imode] );
        allFields.push_back( Et_[imode] );
        allFields.push_back( Bl_[imode] );
        allFields.push_back( Br_[imode] );
        allFields.push_back( Bt_[imode] );
        allFields.push_back( Bl_m[imode] );
        allFields.push_back( Br_m[imode] );
        allFields.push_back( Bt_m[imode] );
        if(use_BTIS3){
            allFields.push_back( Br_mBTIS3[imode] );
            allFields.push_back( Bt_mBTIS3[imode] );
        }
        allFields.push_back( Jl_[imode] );
        allFields.push_back( Jr_[imode] );
        allFields.push_back( Jt_[imode] );
        allFields.push_back( rho_AM_[imode] );
        if (is_pxr){
            allFields.push_back( rho_old_AM_[imode] );
        }
        if( (imode ==0) && (Env_A_abs_ != NULL) ) {
            allFields.push_back( Env_A_abs_ );
            allFields.push_back( Env_Chi_ );
            allFields.push_back( Env_E_abs_ );
            allFields.push_back( Env_Ex_abs_ );
            allFields.push_back( static_cast<LaserEnvelopeAM *>( envelope )->A_);
            allFields.push_back( static_cast<LaserEnvelopeAM *>( envelope )->A0_);
        }
    }

    // For species-related fields
    // The order is necessary in DiagnosticProbes - DO NOT CHANGE -
    species_starts.resize( 0 );
    for( int ispec=0; ispec<nspecies; ispec++ ) {
        species_starts.push_back( allFields.size() );
        for( unsigned int imode=0; imode<nmodes; imode++ ) {
            int ifield = imode*nspecies+ispec;
            allFields.push_back( Jl_s[ifield] );
            allFields.push_back( Jr_s[ifield] );
            allFields.push_back( Jt_s[ifield] );
            allFields.push_back( rho_AM_s[ifield] );
        }
        if( Env_A_abs_ != NULL ){
            int ifield = 0*nspecies+ispec; // only mode 0
            allFields.push_back( Env_Chi_s[ifield] );
        }
    }
    species_starts.push_back( allFields.size() );

}


// ---------------------------------------------------------------------------------------------------------------------
// Destructor for ElectromagnAM
// ---------------------------------------------------------------------------------------------------------------------
ElectroMagnAM::~ElectroMagnAM()
{
    for( unsigned int imode=0 ; imode<nmodes ; imode++ ) {
        delete El_[imode];
        delete Er_[imode];
        delete Et_[imode];
        delete Bl_[imode];
        delete Br_[imode];
        delete Bt_[imode];
        delete Bl_m[imode];
        delete Br_m[imode];
        delete Bt_m[imode];
        if(use_BTIS3){
            delete Br_mBTIS3[imode];
            delete Bt_mBTIS3[imode];
        }
        if (is_pxr) {
            delete rho_old_AM_[imode];
        }

        delete Jl_[imode];
        delete Jr_[imode];
        delete Jt_[imode];
        delete rho_AM_[imode];
        for( unsigned int ispec=0; ispec<n_species; ispec++ ) {
            int ifield = imode*n_species+ispec;
            delete Jl_s[ifield];
            delete Jr_s[ifield];
            delete Jt_s[ifield];
            delete rho_AM_s[ifield];
        }

    }

}//END ElectroMagnAM


void ElectroMagnAM::restartRhoJ()
{
    for( unsigned int imode=0 ; imode<nmodes ; imode++ ) {
        Jl_[imode] ->put_to( 0. );
        Jr_[imode] ->put_to( 0. );
        Jt_[imode] ->put_to( 0. );
        rho_AM_[imode]->put_to( 0. );
    }
}

void ElectroMagnAM::restartRhoold()
{
    for( unsigned int imode=0 ; imode<nmodes ; imode++ ) {
        rho_old_AM_[imode]->put_to( 0. );
    }
    for( unsigned int ifield=0 ; ifield < n_species*nmodes ; ifield++ ) {
        rho_AM_s[ifield]->put_to( 0. );
    }
}

void ElectroMagnAM::restartRhoJs()
{
    for( unsigned int ispec=0 ; ispec < n_species*nmodes ; ispec++ ) {
        if( Jl_s [ispec] ) {
            Jl_s [ispec]->put_to( 0. );
        }
        if( Jr_s [ispec] ) {
            Jr_s [ispec]->put_to( 0. );
        }
        if( Jt_s [ispec] ) {
            Jt_s [ispec]->put_to( 0. );
        }
        if( rho_AM_s[ispec] ) {
            rho_AM_s[ispec]->put_to( 0. );
        }
    }

    for( unsigned int imode=0 ; imode<nmodes ; imode++ ) {
        Jl_[imode] ->put_to( 0. );
        Jr_[imode]->put_to( 0. );
        Jt_[imode]->put_to( 0. );
        rho_AM_[imode]->put_to( 0. );
    }
}

void ElectroMagnAM::restartRhos()
{
    for( unsigned int ispec=0 ; ispec < n_species*nmodes ; ispec++ ) {
        if( rho_AM_s[ispec] ) {
            rho_AM_s[ispec]->put_to( 0. );
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------------
// Begin of Solve Poisson methods
// ---------------------------------------------------------------------------------------------------------------------
// in VectorPatch::solvePoisson
//     - initPoisson
//     - compute_r
//     - compute_Ap
//     - compute_pAp
//     - update_pand_r
//     - update_p
//     - initE
//     - centeringE


void ElectroMagnAM::initPoisson( Patch *patch )
{



    // Min and max indices for calculation of the scalar product (for primal & dual grid)
    //     scalar products are computed accounting only on real nodes
    //     ghost cells are used only for the (non-periodic) boundaries
    // dual indexes suppressed during "patchization"
    // ----------------------------------------------------------------------------------

    index_min_p_.resize( 2, 0 );
    index_max_p_.resize( 2, 0 );

    index_min_p_[0] = oversize[0];
    index_min_p_[1] = oversize[1];
    index_max_p_[0] = dimPrim[0] - 2 - oversize[0];
    index_max_p_[1] = dimPrim[1] - 2 - oversize[1];
    if( patch->isXmin() ) {
        index_min_p_[0] = 0;
    }
    if( patch->isXmax() ) {
        index_max_p_[0] = dimPrim[0]-1;
    }

    phi_AM_ = new cField2D( dimPrim );  // scalar potential
    r_AM_   = new cField2D( dimPrim );  // residual vector
    p_AM_   = new cField2D( dimPrim );  // direction vector
    Ap_AM_  = new cField2D( dimPrim );  // A*p vector

} // initPoisson

void ElectroMagnAM::initPoisson_init_phi_r_p_Ap( unsigned int imode ){
    const unsigned int nl_p = dimPrim[0];
    const unsigned int nr_p = dimPrim[1];

    cField2D *rho   = rho_AM_[imode];
    double j_;
    double dr_sq_dl = dr*dr*dl; // Poisson's equation including the source term is multiplied by r_j*dr*dl
    for( unsigned int i=0; i<nl_p; i++ ) {
        for( unsigned int j=0; j<nr_p; j++ ) {
            j_ = (double)( j_glob_+j);
            ( *phi_AM_ )( i, j )   = 0.;
            ( *r_AM_ )( i, j )     = -(( *rho )( i, j ))*j_*dr_sq_dl;
            ( *p_AM_ )( i, j )     = ( *r_AM_ )( i, j );
        }//j
    }//i

}

void ElectroMagnAM::initPoisson_axis_r_p( unsigned int imode )
{
    if( !isYmin ) {
        return;
    }
    const unsigned int nl_p   = dimPrim[0];
    const unsigned int j_axis = oversize[1];
    cField2D *rho             = rho_AM_[imode];
    double dr_sq_dl           = dr*dr*dl;
    // Axis row: the axis cell has an effective radius dr/8 (as invR on axis in PatchAM and in the projectors,
    // i.e. a cell volume pi*(dr/2)^2*dl). This keeps the operator symmetric (needed by conjugate gradient)
    // and consistent with the Yee divergence on axis, div_perp E = 4 Er(r=dr/2)/dr.
    // Modes > 0 vanish on axis (Dirichlet condition), so their residual is kept null there.
    double axis_weight = ( imode == 0 ) ? 0.125 : 0.;
    for( unsigned int i=0; i<nl_p; i++ ) {
        ( *r_AM_ )( i, j_axis ) = -(( *rho )( i, j_axis ))*axis_weight*dr_sq_dl;
        ( *p_AM_ )( i, j_axis ) = ( *r_AM_ )( i, j_axis );
        // nodes below axis are not unknowns of the problem
        for( unsigned int j=0; j<j_axis; j++ ) {
            ( *r_AM_ )( i, j ) = 0.;
            ( *p_AM_ )( i, j ) = 0.;
        }
    }
}

void ElectroMagnAM::initPoisson_border_r_p_Ap()
{
    // Dirichlet condition phi = 0 on the borders of the domain: the nodes from the border (r = r_max, or the
    // first/last ghost node along x) outward are not unknowns, their r, p and Ap are kept null.
    // Otherwise they evolve with the iterations without being included in the scalar products, the operator seen by
    // conjugate gradient is not symmetric and the iterations depend on the patch decomposition.
    zero_Poisson_border_nodes( r_AM_ );
    zero_Poisson_border_nodes( p_AM_ );
    zero_Poisson_border_nodes( Ap_AM_ );
}

void ElectroMagnAM::zero_Poisson_border_nodes( cField *field_to_zero )
{
    cField2D *field = static_cast<cField2D *>( field_to_zero );
    const unsigned int nl_p = dimPrim[0];
    const unsigned int nr_p = dimPrim[1];
    if( isYmax ) {
        for( unsigned int i=0; i<nl_p; i++ ) {
            for( unsigned int j=index_max_p_[1]+1; j<nr_p; j++ ) {
                ( *field )( i, j ) = 0.;
            }
        }
    }
    if( isXmin ) {
        for( unsigned int j=0; j<nr_p; j++ ) {
            ( *field )( 0, j ) = 0.;
        }
    }
    if( isXmax ) {
        for( unsigned int j=0; j<nr_p; j++ ) {
            ( *field )( nl_p-1, j ) = 0.;
        }
    }
}

void ElectroMagnAM::apply_axis_parity_to_phi( unsigned int imode )
{
    // phi_m(-r) = (-1)^m phi_m(r), with phi_m = 0 on axis for m > 0: fill the nodes below axis,
    // so that the fields computed below axis satisfy the boundary conditions on axis
    // El_m(-r) = (-1)^m El_m(r), Er_m(-r) = -(-1)^m Er_m(r), Et_m(-r) = -(-1)^m Et_m(r)
    if( !isYmin ) {
        return;
    }
    const unsigned int nl_p   = dimPrim[0];
    const unsigned int j_axis = oversize[1];
    double parity_sign        = ( imode % 2 == 0 ) ? 1. : -1.;
    for( unsigned int i=0; i<nl_p; i++ ) {
        if( imode > 0 ) {
            ( *phi_AM_ )( i, j_axis ) = 0.;
        }
        for( unsigned int j=1; j<=j_axis; j++ ) {
            ( *phi_AM_ )( i, j_axis-j ) = parity_sign * ( *phi_AM_ )( i, j_axis+j );
        }
    }
}


double ElectroMagnAM::compute_r()
{
    double rnew_dot_rnew_localAM_( 0. );
    for( unsigned int i=index_min_p_[0]; i<=index_max_p_[0]; i++ ) {
        for( unsigned int j=index_min_p_[1]; j<=index_max_p_[1]; j++ ) {
            rnew_dot_rnew_localAM_ += std::abs(( *r_AM_ )( i, j ))*std::abs(( *r_AM_ )( i, j ));
        }
    }
    return rnew_dot_rnew_localAM_;
} // compute_r

void ElectroMagnAM::compute_Ap( Patch * )
{
#ifdef _TODO_AM
#endif
} // compute_pAp

void ElectroMagnAM::compute_Ap_relativistic_Poisson_AM( Patch *patch, double gamma_mean, unsigned int imode )
{
    const unsigned int nl_p = dimPrim[0];
    const unsigned int nr_p = dimPrim[1];
    // gamma_mean is the average Lorentz factor of the species whose fields will be computed
    // See for example https://doi.org/10.1016/j.nima.2016.02.043 for more details

    // relativistic Poisson's equation in finite differences is multiplied by r_j*dr*dl to condition it before conjugate gradient

    double dr_sq_ov_dl_ov_gamma_sq   = ( dr*dr )/dl/( gamma_mean*gamma_mean );
//    double dl_ov_2                   = dl/2.;
    double m_sq_dl                   = (double)(imode*imode)*dl;
    double j_;
    unsigned int j_min =max(1,isYmin*3); // prevent a segmentation fault
    unsigned int i_min =1;
    unsigned int i_max = nl_p-1;
    unsigned int j_max = nr_p-1;

    // vector product Ap = A*p
    for( unsigned int i=i_min; i<i_max; i++ ) {
        for( unsigned int j=j_min; j<j_max; j++ ) {
            j_ = (double)( j_glob_+j);
            ( *Ap_AM_ )( i, j )= j_ * dr_sq_ov_dl_ov_gamma_sq * (          ( *p_AM_ )( i-1, j   )-2.*   ( *p_AM_ )( i, j   )+         ( *p_AM_ )( i+1, j ) )
                               + dl                           * ( (j_-0.5)*( *p_AM_ )( i  , j-1 )-2.*j_*( *p_AM_ )( i, j   )+(j_+0.5)*( *p_AM_ )( i, j+1 ) )
                               - m_sq_dl/j_                  *                                          ( *p_AM_ )( i, j   );
        }//j
    }//i


    // Axis BC
    if( patch->isYmin() ) {
        unsigned int j=2;
        // Finite volume on the axis cell (radius dr/2): effective radius dr/8, flux through r = dr/2.
        // Multiplied by r_eff*dr*dl like the other rows, so the operator stays symmetric
        // (coupling 0.5*dl with row j+1, as row j+1 has with the axis) as required by conjugate gradient.
        // Modes > 0 are zero on axis (Dirichlet): p = r = 0 there, A*p is kept 0 on the axis row.
        const double axis_weight = ( imode == 0 ) ? 0.125 : 0.;
        const double axis_flux   = ( imode == 0 ) ? 0.5*dl : 0.;
        for( unsigned int i=i_min; i<i_max; i++ ) {
            ( *Ap_AM_ )( i, j )= axis_weight * dr_sq_ov_dl_ov_gamma_sq * ( ( *p_AM_ )( i-1, j )-2.*( *p_AM_ )( i, j )+( *p_AM_ )( i+1, j ) )
                               + axis_flux                             * ( ( *p_AM_ )( i, j+1 )-( *p_AM_ )( i, j ) );
        }
    }

    // Xmin BC
    if( patch->isXmin() ) { // p = phi = 0 on the left border
        for( unsigned int j=1; j<j_max; j++ ) {
            ( *Ap_AM_ )( 0, j )     = 0.;
        }
        // at corners
        ( *Ap_AM_ )( 0, 0 )          = 0.;
        ( *Ap_AM_ )( 0, nr_p-1 )     = 0.;
    }

    // Xmax BC
    if( patch->isXmax() ) { // p = phi = 0 on the right border

        for( unsigned int j=1; j<j_max; j++ ) {
            ( *Ap_AM_ )( nl_p-1, j )= 0.;
        }
        // at corners
        ( *Ap_AM_ )( nl_p-1, 0 )     = 0.;
        ( *Ap_AM_ )( nl_p-1, nr_p-1 )= 0.;
    }

    // Dirichlet border nodes are not unknowns (see initPoisson_border_r_p_Ap)
    zero_Poisson_border_nodes( Ap_AM_ );

} // compute_pAp

void ElectroMagnAM::compute_Ap_Poisson_AM( Patch *patch, unsigned int imode )
{
    const unsigned int nl_p = dimPrim[0];
    const unsigned int nr_p = dimPrim[1];
    // Poisson's equation in finite differences is multiplied by r_j*dr*dl to condition it before conjugate gradient

    double dr_sq_ov_dl   = ( dr*dr )/dl;
//    double dl_ov_2                   = dl/2.;
    double m_sq_dl       = (double)(imode*imode)*dl;
    double j_;
    unsigned int j_min =max(1,isYmin*3); // prevent a segmentation fault
    unsigned int i_min =1;
    unsigned int i_max = nl_p-1;
    unsigned int j_max = nr_p-1;

    // vector product Ap = A*p
    for( unsigned int i=i_min; i<i_max; i++ ) {
        for( unsigned int j=j_min; j<j_max; j++ ) {
            j_ = (double)( j_glob_+j);
            ( *Ap_AM_ )( i, j )= j_ * dr_sq_ov_dl             * (          ( *p_AM_ )( i-1, j   )-2.*   ( *p_AM_ )( i, j   )+         ( *p_AM_ )( i+1, j ) )
                               + dl                           * ( (j_-0.5)*( *p_AM_ )( i  , j-1 )-2.*j_*( *p_AM_ )( i, j   )+(j_+0.5)*( *p_AM_ )( i, j+1 ) )
                               - m_sq_dl/j_                  *                                          ( *p_AM_ )( i, j   );
        }//j
    }//i


    // Axis BC
    if( patch->isYmin() ) {
        unsigned int j=2;
        // same axis treatment as in compute_Ap_relativistic_Poisson_AM
        const double axis_weight = ( imode == 0 ) ? 0.125 : 0.;
        const double axis_flux   = ( imode == 0 ) ? 0.5*dl : 0.;
        for( unsigned int i=i_min; i<i_max; i++ ) {
            ( *Ap_AM_ )( i, j )= axis_weight * dr_sq_ov_dl * ( ( *p_AM_ )( i-1, j )-2.*( *p_AM_ )( i, j )+( *p_AM_ )( i+1, j ) )
                               + axis_flux                 * ( ( *p_AM_ )( i, j+1 )-( *p_AM_ )( i, j ) );
        }
    }

    // Xmin BC
    if( patch->isXmin() ) { // p = phi = 0 on the left border
        for( unsigned int j=1; j<j_max; j++ ) {
            ( *Ap_AM_ )( 0, j )     = 0.;
        }
        // at corners
        ( *Ap_AM_ )( 0, 0 )          = 0.;
        ( *Ap_AM_ )( 0, nr_p-1 )     = 0.;
    }

    // Xmax BC
    if( patch->isXmax() ) { // p = phi = 0 on the right border

        for( unsigned int j=1; j<j_max; j++ ) {
            ( *Ap_AM_ )( nl_p-1, j )= 0.;
        }
        // at corners
        ( *Ap_AM_ )( nl_p-1, 0 )     = 0.;
        ( *Ap_AM_ )( nl_p-1, nr_p-1 )= 0.;
    }

    // Dirichlet border nodes are not unknowns (see initPoisson_border_r_p_Ap)
    zero_Poisson_border_nodes( Ap_AM_ );

} // compute_pAp

std::complex<double> ElectroMagnAM::compute_pAp_AM()
{
    std::complex<double> p_dot_Ap_local = 0.0;
    for( unsigned int i=index_min_p_[0]; i<=index_max_p_[0]; i++ ) {
        for( unsigned int j=index_min_p_[1]; j<=index_max_p_[1]; j++ ) {
            p_dot_Ap_local += ( *p_AM_ )( i, j )*std::conj(( *Ap_AM_ )( i, j ));
        }
    }
    return p_dot_Ap_local;
} // compute_pAp

void ElectroMagnAM::update_pand_r_AM( double r_dot_r, std::complex<double> p_dot_Ap )
{
    const unsigned int nl_p = dimPrim[0];
    const unsigned int nr_p = dimPrim[1];
    std::complex<double> alpha_k = r_dot_r/p_dot_Ap;
    for( unsigned int i=0; i<nl_p; i++ ) {
        for( unsigned int j=0; j<nr_p; j++ ) {
            ( *phi_AM_ )( i, j ) += alpha_k * ( *p_AM_ )( i, j );
            ( *r_AM_ )( i, j )   -= alpha_k * ( *Ap_AM_ )( i, j );
        }
    }

} // update_pand_r

void ElectroMagnAM::update_p( double rnew_dot_rnew, double r_dot_r )
{
    const unsigned int nl_p = dimPrim[0];
    const unsigned int nr_p = dimPrim[1];
    double beta_k = rnew_dot_rnew/r_dot_r;
    for( unsigned int i=0; i<nl_p; i++ ) {
        for( unsigned int j=0; j<nr_p; j++ ) {
            ( *p_AM_ )( i, j ) = ( *r_AM_ )( i, j ) + beta_k * ( *p_AM_ )( i, j );
        }
    }
} // update_p



void ElectroMagnAM::initRelativisticPoissonFields(){
    // ------ Init temporary fields for relativistic field initialization

    // E fields centered as in FDTD, to be added to the already present electric fields
    El_rel_  = new cField2D( dimPrim, 0, false, "El_rel" );
    Er_rel_  = new cField2D( dimPrim, 1, false, "Er_rel" );
    Et_rel_  = new cField2D( dimPrim, 2, false, "Et_rel" );


    // B fields centered as the E fields in FDTD (Bx null)
    Bl_rel_  = new cField2D( dimPrim, 0, true,  "Bl_rel" );  // null
    Br_rel_  = new cField2D( dimPrim, 2, false,  "Br_rel" ); // centered as Et initially
    Bt_rel_  = new cField2D( dimPrim, 1, false,  "Bt_rel" ); // centered as Er initially


    // ----- B fields centered as in FDTD, to be added to the already present magnetic fields

    // B field advanced by dt/2
    Bl_rel_t_plus_halfdt_  = new cField2D( dimPrim, 0, true,  "Bl_rel_t_plus_halfdt" );
    Br_rel_t_plus_halfdt_  = new cField2D( dimPrim, 1, true,  "Br_rel_t_plus_halfdt" );
    Bt_rel_t_plus_halfdt_  = new cField2D( dimPrim, 2, true,  "Bt_rel_t_plus_halfdt" );
    // B field "advanced" by -dt/2
    Bl_rel_t_minus_halfdt_  = new cField2D( dimPrim, 0, true,  "Bl_rel_t_plus_halfdt" );
    Br_rel_t_minus_halfdt_  = new cField2D( dimPrim, 1, true,  "Br_rel_t_plus_halfdt" );
    Bt_rel_t_minus_halfdt_  = new cField2D( dimPrim, 2, true,  "Bt_rel_t_plus_halfdt" );


}

void ElectroMagnAM::initPoissonFields(){
    // ------ Init temporary fields for field initialization

    // E fields centered as in FDTD, to be added to the already present electric fields
    El_Poisson_  = new cField2D( dimPrim, 0, false, "El_Poisson" );
    Er_Poisson_  = new cField2D( dimPrim, 1, false, "Er_Poisson" );
    Et_Poisson_  = new cField2D( dimPrim, 2, false, "Et_Poisson" );

}

void ElectroMagnAM::initE_relativistic_Poisson_AM( double gamma_mean, unsigned int imode )
{
    const unsigned int nl_p = dimPrim[0];
    const unsigned int nr_p = dimPrim[1];
    const unsigned int nl_d = dimDual[0];
    const unsigned int nr_d = dimDual[1];
    // gamma_mean is the average Lorentz factor of the species whose fields will be computed
    // See for example https://doi.org/10.1016/j.nima.2016.02.043 for more details

    cField2D *ElAM  = static_cast<cField2D *>( El_rel_ );
    cField2D *ErAM  = static_cast<cField2D *>( Er_rel_ );
    cField2D *EtAM  = static_cast<cField2D *>( Et_rel_ );
    //cField2D *rhoAM = static_cast<cField2D *>( rho_AM_[imode] );

    complex<double>     i1 = std::complex<double>( 0., 1 );

    // ------------------------------------------
    // Compute the fields El, Er and Et
    // ------------------------------------------

    // phi below axis from its parity, phi_m = 0 on axis for m > 0
    apply_axis_parity_to_phi( imode );

    // El
    MESSAGE( 1, "Computing El from scalar potential, relativistic Poisson problem" );
    for( unsigned int i=1; i<nl_d-1; i++ ) {
        for( unsigned int j=1; j<nr_p; j++ ) {
            ( *ElAM )( i, j ) = ( ( *phi_AM_ )( i-1, j )-( *phi_AM_ )( i, j ) )/dl/gamma_mean/gamma_mean;
        }
    }
    MESSAGE( 1, "El: done" );
    // Er
    MESSAGE( 1, "Computing Er from scalar potential, relativistic Poisson problem" );
    for( unsigned int i=1; i<nl_p-1; i++ ) {
        for( unsigned int j=1; j<nr_d; j++ ) {
            ( *ErAM )( i, j ) = ( ( *phi_AM_ )( i, j-1 )-( *phi_AM_ )( i, j ) )/dr;
        }
    }
    MESSAGE( 1, "Er: done" );
    // Et
    MESSAGE( 1, "Computing Er from scalar potential, relativistic Poisson problem" );
    for( unsigned int i=1; i<nl_p-1; i++ ) {
        for( unsigned int j=1; j<nr_p; j++ ) {
            ( *EtAM )( i, j ) = i1*((double )imode)/(((double)( j_glob_+j ))*dr)* ( *phi_AM_ )( i, j );
        }
    }
    MESSAGE( 1, "Et: done" );


    if( isYmin ) { // Conditions on axis
        unsigned int j=2;
        if( imode==0 ) {
            for( unsigned int i=0 ; i<nl_p  ; i++ ) {
                ( *EtAM )( i, j )=0;
            }
            for( unsigned int i=0 ; i<nl_p  ; i++ ) {
                ( *ErAM )( i, j )= -( *ErAM )( i, j+1 );
            }
            // El on axis is computed from phi on axis, which is an unknown of the relativistic Poisson problem
        } else if( imode==1 ) {
            for( unsigned int i=0 ; i<nl_d  ; i++ ) {
                ( *ElAM )( i, j )= 0;
            }
            for( unsigned int i=0 ; i<nl_p  ; i++ ) {
                ( *EtAM )( i, j )= -1./3.*( 4.*i1*( *ErAM )( i, j+1 )+( *EtAM )( i, j+1 ) );
            }
            for( unsigned int i=0 ; i<nl_p ; i++ ) {
                ( *ErAM )( i, j )=2.*i1*( *EtAM )( i, j )-( *ErAM )( i, j+1 );
            }
        } else {
            for( unsigned int  i=0 ; i<nl_d; i++ ) {
                ( *ElAM )( i, j )= 0;
            }
            for( unsigned int  i=0 ; i<nl_p; i++ ) {
                ( *ErAM )( i, j )= -( *ErAM )( i, j+1 );
            }
            for( unsigned int i=0 ; i<nl_p; i++ ) {
                ( *EtAM )( i, j )= 0;
            }
        }
    }


} // initE_relativistic_Poisson_AM

void ElectroMagnAM::initE_Poisson_AM( unsigned int imode )
{
    const unsigned int nl_p = dimPrim[0];
    const unsigned int nr_p = dimPrim[1];
    const unsigned int nl_d = dimDual[0];
    const unsigned int nr_d = dimDual[1];

    cField2D *ElAM  = static_cast<cField2D *>( El_Poisson_ );
    cField2D *ErAM  = static_cast<cField2D *>( Er_Poisson_ );
    cField2D *EtAM  = static_cast<cField2D *>( Et_Poisson_ );

    complex<double>     i1 = std::complex<double>( 0., 1 );

    // ------------------------------------------
    // Compute the fields El, Er and Et
    // ------------------------------------------

    // phi below axis from its parity, phi_m = 0 on axis for m > 0
    apply_axis_parity_to_phi( imode );

    // El
    MESSAGE( 1, "Computing El from scalar potential, Poisson problem" );
    for( unsigned int i=1; i<nl_d-1; i++ ) {
        for( unsigned int j=1; j<nr_p; j++ ) {
            ( *ElAM )( i, j ) = ( ( *phi_AM_ )( i-1, j )-( *phi_AM_ )( i, j ) )/dl;
        }
    }
    MESSAGE( 1, "El: done" );
    // Er
    MESSAGE( 1, "Computing Er from scalar potential, Poisson problem" );
    for( unsigned int i=1; i<nl_p-1; i++ ) {
        for( unsigned int j=1; j<nr_d; j++ ) {
            ( *ErAM )( i, j ) = ( ( *phi_AM_ )( i, j-1 )-( *phi_AM_ )( i, j ) )/dr;
        }
    }
    MESSAGE( 1, "Er: done" );
    // Et
    MESSAGE( 1, "Computing Er from scalar potential, Poisson problem" );
    for( unsigned int i=1; i<nl_p-1; i++ ) {
        for( unsigned int j=1; j<nr_p; j++ ) {
            ( *EtAM )( i, j ) = i1*((double )imode)/(((double)( j_glob_+j ))*dr)* ( *phi_AM_ )( i, j );
        }
    }
    MESSAGE( 1, "Et: done" );


    if( isYmin ) { // Conditions on axis
        unsigned int j=2;
        if( imode==0 ) {
            for( unsigned int i=0 ; i<nl_p  ; i++ ) {
                ( *EtAM )( i, j )=0;
            }
            for( unsigned int i=0 ; i<nl_p  ; i++ ) {
                ( *ErAM )( i, j )= -( *ErAM )( i, j+1 );
            }
            // El on axis is computed from phi on axis, which is an unknown of the Poisson problem
        } else if( imode==1 ) {
            for( unsigned int i=0 ; i<nl_d  ; i++ ) {
                ( *ElAM )( i, j )= 0;
            }
            for( unsigned int i=0 ; i<nl_p  ; i++ ) {
                ( *EtAM )( i, j )= -1./3.*( 4.*i1*( *ErAM )( i, j+1 )+( *EtAM )( i, j+1 ) );
            }
            for( unsigned int i=0 ; i<nl_p ; i++ ) {
                ( *ErAM )( i, j )=2.*i1*( *EtAM )( i, j )-( *ErAM )( i, j+1 );
            }
        } else {
            for( unsigned int  i=0 ; i<nl_d; i++ ) {
                ( *ElAM )( i, j )= 0;
            }
            for( unsigned int  i=0 ; i<nl_p; i++ ) {
                ( *ErAM )( i, j )= -( *ErAM )( i, j+1 );
            }
            for( unsigned int i=0 ; i<nl_p; i++ ) {
                ( *EtAM )( i, j )= 0;
            }
        }
    }


} // initE_Poisson_AM


void ElectroMagnAM::initB_relativistic_Poisson_AM( double gamma_mean )
{
    const unsigned int nl_p = dimPrim[0];
    const unsigned int nr_p = dimPrim[1];
    // const unsigned int nl_d = dimDual[0];
    const unsigned int nr_d = dimDual[1];
    // gamma_mean is the average Lorentz factor of the species whose fields will be computed
    // See for example https://doi.org/10.1016/j.nima.2016.02.043 for more details


    cField2D *ErAM  = static_cast<cField2D *>( Er_rel_ );
    cField2D *EtAM  = static_cast<cField2D *>( Et_rel_ );

    cField2D *BlAM  = static_cast<cField2D *>( Bl_rel_ ); // Bl is zero everywhere
    cField2D *BrAM  = static_cast<cField2D *>( Br_rel_ );
    cField2D *BtAM  = static_cast<cField2D *>( Bt_rel_ );

    // ------------------------------------------
    // Compute the field Bl, Br, Bt
    // ------------------------------------------

    //The sign of gamma_mean here indicates the direction of propagation hence the sign of beta.
    double beta_mean = copysign(sqrt( 1.-1./gamma_mean/gamma_mean ), gamma_mean);
    MESSAGE( 0, "In relativistic Poisson solver, gamma_mean = " << gamma_mean );

    // Bl^(p,d) is identically zero
    MESSAGE( 1, "Computing Bl, relativistic Poisson problem" );
    for( unsigned int i=1; i<nl_p-1; i++ ) {
        for( unsigned int j=1; j<nr_d-1; j++ ) {
            ( *BlAM )( i, j ) = 0.;
        }
    }
    MESSAGE( 1, "Bl: done" );

    // Br^(d,d) from Et^(p,p)
    MESSAGE( 1, "Computing Br from scalar potential, relativistic Poisson problem" );
    for( unsigned int i=1; i<nl_p-1; i++ ) {
        for( unsigned int j=1; j<nr_p-1; j++ ) {
            ( *BrAM )( i, j ) = -beta_mean*( *EtAM )( i, j );
        }
    }
    MESSAGE( 1, "Br: done" );

    // Bt^(d,p) from Er^(p,d)
    MESSAGE( 1, "Computing Bt from scalar potential, relativistic Poisson problem" );
    for( unsigned int i=1; i<nl_p-1; i++ ) {
        for( unsigned int j=1; j<nr_d-1; j++ ) {
            ( *BtAM )( i, j ) = beta_mean*( *ErAM )( i, j );
        }
    }
    MESSAGE( 1, "Bt: done" );


    // Should we add BCs here?


} // initB_relativistic_Poisson_AM

void ElectroMagnAM::center_fields_from_relativistic_Poisson_AM()
{
    const unsigned int nl_p = dimPrim[0];
    const unsigned int nr_p = dimPrim[1];
    const unsigned int nl_d = dimDual[0];
    const unsigned int nr_d = dimDual[1];

    // B field centered in time as E field, at time t
    cField2D *BlAMrel  = static_cast<cField2D *>( Bl_rel_ );
    cField2D *BrAMrel  = static_cast<cField2D *>( Br_rel_ );
    cField2D *BtAMrel  = static_cast<cField2D *>( Bt_rel_ );

    // B field centered in time at time t+dt/2
    cField2D *BlAM  = static_cast<cField2D *>( Bl_rel_t_plus_halfdt_ );
    cField2D *BrAM  = static_cast<cField2D *>( Br_rel_t_plus_halfdt_ );
    cField2D *BtAM  = static_cast<cField2D *>( Bt_rel_t_plus_halfdt_ );
    // B field centered in time at time t-dt/2
    cField2D *BlAM0  = static_cast<cField2D *>( Bl_rel_t_minus_halfdt_ );
    cField2D *BrAM0  = static_cast<cField2D *>( Br_rel_t_minus_halfdt_ );
    cField2D *BtAM0  = static_cast<cField2D *>( Bt_rel_t_minus_halfdt_ );


    // The B_rel fields, centered as B, will be advanced by dt/2 and -dt/2
    // for proper centering in FDTD, but first they have to be centered in space
    // The advance by dt and -dt and the sum to the existing grid fields is performed in
    // ElectroMagn2D::sum_rel_fields_to_em_fields

    // Bl (p,d)   Bl_rel is identically zero and centered as Bl, no special interpolation of indices
    for( unsigned int i=0; i<nl_p; i++ ) {
        for( unsigned int j=0; j<nr_d; j++ ) {
            ( *BlAM )( i, j ) = ( *BlAMrel )( i, j );
            ( *BlAM0 )( i, j )= ( *BlAMrel )( i, j );
        }
    }

    // ---------- center the B fields
    // Br (d,p) - remember that Byrel is centered as Etrel (p,p)
    for( unsigned int i=1; i<nl_d-1; i++ ) {
        for( unsigned int j=0; j<nr_p; j++ ) {
            ( *BrAM )( i, j ) = 0.5 * ( ( *BrAMrel )( i, j ) + ( *BrAMrel )( i-1, j ) );
            ( *BrAM0 )( i, j )= 0.5 * ( ( *BrAMrel )( i, j ) + ( *BrAMrel )( i-1, j ) );
        }
    }

    // Bt (d,d) - remember that Btrel is centered as Errel (p,d)
    for( unsigned int i=1; i<nl_d-1; i++ ) {
        for( unsigned int j=0; j<nr_d; j++ ) {
            ( *BtAM )( i, j ) = 0.5 * ( ( *BtAMrel )( i, j ) + ( *BtAMrel )( i-1, j ) );
            ( *BtAM0 )( i, j )= 0.5 * ( ( *BtAMrel )( i, j ) + ( *BtAMrel )( i-1, j ) );
        }
    }

}

void ElectroMagnAM::sum_rel_fields_to_em_fields_AM( Params &params, unsigned int imode )
{
    const unsigned int nl_p = dimPrim[0];
    const unsigned int nr_p = dimPrim[1];
    const unsigned int nl_d = dimDual[0];
    const unsigned int nr_d = dimDual[1];
    cField2D *ElAMrel  = static_cast<cField2D *>( El_rel_ );
    cField2D *ErAMrel  = static_cast<cField2D *>( Er_rel_ );
    cField2D *EtAMrel  = static_cast<cField2D *>( Et_rel_ );

    // B_t_plus_halfdt
    cField2D *Bl_rel_t_plus_halfdt = static_cast<cField2D *>( Bl_rel_t_plus_halfdt_ );
    cField2D *Br_rel_t_plus_halfdt = static_cast<cField2D *>( Br_rel_t_plus_halfdt_ );
    cField2D *Bt_rel_t_plus_halfdt = static_cast<cField2D *>( Bt_rel_t_plus_halfdt_ );

    // B_t_minus_halfdt
    cField2D *Bl_rel_t_minus_halfdt = static_cast<cField2D *>( Bl_rel_t_minus_halfdt_ );
    cField2D *Br_rel_t_minus_halfdt = static_cast<cField2D *>( Br_rel_t_minus_halfdt_ );
    cField2D *Bt_rel_t_minus_halfdt = static_cast<cField2D *>( Bt_rel_t_minus_halfdt_ );

    // E and B fields already existing on the grid
    cField2D *ElAM  = static_cast<cField2D *>( El_[imode] );
    cField2D *ErAM  = static_cast<cField2D *>( Er_[imode] );
    cField2D *EtAM  = static_cast<cField2D *>( Et_[imode] );
    cField2D *BlAM  = static_cast<cField2D *>( Bl_[imode] );
    cField2D *BrAM  = static_cast<cField2D *>( Br_[imode]);
    cField2D *BtAM  = static_cast<cField2D *>( Bt_[imode] );
    cField2D *BlAM0  = static_cast<cField2D *>( Bl_m[imode] );
    cField2D *BrAM0  = static_cast<cField2D *>( Br_m[imode] );
    cField2D *BtAM0  = static_cast<cField2D *>( Bt_m[imode] );

    complex<double>     i1 = std::complex<double>( 0., 1 );
    double dt = params.timestep;
    // El (d,p)
    for( unsigned int i=0; i<nl_d; i++ ) {
        for( unsigned int j=0; j<nr_p; j++ ) {
            ( *ElAM )( i, j ) = ( *ElAM )( i, j ) + ( *ElAMrel )( i, j );
        }
    }

    // Er (p,d)
    for( unsigned int i=0; i<nl_p; i++ ) {
        for( unsigned int j=0; j<nr_d; j++ ) {
            ( *ErAM )( i, j ) = ( *ErAM )( i, j ) + ( *ErAMrel )( i, j );
        }
    }

    // Et (p,p)
    for( unsigned int i=0; i<nl_p; i++ ) {
        for( unsigned int j=0; j<nr_p; j++ ) {
            ( *EtAM )( i, j ) = ( *EtAM )( i, j ) + ( *EtAMrel )( i, j );
        }
    }



    // Since Brel is centered in time as E, it is inconsistent with FDTD,
    // where E and B are staggered in time.
    // Possible solution:
    // Use FDTD scheme to integrate Maxwell-Faraday equation forward in time by dt/2 to obtain B
    // Use FDTD scheme to integrate Maxwell-Faraday equation backwards in time by dt/2 to obtain Bm
    // Add the forward-evolved and backward-evolved fields to the grid fields



    // Magnetic field Bl^(p,d)
    for( unsigned int i=0 ; i<nl_p;  i++ ) {
        for( unsigned int j=1+isYmin*2 ; j<nr_d-1 ; j++ ) {
            // forward advance by dt/2
            ( *Bl_rel_t_plus_halfdt )( i, j ) += - dt/2./( ( j_glob_+j-0.5 )*dr ) * ( ( double )( j+j_glob_ )*( *EtAMrel )( i, j )
                                                 - ( double )( j+j_glob_-1. )*( *EtAMrel )( i, j-1 ) + i1*( double )imode*( *ErAMrel )( i, j ) );

            // backward advance by dt/2
            ( *Bl_rel_t_minus_halfdt )( i, j )-= - dt/2./( ( j_glob_+j-0.5 )*dr ) * ( ( double )( j+j_glob_ )*( *EtAMrel )( i, j )
                                                 - ( double )( j+j_glob_-1. )*( *EtAMrel )( i, j-1 ) + i1*( double )imode*( *ErAMrel )( i, j ) );
        }
    }

    // Magnetic field Br^(d,p)
    for( unsigned int i=1 ; i<nl_d-1 ; i++ ) {
        for( unsigned int j=isYmin*3 ; j<nr_p ; j++ ) {
            // forward advance by dt/2
            ( *Br_rel_t_plus_halfdt )( i, j ) += dt_ov_dl/2. * ( ( *EtAMrel )( i, j ) - ( *EtAMrel )( i-1, j ) )
                                                 +i1*dt/2.*( double )imode/( ( double )( j_glob_+j )*dr )*( *ElAMrel )( i, j ) ;
            // backward advance by dt/2
            ( *Br_rel_t_minus_halfdt )( i, j )-= dt_ov_dl/2. * ( ( *EtAMrel )( i, j ) - ( *EtAMrel )( i-1, j ) )
                                                 +i1*dt/2.*( double )imode/( ( double )( j_glob_+j )*dr )*( *ElAMrel )( i, j ) ;
        }
    }

    // Magnetic field Bt^(d,d)
    for( unsigned int i=1 ; i<nl_d-1 ; i++ ) {
        for( unsigned int j=1 + isYmin*2 ; j<nr_d-1 ; j++ ) {
            // forward advance by dt/2
            ( *Bt_rel_t_plus_halfdt )( i, j ) += dt_ov_dr/2. * ( ( *ElAMrel )( i, j ) - ( *ElAMrel )( i, j-1 ) )
                                                -dt_ov_dl/2. * ( ( *ErAMrel )( i, j ) - ( *ErAMrel )( i-1, j ) );

            // backward advance by dt/2
            ( *Bt_rel_t_minus_halfdt )( i, j )-= dt_ov_dr/2. * ( ( *ElAMrel )( i, j ) - ( *ElAMrel )( i, j-1 ) )
                                                -dt_ov_dl/2. * ( ( *ErAMrel )( i, j ) - ( *ErAMrel )( i-1, j ) );
        }
    }


    // Boundary conditions on Axis
    if( isYmin ) {
        unsigned int j=2;
        if( imode==0 ) {
            for( unsigned int i=0 ; i<nl_d ; i++ ) {
                ( *Br_rel_t_plus_halfdt )( i, j ) =0;
                ( *Br_rel_t_minus_halfdt )( i, j )=0;
            }
            for( unsigned int i=0 ; i<nl_d ; i++ ) {
                ( *Bt_rel_t_plus_halfdt )( i, j ) = -( *Bt_rel_t_plus_halfdt )( i, j+1 );
                ( *Bt_rel_t_minus_halfdt )( i, j )= -( *Bt_rel_t_minus_halfdt )( i, j+1 );
            }
            for( unsigned int i=0 ; i<nl_p ; i++ ) {
                ( *Bl_rel_t_plus_halfdt )( i, j ) = ( *Bl_rel_t_plus_halfdt )( i, j+1 );
                ( *Bl_rel_t_minus_halfdt )( i, j )= ( *Bl_rel_t_minus_halfdt )( i, j+1 );
            }
        }

        else if( imode==1 ) {
            for( unsigned int i=0 ; i<nl_p  ; i++ ) {
                ( *Bl_rel_t_plus_halfdt )( i, j ) = -( *Bl_rel_t_plus_halfdt )( i, j+1 );
                ( *Bl_rel_t_minus_halfdt )( i, j )= -( *Bl_rel_t_minus_halfdt )( i, j+1 );
            }

            for( unsigned int i=1 ; i<nl_d-1 ; i++ ) {
                ( *Br_rel_t_plus_halfdt )( i, j ) +=  i1*dt/dr/2.*( *ElAMrel )( i, j+1 )
                                              +			dt/dl/2.*( ( *EtAMrel )( i, j )-( *EtAMrel )( i-1, j ) );
                ( *Br_rel_t_minus_halfdt )( i, j )-=  i1*dt/dr/2.*( *ElAMrel )( i, j+1 )
                                              +			dt/dl/2.*( ( *EtAMrel )( i, j )-( *EtAMrel )( i-1, j ) );
            }
            for( unsigned int i=0; i<nl_d ; i++ ) {
                ( *Bt_rel_t_plus_halfdt )( i, j ) = -2.*i1*( *Br_rel_t_plus_halfdt )( i, j ) -( *Bt_rel_t_plus_halfdt )( i, j+1 );
                ( *Bt_rel_t_minus_halfdt )( i, j )= -2.*i1*( *Br_rel_t_minus_halfdt )( i, j )-( *Bt_rel_t_minus_halfdt )( i, j+1 );
            }

        } else { // modes > 1
            for( unsigned int  i=0 ; i<nl_p; i++ ) {
                ( *Bl_rel_t_plus_halfdt )( i, j ) = -( *Bl_rel_t_plus_halfdt )( i, j+1 );
                ( *Bl_rel_t_minus_halfdt )( i, j )= -( *Bl_rel_t_minus_halfdt )( i, j+1 );
            }
            for( unsigned int i=0 ; i<nl_d; i++ ) {
                ( *Br_rel_t_plus_halfdt )( i, j ) =0;
                ( *Br_rel_t_minus_halfdt )( i, j )=0;
            }
            for( unsigned int  i=0 ; i<nl_d ; i++ ) {
                ( *Bt_rel_t_plus_halfdt )( i, j ) = - ( *Bt_rel_t_plus_halfdt )( i, j+1 );
                ( *Bt_rel_t_minus_halfdt )( i, j )= - ( *Bt_rel_t_minus_halfdt )( i, j+1 );
            }
        }
    }


    // Final addition of the relativistic fields to the grid fields
    // Magnetic field Bl^(p,d)
    for( unsigned int i=0 ; i<nl_p;  i++ ) {
        for( unsigned int j=0 ; j<nr_d-1 ; j++ ) {
            // sum to the fields on grid
            ( *BlAM )( i, j )  += ( *Bl_rel_t_plus_halfdt )( i, j );
            ( *BlAM0 )( i, j ) += ( *Bl_rel_t_minus_halfdt )( i, j );
        }
    }

    // Magnetic field Br^(d,p)
    for( unsigned int i=1 ; i<nl_d-1 ; i++ ) {
        for( unsigned int j=0 ; j<nr_p ; j++ ) {
            // sum to the fields on grid
            ( *BrAM )( i, j )  += ( *Br_rel_t_plus_halfdt )( i, j );
            ( *BrAM0 )( i, j ) += ( *Br_rel_t_minus_halfdt )( i, j );
        }
    }

    // Magnetic field Bt^(d,d)
    for( unsigned int i=1 ; i<nl_d-1 ; i++ ) {
        for( unsigned int j=0 ; j<nr_d-1 ; j++ ) {
            ( *BtAM )( i, j )  += ( *Bt_rel_t_plus_halfdt )( i, j );
            ( *BtAM0 )( i, j ) += ( *Bt_rel_t_minus_halfdt )( i, j );
        }
    }

    // B-TIS3 fields: add the contribution of the relativistic fields, combining
    // B at t+dt/2 (already added to B) and B at t-dt/2 (already added to B_m) as in centerMagneticFields
    if( use_BTIS3 ) {
        cField2D *Br_BTIS3 = Br_mBTIS3[imode];
        cField2D *Bt_BTIS3 = Bt_mBTIS3[imode];
        // Br^(p,p) for B-TIS3 interpolation
        for( unsigned int i=1 ; i<nl_p-1 ; i++ ) {
            for( unsigned int j=0 ; j<nr_p ; j++ ) {
                ( *Br_BTIS3 )( i, j ) += 0.5 * ( ( *Br_rel_t_plus_halfdt )( i+1, j ) + ( *Br_rel_t_minus_halfdt )( i, j ) );
            }
        }
        // Bt^(p,d) for B-TIS3 interpolation
        for( unsigned int i=1 ; i<nl_p-1 ; i++ ) {
            for( unsigned int j=0 ; j<nr_d-1 ; j++ ) {
                ( *Bt_BTIS3 )( i, j ) += 0.5 * ( ( *Bt_rel_t_plus_halfdt )( i+1, j ) + ( *Bt_rel_t_minus_halfdt )( i, j ) );
            }
        }
    }

} // sum_rel_fields_to_em_fields

void ElectroMagnAM::sum_Poisson_fields_to_em_fields_AM( unsigned int imode )
{
    const unsigned int nl_p = dimPrim[0];
    const unsigned int nr_p = dimPrim[1];
    const unsigned int nl_d = dimDual[0];
    const unsigned int nr_d = dimDual[1];
    cField2D *ElAMPoisson  = static_cast<cField2D *>( El_Poisson_ );
    cField2D *ErAMPoisson  = static_cast<cField2D *>( Er_Poisson_ );
    cField2D *EtAMPoisson  = static_cast<cField2D *>( Et_Poisson_ );

    // E field already existing on the grid
    cField2D *ElAM  = static_cast<cField2D *>( El_[imode] );
    cField2D *ErAM  = static_cast<cField2D *>( Er_[imode] );
    cField2D *EtAM  = static_cast<cField2D *>( Et_[imode] );

    // El (d,p)
    for( unsigned int i=0; i<nl_d; i++ ) {
        for( unsigned int j=0; j<nr_p; j++ ) {
            ( *ElAM )( i, j ) = ( *ElAM )( i, j ) + ( *ElAMPoisson )( i, j );
        }
    }

    // Er (p,d)
    for( unsigned int i=0; i<nl_p; i++ ) {
        for( unsigned int j=0; j<nr_d; j++ ) {
            ( *ErAM )( i, j ) = ( *ErAM )( i, j ) + ( *ErAMPoisson )( i, j );
        }
    }

    // Et (p,p)
    for( unsigned int i=0; i<nl_p; i++ ) {
        for( unsigned int j=0; j<nr_p; j++ ) {
            ( *EtAM )( i, j ) = ( *EtAM )( i, j ) + ( *EtAMPoisson )( i, j );
        }
    }

} // sum_Poisson_fields_to_em_fields

void ElectroMagnAM::delete_phi_r_p_Ap(){
    // delete temporary fields used for relativistic initialization
    delete phi_AM_;
    delete r_AM_;
    delete p_AM_;
    delete Ap_AM_;
}

void ElectroMagnAM::delete_relativistic_fields(){
    // delete temporary fields used for relativistic initialization
    delete El_rel_;
    delete Er_rel_;
    delete Et_rel_;
    delete Bl_rel_;
    delete Br_rel_;
    delete Bt_rel_;

    delete Bl_rel_t_plus_halfdt_;
    delete Br_rel_t_plus_halfdt_;
    delete Bt_rel_t_plus_halfdt_;
    delete Bl_rel_t_minus_halfdt_;
    delete Br_rel_t_minus_halfdt_;
    delete Bt_rel_t_minus_halfdt_;
}

void ElectroMagnAM::delete_Poisson_fields(){
    // delete temporary fields used for relativistic initialization
    delete El_Poisson_;
    delete Er_Poisson_;
    delete Et_Poisson_;

}

void ElectroMagnAM::initE( Patch * )
{
#ifdef _TODO_AM
#endif

    delete phi_;
    delete r_;
    delete p_;
    delete Ap_;

} // initE


void ElectroMagnAM::centeringE( std::vector<double> E_Add )
{
    const unsigned int nl_p = dimPrim[0];
    const unsigned int nr_p = dimPrim[1];
    const unsigned int nl_d = dimDual[0];
    const unsigned int nr_d = dimDual[1];
    cField2D *El  = El_[0];
    cField2D *Er  = Er_[0];
    cField2D *Et  = Et_[0];

    // Centering electrostatic fields
    for( unsigned int i=0; i<nl_d; i++ ) {
        for( unsigned int j=0; j<nr_p; j++ ) {
            ( *El )( i, j ) += E_Add[0];
        }
    }
    for( unsigned int i=0; i<nl_p; i++ ) {
        for( unsigned int j=0; j<nr_d; j++ ) {
            ( *Er )( i, j ) += E_Add[1];
        }
    }
    for( unsigned int i=0; i<nl_p; i++ ) {
        for( unsigned int j=0; j<nr_p; j++ ) {
            ( *Et )( i, j ) += E_Add[2];
        }
    }
#ifdef _TODO_AM
#endif

} // centeringE

// ---------------------------------------------------------------------------------------------------------------------
// End of Solve Poisson methods
// ---------------------------------------------------------------------------------------------------------------------


// ---------------------------------------------------------------------------------------------------------------------
// Save the former Magnetic-Fields (used to center them)
// ---------------------------------------------------------------------------------------------------------------------
void ElectroMagnAM::saveMagneticFields( bool is_spectral )
{
    const unsigned int nl_p = dimPrim[0];
    const unsigned int nr_p = dimPrim[1];
    const unsigned int nl_d = dimDual[0];
    const unsigned int nr_d = dimDual[1];
    if( is_spectral ) {
        for( unsigned int imode=0 ; imode<nmodes ; imode++ ) {
            Bl_m[imode]->deallocateDataAndSetTo( Bl_[imode] );
            Br_m[imode]->deallocateDataAndSetTo( Br_[imode] );
            Bt_m[imode]->deallocateDataAndSetTo( Bt_[imode] );
        }
    } else {
        for( unsigned int imode=0 ; imode<nmodes ; imode++ ) {
            // Static cast of the fields
            cField2D *Bl   = Bl_[imode];
            cField2D *Br   = Br_[imode];
            cField2D *Bt   = Bt_[imode];
            cField2D *Bl_old = Bl_m[imode];
            cField2D *Br_old = Br_m[imode];
            cField2D *Bt_old = Bt_m[imode];

            // Magnetic field Bl^(p,d)
            memcpy( &( ( *Bl_old )( 0, 0 ) ), &( ( *Bl )( 0, 0 ) ), nl_p*nr_d*sizeof( complex<double> ) );

            // Magnetic field Br^(d,p)
            memcpy( &( ( *Br_old )( 0, 0 ) ), &( ( *Br )( 0, 0 ) ), nl_d*nr_p*sizeof( complex<double> ) );

            // Magnetic field Bt^(d,d)
            memcpy( &( ( *Bt_old )( 0, 0 ) ), &( ( *Bt )( 0, 0 ) ), nl_d*nr_d*sizeof( complex<double> ) );
            
            if(use_BTIS3){  // for BTIS3 interpolation
                    // Static-cast of the fields
                    cField2D *Br_oldBTIS3 = Br_mBTIS3[imode];
                    cField2D *Bt_oldBTIS3 = Bt_mBTIS3[imode];
                
                    // Magnetic field Br^(d,p) for BTIS3 interpolation
                    for( unsigned int i=0 ; i<nl_p ; i++ ) {
                        for( unsigned int j=0 ; j<nr_p ; j++ ) {
                            ( *Br_oldBTIS3 )( i, j ) = ( *Br_old )( i, j ) ;
                        }
                    }
                    // Magnetic field Bt^(d,d) for BTIS3 interpolation
                    for( unsigned int i=0 ; i<nl_p ; i++ ) {
                        for( unsigned int j=0 ; j<nr_d ; j++ ) {
                            ( *Bt_oldBTIS3 )( i, j ) = ( *Bt_old )( i, j );
                        }
                    }

            } // end if use_BTIS3
        }
    
    }

}//END saveMagneticFields


// Create a new field
Field *ElectroMagnAM::createField( string fieldname, Params& params )
{
    if( fieldname.substr( 0, 2 )=="El" ) {
        return FieldFactory::createAM( dimPrim, 0, false, fieldname, params );
    } else if( fieldname.substr( 0, 2 )=="Er" ) {
        return FieldFactory::createAM( dimPrim, 1, false, fieldname, params );
    } else if( fieldname.substr( 0, 2 )=="Et" ) {
        return FieldFactory::createAM( dimPrim, 2, false, fieldname, params );
    } else if( fieldname.substr( 0, 2 )=="Bl" ) {
        return FieldFactory::createAM( dimPrim, 0, true,  fieldname, params );
    } else if( fieldname.substr( 0, 2 )=="Br" ) {
        return FieldFactory::createAM( dimPrim, 1, true,  fieldname, params );
    } else if( fieldname.substr( 0, 2 )=="Bt" ) {
        return FieldFactory::createAM( dimPrim, 2, true,  fieldname, params );
    } else if( fieldname.substr( 0, 2 )=="Jl" ) {
        return FieldFactory::createAM( dimPrim, 0, false, fieldname, params );
    } else if( fieldname.substr( 0, 2 )=="Jr" ) {
        return FieldFactory::createAM( dimPrim, 1, false, fieldname, params );
    } else if( fieldname.substr( 0, 2 )=="Jt" ) {
        return FieldFactory::createAM( dimPrim, 2, false, fieldname, params );
    } else if( fieldname.substr( 0, 3 )=="Rho" ) {
        return new cField2D( dimPrim, fieldname );
    } else if( fieldname.substr( 0, 9 )=="Env_A_abs" ) {
        return new Field2D( dimPrim, 0, false, fieldname );
    } else if( fieldname.substr( 0, 7 )=="Env_Chi" ) {
        return new Field2D( dimPrim, 0, false, fieldname );
    } else if( fieldname.substr( 0, 9 )=="Env_E_abs" ) {
        return new Field2D( dimPrim, 0, false, fieldname );
    } else if( fieldname.substr( 0, 10 )=="Env_Ex_abs" ) {
        return new Field2D( dimPrim, 0, false, fieldname );
    }

    ERROR( "Cannot create field "<<fieldname );
    return NULL;
}


// ---------------------------------------------------------------------------------------------------------------------
// Center the Magnetic Fields (used to push the particle)
// ---------------------------------------------------------------------------------------------------------------------
void ElectroMagnAM::centerMagneticFields()
{
    const unsigned int nl_p = dimPrim[0];
    const unsigned int nr_p = dimPrim[1];
    const unsigned int nl_d = dimDual[0];
    const unsigned int nr_d = dimDual[1];
    for( unsigned int imode=0 ; imode<nmodes ; imode++ ) {

        // Static cast of the fields
        cField2D *Bl     = Bl_ [imode];
        cField2D *Br     = Br_ [imode];
        cField2D *Bt     = Bt_ [imode];
        cField2D *Bl_old = Bl_m[imode];
        cField2D *Br_old = Br_m[imode];
        cField2D *Bt_old = Bt_m[imode];

        // Magnetic field Bl^(p,d,d)
        for( unsigned int i=0 ; i<nl_p ; i++ ) {
            for( unsigned int j=0 ; j<nr_d ; j++ ) {
                ( *Bl_old )( i, j ) = ( ( *Bl )( i, j ) + ( *Bl_old )( i, j ) )*0.5;
            }
        }

        // Magnetic field Br^(d,p,d)
        for( unsigned int i=0 ; i<nl_d ; i++ ) {
            for( unsigned int j=0 ; j<nr_p ; j++ ) {
                ( *Br_old )( i, j ) = ( ( *Br )( i, j ) + ( *Br_old )( i, j ) )*0.5;
            }
        }

        // Magnetic field Bt^(d,d,p)
        for( unsigned int i=0 ; i<nl_d ; i++ ) {
            for( unsigned int j=0 ; j<nr_d ; j++ ) {
                ( *Bt_old )( i, j ) = ( ( *Bt )( i, j ) + ( *Bt_old )( i, j ) )*0.5;
            } // end for j
        } // end for i
        
        if(use_BTIS3){  // for BTIS3 interpolation
            // Static-cast of the fields
            cField2D *Br_oldBTIS3 = Br_mBTIS3[imode];
            cField2D *Bt_oldBTIS3 = Bt_mBTIS3[imode];
        
            // Magnetic field Br^(d,p) for BTIS3 interpolation
            for( unsigned int i=0 ; i<nl_p-1 ; i++ ) {
                for( unsigned int j=0 ; j<nr_p ; j++ ) {
                    ( *Br_oldBTIS3 )( i, j ) = ( ( *Br )( i+1, j ) + ( *Br_oldBTIS3 )( i, j ) )*0.5;
                }
            }
            // Magnetic field Bt^(d,d) for BTIS3 interpolation
            for( unsigned int i=0 ; i<nl_p-1 ; i++ ) {
                for( unsigned int j=0 ; j<nr_d ; j++ ) {
                    ( *Bt_oldBTIS3 )( i, j ) = ( ( *Bt )( i+1, j ) + ( *Bt_oldBTIS3 )( i, j ) )*0.5;
                }
            }
        } // end if use_BTIS3
        
    }

}//END centerMagneticFields


// ---------------------------------------------------------------------------------------------------------------------
// Apply a single pass binomial filter on currents
// ---------------------------------------------------------------------------------------------------------------------
void ElectroMagnAM::binomialCurrentFilter(unsigned int ipass, std::vector<unsigned int> passes)
{
    // Compared to the binomial filtering in Cartesian geometry, in AMcylindrical geometry
    // a special treatment is needed to ensure that the filter commutes with the discretized divergence.
    // Maxwell-Ampère: d/dt[E = rot B - filter(J)]
    // -> d/dt [div E] = - div [filtered (J)]. 
    // Without filtering d/dt(div E) = - div [J] = d/dt(rho)
    // -> d/dt(div E-rho)=0. 
    // With a linear filter, independent of time, commuting with the discretized divergence
    // (discretized as in the Maxwell-Ampère solver) we have
    // d/dt[div E-filtered(rho)].
    // If this condition is not satisfied, the field E obtained from filtered(J)
    // will behave as if there was an additional rho, that is not compatible with filtered (J).
    // The derivatives along x (and the Cartesian derivatives in the Cartesian solvers)
    // already commute with the discretized divergence, so no modification is needed.
    // In AMcylindrical geometry, a special treatment (implemented below) is needed in the filtering along R.
    // This filtering is compatible with Maxwell-solvers 
    // that change the stencils only in the Maxwell-Faraday equation
    // This filter is time-independent, so it is compatible 
    // with solvers using a time-filtering like the Friedman filter 

    const unsigned int nl_p = dimPrim[0];
    const unsigned int nr_p = dimPrim[1];
    const unsigned int nl_d = dimDual[0];
    const unsigned int nr_d = dimDual[1];
    for( unsigned int imode=0 ; imode<nmodes ; imode++ ) {

        // Static cast of the fields
        cField2D *Jl     = static_cast<cField2D *>(Jl_ [imode]);
        cField2D *Jr     = static_cast<cField2D *>(Jr_ [imode]);
        cField2D *Jt     = static_cast<cField2D *>(Jt_ [imode]);

        // applying a single pass of the binomial filter along X
        if (ipass < passes[0]){
            // on Jl^(d,p) -- external points are treated by exchange. Boundary points not concerned by exchange are treated with a lower order filter.
            for( unsigned int i=0; i<nl_d-1; i++ ) {
                for( unsigned int j=isYmin*2; j<nr_p; j++ ) {
                        ( *Jl )( i, j) = ( ( *Jl )( i, j) + ( *Jl )( i+1, j) )*0.5;
                }
            }
            for( unsigned int i=nl_d-2; i>0; i-- ) {
                for( unsigned int j=isYmin*2; j<nr_p; j++ ) {
                        ( *Jl )( i, j) = ( ( *Jl )( i, j) + ( *Jl )( i-1, j) )*0.5;
                }
            }
            // Jr
            for( unsigned int i=0; i<nl_p-1; i++ ) {
                for( unsigned int j=isYmin*3; j<nr_d; j++ ) {
                        ( *Jr )( i, j) = ( ( *Jr )( i, j) + ( *Jr )( i+1, j) )*0.5;
                }
            }
            for( unsigned int i=nl_p-2; i>0; i-- ) {
                for( unsigned int j=isYmin*3; j<nr_d; j++ ) {
                        ( *Jr )( i, j) = ( ( *Jr )( i, j) + ( *Jr )( i-1, j) )*0.5;
                }
            }
            // Jt
            for( unsigned int i=0; i<nl_p-1; i++ ) {
                for( unsigned int j=isYmin*2; j<nr_p; j++ ) {
                        ( *Jt )( i, j) = ( ( *Jt )( i, j) + ( *Jt )( i+1, j) )*0.5;
                }
            }
            for( unsigned int i=nl_p-2; i>0; i-- ) {
                for( unsigned int j=isYmin*2; j<nr_p; j++ ) {
                        ( *Jt )( i, j) = ( ( *Jt )( i, j) + ( *Jt )( i-1, j) )*0.5;
                }
            }
        }

        // applying a single pass of the binomial filter along R, in conservative form (see radialBinomialCurrentFilterPass)
        if (ipass < passes[1]){
            radialBinomialCurrentFilterPass( Jl, Jr, Jt, imode, 1. );
        }

        //cField2D *tmp   = new cField2D( dimPrim, 0, false );
        //tmp->copyFrom( Jl );
        //for( unsigned int i=1; i<nl_d-1; i++ ) {
        //    for( unsigned int j=isYmin*2+1; j<nr_p-1; j++ ) {
        //        ( *Jl )( i, j ) = ( (   ( *tmp )( i+1, j-1 )+ 2.*( *tmp )( i, j-1 )+    ( *tmp )( i-1, j-1 ))*(double)(j_glob_+j-1)
        //                          + (2.*( *tmp )( i+1, j   )+ 4.*( *tmp )( i, j   )+ 2.*( *tmp )( i-1, j   ))*(double)(j_glob_+j  )
        //                          + (   ( *tmp )( i+1, j+1 )+ 2.*( *tmp )( i, j+1 )+    ( *tmp )( i-1, j+1 ))*(double)(j_glob_+j+1)
        //                          )/16.*dr*invR[j];
        //    }
        //}
        //delete tmp;

        //tmp   = new cField2D( dimPrim, 1, false );
        //tmp->copyFrom( Jr );
        //for( unsigned int i=1; i<nl_p-1; i++ ) {
        //    for( unsigned int j=isYmin*3+1; j<nr_d-1; j++ ) {
        //        ( *Jr )( i, j ) = ( (   ( *tmp )( i+1, j-1 )+ 2.*( *tmp )( i, j-1 )+    ( *tmp )( i-1, j-1 ))*(double)(j_glob_+j-1.5)
        //                          + (2.*( *tmp )( i+1, j   )+ 4.*( *tmp )( i, j   )+ 2.*( *tmp )( i-1, j   ))*(double)(j_glob_+j-0.5)
        //                          + (   ( *tmp )( i+1, j+1 )+ 2.*( *tmp )( i, j+1 )+    ( *tmp )( i-1, j+1 ))*(double)(j_glob_+j+0.5)
        //                          )/16.*dr*invRd[j];
        //    }
        //}
        //delete tmp;

        //tmp   = new cField2D( dimPrim, 2, false );
        //tmp->copyFrom( Jt );
        //for( unsigned int i=1; i<nl_p-1; i++ ) {
        //    for( unsigned int j=isYmin*2+1; j<nr_p-1; j++ ) {
        //        ( *Jt )( i, j ) = ( (   ( *tmp )( i+1, j-1 )+ 2.*( *tmp )( i, j-1 )+    ( *tmp )( i-1, j-1 ))*(double)(j_glob_+j-1)
        //                          + (2.*( *tmp )( i+1, j   )+ 4.*( *tmp )( i, j   )+ 2.*( *tmp )( i-1, j   ))*(double)(j_glob_+j  )
        //                          + (   ( *tmp )( i+1, j+1 )+ 2.*( *tmp )( i, j+1 )+    ( *tmp )( i-1, j+1 ))*(double)(j_glob_+j+1)
        //                          )/16.*dr*invR[j];
        //    }
        //}
        //delete tmp;
    }
}

// ---------------------------------------------------------------------------------------------------------------------
// Apply a single pass of the binomial filter along R on the currents of the mode imode
// The filter is written in conservative form, as an exchange of charge between neighbouring rings,
// so that div(filtered J) = filtered div(J): charge conservation is kept, also on the axis.
// V_j = r_j dr is the volume (divided by dl dtheta) of the ring around the primal point j,
// the axis cell being the disk r < dr/2 (V = dr^2/8).
// A density-like quantity f (e.g. Jl) is filtered as
//   V_j f~_j = V_j f_j + K_{j+1/2} (f_{j+1}-f_j) - K_{j-1/2} (f_j-f_{j-1}),
// where K_{j+1/2} (interface_exchange_weight) is the weight of the exchange between the rings j and j+1
// through their interface at r_{j+1/2}.
// The term K_{j+1/2} (f_{j+1}-f_j) is added to V_j f_j and subtracted from V_{j+1} f_{j+1}:
// what ring j gains, ring j+1 loses, so the sum over j of V_j f_j does not change.
// The choice K_{j+1/2} = dr r_{j+1/2}/4 gives
//   f~_j = [ (r_{j-1/2}/r_j) f_{j-1} + 2 f_j + (r_{j+1/2}/r_j) f_{j+1} ] / 4,
// which is the binomial stencil (1,2,1)/4 far from the axis, where r_{j-1/2}/r_j and r_{j+1/2}/r_j tend to 1.
// To keep div(filtered J) = filtered div(J), the three components are filtered with the same exchanges:
// - Jl is filtered as f;
// - Jt enters r div(J) without the factor r, so Jt/V_j is filtered as f and then multiplied back by V_j;
// - Jr is filtered through the flux Phi = r Jr: Phi~_{j+1/2} = Phi_{j+1/2} + K_{j+1/2} (d_{j+1}-d_j),
//   where d_j = (Phi_{j+1/2}-Phi_{j-1/2})/V_j is the radial part of div(J) in the ring j.
// On the axis:
// - mode 0: K_{1/2} = dr^2/16, half the value given by the formula above, which would flip the sign
//   of the shortest-wavelength radial modulation next to the axis instead of damping it;
// - modes > 0: K_{1/2} = 0 (no exchange through r = dr/2), because the axis cell is not part of
//   the Gauss law of the solver for these modes.
// The exchange weights are multiplied by exchange_weight_factor: 1 for a binomial pass,
// -N for the compensation pass following N binomial passes.
// ---------------------------------------------------------------------------------------------------------------------
void ElectroMagnAM::radialBinomialCurrentFilterPass( cField2D *Jl, cField2D *Jr, cField2D *Jt, unsigned int imode, double exchange_weight_factor )
{
    const unsigned int nl_p = dimPrim[0];
    const unsigned int nr_p = dimPrim[1];
    const unsigned int nl_d = dimDual[0];
    const unsigned int nr_d = dimDual[1];

    const unsigned int j_axis = 2; // primal index of the axis on the axis patch

    double volume[nr_p], r_dual[nr_d], interface_exchange_weight[nr_d];
    for( unsigned int j=0; j<nr_p; j++ ) {
        volume[j] = std::abs( (double)( j_glob_+(int)j ) )*dr*dr;
    }
    for( unsigned int j=0; j<nr_d; j++ ) {
        r_dual[j]                    = std::abs( ( (double)( j_glob_+(int)j ) - 0.5 )*dr );
        interface_exchange_weight[j] = exchange_weight_factor*0.25*dr*r_dual[j];
    }
    if( isYmin ) {
        volume[j_axis]                      = 0.125*dr*dr;
        interface_exchange_weight[j_axis+1] = ( imode==0 ) ? exchange_weight_factor*dr*dr/16. : 0.;
    }

    // first primal point updated and first primal point used to compute a flux
    const unsigned int j_first_updated = isYmin ? ( imode==0 ? j_axis : j_axis+1 ) : 1;
    const unsigned int j_first_flux    = isYmin ? j_axis : 0;
    complex<double> flux[nr_d], divergence[nr_p];

    //Jl
    for( unsigned int i=1; i<nl_d-1; i++ ) {
        for( unsigned int j=j_first_flux; j<nr_p-1; j++ ) {
            flux[j+1] = interface_exchange_weight[j+1]*( ( *Jl )( i, j+1 ) - ( *Jl )( i, j ) );
        }
        for( unsigned int j=j_first_updated; j<nr_p-1; j++ ) {
            complex<double> flux_below = ( j > j_first_flux ) ? flux[j] : 0.;
            ( *Jl )( i, j ) += ( flux[j+1] - flux_below )/volume[j];
        }
    }

    //Jt (the axis value is not modified: zero for mode 0, not used by the solver for modes > 0)
    const unsigned int j_first_flux_Jt = isYmin ? j_axis+1 : 0;
    for( unsigned int i=1; i<nl_p-1; i++ ) {
        for( unsigned int j=j_first_flux_Jt; j<nr_p-1; j++ ) {
            flux[j+1] = interface_exchange_weight[j+1]*( ( *Jt )( i, j+1 )/volume[j+1] - ( *Jt )( i, j )/volume[j] );
        }
        for( unsigned int j=( isYmin ? j_axis+1 : 1 ); j<nr_p-1; j++ ) {
            complex<double> flux_below = ( j > j_first_flux_Jt ) ? flux[j] : 0.;
            ( *Jt )( i, j ) += flux[j+1] - flux_below;
        }
    }

    //Jr: d_j = (Phi_{j+1/2}-Phi_{j-1/2})/V_j, then Phi~_{j+1/2} = Phi_{j+1/2} + K_{j+1/2} (d_{j+1}-d_j)
    const unsigned int j_first_updated_dual = isYmin ? ( imode==0 ? j_axis+1 : j_axis+2 ) : 1;
    for( unsigned int i=1; i<nl_p-1; i++ ) {
        for( unsigned int j=j_first_flux; j<nr_p; j++ ) {
            complex<double> flux_below = ( isYmin && j==j_axis ) ? 0. : r_dual[j]*( *Jr )( i, j );
            divergence[j] = ( r_dual[j+1]*( *Jr )( i, j+1 ) - flux_below )/volume[j];
        }
        for( unsigned int j=j_first_updated_dual; j<nr_d-1; j++ ) {
            ( *Jr )( i, j ) += interface_exchange_weight[j]*( divergence[j] - divergence[j-1] )/r_dual[j];
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------------
// Apply the compensation pass after the passes of the binomial filter on currents
// ---------------------------------------------------------------------------------------------------------------------
void ElectroMagnAM::binomialCurrentFilterCompensation( std::vector<unsigned int> passes, std::vector<bool> compensation )
{
    for( unsigned int imode=0 ; imode<nmodes ; imode++ ) {
        cField2D *Jl = static_cast<cField2D *>( Jl_[imode] );
        cField2D *Jr = static_cast<cField2D *>( Jr_[imode] );
        cField2D *Jt = static_cast<cField2D *>( Jt_[imode] );

        // along X: f_i <- f_i - (N/4) ( f_{i-1} - 2 f_i + f_{i+1} ) after N binomial passes,
        // i.e. the weights (-N/4, 1+N/2, -N/4); external points are treated by exchange
        if( compensation[0] ) {
            const double compensation_weight = 0.25*passes[0];
            cField2D *currents[3] = { Jl, Jr, Jt };
            for( unsigned int icomponent=0; icomponent<3; icomponent++ ) {
                cField2D *J = currents[icomponent];
                const unsigned int nl = J->dims_[0];
                const unsigned int nr = J->dims_[1];
                // values before the compensation pass
                cField2D *J_before = new cField2D( J->dims_ );
                J_before->copyFrom( J );
                for( unsigned int i=1; i<nl-1; i++ ) {
                    for( unsigned int j=0; j<nr; j++ ) {
                        ( *J )( i, j ) = ( *J_before )( i, j ) - compensation_weight*( ( *J_before )( i-1, j ) - 2.*( *J_before )( i, j ) + ( *J_before )( i+1, j ) );
                    }
                }
                delete J_before;
            }
        }

        // along R: radial pass in conservative form, with the exchange weights multiplied by -N
        if( compensation[1] ) {
            radialBinomialCurrentFilterPass( Jl, Jr, Jt, imode, -1.*passes[1] );
        }
    }
}



// ---------------------------------------------------------------------------------------------------------------------
// Compute the total density and currents from species density and currents
// ---------------------------------------------------------------------------------------------------------------------
void ElectroMagnAM::computeTotalRhoold()
{
    const unsigned int nl_p = dimPrim[0];
    const unsigned int nr_p = dimPrim[1];
    // sum all rho_AM_s which were used as temporary buffers on rho_old_AM
    for( unsigned int imode=0 ; imode<nmodes ; imode++ ) {
        cField2D *rhoold  = rho_old_AM_[imode];
        for( unsigned int ispec=0; ispec<n_species; ispec++ ) {
            int ifield = imode*n_species+ispec;
            cField2D *rho2D_s  = rho_AM_s[ifield];
            for( unsigned int i=0 ; i<nl_p ; i++ ) {
                for( unsigned int j=0 ; j<nr_p ; j++ ) {
                    ( *rhoold )( i, j ) += ( *rho2D_s )( i, j );
                }
            }
        }
    }
    return;
}
void ElectroMagnAM::computeTotalRhoJ()
{
    const unsigned int nl_p = dimPrim[0];
    const unsigned int nr_p = dimPrim[1];
    const unsigned int nl_d = dimDual[0];
    const unsigned int nr_d = dimDual[1];
    for( unsigned int imode=0 ; imode<nmodes ; imode++ ) {

        // static cast of the total currents and densities
        cField2D *Jl     = Jl_[imode];
        cField2D *Jr     = Jr_[imode];
        cField2D *Jt     = Jt_[imode];
        cField2D *rho    = rho_AM_[imode];
        // -----------------------------------
        // Species currents and charge density
        // -----------------------------------
        for( unsigned int ispec=0; ispec<n_species; ispec++ ) {

            int ifield = imode*n_species+ispec;
            if( Jl_s[ifield] ) {
                cField2D *Jl2D_s  = Jl_s[ifield];
                for( unsigned int i=0 ; i<nl_d ; i++ ) {
                    for( unsigned int j=0 ; j<nr_p ; j++ ) {
                        ( *Jl )( i, j ) += ( *Jl2D_s )( i, j );
                    }
                }
            }
            if( Jr_s[ifield] ) {
                cField2D *Jr2D_s  = Jr_s[ifield];
                for( unsigned int i=0 ; i<nl_p ; i++ )
                    for( unsigned int j=0 ; j<nr_d ; j++ ) {
                        ( *Jr )( i, j ) += ( *Jr2D_s )( i, j );
                    }
            }
            if( Jt_s[ifield] ) {
                cField2D *Jt2D_s  = Jt_s[ifield];
                for( unsigned int i=0 ; i<nl_p ; i++ )
                    for( unsigned int j=0 ; j<nr_p ; j++ ) {
                        ( *Jt )( i, j ) += ( *Jt2D_s )( i, j );
                    }
            }
            if( rho_AM_s[ifield] ) {
                cField2D *rho2D_s  = rho_AM_s[ifield];
                for( unsigned int i=0 ; i<nl_p ; i++ )
                    for( unsigned int j=0 ; j<nr_p ; j++ ) {
                        ( *rho )( i, j ) += ( *rho2D_s )( i, j );
                    }
            }

        }//END loop on species ispec

    }//END loop on mmodes
} //END computeTotalRhoJ

// #if defined( SMILEI_ACCELERATOR_GPU )
// //! Method used to compute the total charge density and currents by summing over all species on Device
// void ElectroMagnAM::computeTotalRhoJOnDevice()
// {
//     ERROR("not implemented");
// }
// #endif

// ---------------------------------------------------------------------------------------------------------------------
// Compute the total susceptibility from species susceptibility
// ---------------------------------------------------------------------------------------------------------------------
void ElectroMagnAM::computeTotalEnvChi()
{
    const unsigned int nl_p = dimPrim[0];
    const unsigned int nr_p = dimPrim[1];
    // static cast of the total susceptibility
    Field2D *Env_Chi2Dcyl   = static_cast<Field2D *>( Env_Chi_);

    // -----------------------------------
    // Species susceptibility
    // -----------------------------------
    for( unsigned int ispec=0; ispec<n_species; ispec++ ) {
        if( Env_Chi_s[ispec] ) {
            Field2D *Env_Chi2Dcyl_s  = static_cast<Field2D *>( Env_Chi_s[ispec] );
            for( unsigned int i=0 ; i<nl_p ; i++ ) {
                for( unsigned int j=0 ; j<nr_p ; j++ ) {
                    ( *Env_Chi2Dcyl )( i, j ) += ( *Env_Chi2Dcyl_s )( i, j );
                }
            }
        }
    }//END loop on species ispec


} //END computeTotalEnvChi


// ---------------------------------------------------------------------------------------------------------------------
// Compute electromagnetic energy flows vectors on the border of the simulation box
// ---------------------------------------------------------------------------------------------------------------------
void ElectroMagnAM::computePoynting( unsigned int axis, unsigned int side )
{
    double sign = ( side == 0 ) ? 1. : -1;

    if( axis == 0 ) {

        unsigned int offset = ( side == 0 ) ? 0 : bufsize[0][Er_[0]->isDual( 0 )];

        unsigned int iEr = istart[0][Er_ [0]->isDual( 0 )] + offset;
        unsigned int iBt = istart[0][Bt_m[0]->isDual( 0 )] + offset;
        unsigned int iEt = istart[0][Et_ [0]->isDual( 0 )] + offset;
        unsigned int iBr = istart[0][Br_m[0]->isDual( 0 )] + offset;

        unsigned int jEr = istart[1][Er_ [0]->isDual( 1 )];
        unsigned int jBt = istart[1][Bt_m[0]->isDual( 1 )];
        unsigned int jEt = istart[1][Et_ [0]->isDual( 1 )];
        unsigned int jBr = istart[1][Br_m[0]->isDual( 1 )];

        poynting_inst[side][0] = 0.;
        for( unsigned int imode=0; imode<nmodes; imode++ ) {
            for( unsigned int j=0; j<bufsize[1][Et_[imode]->isDual( 1 )]; j++ ) {
                complex<double> Er__ = 0.5*( ( *Er_[imode] )( iEr, jEr+j ) + ( *Er_[imode] )( iEr, jEr+j+1 ) );
                complex<double> Bt__ = 0.25*( ( *Bt_m[imode] )( iBt, jBt+j )+( *Bt_m[imode] )( iBt+1, jBt+j )+( *Bt_m[imode] )( iBt, jBt+j+1 )+( *Bt_m[imode] )( iBt+1, jBt+j+1 ) );
                complex<double> Et__ = ( *Et_[imode] )( iEt, jEt+j );
                complex<double> Br__ = 0.5*( ( *Br_m[imode] )( iBr, jBr+j ) + ( *Br_m[imode] )( iBr+1, jBr+j ) );
                poynting_inst[side][0] += ( j_glob_ + jEt + j ) * ( Er__.real()*Bt__.real() + Er__.imag()*Bt__.imag() - Et__.real()*Br__.real() - Et__.imag()*Br__.imag() );
            }
            if( imode == 0 ) {
                poynting_inst[side][0] *= 2; // mode 0 contribution is double
            }
        }
        poynting_inst[side][0] *= M_PI * dr * dr * timestep;
        poynting[side][0] += sign * poynting_inst[side][0];

    } else if( axis == 1 ) {

        unsigned int offset = ( side == 0 ) ? 0 : bufsize[1][Et_[0]->isDual( 1 )];

        unsigned int iEt = istart[0][Et_ [0]->isDual( 0 )];
        unsigned int iBl = istart[0][Bl_m[0]->isDual( 0 )];
        unsigned int iEl = istart[0][El_ [0]->isDual( 0 )];
        unsigned int iBt = istart[0][Bt_m[0]->isDual( 0 )];

        unsigned int jEt = istart[1][Et_ [0]->isDual( 1 )] + offset;
        unsigned int jBl = istart[1][Bl_m[0]->isDual( 1 )] + offset;
        unsigned int jEl = istart[1][El_ [0]->isDual( 1 )] + offset;
        unsigned int jBt = istart[1][Bt_m[0]->isDual( 1 )] + offset;

        poynting_inst[side][1] = 0.;
        for( unsigned int imode=0; imode<nmodes; imode++ ) {
            for( unsigned int i=0; i<bufsize[0][Et_[imode]->isDual( 0 )]; i++ ) {
                complex<double> Et__ = ( *Et_[imode] )( iEt+i, jEt );
                complex<double> Bl__ = 0.5*( ( *Bl_m[imode] )( iBl+i, jBl ) + ( *Bl_m[imode] )( iBl+i, jBl+1 ) );
                complex<double> El__ = 0.5*( ( *El_[imode] )( iEl+i, jEl ) + ( *El_[imode] )( iEl+i+1, jEl ) );
                complex<double> Bt__ = 0.25*( ( *Bt_m[imode] )( iBt+i, jBt )+( *Bt_m[imode] )( iBt+i+1, jBt )+( *Bt_m[imode] )( iBt+i, jBt+1 )+( *Bt_m[imode] )( iBt+i+1, jBt+1 ) );
                poynting_inst[side][1] += Et__.real()*Bl__.real() + Et__.imag()*Bl__.imag() - El__.real()*Bt__.real() - El__.imag()*Bt__.imag();
            }
        }
        poynting_inst[side][1] *= M_PI * ( j_glob_ + jEt ) * dr * dl * timestep;
        poynting[side][1] += sign * poynting_inst[side][1];

    }
}

void ElectroMagnAM::applyExternalFields( Patch *patch )
{
#ifdef _TODO_AM
#endif
    std::vector<bool> input, copy;
    Field *field;
 
    for( int imode=0; imode<nmodes; imode++ ) {
        input = {false, false, false};
        copy = {true, true, true};
        for( vector<ExtField>::iterator extfield=extFields.begin(); extfield!=extFields.end(); extfield++ ) {
            field = NULL;
            string name = LowerCase( extfield->field );
            if( El_[imode] && name==LowerCase( El_[imode]->name ) ) {
                field = El_[imode];
            } else if( Er_[imode] && name==LowerCase( Er_[imode]->name ) ) {
                field = Er_[imode];
            } else if( Et_[imode] && name==LowerCase( Et_[imode]->name ) ) {
                field = Et_[imode];
            } else if( Bl_[imode] && name==LowerCase( Bl_[imode]->name ) ) {
                field = Bl_[imode];
                input[0] = true;
            } else if( Br_[imode] && name==LowerCase( Br_[imode]->name ) ) {
                field = Br_[imode];
                input[1] = true;
            } else if( Bt_[imode] && name==LowerCase( Bt_[imode]->name ) ) {
                field = Bt_[imode];
                input[2] = true;
            } else if( Bl_m[imode] && name==LowerCase( Bl_m[imode]->name ) ) {
                field = Bl_m[imode];
                copy[0] = false;
            } else if( Br_m[imode] && name==LowerCase( Br_m[imode]->name ) ) {
                field = Br_m[imode];
                copy[1] = false;
            } else if( Bt_m[imode] && name==LowerCase( Bt_m[imode]->name ) ) {
                field = Bt_m[imode];
                copy[2] = false;
            } else {
                if( imode == 0 && static_cast<LaserEnvelopeAM *>( envelope )){
                    if( name==LowerCase(static_cast<LaserEnvelopeAM *>( envelope )->A_->name ) ) {
                        field = static_cast<LaserEnvelopeAM *>( envelope )->A_ ;
                    } else if( name==LowerCase(static_cast<LaserEnvelopeAM *>( envelope )->A0_->name ) ) {
                        field = static_cast<LaserEnvelopeAM *>( envelope )->A0_ ;
                    }
                }
            }

            if( field ) {
                applyExternalField( field, extfield->profile, patch );
            };
        }
        // These should be additions and not copies. In case B is given but not B_m, B is assumed constant over time and B_m=B.
        if (input[0] && copy[0]) Bl_m[imode]->copyFrom( Bl_[imode] );
        if (input[1] && copy[1]) Br_m[imode]->copyFrom( Br_[imode] );
        if (input[2] && copy[2]) Bt_m[imode]->copyFrom( Bt_[imode] );
    }
    // ElectroMagnAM *emAM = static_cast<ElectroMagnAM *>( patch->EMfields );
    //emAM->compute_B_m_fromEB();
}

//Computes B_m (at t = n) from E (at t= n) and B (at t = n+1/2) using the standard Maxwell-Faraday Stencil and boundary conditions
void ElectroMagnAM::compute_B_m_fromEB()
{
    const unsigned int nl_p = dimPrim[0];
    const unsigned int nl_d = dimDual[0];
    // const unsigned int nr_p = dimPrim[1];
    const unsigned int nr_d = dimDual[1];

    for( unsigned int imode=0 ; imode<nmodes ; imode++ ) {
        for( unsigned int i=0 ; i<nl_p;  i++ ) {
            #pragma omp simd
            for( unsigned int j=1+isYmin*2 ; j<nr_d-1 ; j++ ) {
                (*Bl_m[imode])( i, j ) = 0.5 * ( 2.*(*Bl_[imode])( i, j ) + dt_ov_dr/( j_glob_+j-0.5) * ( ( double )( j+j_glob_ )*(*Et_[imode])( i, j ) - ( double )( j+j_glob_-1. )* (*Et_[imode])( i, j-1 ) + Icpx*( double )imode*(*Er_[imode])( i, j ) ) );
            }
        }

        // On axis conditions
        if( isYmin ) {
            unsigned int j=2;
            if( imode==0 ) {
                for( unsigned int i=0 ; i<nl_d ; i++ ) {
                    ( *Br_m[imode] )( i, j )=0;
                    ( *Br_m[imode] )( i, 1 )=-( *Br_m[imode] )( i, 3 );
                }
                for( unsigned int i=0 ; i<nl_d ; i++ ) {
                    //( *Bt )( i, j+1 )= ( *Bt )( i, j+2 )/9.;
                    ( *Bt_m[imode] )( i, j )= -( *Bt_m[imode] )( i, j+1 );
                }
                for( unsigned int i=0 ; i<nl_p ; i++ ) {
                    ( *Bl_m[imode] )( i, j )= ( *Bl_m[imode] )( i, j+1 );
                }
            }
            
            else if( imode==1 ) {
                for( unsigned int i=0 ; i<nl_p  ; i++ ) {
                    ( *Bl_m[imode] )( i, j )= -( *Bl_m[imode] )( i, j+1 );
                }
                
                //for( unsigned int i=1 ; i<nl_d-1 ; i++ ) {
                //    ( *Br )( i, j )+=  Icpx*dt_ov_dr*( *El )( i, j+1 )
                //                       +			dt_ov_dl*( ( *Et )( i, j )-( *Et )( i-1, j ) );
                //    ( *Br )( i, 1 )=( *Br )( i, 3 );
                //}
                //for( unsigned int i=0; i<nl_d ; i++ ) {
                //    ( *Bt )( i, j )= -2.*Icpx*( *Br )( i, j )-( *Bt )( i, j+1 );
                //}
                
            } else { // modes > 1
                for( unsigned int  i=0 ; i<nl_p; i++ ) {
                    ( *Bl_m[imode] )( i, j )= -( *Bl_m[imode] )( i, j+1 );
                }
                //for( unsigned int i=0 ; i<nl_d; i++ ) {
                //    ( *Br )( i, j )= 0;
                //    ( *Br )( i, 1 )=-( *Br )( i, 3 );
                //}
                //for( unsigned int  i=0 ; i<nl_d ; i++ ) {
                //    ( *Bt )( i, j )= - ( *Bt )( i, j+1 );
                //}
            }
        }

    }

}

void ElectroMagnAM::applyExternalField( Field *my_field,  Profile *profile, Patch *patch )
{
     cField2D *field2D=static_cast<cField2D *>( my_field );

     vector<double> pos( 2 );
     pos[0]      = patch->getDomainLocalMin(0) + dl*( (field2D->isDual( 0 )?-0.5:0.) - oversize[0]);
     double pos1 = patch->getDomainLocalMin(1) + dr*( (field2D->isDual( 1 )?-0.5:0.) - oversize[1])+is_pxr*dr/2.;
     int N0 = ( int )field2D->dims()[0];
     int N1 = ( int )field2D->dims()[1];

     vector<Field *> xr( 2 );
     vector<unsigned int> n_space_to_create( 2 );
     n_space_to_create[0] = N0;
     n_space_to_create[1] = N1;

     for( unsigned int idim=0 ; idim<2 ; idim++ ) {
         xr[idim] = new Field2D( n_space_to_create );
     }

     for( int i=0 ; i<N0 ; i++ ) {
         pos[1] = pos1;
         for( int j=0 ; j<N1 ; j++ ) {
             for( unsigned int idim=0 ; idim<2 ; idim++ ) {
                 ( *xr[idim] )( i, j ) = pos[idim];
             }
             pos[1] += dr;
         }
         pos[0] += dl;
     }

     profile->complexValuesAt( xr, *field2D, 1 );

     for( unsigned int idim=0 ; idim<2 ; idim++ ) {
         delete xr[idim];
     }

     //for( auto &embc: emBoundCond ) {
     //    if( embc ) {
     //        embc->save_fields( my_field, patch );
     //    }
     //}

}

void ElectroMagnAM::applyPrescribedField( Field *my_field,  Profile *profile, Patch *patch, double time )
{
    cField2D *field2D=static_cast<cField2D *>( my_field );

    vector<double> pos( 2 );
    pos[0]      = dl*( ( double )( patch->getCellStartingGlobalIndex( 0 ) )+( field2D->isDual( 0 )?-0.5:0. ) );
    double pos1 = dr*( ( double )( patch->getCellStartingGlobalIndex( 1 ) )+( field2D->isDual( 1 )?-0.5:0. ) );
    int N0 = ( int )field2D->dims()[0];
    int N1 = ( int )field2D->dims()[1];

    vector<Field *> xr( 2 );
    vector<unsigned int> n_space_to_create( 2 );
    n_space_to_create[0] = N0;
    n_space_to_create[1] = N1;

    for( unsigned int idim=0 ; idim<2 ; idim++ ) {
        xr[idim] = new Field2D( n_space_to_create );
    }

    for( int i=0 ; i<N0 ; i++ ) {
        pos[1] = pos1;
        for( int j=0 ; j<N1 ; j++ ) {
            for( unsigned int idim=0 ; idim<2 ; idim++ ) {
                ( *xr[idim] )( i, j ) = pos[idim];
            }
            pos[1] += dr;
        }
        pos[0] += dl;
    }

    profile->complexValuesAt( xr, *field2D, 3, time );

    for( unsigned int idim=0 ; idim<2 ; idim++ ) {
        delete xr[idim];
    }

    //for( auto &embc: emBoundCond ) {
    //    if( embc ) {
    //        embc->save_fields( my_field, patch );
    //    }
    //}
}


void ElectroMagnAM::initAntennas( Patch *patch, Params& params )
{

    // Filling the space profiles of antennas
    for( unsigned int i=0; i<antennas.size(); i++ ) {
        if( antennas[i].fieldName == "Jl" ) {
            antennas[i].field = FieldFactory::createAM( dimPrim, 0, false, "Jl", params );
        } else if( antennas[i].fieldName == "Jr" ) {
            antennas[i].field = FieldFactory::createAM( dimPrim, 1, false, "Jr", params );
        } else if( antennas[i].fieldName == "Jt" ) {
            antennas[i].field = FieldFactory::createAM( dimPrim, 2, false, "Jt", params );
        } else {
            ERROR( "Antenna cannot be applied to field "<<antennas[i].fieldName );
        }

        if( ! antennas[i].spacetime && antennas[i].field ) {
            applyExternalField( antennas[i].field, antennas[i].space_profile, patch );
        }
    }

}

void ElectroMagnAM::copyInLocalAMDensities(int ispec, int ibin,
                          std::complex<double> *b_Jl, std::complex<double> *b_Jr,
                          std::complex<double> *b_Jt, std::complex<double> *b_rhoAM,
                          std::vector<unsigned int> b_dim, bool diag_flag)
{
    cField2D *JlAM,*JrAM,*JtAM,*rhoAM;

    unsigned int n_species = Jl_s.size() / nmodes;

    //cout << "In";
    int iloc;

    // Introduced to avoid indirection in data access b_rho[i*b_dim[1]+j]
    int b_dim0 = b_dim[0];
    int b_dim1 = b_dim[1];

    for ( unsigned int imode = 0; imode < nmodes ; imode++){

        unsigned int ifield = imode*n_species+ispec;
        // assign the J and Js

        if ( (Jl_s [ispec] != NULL) & diag_flag){
            JlAM  = Jl_s[ifield] ;
        } else {
            JlAM  = Jl_[imode] ;
        }

        if ( (Jr_s [ispec] != NULL) & diag_flag){
            JrAM  = Jr_s[ifield] ;
        } else {
            JrAM  = Jr_[imode] ;
        }

        if ( (Jt_s [ispec] != NULL) & diag_flag){
            JtAM  = Jt_s[ifield] ;
        } else {
            JtAM  = Jt_[imode] ;
        }

        if ( (rho_AM_s [ispec] != NULL) & diag_flag){
            rhoAM  = rho_AM_s[ifield] ;
        } else {
            rhoAM  = rho_AM_[imode] ;
        }


        // copy the densities from the bin buffers to the global/species densities
        int mode_shift_JlJtRho = imode*b_dim0*b_dim1       ; // for Jl, Jt, rho
        int mode_shift_Jr      = imode*b_dim0*(b_dim1+1)   ; // for Jr

        // Jl (d,p)
        for (int i = 0; i < b_dim0 ; i++) {
    	      iloc = ibin + i ;
            for (int j = 0; j < b_dim1 ; j++) {
                (*JlAM) (iloc,j) += b_Jl [ mode_shift_JlJtRho + i*b_dim1+j];   //  primal along y
            }
        }

        // Jr (p,d)
        for (int i = 0; i < b_dim0 ; i++) {
    	      iloc = ibin + i ;
            for (int j = 0; j < (b_dim1+1) ; j++) {
                //JrAM->data_[ iloc*(*(Jr_).dims_[1])+j ] += b_Jr [ mode_shift_Jr + i*(b_dim1+1)+j];
                JrAM->cdata_[ iloc*(b_dim1+1)+j ] += b_Jr [ mode_shift_Jr + i*(b_dim1+1)+j];
                //(*Jy2D)(iloc,j) +=  b_Jy [i*(b_dim1+1)+j];   //  dual along y
            }
        }

        // Jt (p,p) and rho (p,p)
        for (int i = 0; i < b_dim0 ; i++) {
    	      iloc = ibin + i ;
            for (int j = 0; j < b_dim1 ; j++) {
                (*JtAM) (iloc,j) +=  b_Jt [ mode_shift_JlJtRho + i*b_dim1+j];   //  primal along y
                if (diag_flag){
    	              (*rhoAM)(iloc,j) +=  b_rhoAM[ mode_shift_JlJtRho + i*b_dim1+j];   // primal along y
                }
            }
        }

    }

} // end ElectroMagnAM::copyInLocalAMDensities

void ElectroMagnAM::copyInLocalSusceptibility(int ispec, int ibin,
                          double *b_ChiAM,
                          std::vector<unsigned int> b_dim, bool diag_flag)
{
    Field2D *ChiAM;

    //cout << "In";
    int iloc;
    // Introduced to avoid indirection in data access b_rho[i*b_dim[1]+j]
    int b_dim0 = b_dim[0];
    int b_dim1 = b_dim[1];

    unsigned int imode = 0;
    if ( (Env_Chi_s [ispec] != NULL) & diag_flag){
        ChiAM  = static_cast<Field2D *>(Env_Chi_s[ispec]) ;
    } else {
        ChiAM  = static_cast<Field2D *>(Env_Chi_);
    }

    // copy the densities from the bin buffers to the global/species densities
    int mode_shift_Chi = imode*b_dim0*b_dim1 ; // for Chi

    // Env_Chi (p,p)
    for (int i = 0; i < b_dim0 ; i++) {
        iloc = ibin + i ;
        for (int j = 0; j < b_dim1 ; j++) {
    	      (*ChiAM)(iloc,j) +=  b_ChiAM[ mode_shift_Chi + i*b_dim1+j];   // primal along y
        }
    }

} // end ElectroMagnAM::copyInLocalSusceptibility

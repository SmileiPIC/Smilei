#ifndef CFIELD_H
#define CFIELD_H

#include <cmath>
#include <complex>
#include <vector>

#include "Field.h"
#include "Params.h"
#include "SmileiMPI.h"

class Patch;

//! class cField used to defined an array of Complex
class cField : public Field
{

public:
    //! Constructor for cField: no input argument
    cField() : Field()
    {
        cdata_ = NULL;
        cdata_device_ = nullptr;
    };
    //! Constructor for cField: with the vector dimension as input argument
    cField( std::vector<unsigned int> dims ) : Field( dims )
    {
        cdata_ = NULL;
        cdata_device_ = nullptr;
    };
    //! Constructor, isPrimal define if mainDim is Primal or Dual
    cField( std::vector<unsigned int> dims, unsigned int mainDim, bool isPrimal ) : Field( dims, mainDim, isPrimal )
    {
        cdata_ = NULL;
        cdata_device_ = nullptr;
    };
    //! Constructor for cField: with the vector dimension and filename for the dump as input argument
    cField( std::vector<unsigned int> dims, std::string name_in ) : Field( dims, name_in )
    {
        cdata_ = NULL;
        cdata_device_ = nullptr;
    };
    //! Constructor, isPrimal define if mainDim is Primal or Dual and a name
    cField( std::vector<unsigned int> dims, unsigned int mainDim, bool isPrimal, std::string name_in ) : Field( dims, mainDim, isPrimal, name_in )
    {
        cdata_ = NULL;
        cdata_device_ = nullptr;
    };
    
    //! Destructor for cField
    virtual ~cField()
    {
    };
    
    //! Method used to allocate a cField
    virtual void allocateDims() override = 0;
    virtual void deallocateDataAndSetTo( Field* f ) override = 0;
    //! a cField can also be initialized win two unsigned int
//    void allocateDims(unsigned int dims1,unsigned int dims2,unsigned int dims3);
//    //! allocate dimensions for field3D isPrimal define if mainDim is Primal or Dual
//    void allocateDims(unsigned int mainDim, bool isPrimal );

    virtual void allocateDims( std::vector<unsigned int> dims ) override = 0;
    virtual void allocateDims( std::vector<unsigned int> dims, unsigned int mainDim, bool isPrimal ) override = 0;
    
    virtual void shift_x( unsigned int delta ) override = 0;
    
    virtual double norm2( unsigned int istart[3][2], unsigned int bufsize[3][2] ) override = 0;

    //! Compute the norm2OnDevice of the field
#if defined(SMILEI_ACCELERATOR_GPU)
    virtual double norm2OnDevice( unsigned int istart[3][2], unsigned int bufsize[3][2] ) = 0;
#endif

    std::complex<double> * __attribute__((always_inline)) data_device()
    {
        return cdata_device_;
    }


    inline std::complex<double> &operator()( unsigned int i )
    {
        DEBUGEXEC( if( i>=number_of_points_ ) ERROR( name << " Out of limits "<< i << " < " <<dims_[0] ) );
        DEBUGEXEC( if( !std::isfinite( real( cdata_[i] )+imag( cdata_[i] ) ) ) ERROR( name << " Not finite "<< i << " = " << cdata_[i] ) );
        return cdata_[i];
    };

    //! 2D reference access to the linearized array (with check in DEBUG mode)
    inline std::complex<double> &operator()( unsigned int i, unsigned int j )
    {
        int unsigned idx = i*dims_[1]+j;
        DEBUGEXEC( if( idx>=number_of_points_ ) ERROR( "Out of limits & "<< i << " " << j ) );
        DEBUGEXEC( if( !std::isfinite( real( cdata_[idx] )+imag( cdata_[idx] ) ) ) ERROR( "Not finite "<< i << " " << j << " = " << cdata_[idx] ) );
        return cdata_[idx];
    };
    //! 2D access to the linearized array (with check in DEBUG mode)
    inline std::complex<double> operator()( unsigned int i, unsigned int j ) const
    {
        unsigned int idx = i*dims_[1]+j;
        DEBUGEXEC( if( idx>=number_of_points_ ) ERROR( "Out of limits "<< i << " " << j ) );
        DEBUGEXEC( if( !std::isfinite( real( cdata_[idx] )+imag( cdata_[idx] ) ) ) ERROR( "Not finite "<< i << " " << j << " = " << cdata_[idx] ) );
        return cdata_[idx];
    };
    
    void put( Field *outField, Params &params, Patch *thisPatch, Patch *outPatch ) override = 0;
    void add( Field *outField, Params &params, Patch *thisPatch, Patch *outPatch ) override = 0;
    void get( Field  *inField, Params &params, Patch   *inPatch, Patch *thisPatch ) override = 0;
    
    std::complex<double> *cdata_;
    std::complex<double> *cdata_device_;

    void copyFrom( Field *from_field ) override
    {
        DEBUGEXEC( if( number_of_points_!=from_field->number_of_points_ ) ERROR( "Field size do not match "<< name << " " << from_field->name ) );
        cField *from_cfield = dynamic_cast<cField*>(from_field);
        DEBUGEXEC( if( from_cfield == NULL ) ERROR( "Cannot copy real field "<< from_field->name << " to complex field " << name ) );

        for( unsigned int i=0; i< number_of_points_; i++ ) {
            ( *this )( i )=( *from_cfield )( i );
        }
    }

    void create_sub_fields  ( int iDim, int iNeighbor, int ghost_size ) override = 0;
    void extract_fields_exch( int iDim, int iNeighbor, int ghost_size ) override = 0;
    void inject_fields_exch ( int iDim, int iNeighbor, int ghost_size ) override = 0;
    void extract_fields_sum ( int iDim, int iNeighbor, int ghost_size ) override = 0;
    void inject_fields_sum  ( int iDim, int iNeighbor, int ghost_size ) override = 0;

protected:
};

#endif

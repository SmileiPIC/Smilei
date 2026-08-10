#ifndef FIELD_H
#define FIELD_H

#include <cmath>

#include <vector>
#include <cstdlib>
#include <string>
#include <iostream>
#include <fstream>

#include "Tools.h"
#include "AsyncMPIbuffers.h"

class Params;
class SmileiMPI;
class Patch;

//! Structure containing the fields at a given position (e.g. at a Particle position)
struct LocalFields {
    //! value of the field component along the x-direction
    double x;
    //! value of the field component along the y-direction
    double y;
    //! value of the field component along the z-direction
    double z;

};

//! Class Field: generic class allowing to define vectors
class Field
{
public:
    AsyncMPIbuffers MPIbuff;

    //! name of the field
    std::string name;

    //! Constructor for Field: with no input argument
    Field()
    {
        data_ = NULL;
        data_device_ = NULL;
        number_of_points_ = 0;
    };

    //! Constructor for Field: with the Field dimensions as input argument
    Field( std::vector<unsigned int> )
    {
        data_ = NULL;
        data_device_ = NULL;
    };
    //! Constructor, isPrimal define if mainDim is Primal or Dual
    Field( std::vector<unsigned int>, unsigned int, bool )
    {
        data_ = NULL;
        data_device_ = NULL;
    };

    //! Constructor for Field: with the Field dimensions and dump file name as input argument
    Field( std::vector<unsigned int>, std::string name_in ) : name( name_in )
    {
        data_ = NULL;
        data_device_ = NULL;
    };

    //! Constructor for Field: isPrimal define if mainDim is Primal or Dual
    Field( std::vector<unsigned int>, unsigned int, bool, std::string name_in ) : name( name_in )
    {
        data_ = NULL;
        data_device_ = NULL;
    };

    //! Destructor for Field
    virtual ~Field()
    {
    };

    //! Virtual method used to allocate Field
    virtual void allocateDims() = 0;
    virtual void allocateDims( std::vector<unsigned int> dims ) = 0;

    //! Virtual method used to allocate Field, isPrimal define if mainDim is Primal or Dual
    virtual void allocateDims( unsigned int mainDim, bool isPrimal ) = 0;
    virtual void allocateDims( std::vector<unsigned int> dims, unsigned int mainDim, bool isPrimal ) = 0;

    //! Virtual method to deallocate Field
    virtual void deallocateDataAndSetTo( Field* f ) = 0;

    //! Virtual method to shift field in space
    virtual void shift_x( unsigned int delta ) = 0;

    //! vector containing the dimensions of the Field
    std::vector<unsigned int> dims_;

    //! keep track ofwich direction of the Field is dual
    std::vector<unsigned int> isDual_;

    //! Return 0 if direction i is primal, 1 if dual
    inline unsigned int __attribute__((always_inline)) isDual( unsigned int i )
    {
        if( i<dims_.size() ) {
            return isDual_[i];
        } else {
            return 0;
        }
    }

    //! returns the dimension of the Field
    inline std::vector<unsigned int> __attribute__((always_inline)) dims()
    {
        return dims_;
    }
    //! All arrays may be viewed as a 1D array
    //! Linearized diags
    unsigned int number_of_points_;
    //! pointer to the linearized array on the host
    double *data_;
    //! pointer to the linearized array on the device
    double *data_device_;

    //! Return the size of the linearized array
    inline unsigned int __attribute__((always_inline)) size() {
        return number_of_points_;
    }

    //! Return the pointer to the raw data
    inline double * __attribute__((always_inline)) data()
    {
        return data_;
    }
    //! Return the pointer to the raw data on device
    double * __attribute__((always_inline)) data_device()
    {
        return data_device_;
    }

    //! reference access to the linearized array (with check in DEBUG mode)
    inline double & __attribute__((always_inline)) operator()( unsigned int i )
    {
        DEBUGEXEC( if( i>=number_of_points_ ) ERROR( name << " Out of limits "<< i << " < " << number_of_points_ ) );
        DEBUGEXEC( if( !std::isfinite( data_[i] ) ) ERROR( name << " Not finite "<< i << " = " << data_[i] ) );
        return data_[i];
    };
    //! access to the linearized array (with check in DEBUG mode)
    inline double __attribute__((always_inline)) operator()( unsigned int i ) const
    {
        DEBUGEXEC( if( i>=number_of_points_ ) ERROR( name << " Out of limits "<< i ) );
        DEBUGEXEC( if( !std::isfinite( data_[i] ) ) ERROR( name << " Not finite "<< i << " = " << data_[i] ) );
        return data_[i];
    };
    //! method used to put all entry of a field at a given value val
    virtual void put_to( double val );

    //! method used to put all entry of a field at a given value val
    inline void __attribute__((always_inline)) multiply( double val )
    {
        if( data_ )
            for( unsigned int i=0; i<number_of_points_; i++ ) {
                data_[i] *= val;
            }
    }


    //! 2D reference access to the linearized array (with check in DEBUG mode)
    inline double & __attribute__((always_inline)) operator()( unsigned int i, unsigned int j )
    {
        int unsigned idx = i*dims_[1]+j;
        DEBUGEXEC( if( idx>=number_of_points_ ) ERROR( "Out of limits & "<< i << " " << j ) );
        DEBUGEXEC( if( !std::isfinite( data_[idx] ) ) ERROR( "Not finite "<< i << " " << j << " = " << data_[idx] ) );
        return data_[idx];
    };
    //! 2D access to the linearized array (with check in DEBUG mode)
    inline double __attribute__((always_inline)) operator()( unsigned int i, unsigned int j ) const
    {
        unsigned int idx = i*dims_[1]+j;
        DEBUGEXEC( if( idx>=number_of_points_ ) ERROR( "Out of limits "<< i << " " << j ) );
        DEBUGEXEC( if( !std::isfinite( data_[idx] ) ) ERROR( "Not finite "<< i << " " << j << " = " << data_[idx] ) );
        return data_[idx];
    };

    //! 3D reference access to the linearized array (with check in DEBUG mode)
    inline double __attribute__((always_inline)) &operator()( unsigned int i, unsigned int j, unsigned k )
    {
        unsigned int idx = i*dims_[1]*dims_[2]+j*dims_[2]+k;
        DEBUGEXEC( if( idx>=number_of_points_ ) ERROR( "Out of limits & "<< i << " " << j ) );
        DEBUGEXEC( if( !std::isfinite( data_[idx] ) ) ERROR( "Not finite "<< i << " " << j << " = " << data_[idx] ) );
        return data_[idx];
    };
    //! 3D access to the linearized array (with check in DEBUG mode)
    inline double __attribute__((always_inline)) operator()( unsigned int i, unsigned int j, unsigned k ) const
    {
        unsigned int idx = i*dims_[1]*dims_[2]+j*dims_[2]+k;
        DEBUGEXEC( if( idx>=number_of_points_ ) ERROR( "Out of limits "<< i << " " << j ) );
        DEBUGEXEC( if( !std::isfinite( data_[idx] ) ) ERROR( "Not finite "<< i << " " << j << " = " << data_[idx] ) );
        return data_[idx];
    };

    //! Compute the norm2 of the field
    virtual double norm2( unsigned int istart[3][2], unsigned int bufsize[3][2] ) = 0;


#if defined(SMILEI_ACCELERATOR_GPU)
    //! Compute the norm2OnDevice of the field
    virtual double norm2OnDevice( unsigned int istart[3][2], unsigned int bufsize[3][2] ) = 0;
#endif

    //! Compute the sum of the field
    double sum( unsigned int istart[3][2], unsigned int bufsize[3][2] )
    {
        double sum( 0. );

        int idxlocalstart[3];
        int idxlocalend[3];
        int globalsize[3];
        for( int i=0 ; i<3 ; i++ ) {
            if( i < ( int ) isDual_.size() ) {
                idxlocalstart[i] = istart[i][isDual_[i]];
                idxlocalend[i]   = istart[i][isDual_[i]]+bufsize[i][isDual_[i]];
                globalsize[i]    = dims_[i];
            } else {

                idxlocalstart[i] = 0;
                idxlocalend[i]   = 1;
                globalsize[i]    = 1;
            }
        }
        for( int i=idxlocalstart[0] ; i<idxlocalend[0] ; i++ ) {
            for( int j=idxlocalstart[1] ; j<idxlocalend[1] ; j++ ) {
                for( int k=idxlocalstart[2] ; k<idxlocalend[2] ; k++ ) {
                    unsigned int ii = k+ ( j + i*globalsize[1] ) *globalsize[2];
                    sum += data_[ii];
                }
            }
        }

        return sum;
    }

    inline long double __attribute__((always_inline)) norm()
    {
        long double sum( 0. );
        for( unsigned int i=0; i<number_of_points_; i++ ) {
            sum+= data_[i]*data_[i];
        }
        return sum;
    }

#if defined( SMILEI_ACCELERATOR_GPU )

    inline double __attribute__((always_inline)) normOnDevice()
    {
        double sum = 0.;
        //const double *const __restrict__ field = data();
        const double *const __restrict__ field = data_device_;

#if defined( SMILEI_ACCELERATOR_GPU_OMP )
    #pragma omp target teams distribute parallel for \
		    is_device_ptr( field ) \ 
		    reduction(+:sum) 
            //map(tofrom: sum)  map(to: number_of_points_)
#elif defined( SMILEI_ACCELERATOR_GPU_OACC )
    #pragma acc parallel deviceptr( field ) //present(field) //deviceptr( field )
    #pragma acc loop gang worker vector reduction(+:sum)
#endif

        for( unsigned int i=0; i<number_of_points_; i++ ) {
            sum+= field[i]*field[i];
        }
        return sum;
    }
#endif

    virtual void copyFrom( Field *from_field )
    {
        DEBUGEXEC( if( number_of_points_!=from_field->number_of_points_ ) ERROR( "Field size do not match "<< name << " " << from_field->name ) );
        for( unsigned int i=0; i< number_of_points_; i++ ) {
            ( *this )( i )=( *from_field )( i );
        }
    }

    virtual Field* clone() = 0;

    virtual void put( Field *outField, Params &params, Patch *thisPatch, Patch  *outPatch ) = 0;
    virtual void add( Field *outField, Params &params, Patch *thisPatch, Patch  *outPatch ) = 0;
    virtual void get( Field  *inField, Params &params, Patch   *inPatch, Patch *thisPatch ) = 0;

    std::vector<Field*> sendFields_;
    std::vector<Field*> recvFields_;
    virtual void create_sub_fields  ( int iDim, int iNeighbor, int ghost_size ) = 0;
    virtual void extract_fields_exch( int iDim, int iNeighbor, int ghost_size ) = 0;
    virtual void inject_fields_exch ( int iDim, int iNeighbor, int ghost_size ) = 0;
    virtual void extract_fields_sum ( int iDim, int iNeighbor, int ghost_size ) = 0;
    virtual void inject_fields_sum  ( int iDim, int iNeighbor, int ghost_size ) = 0;

#if defined(SMILEI_ACCELERATOR_GPU)

    //! copy the field from Host to Device
    void copyFromHostToDevice();

    //! copy from Device to Host
    void copyFromDeviceToHost();

    //! copy from Device to Host
    void allocateAndCopyFromHostToDevice();

    //! Allocate only on device (without copy ore init)
    void allocateOnDevice();

    //! Return if the grid is mapped on device
    bool isOnDevice();

    //! Delete memory on device
    void deleteOnDevice();

#endif

protected:

private:

};

#endif

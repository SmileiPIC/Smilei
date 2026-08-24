#include "Field3D.h"

#include <cstring>
#include <iostream>
#include <vector>

#ifdef SMILEI_ACCELERATOR_GPU_OACC
#include <openacc.h>
#endif

#include "Params.h"
#include "Patch.h"
#include "SmileiMPI.h"
#include "Tools.h"
#include "gpu.h"

using namespace std;



// ---------------------------------------------------------------------------------------------------------------------
// Creators for Field3D
// ---------------------------------------------------------------------------------------------------------------------

// with no input argument
Field3D::Field3D() : Field()
{
    sendFields_.resize(6,NULL);
    recvFields_.resize(6,NULL);
}

// with the dimensions as input argument
Field3D::Field3D( vector<unsigned int> dims ) : Field( dims )
{
    allocateDims( dims );
    sendFields_.resize(6,NULL);
    recvFields_.resize(6,NULL);
}

// with the dimensions and output (dump) file name as input argument
Field3D::Field3D( vector<unsigned int> dims, string name_in ) : Field( dims, name_in )
{
    allocateDims( dims );
    sendFields_.resize(6,NULL);
    recvFields_.resize(6,NULL);
}

// with the dimensions as input argument
Field3D::Field3D( vector<unsigned int> dims, unsigned int mainDim, bool isPrimal ) : Field( dims, mainDim, isPrimal )
{
    allocateDims( dims, mainDim, isPrimal );
    sendFields_.resize(6,NULL);
    recvFields_.resize(6,NULL);
}

// with the dimensions and output (dump) file name as input argument
Field3D::Field3D( vector<unsigned int> dims, unsigned int mainDim, bool isPrimal, string name_in ) : Field( dims, mainDim, isPrimal, name_in )
{
    allocateDims( dims, mainDim, isPrimal );
    sendFields_.resize(6,NULL);
    recvFields_.resize(6,NULL);
}


// without allocating
Field3D::Field3D( string name_in, vector<unsigned int> dims ) : Field( dims, name_in )
{
    dims_ = dims;
    number_of_points_ = dims_[0]*dims_[1]*dims_[2];
    sendFields_.resize(6,NULL);
    recvFields_.resize(6,NULL);
    
}


// ---------------------------------------------------------------------------------------------------------------------
// Destructor for Field3D
// ---------------------------------------------------------------------------------------------------------------------
Field3D::~Field3D()
{
    for( unsigned int iside=0 ; iside<sendFields_.size() ; iside++ ) {
        if ( sendFields_[iside] != NULL ) {

#if defined ( SMILEI_ACCELERATOR_GPU )

            if ( sendFields_[iside]->isOnDevice() )
            {
                sendFields_[iside]->deleteOnDevice();
            }
            
            if ( recvFields_[iside]->isOnDevice() )
            {
                recvFields_[iside]->deleteOnDevice();
            }

#endif

            delete sendFields_[iside];
            sendFields_[iside] = NULL;
            delete recvFields_[iside];
            recvFields_[iside] = NULL;
        }
    }
    if( data_!=NULL ) {
/*#if defined(SMILEI_ACCELERATOR_GPU_OACC)
        #pragma acc exit data delete (data_[0:number_of_points_]) if (acc_deviceptr(data_) != NULL)
#endif*/
#if defined ( SMILEI_ACCELERATOR_GPU )
        if ( data_device_ != nullptr){
            deleteOnDevice();
        }
#endif
        delete [] data_;
        for( unsigned int i=0; i<dims_[0]; i++ ) {
            delete [] this->data_3D[i];
        }
        delete [] this->data_3D;
    }
}


// ---------------------------------------------------------------------------------------------------------------------
// Method used for allocating the dimension of a Field3D
// ---------------------------------------------------------------------------------------------------------------------
void Field3D::allocateDims()
{
    if( dims_.size()!=3 ) {
        ERROR( "Alloc error must be 3 : " << dims_.size() );
    }
    if( data_ ) {
        delete [] data_;
    }
    
    isDual_.resize( dims_.size(), 0 );
    
    data_ = new double[dims_[0]*dims_[1]*dims_[2]];
    //! \todo{check row major order!!!}
    data_3D= new double **[dims_[0]];
    for( unsigned int i=0; i<dims_[0]; i++ ) {
        data_3D[i]= new double*[dims_[1]];
        for( unsigned int j=0; j<dims_[1]; j++ ) {
            data_3D[i][j] = data_ + i*dims_[1]*dims_[2] + j*dims_[2];
            for( unsigned int k=0; k<dims_[2]; k++ ) {
                this->data_3D[i][j][k] = 0.0;
            }
        }
    }//i
    
    number_of_points_ = dims_[0]*dims_[1]*dims_[2];
    
}

void Field3D::deallocateDataAndSetTo( Field* f )
{
    delete [] data_;
    data_ = NULL;
#if defined ( SMILEI_ACCELERATOR_GPU )
    if ( data_device_ != nullptr){
        deleteOnDevice();
    }
#endif
    for( unsigned int i=0; i<dims_[0]; i++ ) {
        delete [] data_3D[i];
    }
    delete [] data_3D;
    data_3D = NULL;

    data_   = f->data_;
    data_device_   = f->data_device_;
    data_3D = (static_cast<Field3D *>(f))->data_3D;
    
}


void Field3D::allocateDims( unsigned int dims1, unsigned int dims2, unsigned int dims3 )
{
    vector<unsigned int> dims( 3 );
    dims[0]=dims1;
    dims[1]=dims2;
    dims[2]=dims3;
    allocateDims( dims );
}


// ---------------------------------------------------------------------------------------------------------------------
// Method used for allocating the dimension of a Field3D
// ---------------------------------------------------------------------------------------------------------------------
void Field3D::allocateDims( unsigned int mainDim, bool isPrimal )
{
    if( dims_.size()!=3 ) {
        ERROR( "Alloc error must be 3 : " << dims_.size() );
    }
    if( data_ ) {
        delete [] data_;
    }
    
    // isPrimal define if mainDim is Primal or Dual
    isDual_.resize( dims_.size(), 0 );
    for( unsigned int j=0 ; j<dims_.size() ; j++ ) {
        if( ( j==mainDim ) && ( !isPrimal ) ) {
            isDual_[j] = 1;
        } else if( ( j!=mainDim ) && ( isPrimal ) ) {
            isDual_[j] = 1;
        }
    }
    
    for( unsigned int j=0 ; j<dims_.size() ; j++ ) {
        dims_[j] += isDual_[j];
    }
    
    data_ = new double[dims_[0]*dims_[1]*dims_[2]];
    //! \todo{check row major order!!!}
    data_3D= new double **[dims_[0]*dims_[1]];
    for( unsigned int i=0; i<dims_[0]; i++ ) {
        data_3D[i]= new double*[dims_[1]];
        for( unsigned int j=0; j<dims_[1]; j++ ) {
            this->data_3D[i][j] = data_ + i*dims_[1]*dims_[2] + j*dims_[2];
            for( unsigned int k=0; k<dims_[2]; k++ ) {
                this->data_3D[i][j][k] = 0.0;
            }
        }
    }//i
    
    number_of_points_ = dims_[0]*dims_[1]*dims_[2];
    
    //isDual_ = isPrimal;
}



// ---------------------------------------------------------------------------------------------------------------------
// Method to shift field in space
// ---------------------------------------------------------------------------------------------------------------------
void Field3D::shift_x( unsigned int delta )
{
    memmove( &( data_3D[0][0][0] ), &( data_3D[delta][0][0] ), ( dims_[2]*dims_[1]*dims_[0]-delta*dims_[2]*dims_[1] )*sizeof( double ) );
    memset( &( data_3D[dims_[0]-delta][0][0] ), 0, delta*dims_[1]*dims_[2]*sizeof( double ) );
    
}

double Field3D::norm2( unsigned int istart[3][2], unsigned int bufsize[3][2] )
{
    double nrj( 0. );
    
    int idxlocalstart[3];
    int idxlocalend[3];
    for( int i=0 ; i<3 ; i++ ) {
        idxlocalstart[i] = istart[i][isDual_[i]];
        idxlocalend[i]   = istart[i][isDual_[i]]+bufsize[i][isDual_[i]];
    }
    
    for( int i=idxlocalstart[0] ; i<idxlocalend[0] ; i++ ) {
        for( int j=idxlocalstart[1] ; j<idxlocalend[1] ; j++ ) {
            for( int k=idxlocalstart[2] ; k<idxlocalend[2] ; k++ ) {
                nrj += data_3D[i][j][k]*data_3D[i][j][k];
            }
        }
    }
    
    return nrj;
}

// Perform the norm2 on Device
#if defined(SMILEI_ACCELERATOR_GPU)
double Field3D::norm2OnDevice( unsigned int istart[3][2], unsigned int bufsize[3][2] )
{
    double nrj( 0. );
    
    int idxlocalstart[3];
    int idxlocalend[3];
    for( int i=0 ; i<3 ; i++ ) {
        idxlocalstart[i] = istart[i][isDual_[i]];
        idxlocalend[i]   = istart[i][isDual_[i]]+bufsize[i][isDual_[i]];
    }
    
    const unsigned ixstart = idxlocalstart[0];
    const unsigned ixend = idxlocalend[0];
    const unsigned iystart = idxlocalstart[1];
    const unsigned iyend = idxlocalend[1];
    const unsigned izstart = idxlocalstart[2];
    const unsigned izend = idxlocalend[2];
    const unsigned ny = dims_[1];
    const unsigned nz = dims_[2];

    //const double *const __restrict__ field = data();
    const double *const __restrict__ field = data_device_;

#if defined( SMILEI_ACCELERATOR_GPU_OMP )
    /*#pragma omp target is_device_ptr(field)
    #pragma omp teams distribute parallel for collapse(3) \
	      map(tofrom: nrj)  \
              map(to: ny, nz, ixstart, ixend, iystart, iyend, izstart, izend) \
	      reduction(+:nrj)*/
   #pragma omp target teams distribute parallel for collapse(3) \
          is_device_ptr(field) \
          reduction(+:nrj)
#elif defined( SMILEI_ACCELERATOR_GPU_OACC )
    #pragma acc parallel deviceptr( field )//present(field[0:number_of_points_]) //deviceptr( data_ )
    #pragma acc loop gang worker vector collapse(3) reduction(+:nrj)
#endif

    for( unsigned int i=ixstart ; i<ixend ; i++ ) {
        for( unsigned int j=iystart ; j<iyend ; j++ ) {
            for( unsigned int k=izstart ; k<izend ; k++ ) {
                const unsigned int index = (i * ny + j) * nz + k;
                nrj += field[index]*field[index];
            }
        }
    }

    return nrj;
}
#endif

void Field3D::extract_slice_yz( unsigned int ix, Field2D *slice )
{
    DEBUGEXEC( if( dims_[1]!=slice->dims_[0] ) ERROR( name << " : " <<  dims_[1] << " and " << slice->dims_[0] ) );
    DEBUGEXEC( if( dims_[2]!=slice->dims_[1] ) ERROR( name << " : " <<  dims_[2] << " and " << slice->dims_[1] ) );
    
    for( unsigned int j=0; j<dims_[1]; j++ ) {
        for( unsigned int k=0; k<dims_[2]; k++ ) {
            ( *slice )( j, k ) = ( *this )( ix, j, k );
        }
    }
    
}

void Field3D::extract_slice_xz( unsigned int iy, Field2D *slice )
{
    DEBUGEXEC( if( dims_[0]!=slice->dims_[0] ) ERROR( name << " : " <<  dims_[0] << " and " << slice->dims_[0] ) );
    DEBUGEXEC( if( dims_[2]!=slice->dims_[1] ) ERROR( name << " : " <<  dims_[2] << " and " << slice->dims_[1] ) );
    
    for( unsigned int i=0; i<dims_[0]; i++ ) {
        for( unsigned int k=0; k<dims_[2]; k++ ) {
            ( *slice )( i, k ) = ( *this )( i, iy, k );
        }
    }
    
}

void Field3D::extract_slice_xy( unsigned int iz, Field2D *slice )
{
    DEBUGEXEC( if( dims_[0]!=slice->dims_[0] ) ERROR( name << " : " <<  dims_[0] << " and " << slice->dims_[0] ) );
    DEBUGEXEC( if( dims_[1]!=slice->dims_[1] ) ERROR( name << " : " <<  dims_[1] << " and " << slice->dims_[1] ) );
    
    for( unsigned int i=0; i<dims_[0]; i++ ) {
        for( unsigned int j=0; j<dims_[1]; j++ ) {
            ( *slice )( i, j ) = ( *this )( i, j, iz );
        }
    }
    
}


void Field3D::put( Field *outField, Params &params, Patch *thisPatch, Patch *outPatch )
{
    Field3D *out3D = static_cast<Field3D *>( outField );
    
    std::vector<unsigned int> dual =  this->isDual_;
    
    int iout = thisPatch->Pcoordinates[0]*params.patch_size_[0] - ( outPatch->getCellStartingGlobalIndex(0) + params.region_oversize[0] ) ;
    int jout = thisPatch->Pcoordinates[1]*params.patch_size_[1] - ( outPatch->getCellStartingGlobalIndex(1) + params.region_oversize[1] ) ;
    int kout = thisPatch->Pcoordinates[2]*params.patch_size_[2] - ( outPatch->getCellStartingGlobalIndex(2) + params.region_oversize[2] ) ;    
    
    for( unsigned int i = 0 ; i < params.patch_size_[0]+1+dual[0]+2*params.oversize[0] ; i++ ) {
        for( unsigned int j = 0 ; j < params.patch_size_[1]+1+dual[1]+2*params.oversize[1] ; j++ ) {
            for( unsigned int k = 0 ; k < params.patch_size_[2]+1+dual[2]+2*params.oversize[2] ; k++ ) {
                ( *out3D )( iout+i+params.region_oversize[0]-params.oversize[0], jout+j+params.region_oversize[1]-params.oversize[1], kout+k+params.region_oversize[2]-params.oversize[2] ) = ( *this )( i, j, k );
            }
        }
    }
    
}


void Field3D::add( Field *outField, Params &params, Patch *thisPatch, Patch *outPatch )
{
    Field3D *out3D = static_cast<Field3D *>( outField );
    
    std::vector<unsigned int> dual =  this->isDual_;
    
    int iout = thisPatch->Pcoordinates[0]*params.patch_size_[0] - ( outPatch->getCellStartingGlobalIndex(0) + params.region_oversize[0] ) ;
    int jout = thisPatch->Pcoordinates[1]*params.patch_size_[1] - ( outPatch->getCellStartingGlobalIndex(1) + params.region_oversize[1] ) ;
    int kout = thisPatch->Pcoordinates[2]*params.patch_size_[2] - ( outPatch->getCellStartingGlobalIndex(2) + params.region_oversize[2] ) ;
    
    for( unsigned int i = 0 ; i < params.patch_size_[0]+1+dual[0]+2*params.oversize[0] ; i++ ) {
        for( unsigned int j = 0 ; j < params.patch_size_[1]+1+dual[1]+2*params.oversize[1] ; j++ ) {
            for( unsigned int k = 0 ; k < params.patch_size_[2]+1+dual[2]+2*params.oversize[2] ; k++ ) {
                ( *out3D )( iout+i+params.region_oversize[0]-params.oversize[0], jout+j+params.region_oversize[1]-params.oversize[1], kout+k+params.region_oversize[2]-params.oversize[2] ) += ( *this )( i, j, k );
            }
        }
    }
    
}

void Field3D::get( Field *inField, Params &params, Patch *inPatch, Patch *thisPatch )
{
    Field3D *in3D  = static_cast<Field3D *>( inField );
    
    std::vector<unsigned int> dual =  in3D->isDual_;
    
    int iin = thisPatch->Pcoordinates[0]*params.patch_size_[0] - ( inPatch->getCellStartingGlobalIndex(0) + params.region_oversize[0] );
    int jin = thisPatch->Pcoordinates[1]*params.patch_size_[1] - ( inPatch->getCellStartingGlobalIndex(1) + params.region_oversize[1] );
    int kin = thisPatch->Pcoordinates[2]*params.patch_size_[2] - ( inPatch->getCellStartingGlobalIndex(2) + params.region_oversize[2] );
    
    for( unsigned int i = 0 ; i < params.patch_size_[0]+1+dual[0]+2*params.oversize[0] ; i++ ) {
        for( unsigned int j = 0 ; j < params.patch_size_[1]+1+dual[1]+2*params.oversize[1] ; j++ ) {
            for( unsigned int k = 0 ; k < params.patch_size_[2]+1+dual[2]+2*params.oversize[2] ; k++ ) {
                ( *this )( i, j, k ) = ( *in3D )( iin+i+params.region_oversize[0]-params.oversize[0], jin+j+params.region_oversize[1]-params.oversize[1], kin+k+params.region_oversize[2]-params.oversize[2] );
            }
        }
    }
    
}

void Field3D::create_sub_fields  ( int iDim, int iNeighbor, int ghost_size )
{
    std::vector<unsigned int> size = dims_;
    size[iDim] = ghost_size;
    if( sendFields_[iDim*2+iNeighbor] == NULL ) {

        sendFields_[iDim*2+iNeighbor] = new Field3D(size);
        recvFields_[iDim*2+iNeighbor] = new Field3D(size);

#if defined( SMILEI_ACCELERATOR_GPU )

        if( ( name[0] == 'B' ) || ( name[0] == 'J' || name[0] == 'R' ) ) {

            sendFields_[iDim * 2 + iNeighbor]->allocateAndCopyFromHostToDevice();
            recvFields_[iDim * 2 + iNeighbor]->allocateAndCopyFromHostToDevice();

            // const double *const dsend = sendFields_[iDim*2+iNeighbor]->data();
            // const double *const drecv = recvFields_[iDim*2+iNeighbor]->data();
            // const int           dSize = sendFields_[iDim*2+iNeighbor]->size();

            // TODO(Etienne M): DIAGS. Apply the same fix done for the 2D to the
            // 3D mode.

            // smilei::tools::gpu::HostDeviceMemoryManagement::DeviceAllocateAndCopyHostToDevice( dsend, dSize );
            // smilei::tools::gpu::HostDeviceMemoryManagement::DeviceAllocateAndCopyHostToDevice( drecv, dSize );

        }
#endif

    }
    else if( ghost_size != (int) sendFields_[iDim*2+iNeighbor]->dims_[iDim] ) {
#if defined( SMILEI_ACCELERATOR_GPU_OACC ) || defined( SMILEI_ACCELERATOR_GPU_OMP )
        ERROR( "To Do GPU : envelope" );
#endif
        delete sendFields_[iDim*2+iNeighbor];
        sendFields_[iDim*2+iNeighbor] = new Field3D(size);
        delete recvFields_[iDim*2+iNeighbor];
        recvFields_[iDim*2+iNeighbor] = new Field3D(size);
    }
}

void Field3D::extract_fields_exch( int iDim, int iNeighbor, int ghost_size )
{
    std::vector<unsigned int> size = dims_;
    size[iDim] = ghost_size;

    vector<int> idx( 3, 0 );
    idx[iDim] = 1;
    int istart = iNeighbor * ( dims_[iDim]- ( 2*ghost_size+1+isDual_[iDim] ) ) + ( 1-iNeighbor ) * ( ghost_size + 1 + isDual_[iDim] );
    int ix = idx[0]*istart;
    int iy = idx[1]*istart;
    int iz = idx[2]*istart;

    int NX = size[0];
    int NY = size[1];
    int NZ = size[2];

    int dimY = dims_[1];
    int dimZ = dims_[2];

    const bool is_on_device = ( name[0] == 'B' ) && ( data_device_ != nullptr );

    double *__restrict__         sub = is_on_device ? sendFields_[iDim * 2 + iNeighbor]->data_device_ : sendFields_[iDim * 2 + iNeighbor]->data_;
    const double *__restrict__ field = is_on_device ? data_device_ : data_;

    /*double *const       sub   = sendFields_[iDim * 2 + iNeighbor]->data_;
    const double *const field = data_;*/
#if defined( SMILEI_ACCELERATOR_GPU_OMP )
    //const bool is_the_right_field = name[0] == 'B';

    #pragma omp target if (is_on_device) is_device_ptr(field,sub)//if( is_the_right_field )
    #pragma omp teams distribute parallel for collapse( 3 )
#elif defined( SMILEI_ACCELERATOR_GPU_OACC )
    //const int subSize = sendFields_[iDim*2+iNeighbor]->size();
    //const int fSize = number_of_points_;
    //bool fieldName( (name.substr(0,1) == "B") );
    #pragma acc parallel deviceptr(field, sub) if (is_on_device) //present( field[0:fSize], sub[0:subSize] ) if (fieldName)
    #pragma acc loop gang
#endif
    for( unsigned int i=0; i<(unsigned int)NX; i++ ) {
#ifdef SMILEI_ACCELERATOR_GPU_OACC
	#pragma acc loop worker
#endif
        for( unsigned int j=0; j<(unsigned int)NY; j++ ) {
#ifdef SMILEI_ACCELERATOR_GPU_OACC
	    #pragma acc loop vector
#endif
            for( unsigned int k=0; k<(unsigned int)NZ; k++ ) {
                sub[i*NY*NZ+j*NZ+k] = field[ (ix+i)*dimY*dimZ+(iy+j)*dimZ+(iz+k) ];
            }
        }
    }
}

void Field3D::inject_fields_exch ( int iDim, int iNeighbor, int ghost_size )
{
    std::vector<unsigned int> size = dims_;
    size[iDim] = ghost_size;

    vector<int> idx( 3, 0 );
    idx[iDim] = 1;
    int istart = ( ( iNeighbor+1 )%2 ) * ( dims_[iDim] - 1- ( ghost_size-1 ) ) + ( 1-( iNeighbor+1 )%2 ) * ( 0 )  ;
    int ix = idx[0]*istart;
    int iy = idx[1]*istart;
    int iz = idx[2]*istart;

    int NX = size[0];
    int NY = size[1];
    int NZ = size[2];

    int dimY = dims_[1];
    int dimZ = dims_[2];

    const bool is_on_device = ( name[0] == 'B' ) && ( data_device_ != nullptr );

    const double *__restrict__   sub = is_on_device ? recvFields_[iDim * 2 + ( iNeighbor + 1 ) % 2]->data_device_ : recvFields_[iDim * 2 + ( iNeighbor + 1 ) % 2]->data_;
    double *__restrict__ field = is_on_device ? data_device_ : data_;

    /*const double *const sub   = recvFields_[iDim * 2 + ( iNeighbor + 1 ) % 2]->data_;
    double *const       field = data_;*/

#if defined( SMILEI_ACCELERATOR_GPU_OMP )
    const int  fSize              = number_of_points_;
    //const bool is_the_right_field = name[0] == 'B';

    #pragma omp target if( is_on_device ) is_device_ptr(field,sub) // map( tofrom : field [0:fSize] )
    #pragma omp teams distribute parallel for collapse( 3 )
#elif defined( SMILEI_ACCELERATOR_GPU_OACC )
    //int subSize = recvFields_[iDim*2+(iNeighbor+1)%2]->size();
    //const int fSize = number_of_points_;
    //bool fieldName( name.substr(0,1) == "B" );
    #pragma acc parallel if( is_on_device ) deviceptr(field, sub)  //present( field[0:fSize], sub[0:subSize] ) if (fieldName)
    #pragma acc loop gang
#endif
    for( unsigned int i=0; i<(unsigned int)NX; i++ ) {
#ifdef SMILEI_ACCELERATOR_GPU_OACC
	#pragma acc loop worker
#endif
        for( unsigned int j=0; j<(unsigned int)NY; j++ ) {
#ifdef SMILEI_ACCELERATOR_GPU_OACC
	    #pragma acc loop vector
#endif
            for( unsigned int k=0; k<(unsigned int)NZ; k++ ) {
                field[ (ix+i)*dimY*dimZ+(iy+j)*dimZ+(iz+k) ] = sub[i*NY*NZ+j*NZ+k];
            }
        }
    }
}

void Field3D::extract_fields_sum ( int iDim, int iNeighbor, int ghost_size )
{
    std::vector<unsigned int> size = dims_;
    size[iDim] = 2*ghost_size+1+isDual_[iDim];

    vector<int> idx( 3, 0 );
    idx[iDim] = 1;
    int istart = iNeighbor * ( dims_[iDim]- ( 2*ghost_size+1+isDual_[iDim] ) ) + ( 1-iNeighbor ) * 0;
    int ix = idx[0]*istart;
    int iy = idx[1]*istart;
    int iz = idx[2]*istart;

    int NX = size[0];
    int NY = size[1];
    int NZ = size[2];

    int dimY = dims_[1];
    int dimZ = dims_[2];

    const bool is_on_device = ( name[0] == 'J' || name[0] == 'R' ) && ( data_device_ != nullptr );

    /*double *const       sub   = sendFields_[iDim * 2 + iNeighbor]->data_;
    const double *const field = data_;*/
    double *__restrict__         sub = is_on_device ? sendFields_[iDim * 2 + iNeighbor]->data_device_ : sendFields_[iDim * 2 + iNeighbor]->data_;
    const double *__restrict__ field = is_on_device ? data_device_ : data_;


#if defined( SMILEI_ACCELERATOR_GPU_OMP )
    const int  fSize              = number_of_points_;
    //const bool is_the_right_field = name[0] == 'J' || name[0] == 'R';

    #pragma omp target if( is_on_device ) is_device_ptr(field, sub) // map( to : field [0:fSize] )
    #pragma omp teams distribute parallel for collapse( 3 )
#elif defined( SMILEI_ACCELERATOR_GPU_OACC )
    //const int subSize = sendFields_[iDim*2+iNeighbor]->size();
    const int fSize = number_of_points_;
    //bool fieldName( (name.substr(0,1) == "J") || (name.substr(0,1) == "R"));
    #pragma acc parallel copy(field[0:fSize]) if( is_on_device ) deviceptr(field, sub)  //present(  sub[0:subSize] ) if (fieldName)
    //#pragma acc parallel present( field[0:fSize], sub[0:subSize] ) if (fieldName)
    #pragma acc loop gang
#endif
    for( unsigned int i=0; i<(unsigned int)NX; i++ ) {
#ifdef SMILEI_ACCELERATOR_GPU_OACC
	#pragma acc loop worker
#endif
        for( unsigned int j=0; j<(unsigned int)NY; j++ ) {
#ifdef SMILEI_ACCELERATOR_GPU_OACC
	    #pragma acc loop vector
#endif
            for( unsigned int k=0; k<(unsigned int)NZ; k++ ) {
                sub[i*NY*NZ+j*NZ+k] = field[ (ix+i)*dimY*dimZ+(iy+j)*dimZ+(iz+k) ];
            }
        }
    }
}

void Field3D::inject_fields_sum  ( int iDim, int iNeighbor, int ghost_size )
{
    std::vector<unsigned int> size = dims_;
    size[iDim] = 2*ghost_size+1+isDual_[iDim];

    vector<int> idx( 3, 0 );
    idx[iDim] = 1;
    int istart = ( ( iNeighbor+1 )%2 ) * ( dims_[iDim] - ( 2*ghost_size+1+isDual_[iDim] ) ) + ( 1-( iNeighbor+1 )%2 ) * ( 0 )  ;
    int ix = idx[0]*istart;
    int iy = idx[1]*istart;
    int iz = idx[2]*istart;

    int NX = size[0];
    int NY = size[1];
    int NZ = size[2];

    int dimY = dims_[1];
    int dimZ = dims_[2];

    const bool is_on_device = ( name[0] == 'J' || name[0] == 'R' ) && ( data_device_ != nullptr );

    /*const double *const sub   = recvFields_[iDim * 2 + ( iNeighbor + 1 ) % 2]->data_;
    double *const       field = data_;*/
    const double *__restrict__  sub = is_on_device ? recvFields_[iDim * 2 + ( iNeighbor + 1 ) % 2]->data_device_ : recvFields_[iDim * 2 + ( iNeighbor + 1 ) % 2]->data_;
    double *__restrict__ field = is_on_device ? data_device_ : data_;
#if defined( SMILEI_ACCELERATOR_GPU_OMP )
    const int  fSize              = number_of_points_;
    //const bool is_the_right_field = name[0] == 'J' || name[0] == 'R';

    #pragma omp target  if( is_on_device ) is_device_ptr(field, sub)  //map( tofrom : field [0:fSize] )
    #pragma omp teams distribute parallel for collapse( 3 )
#elif defined( SMILEI_ACCELERATOR_GPU_OACC )
    //int subSize = recvFields_[iDim*2+(iNeighbor+1)%2]->size();
    int fSize = number_of_points_;
    //bool fieldName( name.substr(0,1) == "J" || name.substr(0,1) == "R");
    #pragma acc parallel copy(field[0:fSize]) if( is_on_device ) deviceptr(field, sub) //present(  sub[0:subSize] ) if (fieldName)
    #pragma acc loop gang
#endif
    for( unsigned int i=0; i<(unsigned int)NX; i++ ) {
#ifdef SMILEI_ACCELERATOR_GPU_OACC
	#pragma acc loop worker
#endif
        for( unsigned int j=0; j<(unsigned int)NY; j++ ) {
#ifdef SMILEI_ACCELERATOR_GPU_OACC
	    #pragma acc loop vector
#endif
            for( unsigned int k=0; k<(unsigned int)NZ; k++ ) {
                field[ (ix+i)*dimY*dimZ+(iy+j)*dimZ+(iz+k) ] += sub[i*NY*NZ+j*NZ+k];
            }
        }
    }

}

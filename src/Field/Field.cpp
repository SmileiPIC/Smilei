#include "Field.h"
#include "gpu.h"

void Field::put_to( double val )
{
    SMILEI_ASSERT( data_ != nullptr );

#if defined( SMILEI_ACCELERATOR_GPU_OMP ) || defined( SMILEI_ACCELERATOR_GPU_OACC )
    const bool is_hostptr_mapped_on_device = data_device_ != nullptr ; 
    // smilei::tools::gpu::HostDeviceMemoryManagement::IsHostPointerMappedOnDevice( data_ );
#else
    const bool is_hostptr_mapped_on_device = false ; 
#endif

    // NVCC's OpenACC needs that redundant pointer value
    double* an_other_data_pointer = is_hostptr_mapped_on_device ? data_device_ : data_;

#if defined( SMILEI_ACCELERATOR_GPU_OACC )
    // Test if data exists on GPU, put_to can be used on CPU and GPU during a simulation
    #pragma acc parallel deviceptr(an_other_data_pointer)  if( is_hostptr_mapped_on_device )//present( an_other_data_pointer [0:size()] ) if( is_hostptr_mapped_on_device )
    #pragma acc loop gang worker vector
#elif defined( SMILEI_ACCELERATOR_GPU_OMP )
    #pragma omp target is_device_ptr(an_other_data_pointer) if( is_hostptr_mapped_on_device )
    #pragma omp teams distribute parallel for
#endif
    for( unsigned int i = 0; i < size(); i++ ) {
        an_other_data_pointer[i] = val;
    }
}

#if defined(SMILEI_ACCELERATOR_GPU)
    //! copy the field array from Host to Device
    void Field::copyFromHostToDevice()
    {
        SMILEI_ASSERT( data_device_ != nullptr );
        smilei::tools::gpu::HostDeviceMemoryManagement::CopyHostToDevice( data_, number_of_points_, data_device_ );
    };

    //! copy from Device to Host
    void Field::copyFromDeviceToHost()
    {
        SMILEI_ASSERT( data_device_ != nullptr );
        smilei::tools::gpu::HostDeviceMemoryManagement::CopyDeviceToHost( data_, number_of_points_, data_device_ );
    };

     //! Allocate only on device (without copy ore init)
    void Field::allocateOnDevice()
    {
        if (!isOnDevice()) {
            smilei::tools::gpu::HostDeviceMemoryManagement::DeviceAllocate( data_, number_of_points_, data_device_ ); // remove data_ , it is now useless
        }
    };

    //! allocate and copy from Host to Device
    void Field::allocateAndCopyFromHostToDevice()
    {
        if (!isOnDevice()) {
            smilei::tools::gpu::HostDeviceMemoryManagement::DeviceAllocateAndCopyHostToDevice( data_, number_of_points_, data_device_ );
        } else {
            smilei::tools::gpu::HostDeviceMemoryManagement::CopyHostToDevice( data_, number_of_points_, data_device_ );
        }
    };

    //! Return if the field grid is mapped on device
    bool Field::isOnDevice()
    {
        //return smilei::tools::gpu::HostDeviceMemoryManagement::IsHostPointerMappedOnDevice( data_ );
        return data_device_ != nullptr;
    };

    //! Delete memory on device
    void Field::deleteOnDevice()
    {
        //smilei::tools::gpu::HostDeviceMemoryManagement::DeviceFree( data_, number_of_points_ );
        smilei::tools::gpu::HostDeviceMemoryManagement::DeviceFree( data_device_ ) ;// , number_of_points_);
        data_device_ = nullptr;
    }

#endif

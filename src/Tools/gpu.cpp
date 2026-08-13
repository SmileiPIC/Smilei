#include "gpu.h"

#if defined( SMILEI_ACCELERATOR_GPU_OMP ) && defined( SMILEI_ACCELERATOR_GPU_OACC )
    #error "You can not enable both OpenACC and OpenMP GPU support"
#endif

#if defined( SMILEI_ACCELERATOR_GPU_OMP )
    #if defined( _OPENMP )
        // NOTE: Nvidia offers poor support for OpenMP (they 
        // prefer OpenACC).
        // - NVHPC-sdk 21.3 only support OpenMP 4.0.
        // - We require OpenMP 4.5 and up (Clang has partial 
        // support for 5.0 and AMD GPU).

        // Ask for OpenMP 5.0 so the user has the feature he 
        // would expect from a up to date OpenMP implementation
        #if _OPENMP < 201811
            // 200505 2.5
            // 200805 3.0
            // 201107 3.1
            // 201307 4.0
            // 201511 4.5
            // 201811 5.0
            // 202011 5.1
            #error "OpenMP 5.0 is required"
        #endif

        #include <omp.h>
    #else
        #error "Asking for OpenMP support without enabling compiler support for OpenMP"
    #endif
#elif defined( SMILEI_ACCELERATOR_GPU_OACC )
    #if defined( _OPENACC )
        #include <openacc.h>
        #include <cuda_runtime.h>
        #include <cuda.h>
    #else
        #error "Asking for OpenACC support without enabling compiler support for OpenACC"
    #endif
#endif

namespace smilei {
    namespace tools {
        namespace gpu {
            // TODO : takes const void* a_host_pointer but never uses it -> to be removed
            void HostDeviceMemoryManagement::DoDeviceAllocate( const void* a_host_pointer, std::size_t a_count, std::size_t an_object_size, void*& a_device_pointer)
            {
                //const unsigned char* byte_array = static_cast<const unsigned char*>( a_host_pointer );
#if defined( SMILEI_ACCELERATOR_GPU_OMP )
                //#pragma omp target enter data map( alloc \
                                       : byte_array [0:a_count * an_object_size] )
                a_device_pointer = omp_target_alloc(a_count * an_object_size, omp_get_default_device());
#elif defined( SMILEI_ACCELERATOR_GPU_OACC )
                //#pragma acc enter data create( byte_array [0:a_count * an_object_size] )
                a_device_pointer = acc_malloc(a_count * an_object_size); // maybe we can map with the host pointer
                //printf( "allocating on device from %p with %d object at %p  \n",a_host_pointer, a_count, a_device_pointer);
#else
                SMILEI_UNUSED( a_host_pointer );
                SMILEI_UNUSED( a_count );
                SMILEI_UNUSED( an_object_size );
                //SMILEI_UNUSED( byte_array );
#endif
            }

            void HostDeviceMemoryManagement::DoDeviceAllocateAndCopyHostToDevice( void* a_host_pointer, std::size_t a_count, std::size_t an_object_size, void*& a_device_pointer )
            {
                //const unsigned char* byte_array = static_cast<const unsigned char*>( a_host_pointer );
#if defined( SMILEI_ACCELERATOR_GPU_OMP )
                //#pragma omp target enter data map( to \
                                       : byte_array [0:a_count * an_object_size] )
                a_device_pointer = omp_target_alloc(a_count * an_object_size, omp_get_default_device());
                omp_target_memcpy(a_device_pointer, a_host_pointer, a_count * an_object_size, 0, 0, omp_get_default_device(), omp_get_initial_device());
#elif defined( SMILEI_ACCELERATOR_GPU_OACC )
                //#pragma acc enter data copyin( byte_array [0:a_count * an_object_size] )
                a_device_pointer = acc_malloc(a_count * an_object_size);
                acc_memcpy_to_device(a_device_pointer, a_host_pointer, a_count * an_object_size);
                //printf( "allocating and copy on device from %p with %d object at %p \n",a_host_pointer, a_count, a_device_pointer);
#else
                SMILEI_UNUSED( a_host_pointer );
                SMILEI_UNUSED( a_count );
                SMILEI_UNUSED( an_object_size );
                //SMILEI_UNUSED( byte_array );
#endif
            }

            void HostDeviceMemoryManagement::DoCopyHostToDevice( void* a_host_pointer, std::size_t a_count, std::size_t an_object_size, void* a_device_pointer )
            {
                //const unsigned char* byte_array = static_cast<const unsigned char*>( a_host_pointer );
#if defined( SMILEI_ACCELERATOR_GPU_OMP )
                //#pragma omp target update to( byte_array [0:a_count * an_object_size] )
                omp_target_memcpy(a_device_pointer, a_host_pointer, a_count * an_object_size, 0, 0, omp_get_default_device(), omp_get_initial_device());
#elif defined( SMILEI_ACCELERATOR_GPU_OACC )
                //#pragma acc update device( byte_array [0:a_count * an_object_size] 
                acc_memcpy_to_device(a_device_pointer, a_host_pointer, a_count * an_object_size);
#else
                SMILEI_UNUSED( a_host_pointer );
                SMILEI_UNUSED( a_count );
                SMILEI_UNUSED( an_object_size );
                //SMILEI_UNUSED( byte_array );
#endif
            }

            void HostDeviceMemoryManagement::DoCopyDeviceToHost( void* a_host_pointer, std::size_t a_count, std::size_t an_object_size, void* a_device_pointer )
            {
                //unsigned char* byte_array = static_cast<unsigned char*>( a_host_pointer );
#if defined( SMILEI_ACCELERATOR_GPU_OMP )
                //#pragma omp target update from( byte_array [0:a_count * an_object_size] )
                omp_target_memcpy(a_host_pointer, a_device_pointer, a_count * an_object_size, 0, 0, omp_get_default_device(), omp_get_initial_device());
#elif defined( SMILEI_ACCELERATOR_GPU_OACC )
                //#pragma acc update host( byte_array [0:a_count * an_object_size] )
                acc_memcpy_from_device(a_host_pointer, a_device_pointer, a_count * an_object_size); //acc_copyin
#else
                SMILEI_UNUSED( a_host_pointer );
                SMILEI_UNUSED( a_count );
                SMILEI_UNUSED( an_object_size );
                //SMILEI_UNUSED( byte_array );
#endif
            }

            void HostDeviceMemoryManagement::DoCopyDeviceToHostAndDeviceFree( void* a_host_pointer, std::size_t a_count, std::size_t an_object_size, void*& a_device_pointer )
            {
                //unsigned char* byte_array = static_cast<unsigned char*>( a_host_pointer );
#if defined( SMILEI_ACCELERATOR_GPU_OMP )
                //#pragma omp target exit data map( from \
                                      : byte_array [0:a_count * an_object_size] )
                omp_target_memcpy(a_host_pointer, a_device_pointer, a_count * an_object_size, 0, 0, omp_get_default_device(), omp_get_initial_device());
                omp_target_free(a_device_pointer, omp_get_default_device());
                a_device_pointer = nullptr;
#elif defined( SMILEI_ACCELERATOR_GPU_OACC )
                //#pragma acc exit data copyout( byte_array [0:a_count * an_object_size] )
                acc_memcpy_from_device(a_host_pointer, a_device_pointer, a_count * an_object_size);
                acc_free(a_device_pointer);
                a_device_pointer = nullptr;
#else
                SMILEI_UNUSED( a_host_pointer );
                SMILEI_UNUSED( a_count );
                SMILEI_UNUSED( an_object_size );
                //SMILEI_UNUSED( byte_array );
#endif
            }

            void HostDeviceMemoryManagement::DoDeviceFree( void*& a_device_pointer)//, std::size_t a_count, std::size_t an_object_size )
            {
               // unsigned char* byte_array = static_cast<unsigned char*>( a_host_pointer );
#if defined( SMILEI_ACCELERATOR_GPU_OMP )
                //#pragma omp target exit data map( delete \
                                      : byte_array [0:a_count * an_object_size] )
                omp_target_free(a_device_pointer, omp_get_default_device());
                a_device_pointer = nullptr;
#elif defined( SMILEI_ACCELERATOR_GPU_OACC )
                //#pragma acc exit data delete( byte_array [0:a_count * an_object_size] )
                acc_free(a_device_pointer); // actually we use  a_device_pointer
                a_device_pointer = nullptr;
#else
                SMILEI_UNUSED( a_device_pointer );
                //SMILEI_UNUSED( a_count );
                //SMILEI_UNUSED( an_object_size );
                //SMILEI_UNUSED( byte_array );
#endif
            }

            void* HostDeviceMemoryManagement::DoGetDevicePointer( const void* a_host_pointer )
            {
#if defined( SMILEI_ACCELERATOR_GPU_OMP )
                /*const int device_num = ::omp_get_default_device();

                // Omp Std 5.0: A list item in a use_device_ptr clause must hold
                // the address of an object that has a corresponding list item
                // in the device data environment.
                // To be fully compliant we need to use ::omp_target_is_present

                if( ::omp_target_is_present( a_host_pointer, device_num ) == 0 ) {
                    return nullptr;
                }*/

                 ERROR( "You should just use data_device_" );
                const void* a_device_pointer = nullptr;

                // NOTE: OpenMP 5.1 offers ::omp_get_mapped_ptr to the the 
                // operation below
                /*#pragma omp target data use_device_ptr( a_host_pointer )
                {
                    a_device_pointer = a_host_pointer;
                }*/

                a_device_pointer = omp_get_mapped_ptr(a_host_pointer, omp_get_default_device());

                //SMILEI_ASSERT( a_device_pointer != nullptr );

                return const_cast<void*>( a_device_pointer );
#elif defined( SMILEI_ACCELERATOR_GPU_OACC )
                //return const_cast<void*>( ::acc_deviceptr( a_host_pointer ) );
                //return ::acc_deviceptr( const_cast<void*>(a_host_pointer) ) ;
                 ERROR( "You should just use data_device_" );
#else
                return const_cast<void*>( a_host_pointer );
#endif
            }

            void HostDeviceMemoryManagement::DoDeviceMemoryCopy( void* a_destination, const void* a_source, std::size_t a_count, std::size_t an_object_size ) // to be removed since it is a duplicate of copy HtoD and DtoH 
            {
#if defined( SMILEI_ACCELERATOR_GPU_OMP )
                const int device_num = ::omp_get_default_device();
                if( ::omp_target_memcpy( a_destination,
                                         a_source,
                                         a_count * an_object_size, 0, 0, device_num, device_num ) != 0 ) {
                    ERROR( "omp_target_memcpy failed" );
                }
#elif defined( SMILEI_ACCELERATOR_GPU_OACC )
                ::acc_memcpy_device( a_destination, const_cast<void*>( a_source ), a_count * an_object_size );
#else
                std::memcpy( a_destination, a_source, a_count * an_object_size );
#endif
            }

            void HostDeviceMemoryManagement::DoresizeDeviceBuffer( void*& a_device_ptr, std::size_t old_size, std::size_t new_size, std::size_t element_size )
            {
                if( new_size == old_size ) {
                    return;
                }

                void* new_device_ptr = nullptr;

            #if defined( SMILEI_ACCELERATOR_GPU_OMP )
                new_device_ptr = omp_target_alloc( new_size * element_size, omp_get_default_device() );
            #elif defined( SMILEI_ACCELERATOR_GPU_OACC )
                new_device_ptr = acc_malloc( new_size * element_size );
            #endif

                if( a_device_ptr != nullptr && new_device_ptr != nullptr ) {
                    // Copy the old content up to min(old_size, new_size)
                    const std::size_t copy_size = std::min( old_size, new_size );
                    HostDeviceMemoryManagement::DoDeviceMemoryCopy(
                        new_device_ptr, a_device_ptr, copy_size, element_size );
                }

                if( a_device_ptr != nullptr ) {
                    HostDeviceMemoryManagement::DoDeviceFree( a_device_ptr );
                }

                a_device_ptr = new_device_ptr;
            }

        } // namespace gpu
    }     // namespace tools
} // namespace smilei

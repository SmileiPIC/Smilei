#include "gpu.h"

#if defined( SMILEI_ACCELERATOR_GPU_OMP ) && defined( SMILEI_ACCELERATOR_GPU_OACC )
    #error "You can not enable both OpenACC and OpenMP GPU support"
#endif

#if defined( SMILEI_ACCELERATOR_GPU_OACC )
    #if defined( _OPENACC )
        #include <openacc.h>
        #include <cuda_runtime.h>
        #include <cuda.h>
    #else
        #error "Asking for OpenACC support without enabling compiler support for OpenACC"
    #endif
    #if defined( CUDA_MALLOC )
        // Explicit CUDA allocator — best latency via cudaMallocAsync pool
        #define GPU_Malloc( ptr, size )         cudaMalloc( ptr, size )
        //stream : cudaStream_t — stream CUDA sur lequel l’allocation est ordonnancée. 
        // L’allocation est asynchrone par rapport au host mais ordonnée dans le stream :
        // elle est garantie terminée avant toute opération ultérieure soumise sur ce même stream. 
        // permet d’éviter la synchronisation globale coûteuse de cudaMalloc.
        // Nécessite CUDA 11.2+ et un cudaMemPool_t configuré sur le device.
        #define GPU_MallocAsync( ptr, size, stream ) cudaMallocAsync( ptr, size, stream )
        #define GPU_Free( ptr )                      cudaFree( ptr )
        #define GPU_FreeAsync( ptr, stream )         cudaFreeAsync( ptr, stream )
        //cudaMemcpyHostToDevice : direction explicite. Synchrone par rapport au host
        // bloque jusqu’à la fin du transfert PCIe. Pour un transfert asynchrone, utiliser cudaMemcpyAsync avec un stream
        #define GPU_MemcpyHostToDevice( device_ptr, host_ptr, size )        cudaMemcpy( device_ptr, host_ptr, size, cudaMemcpyHostToDevice )
        #define GPU_MemcpyDeviceToHost( host_ptr, device_ptr, size )        cudaMemcpy( host_ptr, device_ptr, size, cudaMemcpyDeviceToHost )
        #define GPU_MemcpyDeviceToDevice( device_ptr, stream, size )        cudaMemcpy( device_ptr, stream, size, cudaMemcpyDeviceToDevice )
    #else
        // OpenACC runtime allocator (default)
        #define GPU_Malloc( ptr, size )              *( ptr ) = acc_malloc( size )
        #define GPU_MallocAsync( ptr, size, stream ) *( ptr ) = acc_malloc( size )   // no async in OpenACC
        #define GPU_Free( ptr )                      acc_free( ptr )
        #define GPU_FreeAsync( ptr, stream )         acc_free( ptr )                 // no async in OpenACC
        #define GPU_MemcpyHostToDevice( device_ptr, host_ptr, size )        acc_memcpy_to_device( device_ptr, host_ptr, size )
        #define GPU_MemcpyDeviceToHost( host_ptr, device_ptr, size )        acc_memcpy_from_device( host_ptr, device_ptr, size )
        #define GPU_MemcpyDeviceToDevice( device_ptr, stream, size )        acc_memcpy_device( device_ptr, const_cast<void*>( static_cast<const void*>( stream ) ), size )
    #endif

#elif defined( SMILEI_ACCELERATOR_GPU_OMP )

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
    #if defined( HIP_MALLOC )
        // Explicit HIP allocator — best latency via hipMallocAsync pool
        #include <hip/hip_runtime.h>
        #define GPU_Malloc( ptr, size )              hipMalloc( ptr, size )
        #define GPU_MallocAsync( ptr, size, stream ) hipMallocAsync( ptr, size, stream )
        #define GPU_Free( ptr )                      hipFree( ptr )
        #define GPU_FreeAsync( ptr, stream )         hipFreeAsync( ptr, stream )
        #define GPU_MemcpyHostToDevice( device_ptr, host_ptr, size )        hipMemcpy( device_ptr, host_ptr, size, hipMemcpyHostToDevice )
        #define GPU_MemcpyDeviceToHost( host_ptr, device_ptr, size )        hipMemcpy( host_ptr, device_ptr, size, hipMemcpyDeviceToHost )
        #define GPU_MemcpyDeviceToDevice( device_ptr, stream, size )        hipMemcpy( device_ptr, stream, size, hipMemcpyDeviceToDevice )
    #else
        // OpenMP offload runtime allocator (default)
        #define GPU_Malloc( ptr, size )              *( ptr ) = omp_target_alloc( size, omp_get_default_device() )
        #define GPU_MallocAsync( ptr, size, stream ) *( ptr ) = omp_target_alloc( size, omp_get_default_device() )  // no async in OMP target alloc
        #define GPU_Free( ptr )                      omp_target_free( ptr, omp_get_default_device() )
        #define GPU_FreeAsync( ptr, stream )         omp_target_free( ptr, omp_get_default_device() )               // no async in OMP target free
        #define GPU_MemcpyHostToDevice( device_ptr, host_ptr, size )        omp_target_memcpy( device_ptr, host_ptr, size, 0, 0, omp_get_default_device(), omp_get_initial_device() )
        #define GPU_MemcpyDeviceToHost( host_ptr, device_ptr, size )        omp_target_memcpy( host_ptr, device_ptr, size, 0, 0, omp_get_initial_device(), omp_get_default_device() )
        #define GPU_MemcpyDeviceToDevice( device_ptr, stream, size )        omp_target_memcpy( device_ptr, stream, size, 0, 0, omp_get_default_device(), omp_get_default_device() )
    #endif
#endif



/*#if defined( SMILEI_ACCELERATOR_GPU_OMP )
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
#endif*/

namespace smilei {
    namespace tools {
        namespace gpu {
            /*void HostDeviceMemoryManagement::DoDeviceAllocate( std::size_t a_count, std::size_t an_object_size, void*& a_device_pointer)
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
            }*/
            void HostDeviceMemoryManagement::DoDeviceAllocate( std::size_t a_count, std::size_t an_object_size, void*& a_device_pointer )
            {
#if defined( SMILEI_ACCELERATOR_GPU_OMP ) || defined( SMILEI_ACCELERATOR_GPU_OACC )
                GPU_Malloc( &a_device_pointer, a_count * an_object_size );
                if( a_device_pointer == nullptr ) {
                    ERROR( "device allocation of " << a_count * an_object_size << " bytes failed" );
                }
#else
                SMILEI_UNUSED( a_count );
                SMILEI_UNUSED( an_object_size );
                SMILEI_UNUSED( a_device_pointer );
#endif
            }


            /*void HostDeviceMemoryManagement::DoDeviceAllocateAndCopyHostToDevice( void* a_host_pointer, std::size_t a_count, std::size_t an_object_size, void*& a_device_pointer )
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
            }*/
            void HostDeviceMemoryManagement::DoDeviceAllocateAndCopyHostToDevice( void* a_host_pointer, std::size_t a_count, std::size_t an_object_size, void*& a_device_pointer )
            {
#if defined( SMILEI_ACCELERATOR_GPU_OMP ) || defined( SMILEI_ACCELERATOR_GPU_OACC )
                GPU_Malloc( &a_device_pointer, a_count * an_object_size );
                if( a_device_pointer == nullptr ) {
                    ERROR( "device allocation of " << a_count * an_object_size << " bytes failed" );
                }
                GPU_MemcpyHostToDevice( a_device_pointer, a_host_pointer, a_count * an_object_size );
#else
                SMILEI_UNUSED( a_host_pointer );
                SMILEI_UNUSED( a_count );
                SMILEI_UNUSED( an_object_size );
                SMILEI_UNUSED( a_device_pointer );
#endif
            }


            /*void HostDeviceMemoryManagement::DoCopyHostToDevice( void* a_host_pointer, std::size_t a_count, std::size_t an_object_size, void* a_device_pointer )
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
            }*/
            void HostDeviceMemoryManagement::DoCopyHostToDevice( void* a_host_pointer, std::size_t a_count, std::size_t an_object_size, void* a_device_pointer )
            {
#if defined( SMILEI_ACCELERATOR_GPU_OMP ) || defined( SMILEI_ACCELERATOR_GPU_OACC )
                GPU_MemcpyHostToDevice( a_device_pointer, a_host_pointer, a_count * an_object_size );
#else
                SMILEI_UNUSED( a_host_pointer );
                SMILEI_UNUSED( a_count );
                SMILEI_UNUSED( an_object_size );
                SMILEI_UNUSED( a_device_pointer );
#endif
            }


            /*void HostDeviceMemoryManagement::DoCopyDeviceToHost( void* a_host_pointer, std::size_t a_count, std::size_t an_object_size, void* a_device_pointer )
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
            }*/
            void HostDeviceMemoryManagement::DoCopyDeviceToHost( void* a_host_pointer, std::size_t a_count, std::size_t an_object_size, void* a_device_pointer )
            {
#if defined( SMILEI_ACCELERATOR_GPU_OMP ) || defined( SMILEI_ACCELERATOR_GPU_OACC )
                GPU_MemcpyDeviceToHost( a_host_pointer, a_device_pointer, a_count * an_object_size );
#else
                SMILEI_UNUSED( a_host_pointer );
                SMILEI_UNUSED( a_count );
                SMILEI_UNUSED( an_object_size );
                SMILEI_UNUSED( a_device_pointer );
#endif
            }


            /*void HostDeviceMemoryManagement::DoCopyDeviceToHostAndDeviceFree( void* a_host_pointer, std::size_t a_count, std::size_t an_object_size, void*& a_device_pointer )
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
            }*/
            void HostDeviceMemoryManagement::DoCopyDeviceToHostAndDeviceFree( void* a_host_pointer, std::size_t a_count, std::size_t an_object_size, void*& a_device_pointer )
            {
#if defined( SMILEI_ACCELERATOR_GPU_OMP ) || defined( SMILEI_ACCELERATOR_GPU_OACC )
                GPU_MemcpyDeviceToHost( a_host_pointer, a_device_pointer, a_count * an_object_size );
                GPU_Free( a_device_pointer );
                a_device_pointer = nullptr;
#else
                SMILEI_UNUSED( a_host_pointer );
                SMILEI_UNUSED( a_count );
                SMILEI_UNUSED( an_object_size );
                SMILEI_UNUSED( a_device_pointer );
#endif
            }


            /*void HostDeviceMemoryManagement::DoDeviceFree( void*& a_device_pointer)//, std::size_t a_count, std::size_t an_object_size )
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
            }*/
            void HostDeviceMemoryManagement::DoDeviceFree( void*& a_device_pointer )
            {
#if defined( SMILEI_ACCELERATOR_GPU_OMP ) || defined( SMILEI_ACCELERATOR_GPU_OACC )
                GPU_Free( a_device_pointer );
                a_device_pointer = nullptr;
#else
                SMILEI_UNUSED( a_device_pointer );
#endif
            }


            /*void HostDeviceMemoryManagement::DoDeviceMemoryCopy( void* a_destination, const void* a_source, std::size_t a_count, std::size_t an_object_size ) // to be removed since it is a duplicate of copy HtoD and DtoH 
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
            }*/
            void HostDeviceMemoryManagement::DoDeviceMemoryCopy( void* a_destination, const void* a_source, std::size_t a_count, std::size_t an_object_size ) // to be removed since it is a duplicate of copy HtoD and DtoH 
            {
#if defined( SMILEI_ACCELERATOR_GPU_OMP ) || defined( SMILEI_ACCELERATOR_GPU_OACC )
                GPU_MemcpyDeviceToDevice( a_destination, a_source, a_count * an_object_size );
#else
                std::memcpy( a_destination, a_source, a_count * an_object_size );
#endif
            }


            /*void HostDeviceMemoryManagement::DoresizeDeviceBuffer( void*& a_device_ptr, std::size_t old_size, std::size_t new_size, std::size_t element_size )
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
            }*/
            void HostDeviceMemoryManagement::DoresizeDeviceBuffer( void*& a_device_ptr, std::size_t old_size, std::size_t new_size, std::size_t element_size )
            {
                if( new_size == old_size ) {
                    return;
                }

#if defined( SMILEI_ACCELERATOR_GPU_OMP ) || defined( SMILEI_ACCELERATOR_GPU_OACC )
                void* new_device_ptr = nullptr;
                GPU_Malloc( &new_device_ptr, new_size * element_size );

                if( a_device_ptr != nullptr && new_device_ptr != nullptr ) {
                    const std::size_t copy_count = std::min( old_size, new_size );
                    GPU_MemcpyDeviceToDevice( new_device_ptr, a_device_ptr, copy_count * element_size );
                }

                if( a_device_ptr != nullptr ) {
                    GPU_Free( a_device_ptr );
                }

                a_device_ptr = new_device_ptr;
#endif
            }

        } // namespace gpu
    }     // namespace tools
} // namespace smilei

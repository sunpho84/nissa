#ifndef _CUDA_HPP
#define _CUDA_HPP

#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include <algorithm>

#include <base/memory_manager.hpp>
#include <routines/mpi_routines.hpp>

#include <geometry/geometry_lx.hpp>

namespace nissa
{
  /// Number of cuda device
  inline int nCudaDevices;
  
  /// Id of the current cuda device
  inline int iCudaDevice;
  
  /// Properties of the curren device
  inline cudaDeviceProp deviceProp;
  
  /// Initialize cuda
  inline void init_cuda()
  {
    if(cudaGetDeviceCount(&nCudaDevices)!=cudaSuccess)
      CRASH("no CUDA enabled device");
    
    // Every rank lists its devices only at high verbosity: their output, buffered, would otherwise
    // pile up at the end of the log
    MASTER_PRINTF("Number of CUDA enabled devices on rank[%d] (%s) : %d\n",rank,MPI_get_processor_name().c_str(),nCudaDevices);
    for(int i=0;i<nCudaDevices;i++)
      {
	cudaGetDeviceProperties(&deviceProp,i);
	if(VERBOSITY_LV3)
	  printf(" rank %d CUDA Enabled device %d/%d: %d.%d\n",rank,i,nCudaDevices,deviceProp.major,deviceProp.minor);
      }
    //assumes that if we are seeing multiple gpus, there are nDevices ranks to attach to each of it
    if(nCudaDevices!=1)
      {
	iCudaDevice=rank%nCudaDevices;
	DECRYPT_CUDA_ERROR(cudaSetDevice(iCudaDevice),"Unable to set device %d",iCudaDevice);
      }
  }
  
  /// Bound a one-dimensional block by kernel and active-device resource limits
  /// Dynamic shared memory is sharedBytesPerThread*blockSize, in addition to static storage
  /// Use the default shared-memory budget without opting into larger per-block allocations
  /// Callers may cache the result while the active device and kernel attributes stay fixed
  template <typename Kernel>
  inline int cudaBlockSizeLimit(const Kernel kernel,
                                const size_t sharedBytesPerThread=0)
  {
    cudaFuncAttributes attributes{};
    DECRYPT_CUDA_ERROR(cudaFuncGetAttributes(&attributes,kernel),"CUDA block-size kernel attributes");
    int device=0;
    DECRYPT_CUDA_ERROR(cudaGetDevice(&device),"CUDA block-size device");
    cudaDeviceProp properties{};
    DECRYPT_CUDA_ERROR(cudaGetDeviceProperties(&properties,device),"CUDA block-size device properties");
    int limit=std::min(attributes.maxThreadsPerBlock,properties.maxThreadsPerBlock);
    
    if(sharedBytesPerThread!=0)
      {
        const size_t available=
          attributes.sharedSizeBytes>=properties.sharedMemPerBlock?0:
          properties.sharedMemPerBlock-attributes.sharedSizeBytes;
        const size_t dynamicAvailable=
          std::min(available,static_cast<size_t>(attributes.maxDynamicSharedSizeBytes));
        limit=static_cast<int>(std::min(static_cast<size_t>(limit),dynamicAvailable/sharedBytesPerThread));
      }
    
    return limit;
  }
  
  /// Returns the cudaMemcpyKind corresponding to the required copy from/to
  template <MemorySpace TO,
	    MemorySpace FROM>
  inline cudaMemcpyKind memcpyKindForCopy;
  
  /// Returns the cudaMemcpyKind corresponding to the CPU-CPU copy
  template <>
  inline cudaMemcpyKind memcpyKindForCopy<MemorySpace::CPU,MemorySpace::CPU> =
    cudaMemcpyHostToHost;
  
  /// Returns the cudaMemcpyKind corresponding to the CPU-GPU copy
  template <>
  inline cudaMemcpyKind memcpyKindForCopy<MemorySpace::GPU,MemorySpace::CPU> =
    cudaMemcpyHostToDevice;
  
  /// Returns the cudaMemcpyKind corresponding to the GPU-CPU copy
  template <>
  inline cudaMemcpyKind memcpyKindForCopy<MemorySpace::CPU,MemorySpace::GPU> =
    cudaMemcpyDeviceToHost;
  
  /// Returns the cudaMemcpyKind corresponding to the GPU-GPU copy
  template <>
  inline cudaMemcpyKind memcpyKindForCopy<MemorySpace::GPU,MemorySpace::GPU> =
    cudaMemcpyDeviceToDevice;
}

#endif

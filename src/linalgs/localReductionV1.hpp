#ifndef _LOCAL_REDUCTION_V1_HPP
#define _LOCAL_REDUCTION_V1_HPP

#include "base/memory_manager.hpp"
#include "threads/threads.hpp"

namespace nissa
{
  /// Original destructive pairwise reduction, retained for numerical and performance comparison
  template <typename T,
	    typename B,
	    typename Op>
  void locReduceV1(T* loc_res,
		 B& buf,
		 int64_t n,
		 const int nslices,
		 Op&& op)
  {
    if(n%nslices)
      CRASH("number of elements %ld not divisible by number of slices %d",n,nslices);
    
    const int64_t nori_per_slice=n/nslices;
    int64_t nper_slice=n/nslices;
    VERBOSITY_LV3_MASTER_PRINTF("n: %ld, nslices: %d, nori_per_slice: %ld nper_slice: %ld\n",n,nslices,nori_per_slice,nper_slice);
    
    // const double init_time=take_time();
    while(nper_slice>1)
      {
	const int64_t stride=(nper_slice+1)/2;
	const int64_t nreductions_per_slice=nper_slice/2;
	const int64_t nreductions=nreductions_per_slice*nslices;
	VERBOSITY_LV3_MASTER_PRINTF("nper_slice: %ld, stride: %ld, nreductions_per_slice: %ld, nreductions: %ld \n",nper_slice,stride,nreductions_per_slice,nreductions);
	
	PAR_ON_MEMORY_SPACE(B::memorySpace,
			    0,
			    nreductions,
			    CAPTURE(nslices,
				    stride,
				    nori_per_slice,
				    op,
				    TO_WRITE(buf)),
			    ireduction,
	  {
	    const int64_t islice=ireduction%nslices;
	    const int64_t ireduction_in_slice=ireduction/nslices;
	    const int64_t first=ireduction_in_slice+nori_per_slice*islice;
	    const int64_t second=first+stride;
	    
	    op(buf[first],buf[second]);
	  });
	  
	nper_slice=stride;
      }
    
    // MASTER_PRINTF("reduction ended, took %lg s\n",take_time()-init_time);
    
    using Fund=typename B::Fund;
    for(int islice=0;islice<nslices;islice++)
      for(int component=0;component<B::nInternalDegs;component++)
        {
#ifdef USE_CUDA
          if constexpr(B::memorySpace==MemorySpace::GPU)
            DECRYPT_CUDA_ERROR(cudaMemcpy(reinterpret_cast<Fund*>(&loc_res[islice])+component,
                                         buf.template getPtrTo<MemorySpace::GPU>(islice*nori_per_slice,component),
                                         sizeof(Fund),cudaMemcpyDeviceToHost),
                               "Local reduction v1 result transfer");
          else
#endif
            reinterpret_cast<Fund*>(&loc_res[islice])[component]=buf(islice*nori_per_slice,component);
        }
  }
  
}

#endif

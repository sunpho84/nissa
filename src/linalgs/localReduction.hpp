#ifndef _LOCAL_REDUCTION_HPP
#define _LOCAL_REDUCTION_HPP

#include "localReductionV1.hpp"
#include "localReductionV2.hpp"

namespace nissa
{
  /// Apply a field reduction functor independently to each scalar component
  template <typename T,
            typename F>
  struct ComponentwiseReduction
  {
    /// Operation on the field's fundamental value type
    F op;
    
    /// Accept native arrays and layout-aware field proxies alike
    template <typename A,
              typename B>
    CUDA_HOST_AND_DEVICE void operator()(A&& out,
					 const B& in) const
    {
      if constexpr(std::is_array_v<T>)
        for(size_t i=0;i<std::extent_v<T>;i++)
          ComponentwiseReduction<std::remove_extent_t<T>,F>{op}(out[i],in[i]);
      else
        op(out,in);
    }
  };
  
  /// Local algorithm only; the global MPI collective is shared by both versions
  enum class LocalReductionVersion{V1=1,V2=2};
  
  /// Default local reduction algorithm
  inline constexpr int defaultLocalReductionVersion=1;
  
  /// Local algorithm selected through nissa_config
  inline int local_reduction_version=defaultLocalReductionVersion;
  
  /// Return the configured local reduction algorithm
  inline LocalReductionVersion localReductionVersion()
  {
    if(local_reduction_version!=1 and local_reduction_version!=2)
      CRASH("local_reduction_version must be 1 or 2 (received %d)",local_reduction_version);
    
    return static_cast<LocalReductionVersion>(local_reduction_version);
  }
  
  /// Reduce equal nonempty slices using the selected associative, commutative operation
  /// V1 consumes its input; V2 preserves it except for its explicitly reported type fallback
  template <typename T,
            typename B,
            typename Op>
  void locReduce(T* result,
                 B& buffer,
                 const int64_t n,
                 const int nslices,
                 Op&& op,
                 const LocalReductionVersion version=localReductionVersion())
  {
    if(nslices<=0 or n<=0 or n%nslices!=0)
      CRASH("Local reduction requires positive n and slices with n divisible by slices (n=%ld, slices=%d)",n,nslices);
    
    if(version==LocalReductionVersion::V1)
      locReduceV1(result,buffer,n,nslices,op);
    else if(version==LocalReductionVersion::V2)
      locReduceV2(result,buffer,n,nslices,op);
    else
      CRASH("Unsupported local reduction version");
  }
}

#endif

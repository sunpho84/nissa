#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include <map>
#include <utility>

#include "base/chrono_history.hpp"
#include "base/debug.hpp"
#ifdef USE_QUDA
# include "base/quda_bridge.hpp"
#endif

namespace nissa
{
  namespace
  {
    /// Index of the first history of each pair of factor and pseudofermion, the second following it
    std::map<std::pair<size_t,size_t>,int> chronoIndices;
  }
  
  ChronoHistoryPair chrono_histories_of_factor(const size_t ifactor,
					       const size_t ipf,
					       const int maxDim)
  {
    if(maxDim<0)
      CRASH("ChronoMaxDim must not be negative, received %d",maxDim);
    
    if(maxDim==0)
      return {};
    
    const auto [it,created]=
      chronoIndices.try_emplace({ifactor,ipf},2*(int)chronoIndices.size());
    if(created and it->second+1>=maxNChronoHistories)
      CRASH("%d chronological histories are needed for factor %zu, pseudofermion %zu, at most %d are available",
	    it->second+2,ifactor+1,ipf+1,maxNChronoHistories);
    
    return {ChronoHistory{it->second,maxDim},ChronoHistory{it->second+1,maxDim}};
  }
  
  void flush_chrono_histories()
  {
#ifdef USE_QUDA
    if(use_quda)
      for(const auto& [key,index] : chronoIndices)
	for(int sign=0;sign<2;sign++)
	  flushChronoQuda(index+sign);
#endif
  }
}

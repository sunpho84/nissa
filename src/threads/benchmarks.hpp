#ifndef _BENCHMARKS_HPP
#define _BENCHMARKS_HPP

#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include <cmath>
#include <cstdlib>
#include <functional>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "base/debug.hpp"
#include "io/input.hpp"
#include "routines/ios.hpp"
#include "routines/math_routines.hpp"

namespace nissa
{
  /// Type representing an action to be carried out at benchmark begin/end
  using BenchmarkAction=
    std::function<void(void)>;
  
  /// Type representing the list of actions to be carried out at benchmark begin/end
  using BenchmarkActions=
    std::vector<std::function<void(void)>>;
  
  /// List of actions to be carried out at benchmark begin
  inline BenchmarkActions benchmarkBeginActions;
  
  /// List of actions to be carried out at benchmark end
  inline BenchmarkActions benchmarkEndActions;
  
  /// Suppress hook ownership and execution during backup/restore or independent field copies
  inline bool doNotBackupDuringBenchmark;
  
  /// Stores the info of a kernel
  struct KernelInfo
  {
    /// Name of the kernel
    std::string name;
    
    /// Creates from the name, file and line
    KernelInfo(const std::string& name) :
      name(name)
    {
    }
    
    /// Default move constructor
    KernelInfo(KernelInfo&&)=default;
  };
  
  /// Stores the statistics of execution of a kernel, and the optimal block size to execute
  struct KernelSizeLaunchParsStat
  {
    /// Total execution time
    double totalTime{0.0};
    
    /// Number of invokation
    size_t nInvoke{0};
    
    /// Optimal block size for execution
    int optimalBlockSize{0};
  };

  /// Reason for stopping the timing of one block size
  enum struct TuningStopReason
  {
    /// The measured mean reached the requested precision
    Stable,

    /// The time budget was exhausted
    TimeLimit,

    /// The maximum number of launches was reached
    IterationLimit
  };

  /// Return a concise description of a tuning stop reason
  inline const char* tuningStopReasonName(const TuningStopReason reason)
  {
    switch(reason)
      {
      case TuningStopReason::Stable:
        return "stable";

      case TuningStopReason::TimeLimit:
        return "time-limit";

      case TuningStopReason::IterationLimit:
        return "iteration-limit";
      }

    CRASH("Unknown tuning stop reason");
  }

  /// Info, statistics and parameters to launch a kernel
  struct KernelInfoLaunchParsStat
  {
    /// Kernel info
    KernelInfo info;
    
    /// Statistics of execution of each individiual launch size
    std::map<int64_t,KernelSizeLaunchParsStat> launchParsStatList;
    
    /// Constructor from name, file and line
    KernelInfoLaunchParsStat(const std::string& name) :
      info(name),
      launchParsStatList()
    {
    }
  };
  
  /// Stores the info, statistics and parameters to launch a kernel
  inline std::vector<KernelInfoLaunchParsStat> kernelInfoLaunchParsStats;
  
  /// Reuse persisted workload identities, regardless of registration order
  inline int registerTunedWorkload(const std::string& name)
  {
    size_t id=0;
    while(id<kernelInfoLaunchParsStats.size() and kernelInfoLaunchParsStats[id].info.name!=name)
      id++;
    
    if(id==kernelInfoLaunchParsStats.size())
      kernelInfoLaunchParsStats.emplace_back(name);
    
    return static_cast<int>(id);
  }
  
  /// Select whether tuning consumes the pending field backup and restoration hooks
  enum struct TuningBackupPolicy
  {
    /// Preserve ordinary parallel-loop backup behavior
    RegisteredHooks,
    
    /// Leave pending hooks untouched for read-only or independently restored workloads
    None
  };
  
  /// Default launch description for a single linear parallel loop
  struct LinearLaunchGeometry
  {
    /// Describe the grid outside the measured interval
    std::string operator()(const int64_t size,
                           const int blockSize) const
    {
      return "grid="+std::to_string(size>0?1+(size-1)/blockSize:0);
    }
  };
  
  /// Overhead of the benchmark
  inline std::pair<double,double> benchOverhead;
  
  /// Compute and stores the benchmark overhead
  inline std::pair<double,double> estimateBenchOverhead()
  {
    double x=0.0;
    
    double x2=0.0;
    
    const int nt=1000;
    for(int t=0;t<nt;t++)
      {
	const double i=take_time();
	
	const double e=take_time();
	
	const double d=e-i;
	
	x+=d;
	
	x2+=d*d;
      }
    
    x/=nt;
    
    x2/=nt;
    
    x2-=x*x;
    
    return std::make_pair(x,sqrt(x2/(nt-1)));
  }
  
  /// Name of the file used to store the tuned kernel info
  constexpr char tunedKernelInfoFileName[]=
    "autoTunedKernelInfo.snf";
  
  /// Stores the tuned kernel info
  inline void storeTunedKernelsInfo()
  {
    FILE* fout=open_file(tunedKernelInfoFileName,"w");
    
    master_fprintf(fout,"%zu\n",kernelInfoLaunchParsStats.size());
    for(const auto& [kernelInfo,kernelLaunchParsStats] :  kernelInfoLaunchParsStats)
      {
	master_fprintf(fout,"%s %zu\n",kernelInfo.name.c_str(),kernelLaunchParsStats.size());
	for(const auto& u : kernelLaunchParsStats)
	  master_fprintf(fout,"%ld %d\n",u.first,u.second.optimalBlockSize);
      }
    
    close_file(fout);
  }
  
  /// Tries to load the tuned kernel info
  inline void tryLoadTunedKernelsInfo()
  {
    if(not fileExists(tunedKernelInfoFileName))
      {
	MASTER_PRINTF("%s file not found, ignoring load tuned parameters\n",tunedKernelInfoFileName);
	return ;
      }
    
    FILE* fin=
      open_file(tunedKernelInfoFileName,"r");
    
    /// hack
    FILE* back=input_global;
    input_global=fin;
    
    /// Read the number of tuned kernels
    int n;
    read_int(&n);
    MASTER_PRINTF("Found %d tuned kernels\n",n);
    
    for(int i=0;i<n;i++)
      {
	/// Read the kernel name
	char name[1024];
	read_str(name,1024);
	
	/// Read the number of tuned suzes
	int nSizes;
	read_int(&nSizes);
	
	kernelInfoLaunchParsStats.emplace_back(name);
	
	for(int i=0;i<nSizes;i++)
	  {
	    /// Read the loop length
	    int64_t loopLength;
	    read_int64_t(&loopLength);
	    
	    /// Read the optimal block size
	    int optimalBlockSize;
	    read_int(&optimalBlockSize);
	    
	    kernelInfoLaunchParsStats.back().launchParsStatList[loopLength].optimalBlockSize=optimalBlockSize;
	  }
      }
    
    VERBOSITY_LV3_MASTER_PRINTF("-------- List of tuned kernels --------\n");
    int id=0;
    for(const auto& [kernelInfo,kernelLaunchParsStats] :  kernelInfoLaunchParsStats)
      {
	VERBOSITY_LV3_MASTER_PRINTF("| %d - %s %zu\n",id,kernelInfo.name.c_str(),kernelLaunchParsStats.size());
	for([[maybe_unused]] const auto& u : kernelLaunchParsStats)
	  VERBOSITY_LV3_MASTER_PRINTF("|| %ld %d\n",u.first,u.second.optimalBlockSize);
	id++;
      }
    VERBOSITY_LV3_MASTER_PRINTF("-------------------\n");
    
    close_file(fin);
    input_global=back;
  }
  
  /// Nesting depth of CUDA parallel loops, also reported by the workload tuner
  inline int insideParallelFor;
  
  /// Read the tuning trace switch once, sharing its cached value across kernel types
  inline bool getTraceLaunch()
  {
    static const bool traceLaunches=
      getExternalPar<bool>("NISSA_TUNING_TRACE","enable tracing of the kernel benchmark");
    
    return traceLaunches;
  }
  
  /// Fetches the optimal block size in the archive, or tunes the kernel
  template <typename F,
            typename Geometry=LinearLaunchGeometry>
  int getOptimalBlockSize(const int kernelId,
                          const int64_t loopLength,
                          const int minBlockSize,
                          const int maxBlockSize,
                          const F& launch,
                          const TuningBackupPolicy backupPolicy=TuningBackupPolicy::RegisteredHooks,
                          const Geometry& geometry=Geometry{})
  {
    /// Decide whether to print
    const bool print=
      (VERBOSITY_LV3
       and rank==0);
    
    if(minBlockSize<=0 or (minBlockSize&(minBlockSize-1))!=0 or maxBlockSize<minBlockSize)
      CRASH("Invalid tuning block-size range [%d;%d]",minBlockSize,maxBlockSize);
    
    const auto re=
      kernelInfoLaunchParsStats[kernelId].launchParsStatList.try_emplace(loopLength);
    
    /// Determine if tuned needs to be done or not
    const bool toBeTuned=
      re.second;
    
    int optimalBlockSize=re.first->second.optimalBlockSize;
    
    /// A reference block size
    const int defaultBlockSize=128;
    
    /// RunTime for default block size
    double defaultBlockRunTime=0.0;
    
    if(print)
      printf("ToBeTuned: %d\n",toBeTuned);
    
    if(toBeTuned)
      {
        // Callbacks may register nested workloads and reallocate the registry
        const std::string name=kernelInfoLaunchParsStats[kernelId].info.name;
        
	/// Detailed launch diagnostics are opt-in because flushing perturbs tuning execution
	const bool traceLaunches=getTraceLaunch();
	
	/// Bracket each synchronous launch and measure its time without diagnostic output
	const auto measuredLaunch=
	  [&](const int blockSize,
	      const char* phase,
	      const int iteration)
	  {
	    if(traceLaunches)
	      {
		MASTER_PRINTF("NISSA tuning rank=%d kernel=\"%s\" loop=%ld block=%d %s phase=%s iteration=%d state=begin\n",
			      rank,name.c_str(),loopLength,blockSize,
			      geometry(loopLength,blockSize).c_str(),phase,iteration);
		fflush(stdout);
	      }
	    
	    const double start=take_time();
	    launch(blockSize);
	    const double elapsed=take_time()-start;
	    
	    if(traceLaunches)
	      {
		MASTER_PRINTF("NISSA tuning rank=%d kernel=\"%s\" loop=%ld block=%d %s phase=%s iteration=%d state=complete seconds=%.17g\n",
			      rank,name.c_str(),loopLength,blockSize,
			      geometry(loopLength,blockSize).c_str(),phase,iteration,elapsed);
		fflush(stdout);
	      }
	    
	    return elapsed;
	  };
	
	if(print)
	  printf("Benchmarking kernel %s for loop size %ld, doNotBackupDuringBenchmark: %d, insideParallelFor: %d\n",
		 name.c_str(),loopLength,doNotBackupDuringBenchmark,insideParallelFor);
	
	// Decide ownership once: a suppressed or read-only call leaves pending hooks untouched
	const bool useBackupHooks=
	  backupPolicy==TuningBackupPolicy::RegisteredHooks and not doNotBackupDuringBenchmark;
	BenchmarkActions restoreHooks;
	if(useBackupHooks)
	  {
	    const auto backupHooks=std::move(benchmarkBeginActions);
	    restoreHooks=std::move(benchmarkEndActions);
	    benchmarkBeginActions.clear();
	    benchmarkEndActions.clear();
	    
	    doNotBackupDuringBenchmark=true;
	    for(const BenchmarkAction& backup : backupHooks)
	      backup();
	    doNotBackupDuringBenchmark=false;
	  }
	
	optimalBlockSize=0;
	
	/// Repeat cheap candidates for precision and limit time spent on expensive ones
	const int minBench=5;
	const int maxBench=100;
	const double minMeasuredSeconds=0.2;
	const double maxMeasuredSeconds=2.0;
	const double maxRelativeStandardError=0.05;
	
	/// Minimal runtime for the kernel
	double minRunTime=0.0;
	
	/// Stop reason for the selected block size
	TuningStopReason tuningStopReason=TuningStopReason::IterationLimit;
	
	if(print)
	  printf("starting test with block size of powers of two in the range [%d;%d]\n",minBlockSize,maxBlockSize);
	for(int testBlockSize=minBlockSize;testBlockSize<=maxBlockSize;testBlockSize*=2)
	  {
	    // warmup
	    measuredLaunch(testBlockSize,"warmup",0);
	    
	    /// Accumulate the launch times without storing them individually
	    RunningStatistics timing;
	    bool stable=false;
	    while(timing.nEstimates<maxBench and
		  (timing.nEstimates<minBench or (not stable and timing.sum<maxMeasuredSeconds)))
	      {
		const double elapsed=measuredLaunch(testBlockSize,"timed",timing.nEstimates);
		timing.push(elapsed);
		
		if(timing.nEstimates>=minBench and timing.sum>=minMeasuredSeconds and timing.average()>0.0)
		  stable=timing.standardError()<=maxRelativeStandardError*timing.average();
	      }
	    
	    const double runTime=timing.average();
	    
	    /// The stable result takes precedence if limits were reached on the same launch
	    TuningStopReason stopReason;
	    if(stable)
	      stopReason=TuningStopReason::Stable;
	    else if(timing.sum>=maxMeasuredSeconds)
	      stopReason=TuningStopReason::TimeLimit;
	    else
	      stopReason=TuningStopReason::IterationLimit;
	    
	    if(optimalBlockSize==0 or minRunTime>runTime)
	      {
		optimalBlockSize=testBlockSize;
		minRunTime=runTime;
		tuningStopReason=stopReason;
	      }
	    
	    if(testBlockSize==defaultBlockSize)
	      defaultBlockRunTime=runTime;
	    
	    VERBOSITY_LV1_MASTER_PRINTF("Benchmarked kernel %s, loop %ld, block size %d: mean %lg s from %zu launches (%.3g s total), status=%s\n",
				  name.c_str(),loopLength,testBlockSize,runTime,timing.nEstimates,timing.sum,tuningStopReasonName(stopReason));
	  }
	
	// Pair restoration with the ownership decision made before the trials
	if(useBackupHooks)
	  {
	    doNotBackupDuringBenchmark=true;
	    for(const BenchmarkAction& restore : restoreHooks)
	      restore();
	    doNotBackupDuringBenchmark=false;
	  }
	
	if(defaultBlockRunTime>0.0)
	  VERBOSITY_LV1_MASTER_PRINTF("Tuned kernel %s for loop length %ld, optimal block size: %d, minimal time: %lg s, status=%s, time with default block size (%d) would have been %lg s, saved time: %lg %c\n",
				      name.c_str(),loopLength,optimalBlockSize,minRunTime,tuningStopReasonName(tuningStopReason),defaultBlockSize,defaultBlockRunTime,(1-minRunTime/defaultBlockRunTime)*100,'%');
	else
	  VERBOSITY_LV1_MASTER_PRINTF("Tuned kernel %s for loop length %ld, optimal block size: %d, minimal time: %lg s, status=%s\n",
				      name.c_str(),loopLength,optimalBlockSize,minRunTime,tuningStopReasonName(tuningStopReason));
	
	kernelInfoLaunchParsStats[kernelId].launchParsStatList[loopLength].optimalBlockSize=optimalBlockSize;
	storeTunedKernelsInfo();
      }
    else
      if(print)
	printf("Retrieved optimalBlockSize %d, nInvoke: %ld\n",
	       optimalBlockSize,kernelInfoLaunchParsStats[kernelId].launchParsStatList[loopLength].nInvoke);
    
    return optimalBlockSize;
  }
  
  /// Tune and execute any synchronous workload, counting only its production invocation
  /// Benchmark and production callbacks may differ, for example by a blocking result transfer
  /// Callers own allocations and completion; geometry describes their launches only for tracing
  template <typename Benchmark,
            typename Production,
            typename Geometry=LinearLaunchGeometry>
  void runTunedWorkload(const int id,
                        const int64_t size,
                        const int minBlockSize,
                        const int maxBlockSize,
                        const Benchmark& benchmark,
                        const Production& production,
                        const TuningBackupPolicy backupPolicy=TuningBackupPolicy::RegisteredHooks,
                        const Geometry& geometry=Geometry{})
  {
    const int blockSize=
      getOptimalBlockSize(id,size,minBlockSize,maxBlockSize,benchmark,backupPolicy,geometry);
    
    if(blockSize<minBlockSize or blockSize>maxBlockSize or (blockSize&(blockSize-1))!=0)
      CRASH("Invalid cached block size %d (allowed [%d;%d])",blockSize,minBlockSize,maxBlockSize);
    
    VERBOSITY_LV3_MASTER_PRINTF("Launching workload %s with optimal blocksize %d\n",
                                kernelInfoLaunchParsStats[id].info.name.c_str(),blockSize);
    const double begin=take_time();
    production(blockSize);
    const double elapsed=take_time()-begin;
    auto& stat=kernelInfoLaunchParsStats[id].launchParsStatList[size];
    stat.totalTime+=elapsed;
    stat.nInvoke++;
    VERBOSITY_LV3_MASTER_PRINTF(" finished in %lg s\n",elapsed);
  }
}

#endif

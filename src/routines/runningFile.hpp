#ifndef _RUNNING_FILE_HPP
#define _RUNNING_FILE_HPP

#include <atomic>
#include <cstdio>
#include <ctime>
#include <filesystem>
#include <string>
#include <sys/stat.h>

#include "base/debug.hpp"
#include "base/recurringWork.hpp"
#include "routines/ios.hpp"
#include "routines/mpi_routines.hpp"

namespace nissa
{
  /// Whether an operation involves all the ranks or only the calling one
  enum class Collectiveness{COLLECTIVE,LOCAL};
  
  /// Try to remove a file from the master rank
  ///
  /// A collective call broadcasts the return code, so all the ranks must call it; a local one
  /// skips the broadcast, so that a single rank can call it, as the crash cleanup does, and
  /// returns the code on the master rank and zero on the others
  inline int tryRemove(const std::string& path,
		       const std::string& descr,
		       const Collectiveness collectiveness=Collectiveness::COLLECTIVE)
  {
    int rc{};
    
    if(is_master_rank())
      {
	rc=remove(path.c_str());
	
	if(rc==0)
	  fprintf(stderr,"Successfully removed %s file %s\n",descr.c_str(),path.c_str());
	else
	  fprintf(stderr,"Impossible to remove %s file %s, returned %d instead of 0\n",descr.c_str(),path.c_str(),rc);
      }
    
    if(collectiveness==Collectiveness::COLLECTIVE)
      rc=broadcast(rc);
    
    return rc;
  }
  
  /// File marking that a job is running, holding the random tag of the job
  ///
  /// The master rank refreshes it in the background, and a file older than twice the refresh
  /// interval is taken to be abandoned. The file is removed when released, and by the crashing
  /// rank on a crash
  struct RunningFile
  {
    /// Path of the file, set when taking it
    std::string path;
    
    /// Refresh interval in seconds; with 0 the file is not refreshed and never counts as recent
    int updateTime{60};
    
    /// Whether the file exists and was refreshed less than twice the interval ago
    bool isRecent() const
    {
      if(updateTime==0)
	return false;
      
      int res{};
      
      if(is_master_rank())
	{
	  struct stat result;
	  
	  if(stat(path.c_str(),&result)!=0)
	    CRASH("Unable to get the stats for runfile %s",path.c_str());
	  
	  const double d=
	    difftime(time(0),result.st_mtime);
	  
	  res=d<2*updateTime;
	}
      
      return broadcast(res);
    }
    
    /// Set the path, and write the tag in it, returning whether it was written
    bool take(const std::string& _path)
    {
      path=_path;
      
      if(not tagged)
	{
	  lock.init();
	  tagged=true;
	}
      
      return lock.try_lock(path);
    }
    
    /// Verify that no other job overwrote the tag since take, then set the crash cleanup and
    /// start refreshing the file
    bool confirm()
    {
      if(not lock.check_lock())
	return false;
      
      crashOwner=this;
      crashHook=removeOnCrash;
      if(is_master_rank() and updateTime!=0)
	{
	  refreshFailed=false;
	  refresh.start(std::chrono::seconds(updateTime),[this](){return touch();});
	}
      
      return true;
    }
    
    /// Stop refreshing the file, without removing it
    void stopRefresh()
    {
      refresh.stop();
    }
    
    /// Report a background refresh failure, collectively
    void requireHealthy()
    {
      if(broadcast(refreshFailed.load()))
	CRASH("Running file '%s' could not be refreshed",path.c_str());
    }
    
    /// Stop the refresh, remove the file and the crash cleanup, and report a refresh failure,
    /// collectively
    void release()
    {
      remove(Collectiveness::COLLECTIVE);
      crashOwner=nullptr;
      crashHook=nullptr;
      requireHealthy();
    }
    
  private:
    
    /// Tag of the job
    lock_file_t<uint64_t> lock;
    
    /// Whether the tag was generated
    bool tagged{false};
    
    /// Background refresh, started only on the master rank
    RecurringWork refresh;
    
    /// Filesystem failures are reported collectively by the main thread
    std::atomic<bool> refreshFailed{false};
    
    /// File removed by the crash cleanup
    static inline RunningFile* crashOwner{nullptr};
    
    /// Stop the refresh and remove the file, with the given collectiveness of tryRemove
    void remove(const Collectiveness collectiveness)
    {
      // The worker must stop before its file is removed
      refresh.stop();
      tryRemove(path,"running",collectiveness);
    }
    
    /// Refresh the file without MPI or throwing filesystem operations
    bool touch()
    {
      std::error_code error;
      std::filesystem::last_write_time(path,std::filesystem::file_time_type::clock::now(),error);
      
      if(error)
	{
	  refreshFailed=true;
	  std::fprintf(stderr,"Cannot refresh running file '%s': %s\n",path.c_str(),error.message().c_str());
	}
      else
	{
	  std::fprintf(stdout,"Updating running file %s\n",path.c_str());
	  std::fflush(stdout);
	}
      
      return not error;
    }
    
    /// Crash cleanup, run by the crashing rank alone: a collective would wait forever for ranks
    /// still busy elsewhere
    static void removeOnCrash()
    {
      if(crashOwner!=nullptr)
	crashOwner->remove(Collectiveness::LOCAL);
    }
  };
}

#endif

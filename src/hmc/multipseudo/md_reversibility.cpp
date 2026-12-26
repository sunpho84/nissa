#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include <cmath>

#include "io/reader.hpp"
#include "io/writer.hpp"
#include "routines/ios.hpp"

#include "md_reversibility.hpp"

namespace nissa
{
  void write_reversibility_data(const EoField<quad_su3>& initial_conf,
				const EoField<quad_su3>& endpoint_conf,
				const EoField<quad_su3>& H,
				const std::vector<std::vector<pseudofermion_t>>& pf,
				const std::string& path,
				const hmc_evol_pars_t& settings)
  {
    auto file=ILDG_File_open_for_write(path);
    write_real_vector(file,initial_conf,"initial-gauge");
    
    for(const auto& flavour : pf)
      for(const auto& field : flavour)
        std::visit([&file](const auto& value)
        {
          write_real_vector(file,value);
        },field.field);
    
    write_real_vector(file,endpoint_conf,"endpoint-gauge");
    write_real_vector(file,H,"endpoint-momentum");
    ILDG_File_write_text_record(file,"reversibility-nsteps",std::to_string(settings.nmd_steps).c_str());
    std::ostringstream integration;
    integration<<settings.ngauge_substeps<<" "<<settings.hessian_free;
    
    // Nested levels are appended, so that older checkpoints remain readable
    if(not settings.nested_steps.empty())
      {
	integration<<" "<<settings.nested_steps.size();
	for(const int steps : settings.nested_steps)
	  integration<<" "<<steps;
      }
    ILDG_File_write_text_record(file,"reversibility-integrator",integration.str().c_str());
    ILDG_File_close(file);
  }
  
  void load_reversibility_start(MdReversibilityState& state,
				EoField<quad_su3>& endpoint_conf,
				EoField<quad_su3>& H,
				std::vector<std::vector<pseudofermion_t>>& pf,
				const std::string& path)
  {
    auto file=ILDG_File_open_for_read(path);
    state.initial_conf.emplace("MD original gauge field");
    read_real_vector(*state.initial_conf,file,"initial-gauge");
    
    for(auto& flavour : pf)
      for(auto& field : flavour)
        std::visit([&file](auto& value)
        {
          read_real_vector(value,file);
        },field.field);
    
    read_real_vector(endpoint_conf,file,"endpoint-gauge");
    read_real_vector(H,file,"endpoint-momentum");
    ILDG_header header;
    if(ILDG_File_search_record(header,file,"reversibility-nsteps"))
      {
        std::istringstream data(ILDG_File_read_record(file,header));
        data>>state.nsteps;
      }
    if(ILDG_File_search_record(header,file,"reversibility-integrator"))
      {
        std::istringstream data(ILDG_File_read_record(file,header));
        data>>state.substeps>>state.hessian_free;
	
	size_t nNested;
	if(data>>nNested)
	  {
	    state.nested_steps.resize(nNested);
	    for(int& steps : state.nested_steps)
	      if(not(data>>steps))
		CRASH("Reading the nested steps of the reversibility checkpoint");
	  }
      }
    ILDG_File_close(file);
  }
  
  void finish_reversibility_check(const MdReversibilityState& state,
				  EoField<quad_su3>& returned_conf,
				  const int trajectory,
				  const std::string& path,
				  const std::string& report_path,
				  const bool preserve)
  {
    returned_conf-=*state.initial_conf;
    const double nlinks=static_cast<double>(glbVol)*NDIM;
    const double gauge_rms=std::sqrt(returned_conf.norm2()/nlinks);
    VERBOSITY_LV1_MASTER_PRINTF("MD reversibility RMS per link: gauge %.16lg\n",gauge_rms);
    
    FILE* report=open_file(report_path,"a");
    master_fprintf(report,"Trajectory %d: gauge RMS %.16lg\n",trajectory,gauge_rms);
    close_file(report);
    
    if(preserve)
      mv(path+combine(".%08d",trajectory),path);
    else
      removeFile(path);
  }
}

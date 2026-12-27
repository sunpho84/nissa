#ifndef _READER_HPP
#define _READER_HPP

#ifdef HAVE_CONFIG_H
# include "config.hpp"
#endif

#include "geometry/geometry_mix.hpp"
#include "ILDG_File.hpp"
#include "new_types/su3.hpp"
#include "operations/gaugeconf.hpp"

namespace nissa
{
  /// Read and verify a full or fixed-parity field with the record's stored scalar precision
  ///
  /// A missing or mismatching checksum is only reported, unless requireChecksum is set: files
  /// written by other suites often carry a wrong one
  template <typename T,
	    FieldCoverage FC,
	    SpaceTimeLayout STL,
	    MemorySpace MS>
  void read_real_vector(Field<T,FC,STL,MS>& out,
			ILDG_File file,
			ILDG_header header,
			ILDG_message* mess=nullptr,
			const bool requireChecksum=false)
  {
    using F=
      Field<T,FC,STL,MS>;
    F::assertHasDefinedCoverage();
    const uint64_t expected_bytes=
      out.nSites()*nranks*F::nInternalDegs*sizeof(typename F::Fund);
    
    if(header.data_length!=expected_bytes)
      CRASH("Field record contains %lu bytes, expected %lu",header.data_length,expected_bytes);
    
    ILDG_File_read_ildg_data_all(out,file,header);
    
    /// Read the checksum
    const Checksum read_check=
      ILDG_File_read_checksum(file);
    
    //check the checksum
    if(read_check[0]!=0 or read_check[1]!=0)
      {
	MASTER_PRINTF("Checksums read:      %#010x %#010x\n",read_check[0],read_check[1]);
	
	//compute checksum
	const Checksum comp_check=
	  ildgChecksum(out);
	
	//print the comparison between checksums
	MASTER_PRINTF("Checksums computed:  %#010x %#010x\n",comp_check[0],comp_check[1]);
	if((read_check[0]!=comp_check[0]) or (read_check[1]!=comp_check[1]))
	  {
	    if(requireChecksum)
	      CRASH("checksums do not agree, the file is corrupted");
	    
	    MASTER_PRINTF("Warning, checksums do not agree!\n");
	  }
      }
    else
      {
	if(requireChecksum)
	  CRASH("data checksum not found");
	
	MASTER_PRINTF("Data checksum not found.\n");
      }
  }
  
  /// Read a named lattice field from the current position in an open ILDG file
  template <typename T,
	    FieldCoverage FC,
	    SpaceTimeLayout STL,
	    MemorySpace MS>
  void read_real_vector(Field<T,FC,STL,MS>& out,
			ILDG_File& file,
			const char *record_name=binary_field_record_name<FC>(),
			ILDG_message *mess=nullptr,
			const bool requireChecksum=false)
  {
    //Search the record
    ILDG_header header;
    const int found=ILDG_File_search_record(header,file,record_name,mess);
    if(not found) CRASH("Error, record %s not found.\n",record_name);
    
    read_real_vector(out,file,header,mess,requireChecksum);
  }
  
  /// Read a named lattice field into both parities
  template <typename T>
  void read_real_vector(EoField<T>& out,
			ILDG_File& file,
			const char* record)
  {
    LxField<T> work("EO field input");
    read_real_vector(work,file,record);
    split_lx_vector_into_eo_parts(out,work);
  }
  
  /// Open, read and close an ILDG file containing a named lattice field
  template <typename T,
	    FieldCoverage FC,
	    SpaceTimeLayout STL,
	    MemorySpace MS>
  void read_real_vector(Field<T,FC,STL,MS>& out,
			const std::string& path,
			const char* record=binary_field_record_name<FC>(),
			ILDG_message* mess=nullptr,
			const bool requireChecksum=false)
  {
    ILDG_File file=ILDG_File_open_for_read(path);
    read_real_vector(out,file,record,mess,requireChecksum);
    ILDG_File_close(file);
  }
  
  /// Reads a gauge configuration
  inline void read_ildg_gauge_conf(LxField<quad_su3>& conf,
				   const std::string& path,
				   ILDG_message* mess=nullptr,
				   const bool requireChecksum=false)
  {
    //read
    VERBOSITY_LV1_MASTER_PRINTF("\nReading configuration from file: %s\n",path.c_str());
    read_real_vector(conf,path,"ildg-binary-data",mess,requireChecksum);
    VERBOSITY_LV2_MASTER_PRINTF("Configuration read!\n\n");
    
    //reorder from ILDG
    PAR(0,locVol,
	CAPTURE(TO_WRITE(conf)),
	ivol,
	{
	  quad_su3_ildg_to_nissa_reord(conf[ivol],conf[ivol]);
	});
    
    //perform unitarity test
    const unitarity_check_result_t unitarity_check_result=
      unitarity_check_lx_conf(conf);
    
    VERBOSITY_LV1_MASTER_PRINTF("Plaquette of read conf: %16.16lg\n",global_plaquette_lx_conf(conf));
    VERBOSITY_LV1_MASTER_PRINTF("Deviation from unitarity: %lg average, %lg max\n",unitarity_check_result.average_diff,unitarity_check_result.max_diff);
  }
  
  //read an ildg conf and split it into e/o parts
  inline void read_ildg_gauge_conf_and_split_into_eo_parts(EoField<quad_su3>& eo_conf,
							   const std::string& path,
							   ILDG_message* mess=nullptr,
							   const bool requireChecksum=false)
  {
    //read the conf in lx and reorder it
    LxField<quad_su3> lx_conf("temp_conf",WITH_HALO);
    read_ildg_gauge_conf(lx_conf,path,mess,requireChecksum);
    split_lx_vector_into_eo_parts(eo_conf,lx_conf);
    
    VERBOSITY_LV3_MASTER_PRINTF("Plaquette after e/o reordering: %16.16lg\n",global_plaquette_eo_conf(eo_conf));
  }
}

#endif

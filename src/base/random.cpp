#ifdef HAVE_CONFIG_H
 #include "config.hpp"
#endif

#include <math.h>
#include <string.h>
#include <stdlib.h>
#include <sstream>

#define EXTERN_RANDOM
# include "base/random.hpp"

#include "base/debug.hpp"
#include "base/field.hpp"
#include "base/random.hpp"
#include "base/vectors.hpp"
#include "geometry/geometry_lx.hpp"
#include "geometry/geometry_eo.hpp"
#include "new_types/complex.hpp"
#include "new_types/su3_op.hpp"
#include "routines/ios.hpp"
#include "routines/math_routines.hpp"

namespace nissa
{
  void start_random_generators(const int seed)
  {
    if(scalar_rng_inited)
      CRASH("Scalar random generator already initialized");
    
    scalar_rng.seed(static_cast<uint32_t>(seed));
    
    // Scalar decisions use a separate key domain from the field stream
    scalar_rng.key=
      Sitmo::buildKey(Sitmo::Counter{{{static_cast<uint32_t>(seed),1,0,0}}});
    scalar_rng_inited=true;
    
    if(not field_rng_stream.inited)
      field_rng_stream.init(static_cast<uint32_t>(seed));
    
    MASTER_PRINTF("Scalar and field Sitmo streams initialized with seed: %d\n",seed);
  }
  
  std::string random_generators_state()
  {
    std::ostringstream data;
    data<<"SITMO";
    for(const auto* engine : {&scalar_rng,&field_rng_stream.rng})
      {
        for(int i=0;i<4;i++)
          data<<" "<<engine->key[i];
        for(int i=0;i<4;i++)
          data<<" "<<engine->state[i];
      }
    for(int i=0;i<4;i++)
      data<<" "<<field_rng_stream.nGeneratedDouble[i];
    
    return data.str();
  }
  
  void start_random_generators(const std::string& state)
  {
    if(scalar_rng_inited or field_rng_stream.inited)
      CRASH("Random generators already initialized");
    
    std::istringstream data(state);
    std::string engine;
    data>>engine;
    if(engine!="SITMO")
      CRASH("Expected a Sitmo checkpoint");
    
    for(auto* rng : {&scalar_rng,&field_rng_stream.rng})
      {
        Sitmo::Counter key{};
        for(int i=0;i<4;i++)
          data>>key[i];
        for(int i=0;i<4;i++)
          data>>rng->state[i];
        rng->key=Sitmo::buildKey(key);
      }
    for(int i=0;i<4;i++)
      data>>field_rng_stream.nGeneratedDouble[i];
    if(not data)
      CRASH("Incomplete Sitmo checkpoint");
    
    scalar_rng_inited=true;
    field_rng_stream.inited=true;
    MASTER_PRINTF("Scalar and field Sitmo streams restored from checkpoint\n");
  }
  
  void stop_random_generators()
  {
    scalar_rng_inited=false;
    field_rng_stream=FieldRngStream{};
  }
  
  //generate a random postion
  Coords generate_random_coord()
  {
    Coords c;
    for(int mu=0;mu<NDIM;mu++)
      c[mu]=(int)(uniformDouble(scalar_rng)*glbSize[mu]);
    
    return c;
  }
  
  //get the type of random from a string
  rnd_t convert_str_to_rnd_t(const char *str)
  {
    for(int i=0;i<nrnd_type;i++)
      if(strcasecmp(str,rnd_t_str[i])==0)
	return (rnd_t)i;
    
    master_fprintf(stderr,"Error, unknown random string %s, known ones:\n",str);
    for(int i=0;i<nrnd_type;i++)
      master_fprintf(stderr," %s\n",rnd_t_str[i]);
    CRASH("Choose one of them");
    
    return (rnd_t)RND_ALL_MINUS_ONE;
  }
  
  //generate a spindiluted vector according to the passed type
  void generate_colorspindiluted_source(LxField<su3spinspin>& source,
					const rnd_t& rtype,
					const int& twall)
  {
    source.reset();
    const auto drawer=field_rng_stream.getDrawer<complex>();
    
    PAR(0,
	locVol,
	CAPTURE(twall,
		rtype,
		drawer,
		TO_WRITE(source)),
	ivol,
	{
	  if(glbCoordOfLoclx[ivol][0]==twall or twall<0)
	    {
              complex noise;
              auto localDrawer=drawer;
              localDrawer.fillLocSite(noise,ivol);
              transform_random_complex(noise,rtype);
              complex_copy(source[ivol][0][0][0][0],noise);
	      for(int c=0;c<NCOL;c++)
		for(int d=0;d<NDIRAC;d++)
		  if(c or d)
		    complex_copy(source[ivol][c][c][d][d],source[ivol][0][0][0][0]);
	    }
	});
  }
  
  //generate a spindiluted vector according to the passed type
  void generate_spindiluted_source(LxField<colorspinspin>& source,
				   const rnd_t& rtype,
				   const int& twall)
  {
    source.reset();
    const auto drawer=field_rng_stream.getDrawer<color>();
    
    PAR(0,
	locVol,
	CAPTURE(twall,
		rtype,
		drawer,
		TO_WRITE(source)),
	ivol,
	{
	  if(glbCoordOfLoclx[ivol][0]==twall or twall<0)
	    {
	      color noise;
	      auto localDrawer=drawer;
	      localDrawer.fillLocSite(noise,ivol);
	      for(int ic=0;ic<NCOL;ic++)
		{
		  transform_random_complex(noise[ic],rtype);
		  complex_copy(source[ivol][ic][0][0],noise[ic]);
		  for(int d=1;d<NDIRAC;d++)
		    complex_copy(source[ivol][ic][d][d],source[ivol][ic][0][0]);
		}
	    }
        });
  }
  
  void generate_undiluted_source(LxField<spincolor>& source,
                                 const rnd_t& type,
                                 const int& wall)
  {
    fill_random_field(source,field_rng_stream.getDrawer<spincolor>(),type,wall);
  }
  
  void generate_fully_undiluted_lx_source(LxField<color>& source,
                                          const rnd_t& type,
                                          const int& wall,
                                          const int& dir)
  {
    fill_random_field(source,field_rng_stream.getDrawer<color>(),type,wall,dir);
  }
  
  void generate_fully_undiluted_eo_source(EvenOrOddField<color>& source,
                                          const rnd_t& type,
                                          const int& wall,
                                          const int& parity,
                                          const int& dir)
  {
    fill_random_field(source,field_rng_stream.getDrawer<color>(),type,wall,dir,parity);
  }
  
  void generate_fully_undiluted_eo_source(EoField<color>& source,
                                          const rnd_t& type,
                                          const int& wall,
                                          const int& dir)
  {
    const auto drawer=field_rng_stream.getDrawer<color>();
    for(int parity=0;parity<2;parity++)
      fill_random_field(source[parity],drawer,type,wall,dir,parity);
  }
  
  void generate_fully_undiluted_eo_source(EvenOrOddField<spincolor>& source,
                                          const rnd_t& type,
                                          const int& wall,
                                          const int& parity,
                                          const int& dir)
  {
    fill_random_field(source,field_rng_stream.getDrawer<spincolor>(),type,wall,dir,parity);
  }
  
  void generate_fully_undiluted_eo_source(EoField<spincolor>& source,
                                          const rnd_t& type,
                                          const int& wall,
                                          const int& dir)
  {
    const auto drawer=field_rng_stream.getDrawer<spincolor>();
    for(int parity=0;parity<2;parity++)
      fill_random_field(source[parity],drawer,type,wall,dir,parity);
  }
  
  //generate a delta source
  void generate_delta_source(LxField<su3spinspin>& source,
			     const Coords& x)
  {
    //reset
    source.reset();
    
    int islocal=1;
    Coords lx;
    for(int mu=0;mu<NDIM;mu++)
      {
	lx[mu]=x[mu]-rankCoord[mu]*locSize[mu];
	islocal&=(lx[mu]>=0);
	islocal&=(lx[mu]<locSize[mu]);
      }
    
    if(islocal)
      {
	auto s=source.getWritable();
	
	for(int id=0;id<NDIRAC;id++)
	  for(int ic=0;ic<NCOL;ic++)
	    s[loclxOfCoord(lx)][ic][ic][id][id][0]=1;
      }
  }
  
  //generate a delta source
  void generate_delta_eo_source(EoField<su3>& source,
				const Coords& x)
  {
    //reset
    source.reset();
    
    int islocal=1;
    Coords lx;
    for(int mu=0;mu<NDIM;mu++)
      {
        lx[mu]=x[mu]-rankCoord[mu]*locSize[mu];
        islocal&=(lx[mu]>=0);
        islocal&=(lx[mu]<locSize[mu]);
      }
    
    if(islocal)
      {
	auto s=source.getWritable();
	
	const int ivol=loclxOfCoord(lx);
	su3_put_to_id(s[loclx_parity[ivol]][loceo_of_loclx[ivol]]);
      }
  }
  
}

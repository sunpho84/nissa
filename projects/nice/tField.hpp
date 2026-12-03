#ifndef _NICE_T_FIELD_HPP
#define _NICE_T_FIELD_HPP

#include "tensorValues.hpp"
#include "base/field.hpp"
#include "geometry/geometry_lx.hpp"

#include <cstddef>
#include <span>
#include <type_traits>
#include <utility>
#include <vector>

namespace nissa::nice
{
  /// Lattice field over one tensor, with site between outer and inner components
  struct TField
  {
    /// Components selected to obtain a complete lattice field
    std::vector<Comp> outer;
    
    /// Components traversed by a numerical field kernel
    std::vector<Comp> inner;
    
    /// Sites allocated in each outer-component block
    size_t nSites;
    
    /// Scalar elements per site in each outer-component block
    size_t nInner;
    
    /// Number of doubles per scalar element
    size_t scalarWidth;
    
    /// Physical ordering of site and inner components
    SpaceTimeLayout layout;
    
    /// Halo allocation requested for the field
    HaloEdgesPresence halo;
    
    /// Sole owner of all outer blocks and their site/inner data
    Tensor tensor;
    
    /// Get allocated site count only after lattice geometry is ready
    static size_t allocatedSites(const HaloEdgesPresence halo)
    {
      if(not lxGeomInited)
        CRASH("NICE field requires initialized geometry");
      
      return static_cast<size_t>(FieldSizes<FULL_SPACE>::nSitesToAllocate(halo));
    }
    
    /// Construct the physical tensor shape from outer, site, and inner components
    static TensorDescriptor storageDescriptor(const std::vector<Comp>& inner,
                                              const std::vector<Comp>& outer,
                                              const size_t nSites,
                                              const SpaceTimeLayout layout)
    {
      TensorDescriptor result{outer};
      const Comp site{StandardComp::Site,CompSide::None,nSites};
      
      for(const Comp& comp : outer)
        if(comp.size()==0)
          CRASH("NICE field outer components must have positive extent");
      
      for(const Comp& comp : inner)
        if(comp.size()==0)
          CRASH("NICE field inner components must have positive extent");
      
      if(layout==SpaceTimeLayout::CPU)
        {
          result.comps.push_back(site);
          result.comps.insert(result.comps.end(),inner.begin(),inner.end());
        }
      else if(layout==SpaceTimeLayout::GPU)
        {
          result.comps.insert(result.comps.end(),inner.begin(),inner.end());
          result.comps.push_back(site);
        }
      else
        CRASH("NICE field has an unsupported site layout");
      
      result.validate();
      
      return result;
    }
    
    /// Count inner elements without making site or outer components part of them
    static size_t nInnerElements(const std::vector<Comp>& inner)
    {
      size_t count=1;
      
      for(const Comp& comp : inner)
        if(not comp.sameAs({StandardComp::Complex,CompSide::None,0}))
          count=checkedMultiply(count,comp.size(),"NICE field inner size overflow");
      
      return count;
    }
    
    /// Allocate one tensor with a site component added automatically
    TField(std::vector<Comp> inner,
          std::vector<Comp> outer,
          const MemorySpace space=defaultMemorySpace,
          const SpaceTimeLayout layout=defaultSpaceTimeLayout,
          const HaloEdgesPresence halo=WITHOUT_HALO) :
      outer(std::move(outer)),
      inner(std::move(inner)),
      nSites(allocatedSites(halo)),
      nInner(nInnerElements(this->inner)),
      scalarWidth(1),
      layout(layout),
      halo(halo),
      tensor(storageDescriptor(this->inner,this->outer,nSites,layout),space)
    {
      for(size_t i=0;i<this->outer.size();i++)
        if(this->outer[i].kind==StandardComp::Complex)
          CRASH("NICE field Complex belongs to its inner components");
      
      for(size_t i=0;i<this->inner.size();i++)
        if(this->inner[i].kind==StandardComp::Complex)
          {
            if(not this->inner[i].sameAs({StandardComp::Complex,CompSide::None,0}) or
               i+1!=this->inner.size())
              CRASH("NICE flattened field requires Complex as its last inner component");
            
            scalarWidth=this->inner[i].size();
          }
    }
    
    /// Locate a complete outer block for the existing library-field adapter
    double* outerBlock(const std::span<const size_t> coordinates) const
    {
      if(coordinates.size()!=outer.size())
        CRASH("NICE field view needs one coordinate per outer component");
      
      size_t block=0;
      
      for(size_t i=0;i<outer.size();i++)
        {
          if(coordinates[i]>=outer[i].size())
            CRASH("NICE field view outer component %zu is out of range",i);
          
          block=block*outer[i].size()+coordinates[i];
        }
      
      const size_t blockDoubles=nSites*nInner*scalarWidth;
      
      return tensor.data+block*blockDoubles;
    }
    
    /// Materialize a library field borrowing one selected outer block
    template<typename T,
             SpaceTimeLayout STL,
             MemorySpace MS>
    nissa::LxField<T,STL,MS> shadow(const char* name,
                                    const std::span<const size_t> coordinates) const
    {
      using Fund=std::remove_all_extents_t<T>;
      static_assert(std::is_same_v<Fund,double>);
      
      if(layout!=STL or tensor.space!=MS)
        CRASH("NICE field shadow has incompatible layout or memory space");
      
      if(sizeof(T)!=nInner*scalarWidth*sizeof(double))
        CRASH("NICE field shadow has incompatible inner component size");
      
      return nissa::LxField<T,STL,MS>{name,outerBlock(coordinates),halo};
    }
  };
  
  /// Allocate a line field with source columns and copies as outer components
  inline TField makeLineField(const size_t nCopies,
                             const bool diluteSpin,
                             const bool diluteColor,
                             const MemorySpace space=defaultMemorySpace,
                             const SpaceTimeLayout layout=defaultSpaceTimeLayout)
  {
    if(nCopies==0)
      CRASH("NICE line field requires positive copies");
    
    std::vector<Comp> inner{{StandardComp::Spin,CompSide::Row},
                            {StandardComp::Color,CompSide::Row},
                            {StandardComp::Complex}};
    std::vector<Comp> outer;
    
    if(diluteSpin)
      outer.push_back({StandardComp::Spin,CompSide::Column,NDIRAC});
    
    outer.push_back({StandardComp::Copy,CompSide::None,nCopies});
    
    if(diluteColor)
      outer.push_back({StandardComp::Color,CompSide::Column,NCOL});
    
    return TField{std::move(inner),std::move(outer),
                  space,layout,WITH_HALO};
  }
  
}

#endif

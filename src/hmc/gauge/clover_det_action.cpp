#ifdef HAVE_CONFIG_H
 #include "config.hpp"
#endif

#include "hmc/gauge/clover_det_action.hpp"

#include "hmc/backfield.hpp"
#include "geometry/geometry_eo.hpp"
#include "operations/su3_paths/clover_term.hpp"

#include <cmath>

namespace nissa
{
  namespace
  {
    /// Log of the absolute determinant of a six-component chiral block, by pivoted elimination
    ///
    /// The block is overwritten: it is read as an n*n matrix with row=spin*NCOL+colour
    ///
    /// Marked maybe_unused since clangd does not see its use inside the PAR body
    [[maybe_unused]] CUDA_HOST_AND_DEVICE double log_abs_clover_block_det(halfspincolor_halfspincolor& block)
    {
      constexpr int n=NDIRAC*NCOL/2;
      
      /// Entry of the block, seen as an n*n matrix
      auto entry=
        [&block](const int row,
                 const int column)->complex&
        {
          return block[row/NCOL][row%NCOL][column/NCOL][column%NCOL];
        };
      
      double logDet=0;
      for(int pivot=0;pivot<n;pivot++)
        {
          int best=pivot;
          double bestNorm=complex_norm2(entry(pivot,pivot));
          for(int row=pivot+1;row<n;row++)
            if(const double norm=complex_norm2(entry(row,pivot));norm>bestNorm)
              {
                best=row;
                bestNorm=norm;
              }
          
          if(bestNorm<=0 or not isfinite(bestNorm))
            CRASH("Singular or nonfinite even-site clover block");
          
          // A row exchange flips the sign of the determinant only, not its modulus
          if(best!=pivot)
            for(int column=pivot;column<n;column++)
              for(int ri=0;ri<2;ri++)
                {
                  const double temporary=entry(pivot,column)[ri];
                  entry(pivot,column)[ri]=entry(best,column)[ri];
                  entry(best,column)[ri]=temporary;
                }
          
          logDet+=0.5*log(bestNorm);
          complex inversePivot;
          complex_reciprocal(inversePivot,entry(pivot,pivot));
          for(int row=pivot+1;row<n;row++)
            {
              complex factor;
              unsafe_complex_prod(factor,entry(row,pivot),inversePivot);
              for(int column=pivot+1;column<n;column++)
                complex_subt_the_prod(entry(row,column),factor,entry(pivot,column));
            }
        }
      
      return logDet;
    }
  }
  
  double clover_det_action(const std::vector<quark_content_t>& quarks,
                           EoField<quad_su3>& conf,
                           const std::vector<EoField<quad_u1>>& phases,
                           std::vector<double>* flavourActions)
  {
    double action=0;
    if(flavourActions)
      flavourActions->assign(quarks.size(),0);
    
    for(size_t flavour=0;flavour<quarks.size();flavour++)
      {
        const auto& q=quarks[flavour];
        if(q.discretiz==ferm_discretiz::ROOT_TM_CLOV and q.cSW!=0)
          {
            // Use the phased links of this flavour, as in its Schur operator
            add_backfield_without_stagphases_to_conf(conf,phases[flavour]);
            EoField<clover_term_t> clover("clover determinant");
            clover_term(clover,q.cSW,conf);
            
            // Free-field value of the local log determinant of the pair, |1/(2*kappa)+i*mass|^2 per component
            const double baseline=
              NDIRAC*NCOL*log(1/(4*q.kappa*q.kappa)+q.mass*q.mass);
            EvnField<double> localAction("local clover determinant");
            PAR(0,
                locVolh,
                CAPTURE(baseline,
                        mass=q.mass,
                        kappa=q.kappa,
                        evenClover=clover.evenPart.getReadable(),
                        TO_WRITE(localAction)),
                site,
                {
                  // The pair contributes |det|^2 of each chiral block
                  double logPairDet=0;
                  for(int chirality=0;chirality<2;chirality++)
                    {
                      halfspincolor_halfspincolor block;
                      fill_point_twisted_clover_term(block,chirality,evenClover[site],mass,kappa);
                      logPairDet+=2*log_abs_clover_block_det(block);
                    }
                  localAction[site]=baseline-logPairDet;
                });
            
            double flavourAction;
            localAction.reduce(flavourAction);
            
            // A pair contributes once, a rooted flavour of degeneracy deg takes deg/2 of it
            action+=q.deg/2.0*flavourAction;
            if(flavourActions)
              (*flavourActions)[flavour]=q.deg/2.0*flavourAction;
            rem_backfield_without_stagphases_from_conf(conf,phases[flavour]);
          }
      }
    
    return action;
  }
}

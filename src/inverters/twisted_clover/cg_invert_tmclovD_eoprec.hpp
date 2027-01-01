#ifndef _CG_INVERT_TMCLOVD_EOPREC_HPP
#define _CG_INVERT_TMCLOVD_EOPREC_HPP

#include <base/chrono_history.hpp>
#include <base/field.hpp>
#include <dirac_operators/tmQ/dirac_operator_tmQ.hpp>

namespace nissa
{
  /// Solve the twisted-clover operator with e/o preconditioning, by an external solver if available,
  /// otherwise by the CG on the odd sites: with useMixedPrec this iterates in single precision, with
  /// reliable updates in double. QUDA forecasts the initial guess from an active chrono history
  void inv_tmclovD_cg_eoprec(LxField<spincolor>& solution_lx,
			     std::optional<OddField<spincolor>> guess_Koo,
			     const LxField<quad_su3>& conf_lx,
			     const double& kappa,
			     const AnisDopPars& anisDopPars,
			     const double& cSW,
			     const double& mass,
			     const int& nitermax,
			     const double& targResidue,
			     const LxField<spincolor>& source_lx,
			     const bool useMixedPrec=false,
			     const ChronoHistory& chrono=ChronoHistory{});
  
  /// Whether the multigrid of an external solver is available for the twisted mass
  bool tmclov_multigrid_available(const double& mass);
  
  /// Solve K_+ on odd sites with one solve of the full operator, if the multigrid is available
  /// for the mass, returning whether it was; the source can be the solution. The initial guess
  /// is forecast from an active chrono history
  bool inv_tmclovDkern_eoprec_with_multigrid(OddField<spincolor>& sol,
					     const EoField<quad_su3>& conf,
					     const double& kappa,
					     const double& cSW,
					     const double& mass,
					     const double& residue,
					     const OddField<spincolor>& source,
					     const ChronoHistory& chrono=ChronoHistory{});
  
  /// Solve K_+*K_- on odd sites with two solves of the full operator, at the mass and at its
  /// opposite, when the multigrid of an external solver is available for the mass, returning
  /// whether it was. The two solves forecast their guesses from the two chrono histories
  bool inv_tmclovDkern_eoprec_square_with_multigrid(OddField<spincolor>& sol,
						    const EoField<quad_su3>& conf,
						    const double& kappa,
						    const double& cSW,
						    const double& mass,
						    const double& residue,
						    const OddField<spincolor>& source,
						    const ChronoHistoryPair& chrono=ChronoHistoryPair{});
}

#endif

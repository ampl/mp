/*
 Abstract MIP solver backend wrapper.

 Copyright (C) 2022 AMPL Optimization Inc

 Permission to use, copy, modify, and distribute this software and its
 documentation for any purpose and without fee is hereby granted,
 provided that the above copyright notice appear in all copies and that
 both that the copyright notice and this permission notice and warranty
 disclaimer appear in supporting documentation.

 The author and AMPL Optimization Inc disclaim all warranties with
 regard to this software, including all implied warranties of
 merchantability and fitness.  In no event shall the author be liable
 for any special, indirect or consequential damages or any damages
 whatsoever resulting from loss of use, data or profits, whether in an
 action of contract, negligence or other tortious action, arising out
 of or in connection with the use or performance of this software.

 */

#ifndef MIPBACKEND_H_
#define MIPBACKEND_H_

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <vector>

#include "mp/common.h"
#include "mp/backend-std.h"
#include "mp/backend-plateau-state.h"


namespace mp {

/// Basis status values of a solution (postsolved)
struct SolutionBasis {
  /// Check if has both vars and cons' statuses
  operator bool() const { return varstt.size() && constt.size(); }
  /// Var and con statuses
  std::vector<int> varstt, constt;
};


/// IIS (postsolved).
/// Elements correspond to IISStatus
struct IIS {
  /// Var and con IIS statuses
  std::vector<int> variis, coniis;
};


/// Sensitivity ranges (postsolved)
struct SensRanges {
  std::vector<double>
      varlblo, varlb, varlbhi,         // varlb/ub, conlb/ub/rhs not needed
      varublo, varub, varubhi,
      varobjlo, varobj, varobjhi,      // varobj is compulsory
      conrhslo, conrhs, conrhshi,      // for rhs-constraints
      conlblo, conlb, conlbhi,
      conublo, conub, conubhi;         // for range constraints
};


/// MIP backend wrapper
///
/// The MIP wrapper provides common functionality relative to MIP solvers;
/// it implements the common suffixes and the logic shared across all MIP
/// solvers
template <class Impl,
          class BaseBackend = StdBackend<Impl> >  ///< parameter for base class
class MIPBackend : public BaseBackend
{
public:
  /// IsMIP().
  /// Basic version: does not consider PL or SOS or Q(C)P.
  bool IsMIP() const override
  { return BackendWithModelManager::HasUnfixedIntVars(); }
  /// IsQP()
  virtual bool IsQP() const { return false; }
  /// IsQCP()
  virtual bool IsQCP() const { return false; }

  /// Always add MIP start if supported:
  /// Gurobi 9.1.2 solves non-convex Q(C)P as MIP.
  /// But model attributes don't work before solve.
  /// Distinguish LP / non-LP instead?
  virtual bool CanBeMIP() const { return true; }

  ////////////////////////////////////////////////////////////
  /////////////// OPTIONAL STANDARD FEATURES /////////////////
  /////////////// Most are disabled by default ///////////////
  //// To enable, declare ALLOW_STD_FEATURE( name, true ) ////
  /////////// and implement the relevant methods /////////////
  ////////////////////////////////////////////////////////////
  USING_STD_FEATURES;
  /**
  * Set lazy/user cut attributes.
  * Negative suffix values are "user cuts".
  * Check lazy_/user_cuts() to see which kinds are allowed.
  * Presolve the values if needed.
  **/
  DEFINE_STD_FEATURE( LAZY_USER_CUTS )
  ALLOW_STD_FEATURE( LAZY_USER_CUTS, false )
  virtual void MarkLazyOrUserCuts(ArrayRef<int> ) { }
  /**
  * Get/Set AMPL var/con statii
  **/
  DEFINE_STD_FEATURE( BASIS )
  ALLOW_STD_FEATURE( BASIS, false )
  /// The basis statuses of vars and cons.
  /// MIPBackend handles them in postsolved form (for the NL model)
  /// Impl has to perform value pre- / postsolve if needed
  /// Getter (returns postsolved basis)
  virtual SolutionBasis GetBasis() { return {}; }
  /// Setter (takes unpresolved basis)
  virtual void SetBasis(SolutionBasis )
  { MP_UNSUPPORTED("MIPBackend::SetBasis"); }
  /**
  * General LP warm start, e.g.,
  * set primal+dual initial guesses for continuous case.
  * The specific Backend should
  * presolve the values if needed.
  *
  * @note For models with integer variables, only called when both
  *   primal and dual initial guesses are provided (use MIPSTART
  *   for primal-only starts). For continuous models, also called
  *   with primal or dual values alone (see alg:startpartial);
  *   the other vector is then empty. Value presolve fills
  *   an empty vector with zeros: pass to the solver only
  *   the vectors nonempty before presolve.
  *
  * @return bit 1: primal values passed to the solver;
  *   bit 2: dual values passed. For continuous models, the caller
  *   warns about incoming values not passed.
  **/
  DEFINE_STD_FEATURE( WARMSTART )
  ALLOW_STD_FEATURE( WARMSTART, false )
  virtual int AddPrimalDualStart(Solution )
  { MP_UNSUPPORTED("MIPBackend::AddPrimalDualStart"); return 0; }
  /**
  * Primal-only (MIP / NLP) warm start.
  * Provides solution hints (dense vector),
  * as well as sparsity pattern (dense 0-1 vector),
  * allowing partial MIP / NLP warm start.
  * Presolve the values if needed.
  **/
  DEFINE_STD_FEATURE( MIPSTART )
  ALLOW_STD_FEATURE( MIPSTART, false )
  virtual void AddMIPStart(
      ArrayRef<double> , ArrayRef<int> )
  { MP_UNSUPPORTED("MIPBackend::AddMIPStart"); }
  /**
  * Set branch and bound priority
  **/
  DEFINE_STD_FEATURE( VAR_PRIORITIES )
  ALLOW_STD_FEATURE( VAR_PRIORITIES, false )
  virtual void VarPriorities(ArrayRef<int>)
  { MP_UNSUPPORTED("MIPBackend::VarPriorities"); }
  /**
  * Obtain unbounded/inf rays
  **/
  DEFINE_STD_FEATURE( RAYS )
  ALLOW_STD_FEATURE( RAYS, false )
  virtual ArrayRef<double> Ray() { return {}; }
  virtual ArrayRef<double> DRay() { return {}; }
  /**
  * Compute the IIS and obtain relevant values (postsolved)
  **/
  DEFINE_STD_FEATURE( IIS )
  ALLOW_STD_FEATURE( IIS, false )
  virtual void ComputeIIS() {}
  virtual IIS GetIIS() { return {}; }
  /**
  * Get MIP Gap
  **/
  DEFINE_STD_FEATURE( RETURN_MIP_GAP )
  ALLOW_STD_FEATURE( RETURN_MIP_GAP, false )
  /// Should return AMPLInf() if not available
  virtual double MIPGap() { return MP_DISPATCH( AMPLInf() ); }
  /// Should return AMPLInf() if not available
  virtual double MIPGapAbs() { return MP_DISPATCH( AMPLInf() ); }
  /**
  * Get MIP dual bound
  **/
  DEFINE_STD_FEATURE( RETURN_BEST_DUAL_BOUND )
  ALLOW_STD_FEATURE( RETURN_BEST_DUAL_BOUND, false )
  virtual double BestDualBound()
  { MP_UNSUPPORTED("BestDualBound()"); return 0.0; }
  /**
  * Report sensitivity analysis suffixes
  **/
  DEFINE_STD_FEATURE( SENSITIVITY_ANALYSIS )
  ALLOW_STD_FEATURE( SENSITIVITY_ANALYSIS, false )
  virtual SensRanges GetSensRanges() { return {}; }
  /**
  * FixModel - duals, basis, and sensitivity for MIP
  * No API to overload,
  * Impl should check need_fixed_MIP()
  **/
  DEFINE_STD_FEATURE( FIX_MODEL )
  ALLOW_STD_FEATURE( FIX_MODEL, false )
  /// Whether the driver implements the fixed-model operation by emulation.
  virtual bool IsFixedModelEmulated() const { return false; }
  virtual bool FixedModelReady() const { return true; }
  virtual const char* FixedModelIterationLimitHelp() const {
    return "Iteration limit for the fixed-model solve only. -1 (default) uses "
           "the solver default. For emulation, 0 skips the supplementary solve.";
  }
  /**
  * Stop the MIP search once the incumbent objective (and, if
  * PLATEAU_STOP_BOUND is also enabled, the absolute/relative MIP gap)
  * has not improved enough for mip:plateautime seconds.
  * Implement by registering, in one override of SetupPlateauCallbacks(),
  * the solver's native new-incumbent callback and any other native
  * callback(s) needed to obtain the current gap, and from them call:
  * - ReportIncumbentForPlateau(objVal) with each new incumbent
  *   objective value;
  * - ReportGapForPlateau(absgap, relgap) with the current absolute and
  *   relative MIP gap, whenever available (only meaningful together
  *   with PLATEAU_STOP_BOUND: derive both from whatever
  *   incumbent/bound values the native API provides, e.g.
  *   absgap=|obj-bound|, relgap=absgap/|obj|, unless the solver already
  *   computes them, like HiGHS's mip_gap);
  * - CheckTimeoutForPlateau() from any other periodic/polling callback
  *   that doesn't have a fresh incumbent or gap value to report (e.g.
  *   Gurobi's GRB_CB_POLLING), just to keep checking the shared clock.
  * If any of these return true, terminate the native solve right there.
  **/
  DEFINE_STD_FEATURE( PLATEAU_STOP )
  ALLOW_STD_FEATURE( PLATEAU_STOP, false )
  DEFINE_STD_FEATURE ( PLATEAU_STOP_BOUND )
  ALLOW_STD_FEATURE( PLATEAU_STOP_BOUND, false )
  virtual void SetupPlateauCallbacks()
  { MP_UNSUPPORTED("MIPBackend::SetupPlateauCallbacks"); }


  ////////////////////////////////////////////////////////////////////////////
  /////////////////////// MIP specific derived calculations //////////////////
  ////////////////////////////////////////////////////////////////////////////

  //////////////////////// STANDARD MIP SUFFIXES //////////////////////////
  ////////////////////////         INPUT         //////////////////////////
  using BaseBackend::ReadSuffix;
  using BaseBackend::ReadIntSuffix;
  using BaseBackend::ReadDblSuffix;
  using BaseBackend::ReportSuffix;
  using BaseBackend::ReportIntSuffix;
  using BaseBackend::ReportDblSuffix;

  void InputExtras() override {
    if (!nPlateauSetups_++)
      plateauState_.SaveOptions();        // before native MO options
    BaseBackend::InputExtras();
    InputMIPExtras();
  }

  virtual void InputMIPExtras() {
    if (lazy_user_cuts())
      InputLazyUserCuts();
    InputStartValues();
    if (priorities()) {
      if (auto pri_array = ReadSuffix(suf_varpriority))
        VarPriorities( pri_array );
    }
  }

  virtual void InputLazyUserCuts() {
    auto sufLazyVal = ReadIntSuffix( {"lazy", suf::CON} );
    if (sufLazyVal)
      MarkLazyOrUserCuts(sufLazyVal);
  }

  /// Report a suffix on the problem.
  /// Mainly used for testing.
  virtual void ReportProblemSuffix(const char* suf_name, int val) {
    ReportIntSuffix({suf_name, suf::PROBLEM}, {{val}});
  }

  virtual void InputStartValues() {
    InputPrimalDualStartOrBasis(); /// Always
    if ( CanBeMIP() ) {
      InputMIPStart();
    }
  }

  virtual void InputPrimalDualStartOrBasis() {
    bool useBasis = need_basis_in();
    SolutionBasis basis;
    if (useBasis) {
      basis.varstt = ReadSuffix(suf_varstatus);
      basis.constt = ReadSuffix(suf_constatus);
      useBasis = bool(basis);
    }
    Solution sol0;           // initial guesses
    sol0.primal = this->InitialValues();
    sol0.spars_primal = this->InitialValuesSparsity();
    sol0.dual = this->InitialDualValues();
    if (HavePrimalDualStart(sol0) && (
          2<=warmstart() ||
          (1==warmstart() && !useBasis))) {
      const int passed = AddPrimalDualStart(sol0);
      if ( 2==warmstart() )  // Why should we submit only the warmstart?
        useBasis = false;
      ReportPrimalDualStartUse(sol0, passed);
    }
    if (useBasis) {
      SetBasis(basis);
      if (debug_mode()) {                    // Report received statuses
        ReportSuffix(suf_testvarstatus, basis.varstt); // Should we check that
        ReportSuffix(suf_testconstatus, basis.constt); // Impl uses them?
      }
    }
  }

  /// Report the use of the incoming primal-dual start.
  /// @param passed: result of AddPrimalDualStart() (bits 1, 2).
  /// Debug suffixes show the values passed to the solver.
  /// Where partial starts apply (see PartialStartApplies()), warn about
  /// incoming primal values not passed, and about incoming dual values
  /// not passed unless primal values were: after a solve, AMPL sends
  /// both, and drivers taking primal values only would warn on every
  /// re-solve. Otherwise primal values go to the MIP start.
  void ReportPrimalDualStartUse(const Solution& sol0, int passed) {
    const bool fPrimal = sol0.primal.size(), fDual = sol0.dual.size();
    if (debug_mode()) {
      if (fPrimal && (1 & passed))
        ReportSuffix(suf_testvarini, sol0.primal);
      if (fDual && (2 & passed))
        ReportSuffix(suf_testconini, sol0.dual);
    }
    if (!PartialStartApplies())
      return;
    if (fPrimal && !(1 & passed))
      this->AddWarning("alg:start:primal",
                       "Incoming primal start values not used: "
                       "not supported by the driver for this model "
                       "or without dual values");
    if (fDual && !(2 & passed) && !(1 & passed))
      this->AddWarning("alg:start:dual",
                       "Incoming dual start values not used: "
                       "not supported by the driver for this model "
                       "or without primal values");
  }

  /// Whether the incoming initial values make a primal-dual start.
  /// Where partial starts apply (see PartialStartApplies()), primal
  /// or dual values alone suffice, as allowed by alg:startpartial;
  /// otherwise both are needed (primal values go to the MIP start,
  /// see InputMIPStart()).
  /// AddPrimalDualStart() receives the vectors as they came: an empty one
  /// is filled with zeros by value presolve, so implementations
  /// should pass to the solver only vectors nonempty before presolve.
  bool HavePrimalDualStart(const Solution& sol0) const {
    const bool fPrimal = sol0.primal.size(), fDual = sol0.dual.size();
    if (fPrimal && fDual)
      return true;
    const int partial =
        PartialStartApplies() ? GetMIPOptions().startpartial_ : 0;
    return (fPrimal && (1 & partial)) || (fDual && (2 & partial));
  }

  /// Whether primal or dual values alone can make a primal-dual start:
  /// for models without unfixed integer variables (after reformulation),
  /// and for drivers without MIP starts (e.g., MINLP in Knitro).
  /// Not IsMIP(): a solver may classify a continuous model with
  /// general constraints as MIP (Gurobi 13 with nonlinear functions).
  bool PartialStartApplies() const {
    return !BackendWithModelManager::HasUnfixedIntVars()
        || !IMPL_HAS_STD_FEATURE( MIPSTART );
  }

  virtual void InputMIPStart() {
    if (warmstart() && this->InitialValues().size() > 0) {
      if (IMPL_HAS_STD_FEATURE( MIPSTART )) {
        AddMIPStart(
              this->InitialValues(),
              this->InitialValuesSparsity() );
        if (debug_mode()) {                    // Report received initials
          ReportSuffix(suf_testMIPini,         // Should we check that
                       this->InitialValues());
        }                                      // Impl uses them?
      }
    }
  }


  //////////////////////// STANDARD MIP SUFFIXES //////////////////////////
  ////////////////////////         OUtPUT        //////////////////////////
  void ReportStandardSuffixes() override {
    BaseBackend::ReportStandardSuffixes();
    ReportStandardMIPSuffixes();
  }

  virtual void ReportStandardMIPSuffixes() {
    if (need_basis_out())
      ReportBasis();
    ReportRays();
    CalculateAndReportIIS();
    if (IsMIP())
      CalculateAndReportMIPGap();
    ReportBestDualBound();
    if (sensitivity() && (!IsMIP() || FixedModelReady()))
      ReportSensitivity();
  }

  virtual void ReportBasis() {
    /// Rely on solver reporting both vectors only if valid basis exists
    if (auto basis = GetBasis()) {
      ReportSuffix(suf_varstatus, basis.varstt);
      ReportSuffix(suf_constatus, basis.constt);
    }
  }

  virtual void ReportRays() {
    if ( need_ray_primal() &&
         ( this->IsProblemUnbounded() ||
           this->IsProblemIndiffInfOrUnb() )) {
      ReportSuffix(suf_unbdd, Ray() );
    }
    if ( need_ray_dual() &&
         ( this->IsProblemInfeasible() ||
           this->IsProblemIndiffInfOrUnb() )) {
      ReportSuffix(suf_dunbdd, DRay() );
    }
  }

  /// MIP gap, dual bound
  void RecordMOPassMIPStats(MultiobjPassStats& stats) override {
    if (IMPL_HAS_STD_FEATURE( RETURN_MIP_GAP ))
      this->RecordMOPassValue(stats.objpass_mipgap_, MIPGap());
    if (IMPL_HAS_STD_FEATURE( RETURN_BEST_DUAL_BOUND ))
      this->RecordMOPassValue(stats.objpass_objbound_, BestDualBound());
  }


  virtual void CalculateAndReportIIS() {
    if (( this->IsProblemInfeasible() ||
               this->IsProblemIndiffInfOrUnb() ) &&
        GetMIPOptions().exportIIS_) {
      try {
        ComputeIIS();
      } catch (const std::exception& exc) {
        this->AddWarning("IIS_COMPUTE",   // Can add warning before SOL output
                   std::string("Error computing IIS: ")
                       + exc.what());
      }
      this->SetStatus( this->GetSolveResult() );

      if (this->IsProblemInfeasible()) {      // can be unbounded
        auto iis = GetIIS();
        ReportSuffix(sufIISCon, iis.coniis);
        ReportSuffix(sufIISVar, iis.variis);
      }
    }
  }

  virtual void CalculateAndReportMIPGap() {
    double gaprel[] = {0.0};
    double gapabs[] = {0.0};
    if (1 & GetMIPOptions().returnMipGap_
        || !(GetMIPOptions().returnMipGap_ & 4)) {
      try {
        gaprel[0] = MP_DISPATCH( MIPGap() );
        if (1 & GetMIPOptions().returnMipGap_) {
          this->ReportFirstSuffixValue(sufRelMipGapObj, gaprel[0]);
          ReportSuffix(sufRelMipGapProb, gaprel);
        }
      } catch (const std::exception& exc) {
        this->AddWarning(".relmipgap", exc.what());
      }
    }
    if (2 & GetMIPOptions().returnMipGap_
        || !(GetMIPOptions().returnMipGap_ & 4)) {
      try {
        gapabs[0] = MP_DISPATCH( MIPGapAbs() );
        if (2 & GetMIPOptions().returnMipGap_) {
          this->ReportFirstSuffixValue(sufAbsMipGapObj, gapabs[0]);
          ReportSuffix(sufAbsMipGapProb, gapabs);
        }
      } catch (const std::exception& exc) {
        this->AddWarning(".absmipgap", exc.what());
      }
    }
    if (!(GetMIPOptions().returnMipGap_ & 4)) {
      if(gapabs[0] > 0. && gapabs[0] < MP_DISPATCH(Infinity()))
        BaseBackend::AddToSolverMessage(
              fmt::format("absmipgap={}, relmipgap={}",
                          gapabs[0], gaprel[0]));
    }
  }

  virtual void ReportBestDualBound() {
    if (GetMIPOptions().returnBestDualBound_) {
      try {
        std::vector<double> dbl(1, MP_DISPATCH( BestDualBound() ));
        this->ReportFirstSuffixValue(sufBestBoundObj, dbl[0]);
        ReportSuffix(sufBestBoundProb, dbl);
      } catch (const std::exception& exc) {
        this->AddWarning(".bestbound", exc.what());
      }
    }
  }

  virtual void ReportSensitivity() {
    SensRanges sensr = GetSensRanges();
    ReportSuffix( {"senslbhi", suf::Kind::VAR}, sensr.varlbhi );
    // ReportSuffix( {"senslb", suf::Kind::VAR}, sensr.varlb );
    ReportSuffix( {"senslblo", suf::Kind::VAR}, sensr.varlblo );
    ReportSuffix( {"sensubhi", suf::Kind::VAR}, sensr.varubhi );
    // ReportSuffix( {"sensub", suf::Kind::VAR}, sensr.varub );
    ReportSuffix( {"sensublo", suf::Kind::VAR}, sensr.varublo );
    ReportSuffix( {"sensobjhi", suf::Kind::VAR}, sensr.varobjhi );
    ReportSuffix( {"up", suf::Kind::VAR}, sensr.varobjhi );   // CPLEXASL
    ReportSuffix( {"sensobj", suf::Kind::VAR}, sensr.varobj );
    ReportSuffix( {"current", suf::Kind::VAR}, sensr.varobj );
    ReportSuffix( {"sensobjlo", suf::Kind::VAR}, sensr.varobjlo );
    ReportSuffix( {"down", suf::Kind::VAR}, sensr.varobjlo );
    ReportSuffix( {"sensrhshi", suf::Kind::CON}, sensr.conrhshi );
    ReportSuffix( {"up", suf::Kind::CON}, sensr.conrhshi );
    // ReportSuffix( {"sensrhs", suf::Kind::CON}, sensr.conrhs );
    ReportSuffix( {"sensrhslo", suf::Kind::CON}, sensr.conrhslo );
    ReportSuffix( {"down", suf::Kind::CON}, sensr.conrhslo );
    ReportSuffix( {"senslbhi", suf::Kind::CON}, sensr.conlbhi );
    // ReportSuffix( {"senslb", suf::Kind::CON}, sensr.conlb );
    ReportSuffix( {"senslblo", suf::Kind::CON}, sensr.conlblo );
    ReportSuffix( {"sensubhi", suf::Kind::CON}, sensr.conubhi );
    // ReportSuffix( {"sensub", suf::Kind::CON}, sensr.conub );
    ReportSuffix( {"sensublo", suf::Kind::CON}, sensr.conublo );
  }


  ////////////////////////////////////////////////////////////
  /////////////////// MIP Backend options ////////////////////
  ////////////////////////////////////////////////////////////
private:
  struct Options {
    int lazy_user_cuts_ = 3;
    int basis_=3;
    int warmstart_=3;
    int startpartial_=3;
    int importPriorities_=1;
    int rays_=3;
    int exportIIS_=0;
    int returnMipGap_=0;
    int returnBestDualBound_=0;
    int solnSens_=0;
    int fixModel_=0;
    double fixedTimeLimit_ = -1;
    int fixedIterLimit_ = -1;
  };
  Options mipStoredOptions_;

  PlateauState plateauState_;
  int nPlateauSetups_ {0};


protected:
  const Options& GetMIPOptions() const { return mipStoredOptions_; }
  Options& GetMIPOptions() { return mipStoredOptions_; }

  int lazy_user_cuts() const {
    return IMPL_HAS_STD_FEATURE(LAZY_USER_CUTS) ?
                GetMIPOptions().lazy_user_cuts_ : 0;
  }
  /// Whether we need to mark .lazy>0 cuts as 'lazy'
  bool lazy_cuts() const { return 1 & lazy_user_cuts(); }
  /// Whether we need to mark .lazy<0 cuts as 'user'
  bool user_cuts() const { return 2 & lazy_user_cuts(); }

  int basis() const
  { return IMPL_HAS_STD_FEATURE(BASIS) ? GetMIPOptions().basis_ : 0; }
  bool need_basis_in() const { return 1 & basis(); }
  bool need_basis_out() const {
    return IsMIP() ?
          (need_fixed_MIP()) :          // assume the solver did it
          (2 & basis());
  }

  int warmstart() const
  { return IMPL_HAS_STD_FEATURE(WARMSTART) ? GetMIPOptions().warmstart_ : 0; }

  int priorities() const {
    return IMPL_HAS_STD_FEATURE(VAR_PRIORITIES) ?
          GetMIPOptions().importPriorities_ : 0;
  }

  int rays() const
  { return IMPL_HAS_STD_FEATURE(RAYS) ? GetMIPOptions().rays_ : 0; }
  bool need_ray_primal() const { return 1 & rays(); }
  bool need_ray_dual() const { return 2 & rays(); }

  int sensitivity() const {
      return IMPL_HAS_STD_FEATURE(SENSITIVITY_ANALYSIS) ?
                  GetMIPOptions().solnSens_ : 0;
  }

  /// Whether need duals/basis/sens from MIP
  /// Need at least duals when this option is on
  int need_fixed_MIP() const {
    return IMPL_HAS_STD_FEATURE( FIX_MODEL ) ?
          GetMIPOptions().fixModel_ : 0;
  }

  double fixed_model_time_limit() const { return GetMIPOptions().fixedTimeLimit_; }
  int fixed_model_iter_limit() const { return GetMIPOptions().fixedIterLimit_; }

  double plateau_time() const {
    return IMPL_HAS_STD_FEATURE(PLATEAU_STOP) ?
               plateauState_.opts_.plateau_time_ : 0.0;
  }

  /// Whether the plateau stopping logic should be armed for this solve
  bool plateau_active() const
  { return plateau_time() > 0.0; }

  int plateau_get_current_objective() const {
    assert(n_current_pass_ >= 0);
    return n_current_pass_;
  }

  void plateau_set_current_objective(int objn, int nobjs) {
    // When setting the current objective in a native solve,
    // also update the per-pass overrides from the options
    // NOTE: check pass vs objective number for objectives with
    // equal priority
    // auto passes = pSetter->GetPassesWithOptions();

    assert(nPlateauSetups_);    // before we reset options from dflt

    n_current_pass_ = objn;
    plateauState_.SetCurrentObjective(objn);
    // If nobjs==-1, then we are in a MO-emulator solve, so the options
    // are set while preparing the iteration
    if (nobjs == -1) return;

    auto pSetter = this->GetObjOptionSetter();
    double v;
    int iv;
    int pass = objn;


    static const std::unordered_map<std::string, double PlateauState::Options::*>
        dblOptions = {
            {"plateautime", &PlateauState::Options::plateau_time_},
            {"plateauabstol", &PlateauState::Options::abstol_},
            {"plateaureltol", &PlateauState::Options::reltol_},
            {"plateauwarmup", &PlateauState::Options::warmup_time_},
            {"plateauwarmuprelgap", &PlateauState::Options::warmup_relgap_},
            {"plateauwarmupabsgap", &PlateauState::Options::warmup_absgap_},
            {"plateaurelgaptol", &PlateauState::Options::relmipgap_tol_},
            {"plateauabsgaptol", &PlateauState::Options::absmipgap_tol_}
    };
    static const std::unordered_map<std::string, int PlateauState::Options::*>
        intOptions = {
            {"plateaulog", &PlateauState::Options::log_}
    };
    for (const auto& [optName, member] : dblOptions) {
      if (pSetter->GetPassOptionValueDbl(pass, optName.c_str(), v))
        plateauState_.opts_.*member = v;
    }
    for (const auto& [optName, member] : intOptions)
      if (pSetter->GetPassOptionValueInt(pass, optName.c_str(), iv)) {
        plateauState_.opts_.*member = iv;
      }
  }

  /// Whether to print plateau status on every callback report
  bool plateau_log() const
  { return 0!=plateauState_.opts_.log_; }

  /// To be called by the driver's native incumbent callback with the
  /// new incumbent objective value.
  /// Return true if the solve should be terminated now (plateau reached).
  bool ReportIncumbentForPlateau(double objVal) {
    return plateauState_.ReportIncumbent(objVal);
  }

  /// To be called by the driver's native callback with the current
  /// (relative) MIP gap. Uses mip:plateauabsgaptol and mip:plateaurelgaptol as 
  /// tolerances for the gap value(s)
  /// Return true if the solve should be terminated now (plateau reached).
  bool ReportGapForPlateau(double absgap, double relgap) {
    return plateauState_.ReportGap(absgap, relgap);
  }

  /// Can be called in auxiliary callbacks to increase the granularity
  /// of the plateau stopping logic. Returns true if the solve should be
  /// stopped (only checks if the time since the last sufficient improvement 
  /// has exceeded mip:plateautime).
  bool CheckTimeoutForPlateau() {
	  return plateauState_.CheckTimeout();
  }

private:
  int n_current_pass_ {-1};


public:
  void InitStandardOptions() override {
    BaseBackend::InitStandardOptions();
    InitMIPOptions();
  }

  /// Arm the plateau-stop callback(s), if requested and supported,
  /// alongside the standard timer/interrupter setup.
  void SetupTimerAndInterrupter() override {
    BaseBackend::SetupTimerAndInterrupter();
  }

  void SetupPlateau() override {
    if (plateau_active()) {
      SetupPlateauCallbacks();
      if (this->GetMM().IsMOEmulationOn())
        // Emulated MO: this pass's per-objective options are applied
        // separately, while preparing the iteration (SetMultiObjectiveOptions()).
        plateau_set_current_objective(0, -1);
      else
        // Native multiobj (or plain single-objective solve): there is
        // no separate per-iteration setup call, so pass 0's options
        // (if overridden) must be applied right away. Any later
        // passes are picked up by the driver's native per-objective
        // callback invoking plateau_set_current_objective() itself.
        plateau_set_current_objective(0, 0);
    }
  }

  using BaseBackend::AddStoredOption;

  using BaseBackend::debug_mode;


  ////////////////////////////////////////////////////////////////
protected:
  const mp::OptionValueInfo values_01_noyes_0default_[2] = {
    {     "0", "No (default)", 0 },
    {     "1", "Yes.", 1}
  };

  const mp::OptionValueInfo values_01_noyes_1default_[2] = {
    {     "0", "No", 0 },
    {     "1", "Yes (default)", 1}
  };

  const mp::OptionValueInfo values_lpwarmstart_[4] = {
      {     "-1", "Default (equivalent to 2 for PDHG, to 1 otherwise)", -1 },
      {     "0", "Ignore any warm start information (generally).", 0 },
      {     "1", "Use warm start information to solve the original, unpresolved problem.", 1},
      {     "2", "If presolve is enabled, use warm start to solve the presolved problem. "
       "Otherwise, setting 2 prioritizes start vectors (primal/dual), while "
       "setting 1 prioritizes basis statuses.", 2 }
  };

  const mp::OptionValueInfo values_autonoyes_[3] = {
    {     "-1", "Automatic choice (default)", 0 },
    {     "0", "No", 0 },
    {     "1", "Yes.", 1}
  };

  const mp::OptionValueInfo values_autonomodaggr_[4] = {
    {     "-1", "Automatic choice (default)", 0 },
    {     "0", "No", 0 },
    {     "1", "Yes, moderate", 1},
    {     "2", "Yes, aggressive.", 2}
  };

  const mp::OptionValueInfo values_autonoconsaggr_[4] = {
      { "-1", "Automatic choice (default)", -1},
      { "0", "No", 0},
      { "1", "Conservative", 1},
      { "2", "Aggressive.", 2}
  };

  const mp::OptionValueInfo values_basis_[4] = {
    {     "0", "No", 0 },
    {     "1", "Use incoming basis (if provided)", 1},
    {     "2", "Return final basis", 2},
    {     "3", "Both (1 + 2 = default)", 3}
  };

  const mp::OptionValueInfo values_warmstart_[4] = {
      {     "0", "No (an incoming LP basis is still used, see alg:basis)", 0 },
      {     "1", "Yes (for LP: if there is no incoming alg:basis)", 1},
      {     "2", "Yes (for LP: omitting the incoming alg:basis, if any)", 2},
      {     "3", "Yes (for LP: together with the incoming alg:basis, if any; default).", 3}
  };

  const mp::OptionValueInfo values_rays_[4] = {
    {     "0", "Neither", 0 },
    {     "1", "Just .unbdd", 1},
    {     "2", "Just .dunbdd", 2},
    {     "3", "Both (default)", 3}
  };

  ////////////////////////////////////////////////////////////////
  virtual void InitMIPOptions() {
      if (IMPL_HAS_STD_FEATURE( LAZY_USER_CUTS ))
        AddStoredOption("mip:lazy lazy",
          "Whether to recognize suffix .lazy on constraints: "
          "sum of\n"
          "\n"
          "|  1 - Accept .lazy>0 values (true lazy constraints, if supported)\n"
          "|  2 - Accept .lazy<0 values (user cuts, if supported)\n"
          "\n"
          "Default lazy = 3 ==> accept both.",
          GetMIPOptions().lazy_user_cuts_);

    if (IMPL_HAS_STD_FEATURE( BASIS ))
      AddStoredOption("alg:basis basis",
                      "Whether to use and/or return a basis for LP models "
                      "(variable/constraint suffixes .(s)status):\n"
                      "\n.. value-table::\n"
                      "\n"
                      "See alg:start for interaction with the LP warmstart.\n"
                      "\n"
                      "See also mip:basis and qcp:dual (for some solvers).",
                      GetMIPOptions().basis_, values_basis_);

    if (IMPL_HAS_STD_FEATURE( WARMSTART ))
      AddStoredOption("alg:start warmstart",
                      "Whether to use incoming primal (and dual, for LP) variable values "
                      "in a warmstart:\n "
                      "\n.. value-table::",
                      GetMIPOptions().warmstart_, values_warmstart_);

    if (IMPL_HAS_STD_FEATURE( WARMSTART ))
      AddStoredOption("alg:startpartial startpartial",
                      "For continuous models (no unfixed integer "
                      "variables, also after reformulation), and for solvers "
                      "without MIP starts, whether to use incoming "
                      "primal or dual values (see alg:start) when the "
                      "other ones are not provided: sum of\n"
                      "\n"
                      "|  1 - Primal values without dual values\n"
                      "|  2 - Dual values without primal values\n"
                      "\n"
                      "Default = 3 (both). With 0, primal and dual values "
                      "are only used together (the behavior of earlier "
                      "versions). A solver or algorithm may ignore an "
                      "incomplete start. With alg:start=2, the incoming "
                      "basis is not used also with an incomplete start.",
                      GetMIPOptions().startpartial_);

    if (IMPL_HAS_STD_FEATURE( VAR_PRIORITIES ))
      AddStoredOption("mip:priorities priorities",
        "0/1*: Whether to read the branch and bound priorities from the"
        " .priority suffix.",
        GetMIPOptions().importPriorities_);


    if (IMPL_HAS_STD_FEATURE( RAYS ))
      AddStoredOption("alg:rays rays",
                      "Whether to return suffix .unbdd (unbounded ray) "
                      "if the objective is unbounded "
                      "or suffix .dunbdd (Farkas dual) if the constraints "
                      "are infeasible:\n"
                      "\n.. value-table::\n",
                      GetMIPOptions().rays_, values_rays_);

    if (IMPL_HAS_STD_FEATURE( IIS ))
      AddStoredOption("iis:find iisfind iis alg:iisfind",
                      "Whether to find and export an IIS. "
                      "Default = 0 (don't export).\n"
                      "\n"
                      "Presolve can make the IIS refer to transformed "
                      "constraints, or miss original ones. For exact "
                      "results, switch it off: in AMPL ``option presolve 0;``, "
                      "in MP ``cvt:pre:all=0``.",
                      GetMIPOptions().exportIIS_);

    if (IMPL_HAS_STD_FEATURE( RETURN_MIP_GAP ))
      AddStoredOption("mip:return_gap return_mipgap",
        "Whether to return mipgap suffixes or include mipgap values "
    "(|objectve - .bestbound|) in the solve_message:  sum of\n"
    "\n"
    "| 1 - Return .relmipgap suffix (relative to |obj|)\n"
    "| 2 - Return .absmipgap suffix (absolute mipgap)\n"
    "| 4 - Suppress mipgap values in solve_message.\n"
    "\n"
    "Default = 0.  The suffixes are on the objective and problem. "
    "Returned suffix values are +Infinity if no integer-feasible "
    "solution has been found, in which case no mipgap values are "
    "reported in the solve_message.",
        GetMIPOptions().returnMipGap_);

    if (IMPL_HAS_STD_FEATURE( RETURN_BEST_DUAL_BOUND ))
      AddStoredOption("mip:bestbound bestbound return_bound",
        "Whether to return suffix .bestbound for the "
        "best known MIP dual bound on the objective value:\n"
        "\n.. value-table::\n"
        "The suffix is on the objective and problem and is -Infinity "
        "for minimization problems and +Infinity for maximization "
        "problems if there are no integer variables or if a dual bound "
        "is not available.",
          GetMIPOptions().returnBestDualBound_, values_01_noyes_0default_);

    if (IMPL_HAS_STD_FEATURE( SENSITIVITY_ANALYSIS ))
      AddStoredOption("alg:sens sens solnsens sensitivity",
                      "Whether to return suffixes for solution sensitivities, i.e., "
                      "ranges of values for which the optimal basis remains optimal "
                      "(note that the variable and objective values can change):\n"
                      "\n"
                      "|  0 - No (default)\n"
                      "|  1 - Yes:  suffixes returned on variables are\n"
                      "|    .sensobjlo = smallest objective coefficients\n"
                      "|    .down      = same as .sensobjlo\n"
                      "|    .sensobj   = current objective coefficients\n"
                      "|    .current   = same as .sensobj\n"
                      "|    .sensobjhi = greatest objective coefficients\n"
                      "|    .up        = same as .sensobjhi\n"
                      "|    .senslblo  = smallest variable lower bounds\n"
                      // "|    .senslb   = current variable lower bounds\n"
                      "|    .senslbhi  = greatest variable lower bounds\n"
                      "|    .sensublo  = smallest variable upper bounds\n"
                      // "|    .sensub   = current variable upper bounds\n"
                      "|    .sensubhi  = greatest variable upper bounds;\n\n"
                      " suffixes for all constraints are\n"
                      "|    .senslblo = smallest constraint lower bounds\n"
                      // "|    .senslb   = current constraint lower bounds\n"
                      "|    .senslbhi = greatest constraint lower bounds\n"
                      "|    .sensublo = smallest constraint upper bounds\n"
                      // "|    .sensub   = current constraint upper bounds\n"
                      "|    .sensubhi = greatest constraint upper bounds;\n\n"
                      " suffixes for one-sided constraints only:\n"
                      "|    .sensrhslo = smallest right-hand side values\n"
                      "|    .down      = same as .sensrhslo\n"
                      // "|    .sensrhs   = current right-hand side values\n"
                      "|    .sensrhshi = greatest right-hand side values.\n"
                      "|    .up        = same as .sensrhshi.\n"
                      "\n"
                      "The suffixes correspond to the AMPL solver model, "
                      "command 'solexpand'. For easiest interpretation, "
                      "disable AMPL presolve, 'option presolve 0;'"
                      ,
                    GetMIPOptions().solnSens_);

    if (IMPL_HAS_STD_FEATURE( FIX_MODEL )) {
      AddStoredOption("mip:basis fixmodel mip:fix",
                      (std::string("Whether to compute duals / basis / sensitivity for MIP models. ") +
                      (IsFixedModelEmulated() ?
                       "Emulated by fixing integer variables to an incumbent and solving "
                       "a continuous model. Currently supports linear algebraic models only "
                       "(no SOS, piecewise-linear, logical, or general constraints). " : "") +
                      "\n\n.. value-table::\n").c_str(),
                    GetMIPOptions().fixModel_, values_01_noyes_0default_);
      AddStoredOption("mip:basis:timelimit",
                      "Time limit in seconds for the fixed-model solve only. "
                      "-1 (default) uses the solver default, independently of the MIP time limit. "
                      "For emulation, 0 skips the supplementary solve.",
                      GetMIPOptions().fixedTimeLimit_, -1.0, DBL_MAX);
      AddStoredOption("mip:basis:iterlimit", FixedModelIterationLimitHelp(),
                      GetMIPOptions().fixedIterLimit_, -1, INT_MAX);
    }

    if (IMPL_HAS_STD_FEATURE( PLATEAU_STOP )) {
      AddStoredOption("mip:plateau:time mip:plateautime plateautime",
        "Stop the MIP search if the incumbent objective (and, if "
        "mip:plateauabsgaptol/mip:plateaurelgaptol are set, the MIP gap) "
        "has not improved by at least mip:plateauabstol or "
        "mip:plateaureltol for this many seconds. Default 0 (disabled).",
        plateauState_.opts_.plateau_time_);

      AddStoredOption("mip:plateau:abstol mip:plateauabstol plateauabstol",
        "Minimum absolute objective improvement to reset the "
        "mip:plateautime timer. Default 0 (any improvement resets the timer).",
        plateauState_.opts_.abstol_);

      AddStoredOption("mip:plateau:reltol mip:plateaureltol plateaureltol",
        "Minimum relative objective improvement, as a fraction of the current "
        "value, to reset the mip:plateautime timer. Default 0.",
        plateauState_.opts_.reltol_);

      AddStoredOption("mip:plateau:warmup mip:plateauwarmup plateauwarmup",
        "Grace period (in seconds) after the solve starts before "
        "mip:plateautime is checked. Default 0.",
        plateauState_.opts_.warmup_time_);

      AddStoredOption("mip:plateau:log mip:plateaulog plateaulog",
          "Whether to print the current plateau status. Default 0 (silent).",
          plateauState_.opts_.log_);
    }

    if (IMPL_HAS_STD_FEATURE( PLATEAU_STOP_BOUND )) {
        // Only meaningful for solvers that also report gap: an
        // incumbent-only driver never has a real gap value to offer
        // these checks, so they'd never do anything for it.
        AddStoredOption("mip:plateau:warmup:relgap mip:plateauwarmuprelgap plateauwarmuprelgap",
            "Relative MIP gap to be reached before mip:plateautime is "
            "checked. Default 0.",
            plateauState_.opts_.warmup_relgap_);

        AddStoredOption("mip:plateau:warmup:absgap mip:plateauwarmupabsgap plateauwarmupabsgap",
            "Absolute MIP gap to be reached before mip:plateautime is "
            "checked. Default 0.",
            plateauState_.opts_.warmup_absgap_);

        AddStoredOption("mip:plateau:relgaptol mip:plateaurelgaptol plateaurelgaptol",
            "If set (>0), also track the reported relative MIP gap as progress "
            "for mip:plateautime: the plateau timer resets whenever the relative "
            "gap shrinks by at least this amount. Default 0 (disabled).",
            plateauState_.opts_.relmipgap_tol_);

        AddStoredOption("mip:plateau:absgaptol mip:plateauabsgaptol plateauabsgaptol",
            "If set (>0), also track the reported absolute MIP gap as progress "
            "for mip:plateautime: the plateau timer resets whenever the absolute "
            "gap shrinks by at least this amount. Default 0 (disabled).",
            plateauState_.opts_.absmipgap_tol_);
    }
  }



  //////////////////////////////////////////////////////////////////////////////
  //////////////////////////// STANDARD MIP SUFFIXES ///////////////////////////
  //////////////////////////////////////////////////////////////////////////////
private:

  const SuffixDef<int> suf_varstatus = { "sstatus", suf::VAR | suf::OUTPUT };
  const SuffixDef<int> suf_constatus = { "sstatus", suf::CON | suf::OUTPUT };
  /// Testing API
  /// Output suffix values to check they were read correctly
  const SuffixDef<int> suf_testvarstatus = { "test_sstatus", suf::VAR | suf::OUTPUT };
  const SuffixDef<int> suf_testconstatus = { "test_sstatus", suf::CON | suf::OUTPUT };

  /// Testing API
  /// Output primal/dual initials to check they were read correctly
  const SuffixDef<double> suf_testvarini = { "test_ini_pri", suf::VAR | suf::OUTPUT };
  const SuffixDef<double> suf_testconini = { "test_ini_dua", suf::CON | suf::OUTPUT };

  /// Testing API
  /// Output MIP initials to check they were read correctly
  const SuffixDef<double> suf_testMIPini = { "test_ini_mip", suf::VAR | suf::OUTPUT };

  const SuffixDef<int> suf_varpriority = { "priority", suf::VAR | suf::INPUT };

  const SuffixDef<double> suf_unbdd  = { "unbdd",   suf::VAR | suf::OUTPUT };
  const SuffixDef<double> suf_dunbdd = { "dunbdd",  suf::CON | suf::OUTPUT };

  const SuffixTable iis_table =
      "\n"
      "0\tnon\tnot in the iis\n"
      "1\tlow\tlower bound in the iis\n"
      "2\tfix\tboth bounds in the iis\n"
      "3\tupp\tupper bound in the iis\n"
      "4\tmem\tmember\n"
      "5\tpmem\tpossible member\n"
      "6\tplow\tpossibly lower bound\n"
      "7\tpupp\tpossibly upper bound\n"
      "8\tbug\n"
      "9\tintvar\tinteger variable\n"
      "10\tsemi\tsemi-continuous or semi-integer variable\n"
      ;
  const SuffixDef<int> sufIISCon = { "iis", suf::CON | suf::OUTPUT, iis_table };
  const SuffixDef<int> sufIISVar = { "iis", suf::VAR | suf::OUTPUT, iis_table };

  const SuffixDef<double> sufRelMipGapObj = { "relmipgap", suf::OBJ | suf::OUTPUT };
  const SuffixDef<double> sufRelMipGapProb = { "relmipgap", suf::PROBLEM | suf::OUTPUT };
  const SuffixDef<double> sufAbsMipGapObj = { "absmipgap", suf::OBJ | suf::OUTPUT };
  const SuffixDef<double> sufAbsMipGapProb = { "absmipgap", suf::PROBLEM | suf::OUTPUT };
  const SuffixDef<double> sufBestBoundObj = { "bestbound", suf::OBJ | suf::OUTPUT };
  const SuffixDef<double> sufBestBoundProb = { "bestbound", suf::PROBLEM | suf::OUTPUT };

};

}  // namespace mp

#endif  // MIPBACKEND_H_

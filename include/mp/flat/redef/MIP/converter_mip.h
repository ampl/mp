#ifndef MP2MIP_H
#define MP2MIP_H

#include <climits>
#include <unordered_map>

#include "mp/flat/converter.h"
#include "mp/flat/redef/MIP/redefs_mip_std.h"
#include "mp/flat/redef/encodings.h"
#include "mp/flat/redef/MIP/disj2ind.h"

namespace mp {

/// MIPFlatConverter: converts flattened expressions for MIP
template <class Impl, class ModelAPI,
          class Model = FlatModel< > >
class MIPFlatConverter
    : public FlatConverter<Impl, ModelAPI, Model>,
      public Disj2IndMixin<Impl>
{
public:
  /// Class name for diagnostics
  static constexpr const char* GetTypeName() { return "MIPFlatConverter"; }

  /// BaseConverter typedef
  using BaseConverter = FlatConverter<Impl, ModelAPI, Model>;

  /// Constructor
  MIPFlatConverter(Env& e) : BaseConverter(e) {  }

  /// Disjunction absorption mix-in
  using Disj2Ind = Disj2IndMixin<Impl>;

  /// Hooks: from the mix-in, hiding the empty defaults
  using Disj2Ind::NoteConstraintAdded;
  using Disj2Ind::IfNeedsCvtForParent;
  using Disj2Ind::IfDelayCvtForParent;
  using Disj2Ind::TryConvertParentFirst;


  ///////////////////// MIP CONSTRAINT CONVERTERS ///////////////////////
  /// Reuse default (empty) ones
  USE_BASE_CONSTRAINT_CONVERTERS( BaseConverter );

  /// Abs
  INSTALL_ITEM_CONVERTER(AbsConverter_MIP)
  /// And
  INSTALL_ITEM_CONVERTER(AndConverter_MIP)
  /// AllDiff
  INSTALL_ITEM_CONVERTER(AllDiffConverter_MIP)
  /// Complementarity linear
  INSTALL_ITEM_CONVERTER(ComplCvtLin_MIP)
  /// Complementarity quadratic
  INSTALL_ITEM_CONVERTER(ComplCvtQuad_MIP)
  /// Count
  INSTALL_ITEM_CONVERTER(CountConverter_MIP)
  /// Div
  INSTALL_ITEM_CONVERTER(DivConverter_MIP)
  /// Integer div, mod (AMPL div, mod)
  INSTALL_ITEM_CONVERTER(IntDivConverter_MIP)
  INSTALL_ITEM_CONVERTER(ModConverter_MIP)
  /// Floor, ceil, round
  INSTALL_ITEM_CONVERTER(FloorConverter_MIP)
  INSTALL_ITEM_CONVERTER(CeilConverter_MIP)
  INSTALL_ITEM_CONVERTER(RoundConverter_MIP)
  /// Products r = x*y (when not accepted natively)
  INSTALL_ITEM_CONVERTER(MulConverter_MIP)
  /// CondLinEQ
  INSTALL_ITEM_CONVERTER(CondLinEQConverter_MIP)
  /// CondQuadEQ
  INSTALL_ITEM_CONVERTER(CondQuadEQConverter_MIP)
  /// CondLinLE
  INSTALL_ITEM_CONVERTER(CondLinLEConverter_MIP)
  /// CondQuadLE
  INSTALL_ITEM_CONVERTER(CondQuadLEConverter_MIP)
  /// CondLinLT
  INSTALL_ITEM_CONVERTER(CondLinLTConverter_MIP)
  /// CondQuadLT
  INSTALL_ITEM_CONVERTER(CondQuadLTConverter_MIP)
  /// CondLinGE
  INSTALL_ITEM_CONVERTER(CondLinGEConverter_MIP)
  /// CondQuadGE
  INSTALL_ITEM_CONVERTER(CondQuadGEConverter_MIP)
  /// CondLinGT
  INSTALL_ITEM_CONVERTER(CondLinGTConverter_MIP)
  /// CondQuadGT
  INSTALL_ITEM_CONVERTER(CondQuadGTConverter_MIP)
  /// IfThenElse
  INSTALL_ITEM_CONVERTER(IfThenElseConverter_MIP)
  /// Implication
  INSTALL_ITEM_CONVERTER(ImplicationConverter_MIP)
  /// ImplLE
  INSTALL_ITEM_CONVERTER(IndicatorLinLEConverter_MIP)
  /// ImplEQ
  INSTALL_ITEM_CONVERTER(IndicatorLinEQConverter_MIP)
  /// ImplGE
  INSTALL_ITEM_CONVERTER(IndicatorLinGEConverter_MIP)
  /// ImplQuadLE
  INSTALL_ITEM_CONVERTER(IndicatorQuadLEConverter_MIP)
  /// ImplQuadEQ
  INSTALL_ITEM_CONVERTER(IndicatorQuadEQConverter_MIP)
  /// ImplQuadGE
  INSTALL_ITEM_CONVERTER(IndicatorQuadGEConverter_MIP)
  /// Min
  INSTALL_ITEM_CONVERTER(MinConverter_MIP)
  /// Max
  INSTALL_ITEM_CONVERTER(MaxConverter_MIP)
  /// Not
  INSTALL_ITEM_CONVERTER(NotConverter_MIP)
  /// NumberofConst
  INSTALL_ITEM_CONVERTER(NumberofConstConverter_MIP)
  /// NumberofVar
  INSTALL_ITEM_CONVERTER(NumberofVarConverter_MIP)
  /// Or
  INSTALL_ITEM_CONVERTER(OrConverter_MIP)
  /// PLConstraint
  INSTALL_ITEM_CONVERTER(PLConverter_MIP)
  /// Pow
  INSTALL_ITEM_CONVERTER(PowConverter_MIP)
  /// PowConstExp
  INSTALL_ITEM_CONVERTER(PowConstExponentConverter_MIP)
  /// SOS2
  INSTALL_ITEM_CONVERTER(SOS2Converter_MIP)

  /// Smooth nonlinear

  /// Multiplication
  INSTALL_ITEM_CONVERTER(MulCvtLE_MIP)
  INSTALL_ITEM_CONVERTER(MulCvtEQ_MIP)
  INSTALL_ITEM_CONVERTER(MulCvtGE_MIP)

  /// Exp
  INSTALL_ITEM_CONVERTER(FuncConConverter_MIP_Exp)
  /// ExpA
  INSTALL_ITEM_CONVERTER(FuncConConverter_MIP_ExpA)
  /// Log
  INSTALL_ITEM_CONVERTER(FuncConConverter_MIP_Log)
  /// LogA
  INSTALL_ITEM_CONVERTER(FuncConConverter_MIP_LogA)
  /// Sin
  INSTALL_ITEM_CONVERTER(FuncConConverter_MIP_Sin)
  /// Cos
  INSTALL_ITEM_CONVERTER(FuncConConverter_MIP_Cos)
  /// Tan
  INSTALL_ITEM_CONVERTER(FuncConConverter_MIP_Tan)
  /// ASin
  INSTALL_ITEM_CONVERTER(FuncConConverter_MIP_Asin)
  /// ACos
  INSTALL_ITEM_CONVERTER(FuncConConverter_MIP_Acos)
  /// ATan
  INSTALL_ITEM_CONVERTER(FuncConConverter_MIP_Atan)
  /// Sinh
  INSTALL_ITEM_CONVERTER(FuncConConverter_MIP_Sinh)
  /// Cosh
  INSTALL_ITEM_CONVERTER(FuncConConverter_MIP_Cosh)
  /// Tanh
  INSTALL_ITEM_CONVERTER(FuncConConverter_MIP_Tanh)
  /// ASinh
  INSTALL_ITEM_CONVERTER(FuncConConverter_MIP_Asinh)
  /// ACosh
  INSTALL_ITEM_CONVERTER(FuncConConverter_MIP_Acosh)
  /// ATanh
  INSTALL_ITEM_CONVERTER(FuncConConverter_MIP_Atanh)


  /// Strict comparison tolerance.
  /// Need a big eps to avoid misinterpretation,
  /// at least the solver's feasibility tolerance
  /// @todo Also for integers if >1?
  /// @todo suffixes?
  double ComparisonEps(int var) const {
    return MPCD(is_var_integer(var)) ? 1.0 : cmpEpsContinuous();
  }
  /// Strict comparison tolerance
  double ComparisonEps(var::Type vartype) const {
    return var::INTEGER==vartype ? 1.0 : cmpEpsContinuous();
  }
  /// Strict comparison tolerance
  template <class BndNType>
  double ComparisonEps(const BndNType& bnt) const
  { return ComparisonEps(bnt.get_result_type()); }


  ///////////////////////////////////////////////////////////////////////
  /////////////////////////// MIP CONSTRAINT MAPS ///////////////////////
public:
  USE_BASE_MAP_FINDERS( BaseConverter )

  /// Specialize MapFind for CondLinConEQ.
  /// We distinguish the case var==const
  int MapFind(const CondLinConEQ& eq0c) {
    const auto isVCC = IsVarConstCmp( eq0c );
    if (isVCC.first)                    // only var==const comparisons
      return MapFind__VarConstCmp(isVCC.second.first, isVCC.second.second);
    return MPD( MapFind__Impl(eq0c) );
  }

  /// Specialize MapInsert for CondLiConEQ
  bool MapInsert(const CondLinConEQ& eq0c, int i) {
    const auto isVCC = IsVarConstCmp( eq0c );
    if (isVCC.first)                    // only var==const comparisons
      return MapInsert__VarConstCmp(isVCC.second.first, isVCC.second.second, i);
    return MPD( MapInsert__Impl(eq0c, i) );
  }

  /// Convert MIP-specific maps
  void ConvertMaps() {
    BaseConverter::ConvertMaps();
    MP_DISPATCH( ConvertEqVarConstMaps() );
  }

  /// Whether might use equality encoding for \a var.
  /// @return false when UEnc apriori not applicable
  bool IfMightUseEqualityEncodingForVar(int var) const {
    if (n_map_cvt_cycles_)   // we've started map conversion
      return false;
    if (IsUEncAprioriExcluded(var))
      return false;
    if (!MPCD(is_var_integer(var))) {
      ExcludeUEncApriori(var);
      return false;
    }
    const bool fMight = IfDomainFitsUEnc(this->lb(var), this->ub(var));
    if (!fMight)
      ExcludeUEncApriori(var);
    return fMight;
  }

  /// Whether an integer domain [lb, ub] is small enough for unary
  /// encoding: at most cvt:uenc:maxdom values, within the int range.
  /// Larger domains use reified inequalities for each compared value.
  bool IfDomainFitsUEnc(double lb, double ub) const {
    return lb>=std::numeric_limits<int>::min()
        && ub<=std::numeric_limits<int>::max()
        && ub-lb+1.0 <= options_.UEncMaxDom_;
  }

  /// Mark variable as "apriori no UEnc"
  void ExcludeUEncApriori(int var) const
  { set_vars_noUEnc_apriori_.insert(var); }
  /// Is var apriori not for UEnc?
  bool IsUEncAprioriExcluded(int var) const {
    return set_vars_noUEnc_apriori_.end() != set_vars_noUEnc_apriori_.find(var);
  }

  /// Obtain extended column \a k of ZZI encoding C^r
  std::vector<double>
  GetZZIExtendedColumn(int r, int k, int v0, int v1) {
    return GetExtendedColumn(*p_zzi_, r, k, v0, v1);
  }


private:
  /// For a single variable, map its equality comparisons
  /// for the comparison value (double), map the EQ0Constraint index
  using SingleVarEqConstMap = std::unordered_map<double, int>;
  /// A map keeping such maps for certain variables
  using VarsEqConstMap = std::unordered_map<int, SingleVarEqConstMap>;
  /// A set for variables not subject to UEncoding apriori
  using AprioriNoUEncSet = std::unordered_set<int>;

  VarsEqConstMap map_vars_eq_const_;
  mutable AprioriNoUEncSet set_vars_noUEnc_apriori_;
  int n_map_cvt_cycles_ = 0;      // number of cycles for map conversion

  P_ZZI_Encoding p_zzi_ { MakeZZIEncoding() };


protected:
  /// Return index of CondLinEQ for this \a val,
  /// if saved before
  int MapFind__VarConstCmp(int var, double val) {
    auto itVar = map_vars_eq_const_.find(var);
    if (map_vars_eq_const_.end() != itVar) {
      auto itCmp = itVar->second.find( val );
      if (itVar->second.end() != itCmp)
        /// Make sure we store the comparisons in CondConEQ's
        return itCmp->second;
    }
    return -1;
  }

  bool MapInsert__VarConstCmp(int var, double val, int i) {
    auto result = map_vars_eq_const_[var].
        insert( { val, i } );
    return result.second;
  }

  /// Result of IsVarConstCmp(): var, const
  using VarConstCmp = std::pair<int, double>;

  /// Check if \a con is a conditional var==const.
  /// For an integer variable, a constant within cvt:pre:inteps of an
  /// integer is that integer (as in FixEqualityResult(), which is off
  /// with cvt:pre:eqresult=0): one flag per integer value. By default
  /// (inteps 0) only an exact integer is; x == 0.3/0.1 is false.
  std::pair<bool, VarConstCmp>
  IsVarConstCmp(const CondLinConEQ& con) const {
    const auto& linEQ = con.GetConstraint();
    if (1==linEQ.size()) {
      assert(1.0==linEQ.coef(0));
      const int x = linEQ.var(0);
      const double c = MPCD( is_var_integer(x) )
          ? MPCD( tolerances() ).SnapToInteger(linEQ.rhs()) : linEQ.rhs();
      return { true, { x, c } };
    }
    return { false, {} };
  }

  /// Convert the var-to-const comparisons left until now
  void ConvertEqVarConstMaps() {
    if (n_map_cvt_cycles_++)
      MP_RAISE("Repeated map conversion cycle");
    for (const auto& m: map_vars_eq_const_) {
      if (!IsUEncAprioriExcluded(m.first)) {  // else it's all done
        if (!WentWithoutEqEncForVar(m.first, m.second)) {
          ConvertEqVarConstMap(m.first, m.second);
          MarkUnusedConditionals(m.first, m.second);
        }
      }
    }
    // 2. Initiate possible conversions into big-M's
    MPD( ConvertAllConstraints() );
  }   // But why the map then?

  /// Aposteriori decide & reformulate cond equalities
  /// without unary encoding?
  bool WentWithoutEqEncForVar(
      int var, const SingleVarEqConstMap& map) {
    if (DontNeedEqEncForVar(var, map)) {
      GoWithoutEqEnc(var, map);
      return true;
    }
    return false;
  }

  /// @return true if don't need UEnc for var _aposteriori_
  bool DontNeedEqEncForVar(
      int var, const SingleVarEqConstMap& map) {
    if (IsUEncAprioriExcluded(var))
      return true;
    const auto& ck = GET_CONSTRAINT_KEEPER(CondLinConEQ);
    if (!ck.IfConsiderConversion())
      return true;
    if (!IfDomainFitsUEnc(MPCD(lb(var)), MPCD(ub(var))))
      return true;                      // final bounds: cvt:uenc:maxdom
    auto lb = int(std::ceil(MPCD(lb(var))));
    auto ub = int(std::floor(MPCD(ub(var))));
    double dom_rng = ub-lb+1;
    if (options_.NoUEncPosCtxRatio_ * map.size()   // Use UEnc if >
        > dom_rng)
      return false;
    int nNegCtx = 0;
    for (const auto& el: map) {
      // Except lb/ub, and conditionals no longer used (e.g., in an
      // implication whose consequent is always true): they have no context
      if (el.first!=lb && el.first!=ub && !ck.IsRedundant(el.second)) {
        const auto& con = ck.GetConstraint(el.second);
        assert(con.GetContext().HasPositive()
               || con.GetContext().HasNegative());
        if (con.GetContext().HasNegative())
          ++nNegCtx;
      }
    }  // When up to (options_.NoUEncNegCtxMax_) values
    // in negative ctx, allow indicators.
    // Example.
    // x is conditionally equated to a single value 5:
    // x==5 ==> ...
    return nNegCtx <= options_.NoUEncNegCtxMax_;
  }

  /// Manually convert all comparisons for this variable
  void GoWithoutEqEnc(int , const SingleVarEqConstMap& map) {
    auto& ck = GET_CONSTRAINT_KEEPER(CondLinConEQ);
    if (!ck.IfConsiderConversion())
      return;
    // 1. Convert the ConLinEq's into indicators.
    // Make sure IfMightUseEqualityEncoding() returns false.
    for (const auto& el: map) {
      if (!ck.IsRedundant(el.second)) {
        ck.ConvertConstraintStd(el.second);  // might absorb its disjunction
      }
    }
    // 2. Initiate possible conversions into big-M's
    //    - done later for all.
  }

  void ConvertEqVarConstMap(int var, const SingleVarEqConstMap& map) {
    CreateUnaryEncoding(var, map);
  }

  /// Create unary encoding once we go for it.
  /// Adds a dummy UnaryEncodingConstraint for graph linking.
  /// Another design would be to have an "EqualityEncodingConstraint"
  /// and move all conversions there (indicators vs unary encoding.)
  /// That would partially automate linking.
  /// A benefit would be if some solver later supports them natively
  /// (IloDistribute?), now they are always converted below.
  void CreateUnaryEncoding(int var, const SingleVarEqConstMap& map) {
    pre::NodeRange valnode;
    {
      auto& ck = GET_CONSTRAINT_KEEPER(CondLinConEQ);
      auto emptylinker =
          MPD( MakeEmptyLinker(ck.SelectValueNodeRange(map.begin()->second)) );
      // Create links from CondLinEQ's into the dummy UEnc
      // @todo We could extend AutoLinkScope to handle many-to-1
      valnode = MPD( AddConstraint( UnaryEncodingConstraint{{var}} ) );
      for (const auto& veq : map) {
        MPD( GetMany2OneLink().AddEntry(
            { ck.SelectValueNodeRange(veq.second), valnode } ));
      }
    }
    // Start AutoLinking from the dummy UEnc into its reformulation
    pre::AutoLinkScope<Impl> auto_link_scope{
      *(Impl*)this, valnode
    };
    // Create UEncoding
    const Model& model = MP_DISPATCH( GetModel() );
    if (!model.is_integer_var(var))
      MP_RAISE("Unary encoding: comparing non-integer variables not implemented");
    const auto lb_dbl = this->lb(var);
    const auto ub_dbl = this->ub(var);
    if (lb_dbl==this->MinusInfty() || ub_dbl==this->Infty())
      MP_RAISE("Equality-comparing unbounded variables not implemented");
    if (lb_dbl<std::numeric_limits<int>::min() || ub_dbl>std::numeric_limits<int>::max())
      MP_RAISE("Equality-comparing variables with domain out of integer range not implemented");
    const int lb = (int)std::round(lb_dbl);
    const int ub = (int)std::round(ub_dbl);
    if (lb > ub)        // empty domain (contradictory bounds passed on
      MP_INFEAS(fmt::format(  // by cvt:pre:infeasvarbnd=0): no encoding
          "Unary encoding: the domain [{}, {}] of a variable is empty",
          lb_dbl, ub_dbl));
    std::vector<int> unaryEncVars(ub-lb+1);
    int nTaken=0;
    // Compared constants outside the (possibly later narrowed) domain,
    // or fractional (beyond cvt:pre:inteps, exactly by default):
    // x==c is false. Their flags have no place in the
    // encoding below and must be fixed here, or they stay free.
    int nOutside=0;
    for (const auto& veq: map) {
      const double c = veq.first;   // keys snapped by IsVarConstCmp()
      if (c<lb || c>ub || !MPCD( tolerances() ).IsNearInteger(c)) {
        ++nOutside;
        this->NarrowVarBounds(
              GET_CONSTRAINT_KEEPER(CondLinConEQ).GetResultVar(veq.second),
              0.0, 0.0);
      }
    }
    for (int v=lb; v!=ub+1; ++v) {  // Running thru the map faster?
      auto itV = map.find(v);
      if (map.end() != itV) {
        ++nTaken;
        unaryEncVars[v-lb] =
          GET_CONSTRAINT_KEEPER(CondLinConEQ).GetResultVar(itV->second);
      } else {
        unaryEncVars[v-lb] = int( this->AddVar(0.0, 1.0, var::INTEGER) );
      }
    }
    assert(map.size()==(size_t)(nTaken+nOutside));
    std::vector<double> coefs(ub-lb+1, 1.0);
    this->AddConstraint(LinConEQ({coefs, unaryEncVars}, 1.0));
    unaryEncVars.push_back(var);
    for (int v=lb; v!=ub+1; ++v) {
      coefs[v-lb] = v;
    }
    coefs.push_back(-1.0);
    this->AddConstraint(LinConEQ({coefs, unaryEncVars}, 0.0));
  }

  /// Mark unused CondLinEQ's which were replaced by UEnc
  void MarkUnusedConditionals(int /*var*/,
      const SingleVarEqConstMap& map) {
    auto& ck = GET_CONSTRAINT_KEEPER(CondLinConEQ);
    for (const auto& el: map) {
      if (!ck.IsRedundant(el.second))   // unused ones need nothing
        ck.MarkAsBridged(el.second);
    }
  }

  ///////////////////////////////////////////////////////////////////////
  /////////////////////// OPTIONS /////////////////////////           ///
public:
  /// Init MIPFlatConverter options
  void InitOptions() {
    BaseConverter::InitOptions();
    InitOwnOptions();
  }

public:
  double cmpEpsContinuous() const { return options_.cmpEps_; }
  double bigMDefault() const { return options_.bigM_default_; }
  /// cvt:bigM_max: warning threshold for big-M values
  double bigMMax() const { return options_.bigM_max_; }

  /// Warn (key "BigMLarge") if the big-M of an indicator
  /// linearization exceeds cvt:bigM_max.
  /// Why: b==1 ==> body <= rhs becomes body + M*b <= U, with U the
  /// body's upper bound (or cvt:bigM) and M = U - rhs (>= forms
  /// alike with the lower bound). The solver's feasibility and
  /// integrality tolerances act on M*b: a b within the integrality
  /// tolerance of 1 relaxes the row by M times that tolerance, so a
  /// large M lets solvers accept wrong points. Derived bounds can be
  /// huge, e.g., e^40 = 2.35e17 for exp(x) at x <= 40.
  /// The conversion is not changed; AddWarning() counts the cases.
  /// @param U: the body bound used, @param rhs: the original rhs,
  /// @param name: the indicator's name, can be empty.
  void WarnIfBigMLarge(double U, double rhs, const char* name) {
    const double M = U - rhs;          // as the row gets it, rounded
    const double Mmax = bigMMax();
    if (Mmax <= 0.0 || std::fabs(M) <= Mmax)
      return;
    // Rhs lost: with b = 1 the row means body <= U - M, which should be
    // rhs; when M is so large that fl(U - rhs) absorbs rhs (e^40 - 5 ==
    // e^40 in double), it is body <= 0 instead. A tiny relative
    // tolerance ignores ordinary rounding of U - M.
    const bool lost = std::fabs((U - M) - rhs)
        > 1e-9 * std::max(1.0, std::fabs(rhs));
    this->AddWarning("BigMLarge", fmt::format(
        "An indicator constraint{}{}{} was linearized with big-M {:.6g}, "
        "above cvt:bigM_max={:g}. Solvers can accept wrong points with "
        "large big-M values, as their tolerances are multiplied by it.{} "
        "Tighten the bounds of the variables involved, or let the solver "
        "accept indicators natively if it can (acc:ind...).",
        *name ? " '" : "", name, *name ? "'" : "", std::fabs(M), Mmax,
        lost ? fmt::format(" Here the right-hand side {:.6g} is lost to "
                           "rounding: the body bound is {:.17g}.", rhs, U)
             : std::string()),
        lost);                       // a lost rhs replaces the example
  }
  double PLApproxRelTol() const { return options_.PLApproxRelTol_; }
  double PLApproxDomain() const { return options_.PLApproxDomain_; }
  /// Max abs value of a PL argument's domain for PL -> SOS2,
  /// <0 if not set
  double PLDomain() const { return options_.PLDomain_; }
  /// Max number of binaries for the exact MIP reformulation of
  /// a product with an integer factor (cvt:mip:intprodbits)
  int IntProdBits() const { return options_.IntProdBits_; }
  /// Flags of cvt:mip:mulflat
  int MulFlatFlags() const { return options_.mulFlat_; }
  /// cvt:mip:prodsq: squares representing x*y
  int ProdSquares() const { return options_.prodSq_; }
  /// How to convert complementarity
  int ComplementarityCvt() const { return options_.complCvt_; }
  /// Complementarity smoothing tolerance
  double ComplementarityCvtTol() const { return options_.complCvtEps_; }

  /// Copies of variables whose squares were already converted for
  /// another direction (SquareWithCtx()): variable -> its last copy
  std::unordered_map<int, int>& SquareArgCopies() { return sq_arg_copies_; }

private:
  std::unordered_map<int, int> sq_arg_copies_;

  struct Options {
    double cmpEps_ { 1e-4 };
    int complCvt_ = 0;
    double complCvtEps_ {1e-9};
    double bigM_default_ { -1 };
    double bigM_max_ { 1e6 };
    double PLApproxRelTol_ { 1e-2 };
    double PLApproxDomain_ { 1e6 };
    double PLDomain_ { -1 };
    int IntProdBits_ { 30 };
    int mulFlat_ { 15 };
    int prodSq_ { 1 };
    double NoUEncPosCtxRatio_ { 0.0 };
    int NoUEncNegCtxMax_ { 1 };
    double UEncMaxDom_ { 10000 };
  };
  Options options_;

  static constexpr mp::OptionValueInfo values_complcvt_[4] = {
      {     "0", "Disjunction: a<=0 || b<=0, a>=0, b>=0", 0 },
      {     "1", "Product: a*b=cvt:compl:tol", 1 },
      {     "2", "Fischer-Burmeister function: sqrt(a^2+b^2+2*cvt:compl:tol)=a+b", 2},
      {     "3", "min(a,b)=0", 3}
  };

  void InitOwnOptions() {
    this->InitDisj2IndOptions();
    this->GetEnv().AddOption("cvt:mip:eps cvt:cmp:eps cmp:eps",
                       "Tolerance for strict comparison of continuous variables for MIP. "
                             "Applies to <, >, and != operators. "
                       "Also applies to negation of conditional comparisons: "
                       "b==1 <==> x<=5 means that with b==0, x>=5+eps. "
                       "Where a bound of x is closer than eps, the strict "
                       "side becomes that bound (x<5e-5 at x>=0: x<=0). "
                             "Normally should be larger or equal to the solver's feasibility tolerance. "
                             "Default: 1e-4.",
                       options_.cmpEps_, 0.0, 1e100);
    this->GetEnv().AddOption("cvt:bigM cvt:bigm cvt:mip:bigM cvt:mip:bigm",
                       "Default value of big-M for linearization of logical constraints. "
                       "Not used by default. Use with care (prefer tight bounds). "
                       "Should be smaller than (1.0 / [integrality tolerance]). "
                       "See also cvt:bigM_max.",
                       options_.bigM_default_, -1.0, 1e100);
    this->GetEnv().AddOption("cvt:bigM_max cvt:bigm_max "
                             "cvt:mip:bigM_max cvt:mip:bigm_max",
                       "Warn (\"BigMLarge\") when the linearization of an "
                       "indicator constraint, also one from a logical "
                       "expression, uses a big-M larger than this value "
                       "(the big-M comes from the bounds of the constraint "
                       "body, or from cvt:bigM). Larger big-M values can "
                       "make solvers accept wrong points, as their "
                       "feasibility and integrality tolerances are "
                       "multiplied by it, and can lose the right-hand side "
                       "to rounding. The conversion itself is not changed. "
                       "0: no warning. Default 1e6.",
                       options_.bigM_max_, 0.0, 1e100);
    this->GetEnv().AddStoredOption("cvt:compl cvt:complementarity",
                             MPCD( ModelAPIAcceptsAndRecommends(
                                     (const NLComplementarity*)nullptr) )
                             ? "Complementarity conversion method. "
                               "Applies only with acc:nlcompl=0: "
                               "by default, complementarity is passed natively. "
                                   "Default 0:\n"
                                   "\n"
                                   ".. value-table::\n"
                             : "Complementarity conversion method "
                               "(unless accepted natively). "
                                   "Default 0:\n"
                                   "\n"
                                   ".. value-table::\n",
                             options_.complCvt_, values_complcvt_);
    this->GetEnv().AddOption("cvt:compl:tol cvt:compl:eps compl:eps",
                             "Tolerance parameter for the product "
                             "and Fischer-Burmeister encodings of complementarity, "
                             "see cvt:compl. Default 1e-9.",
                             options_.complCvtEps_, 0.0, 1e100);
    this->GetEnv().AddOption("cvt:plapprox:reltol plapprox:reltol plapproxreltol",
                       "Relative tolerance for piecewise-linear approximation. Default 0.01.",
                       options_.PLApproxRelTol_, 0.0, 1e100);
    this->GetEnv().AddOption("cvt:plapprox:domain plapprox:domain plapproxdomain",
                       "For piecewise-linear approximated functions, both arguments and result "
                       "are bounded to +-[pladomain]. Default 1e6.",
                       options_.PLApproxDomain_, 0.0, 1e100);
    this->GetEnv().AddOption("cvt:pl:domain pl:domain pldomain",
                       "Max absolute value of the argument of a piecewise-linear "
                       "expression converted to SOS2 (and further to MIP if SOS2 "
                       "is not accepted natively). In the MIP reformulation, "
                       "the solver's feasibility tolerance is amplified by up to "
                       "this value. Not used by default: then an unbounded "
                       "argument is an error in the MIP reformulation, and "
                       "native SOS2 gets exact rays for unbounded sides. "
                       "Use with care (prefer tight bounds).",
                       options_.PLDomain_, -1.0, 1e100);
    this->GetEnv().AddOption("cvt:mip:intprodbits intprodbits",
                       "Products x*y of variables, when not accepted "
                       "natively, with an integer factor of finite bounds "
                       "(and the other factor bounded): "
                       "exact MIP reformulation by binary expansion of the "
                       "integer factor with the smaller range if it needs "
                       "at most this many binary variables. Default 30. "
                       "Otherwise, and with 0, such products are "
                       "approximated as ((x+y)^2-x^2-y^2)/2 with "
                       "piecewise-linear squares, as for continuous factors. "
                       "Products with a binary factor are always exact.",
                       options_.IntProdBits_, 0, 62);
    this->GetEnv().AddOption("cvt:mip:mulflat mulflat",
                       "When quadratic constraints are linearized "
                       "(not accepted by the solver, cvt:quadcon=0, or "
                       "acc:quad...=0), products x*y of variables become "
                       "new variables r = x*y when the model is read "
                       "(x*x: x^2; a product with a binary factor: an "
                       "if-then). Then r gets the direction of its term "
                       "before any conversion, and a square x^2 used both "
                       "by the products and elsewhere is approximated once "
                       "for all its uses. Otherwise, products are "
                       "linearized only when a quadratic constraint is "
                       "converted, after other expressions, and a square "
                       "converted before for one direction is taken of a "
                       "copy of x (see cvt:chk:latectx). Bitwise OR of "
                       "the following values:\n"
                       "\n"
                       "| 1 - Products in constraints, and in a quadratic "
                       "objective not passed to the solver (cvt:quadobj=0)\n"
                       "| 2 - Products in nested expressions, e.g., "
                       "abs(x*y) or (y-x^2)^2, also in the objective\n"
                       "| 4 - Do not substitute quadratic subexpressions "
                       "into linear constraints (cvt:pre:unnest)\n"
                       "| 8 - x*x in a quadratic constraint created by a "
                       "conversion: x^2 instead of ((2x)^2-x^2-x^2)/2\n"
                       "\n"
                       "Default 15. 0: the behavior before this option. "
                       "Values other than 0 and 15 are for diagnostics: "
                       "a single bit can give more late contexts than 0 "
                       "(e.g., with 1, products in rows are converted "
                       "before the nested ones that share them).",
                       options_.mulFlat_, 0, 15);
    this->GetEnv().AddOption("cvt:mip:prodsq prodsq",
                       "Squares representing a product x*y of variables "
                       "for its linearization (when not accepted natively "
                       "and not reformulated exactly, see "
                       "cvt:mip:intprodbits), approximated piecewise-"
                       "linearly:\n"
                       "\n"
                       "| 0 - ((x+y)^2-x^2-y^2)/2: x^2 and y^2 are shared "
                       "with other uses, e.g., the user's x^2, which then "
                       "may need approximation from both sides; smaller "
                       "when many products share the same factors\n"
                       "| 1 - ((x+y)^2-(x-y)^2)/4 (default): two squares "
                       "of their own per product, each approximated for "
                       "one direction; fewer squares when the factors are "
                       "not shared.",
                       options_.prodSq_, 0, 1);
    this->GetEnv().AddOption("cvt:uenc:maxdom uenc:maxdom",
                       "Max number of values ub-lb+1 of an integer "
                       "variable x for its unary encoding (one binary "
                       "variable per value), used for comparisons "
                       "x==const. Larger domains use reified "
                       "inequalities (indicators or big-M) for each "
                       "compared value. 0: never. Default 10000.",
                       options_.UEncMaxDom_, 0.0, 1e100);
    this->GetEnv().AddOption("cvt:uenc:ratio uenc:ratio",
                       "Min ratio (ub-lb+1)/Nvalues to skip unary encoding "
                       "for a variable x, where Nvalues is the number of constants "
                       "used in conditional comparisons x==const. Instead, "
                       "indicator constraints (or big-Ms) are used, if "
                       "uenc:negctx also applies. Default 0.\n"
                             "\n"
                             "Example:\n"
                             "\n"
                             " | var x in 1..9;\n"
                             " | var y >=1 <=200;\n"
                             " | \n"
                             " | s.t. Con: y>3 ==> (x==2 || x==6 || x==5);\n"
                             "\n"
                             "With uenc:ratio>3, this triggers unary encoding for x.",
                       options_.NoUEncPosCtxRatio_, 0.0, 1e100);
    this->GetEnv().AddOption("cvt:uenc:negctx:max uenc:negctx:max cvt:uenc:negctx uenc:negctx",
                       "If cvt:uenc:ratio applies, max number of constants "
                       "in comparisons x==const in negative context "
                       "(equivalently, x!=const in positive context), "
                             "where const!=lb(x) and const!=ub(x), to skip "
                       "unary encoding of x. Default 1.\n"
                             "\n"
                             "Example:\n"
                             "\n"
                             " | var x in 1..9;\n"
                             " | var y >=1 <=200;\n"
                             " | \n"
                             " | s.t. Con: (x==9 || x==2 || x==6) ==> y >= 4;\n"
                             "\n"
                             "With uenc:negctx<=1, this triggers unary encoding for x.",
                       options_.NoUEncNegCtxMax_, 0, INT_MAX);
  }
};

} // namespace mp

#endif // MP2MIP_H

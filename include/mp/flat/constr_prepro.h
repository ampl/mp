#ifndef CONSTR_PREPRO_H
#define CONSTR_PREPRO_H

/*
 * Preprocess flat constraints before adding.
 *
 * Possible tasks:
 * 1. Simplify constraints.
 * 2. Replace a functional constraint by a different one,
 *    via returning its result variable from another
 *    (see, e.g., conditional inequalities, pow).
 * 3. Narrow domain of the result variable,
 *    so that reformulations can be tight
 *    (variable bounds, integrality.)
 *    HOWEVER this now happens only for logical expressions
 *    since nonlinear solvers prefer unbounded result.
 *
 * Possible design for future:
 * A. Standardize fail procedure for infeasibility
 *    (which should be optional,
 *     by default we might leave it to solver?)
 * B. Make prepro code reentrable for presolve.
 * C. Consider existing result bounds.
 *    Example:
 *
 *      max(x, y) <= 5;
 *
 * After functional constraints, this file currently contains
 * preprocessing for static constraints.
 */

#include <type_traits>
#include <cmath>
#include <algorithm>

#include "mp/flat/preprocess.h"
#include "mp/flat/constr_std.h"

namespace mp {

/// A mix-in base class
/// providing preprocessors of flat constraints.
/// Currently used before adding a constraint
/// (if not simplified to nothing).
template <class Impl>
class ConstraintPreprocessors {
public:

  /// Preprocess LFC
  template <class PreprocessInfo>
  void PreprocessConstraint(
      LinearFunctionalConstraint& c, PreprocessInfo& prepro) {
    auto pre = MPD( ComputeBoundsAndType(c.GetAffineExpr()) );
    prepro.narrow_result_bounds( pre.lb(), pre.ub() );
    prepro.set_result_type( pre.type() );
  }

  /// Preprocess QFC
  template <class PreprocessInfo>
  void PreprocessConstraint(
      QuadraticFunctionalConstraint& c, PreprocessInfo& prepro) {
    auto pre = MPD( ComputeBoundsAndType(c.GetQuadExpr()) );
    prepro.narrow_result_bounds( pre.lb(), pre.ub() );
    prepro.set_result_type( pre.type() );
  }

  /// Preprocess Pow
  template <class PreprocessInfo>
  void PreprocessConstraint(
      PowConstraint& c, PreprocessInfo& prepro) {
    auto x = c.GetArguments()[0];
    auto lbx = MPCD( lb(x) );
    if (lbx >= 0.0) {
      auto y = c.GetArguments()[1];
      auto ubx = MPCD( ub(x) );
      auto lby = MPCD( lb(y) );
      auto uby = MPCD( ub(y) );
      if (lbx >= 1e-10 || lby >= 1e-10) {
        std::array<double, 4> rb
            {std::pow(lbx, lby), std::pow(lbx, uby),
                                 std::pow(ubx, lby), std::pow(ubx, uby)};
        prepro.narrow_result_bounds(
            *std::min_element(rb.begin(), rb.end()),
            *std::max_element(rb.begin(), rb.end()) );
      } else {
        std::array<double, 4> rb
            {std::pow(1e-10, lby), std::pow(1e-10, uby),
             std::pow(ubx, lby), std::pow(ubx, uby)};
        prepro.narrow_result_bounds(
            *std::min_element(rb.begin(), rb.end()),
            *std::max_element(rb.begin(), rb.end()) );
      }
    }
  }

  /// Preprocess PowConstExp
  template <class PreprocessInfo>
  void PreprocessConstraint(
      PowConstExpConstraint& c, PreprocessInfo& prepro) {
    auto pwr = c.GetParameters()[0];
    if (0.0==std::fabs(pwr)) {              // decidable case
      prepro.narrow_result_bounds(1.0, 1.0);
      return;
    }
    auto arg = c.GetArguments()[0];
    if (1.0==pwr) {                         // decidable case
      prepro.set_result_var(arg);
      return;
    }
    auto& m = MP_DISPATCH( GetModel() );
    bool lbx_neg = m.lb(arg)<0.0;
    bool ubx_pos = m.ub(arg)>0.0;
    bool pow_int = MPD( is_integer_value(pwr) );
    if ((!pow_int && lbx_neg)          // a is fractional, lbx<0
        || (pwr<0 && lbx_neg)) {       // a<0, lbx<=0
      // We _COULD_ PL approximate when pwr<0, pow_int, lbx<0.
      // But we leave it here (don't even narrow result).
      // Gurobi 10 does not handle a<0 && lbx<0.
    } else {
      auto lbr = std::pow(m.lb(arg), pwr),
          ubr = std::pow(m.ub(arg), pwr);
      if (pow_int && pwr>=0.0) {
        // result integer if x integer, a>=0
        prepro.set_result_type( m.var_type(arg) );
      }
      if (MPD( is_integer_value(pwr / 2.0) )) {  // a even
        if (lbx_neg && ubx_pos) {
          ubr = std::max(lbr, ubr);
          lbr = 0.0;
        }
      }  // else, monotone
      prepro.narrow_result_bounds( std::min(lbr, ubr),
                                   std::max(lbr, ubr) );
    }
  }

  /// Preprocess SignpowConstExp
  template <class PreprocessInfo>
  void PreprocessConstraint(
      SignpowConstExpConstraint& c, PreprocessInfo& prepro) {
    auto pwr = c.GetParameters()[0];
    auto arg = c.GetArguments()[0];
    if (1.0==pwr) {                         // decidable case
      prepro.set_result_var(arg);
      return;
    }
    auto& m = MP_DISPATCH( GetModel() );
    bool lbx_neg = m.lb(arg)<0.0;
    bool ubx_pos = m.ub(arg)>0.0;
    bool pow_int = MPD( is_integer_value(pwr) );
    if ((pwr<0 && lbx_neg)) {       // a<0, lbx<=0
      // We _COULD_ PL approximate when pwr<0, pow_int, lbx<0.
      // But we leave it here (don't even narrow result).
      // Gurobi 13 does not handle a<1 (&& lbx<0).
    } else {
      auto lbr = signpow(m.lb(arg), pwr),
          ubr = signpow(m.ub(arg), pwr);
      prepro.narrow_result_bounds( lbr, ubr );
      if (pow_int && pwr>=0.0) {
        // result integer if x integer, a>=0
        prepro.set_result_type( m.var_type(arg) );
      }
    }
  }

  /// Preprocess Logistic
  template <class PreprocessInfo>
  void PreprocessConstraint(
      LogisticConstraint& c, PreprocessInfo& prepro) {
    auto arg = c.GetArguments()[0];
    auto& m = MP_DISPATCH( GetModel() );
    auto lbx = m.lb(arg);
    auto ubx = m.ub(arg);
    auto lb = (lbx > -INFINITY) ?
                  1.0 / (1.0 + std::exp(-lbx)) : 0.0;
    auto ub = (ubx < INFINITY) ?
                  1.0 / (1.0 + std::exp(-ubx)) : 1.0;
    prepro.narrow_result_bounds(lb, ub);
  }

  /// Preprocess Min
  template <class PreprocessInfo>
  void PreprocessConstraint(
      MinConstraint& c, PreprocessInfo& prepro) {
    auto& m = MP_DISPATCH( GetModel() );
    auto& args = c.GetArguments();
    if (MPCD( IfPreproUnnest() & 8 ))
      IntegrateNested(c);
    if (MPCD( IfPreproSortUnify() ))
      SortAndUnify(args);
    prepro.narrow_result_bounds( m.lb_array(args),
                          m.ub_min_array(args) );
    prepro.set_result_type( m.common_type(args) );
  }

  /// Preprocess Max
  template <class PreprocessInfo>
  void PreprocessConstraint(
      MaxConstraint& c, PreprocessInfo& prepro) {
    auto& m = MP_DISPATCH( GetModel() );
    auto& args = c.GetArguments();
    if (MPCD( IfPreproUnnest() & 8 ))
      IntegrateNested(c);
    if (MPCD( IfPreproSortUnify() ))
      SortAndUnify(args);
    prepro.narrow_result_bounds( m.lb_max_array(args),
                          m.ub_array(args) );
    prepro.set_result_type( m.common_type(args) );
  }

  /// When the result variable is set,
  /// the constraint is skipped
  template <class PreprocessInfo>
  void PreprocessConstraint(
      AbsConstraint& c, PreprocessInfo& prepro) {
    const auto argvar = c.GetArguments()[0];
    const auto lb = MPD( lb(argvar) ),
        ub = MPD( ub(argvar) );
    if (lb>=0.0) {  // When result var is set, \a c is skipped
      prepro.set_result_var(argvar);
      return;
    } else if (ub<=0.0 && !MPCD( IfPreproBoundsOnly() )) {
      // The result can be a constant (argvar fixed at a negative value):
      // then it needs a fixed variable, get_var() of a constant is garbage
      auto res = MPD( AssignResultVar2Args(  // create newvar = -argvar
            LinearFunctionalConstraint({ {{-1.0}, {argvar}}, 0.0 })) );
      prepro.set_result_var(res);
      return;
    }
    prepro.narrow_result_bounds(0.0, std::max(-lb, ub));
    prepro.set_result_type( MPD( var_type(argvar) ) );
  }

  /// Preprocess CondLinConEQ
  template <class PreprocessInfo>
  void PreprocessConstraint(
      CondLinConEQ& c, PreprocessInfo& prepro) {
    if (CheckEmptySubCon(c, prepro))
      return;
    prepro.narrow_result_bounds(0.0, 1.0);
    prepro.set_result_type( var::INTEGER );
    if (!IsNormalized(c))
      c.GetConstraint().negate();   // for equality
    if (0!=MPD( IfPreproEqResBounds() ))
      if (FixEqualityResult(c, prepro))
        return;
    if (PreprocessEqVarConst__unifyCoef(c)
        && 0!=MPD( IfPreproEqResBounds() )
        && !SnapIntegerEqualityRhs(c.GetConstraint())) {
      prepro.narrow_result_bounds(0.0, 0.0);  // int var == fraction
      return;
    }
    if (0!=MPD( IfPreproEqBinVar() ))
      if (ReuseEqualityBinaryVar(c, prepro))
        return;
    const auto& con = c.GetConstraint();
    if (!IfPreprocessVarBnd<0>(con.GetBody(), con.rhs(), prepro))
      IfPreprocessHole<0>(con.GetBody(), con.rhs(), prepro);
  }

  /// See if the argument of a conditional
  /// algebraic constraint is normalized
  template <class Body, int kind>
  bool IsNormalized(
      ConditionalConstraint<
        AlgebraicConstraint< Body, AlgConRhs<kind> > >& cc) {
    auto& arg = cc.GetConstraint();
    return arg.is_normalized();
  }

  /// Preprocess CondQuadConEQ
  template <class PreprocessInfo>
  void PreprocessConstraint(
      CondQuadConEQ& c, PreprocessInfo& prepro) {
    if (CheckEmptySubCon(c, prepro))
      return;
    prepro.narrow_result_bounds(0.0, 1.0);
    prepro.set_result_type( var::INTEGER );
    if (0!=MPD( IfPreproEqResBounds() ))
      if (FixEqualityResult(c, prepro))
        return;
  }

  /// Try and fix conditional equality result.
  /// An integer-valued body equals only an integer rhs: by default
  /// (cvt:pre:inteps 0) a fractional rhs makes the equality false,
  /// exactly as AMPL evaluates it (x == 0.3/0.1 is false for integer
  /// x); with cvt:pre:inteps > 0, an rhs within it of an integer is
  /// set to that integer.
  /// Otherwise, the equality is decided only if the body's bounds
  /// lie within, or miss the rhs by more than, the decision margin
  /// (DecisionMargin(), 0 by default: exact).
  /// @return true if success
  template <class PreprocessInfo, class CondAlgCon>
  bool FixEqualityResult(
      CondAlgCon& c, PreprocessInfo& prepro) {
    auto& con = c.GetConstraint();
    const auto& body = con.GetBody();
    auto bndsNType = MPD( ComputeBoundsAndType(body) );
    if (var::INTEGER==bndsNType.type_ && !SnapIntegerEqualityRhs(con)) {
      prepro.narrow_result_bounds(0.0, 0.0);
      return true;
    }
    const auto rhs = con.rhs();
    const int res = DecideEqualityByBounds(
          bndsNType.lb(), bndsNType.ub(), rhs,
          DecisionMargin(rhs, bndsNType));
    WarnIfDecisionWouldChange(
        res, bndsNType, rhs, [&](double d2, double) {
          return DecideEqualityByBounds(
              bndsNType.lb(), bndsNType.ub(), rhs, d2); });
    if (res) {
      const double val = res > 0 ? 1.0 : 0.0;   // FIX: TRUE / FALSE
      prepro.narrow_result_bounds(val, val);
      return true;
    }
    if (var::INTEGER!=bndsNType.type_)
      SnapEqualityRhsToBound(con, bndsNType);
    return false;
  }

  /// Decide  body == rhs  from body bounds [L, U] with decision
  /// margin \a d: FALSE if they miss the rhs by more than d,
  /// TRUE if both lie within d of it.
  /// @return 1: true, -1: false, 0: undecided
  static int DecideEqualityByBounds(
      double L, double U, double rhs, double d) {
    if (L > rhs + d || U < rhs - d)
      return -1;
    return (L >= rhs - d && U <= rhs + d) ? 1 : 0;
  }

  /// An equality's rhs within the floating-point margin
  /// (cvt:pre:ulps ulp of the rhs; none by default) of a bound of the
  /// body becomes that bound: with a margin, 0.3*b == 0.1*3
  /// (0.30000000000000004) at b <= 1 is 0.3*b == 0.3. By default the
  /// equality stays exact: here it is false for all b in the bounds
  /// and decided so before (DecideEqualityByBounds()); in general an
  /// rhs this close to a bound gives a reformulation with a tiny big-M
  /// (5.6e-17 here).
  /// Never by a tolerance: x == 0.9999995 at x <= 1 stays.
  template <class AlgCon, class BndNType>
  void SnapEqualityRhsToBound(AlgCon& con, const BndNType& bnt) const {
    const double m = MPCD( tolerances() ).FPMargin(con.rhs());
    for (double b: {bnt.ub(), bnt.lb()})
      if (std::fabs(con.rhs() - b) <= m && con.rhs() != b) {
        con.set_rhs(b);
        return;
      }
  }

  /// For an integer-valued body of equality \a con:
  /// set the rhs to the integer within cvt:pre:inteps of it
  /// (by default only an exactly integral rhs qualifies).
  /// @return false if there is none (the equality is false)
  template <class AlgCon>
  bool SnapIntegerEqualityRhs(AlgCon& con) const {
    const double r = MPCD( tolerances() ).SnapToInteger(con.rhs());
    if (!is_integer(r))
      return false;
    if (r != con.rhs())
      con.set_rhs(r);
    return true;
  }

  /// Normalize conditional equality coef * var == const.
  /// @return true if the coefficient was changed
  ///   and the body is an integer variable
  bool PreprocessEqVarConst__unifyCoef(CondLinConEQ& c) const {
    auto& con = c.GetConstraint();
    auto& body = con.GetBody();
    if (1==body.size()) {
      const double coef = body.coef(0);
      if (1.0!=coef) {
        assert(0.0!=std::fabs(coef));
        con.set_rhs(con.rhs() / coef);
        body.set_coef(0, 1.0);
        return MPCD( is_var_integer(body.var(0)) );
      }
    }
    return false;
  }

  /// Simplify conditional equality bin_var==0/1
  /// by reusing bin_var or its complement
  template <class PreprocessInfo>
  bool ReuseEqualityBinaryVar(
      CondLinConEQ& c, PreprocessInfo& prepro) {
    auto& m = MP_DISPATCH( GetModel() );
    const auto& con = c.GetConstraint();
    const auto& body = con.GetBody();
    if (1==body.size() && !MPCD( IfPreproBoundsOnly() )) {   // var==const; complement var
      assert( 1.0==body.coef(0) );                  // is normalized
      int var = body.var(0);
      if (m.is_binary_var(var)) {            // See if this is binary var==const
        const double rhs = con.rhs();
        if (1.0==rhs)
          prepro.set_result_var( var );
        else if (0.0==std::fabs(rhs))
          prepro.set_result_var( MPD( MakeComplementVar(var) ) );
        else
          prepro.narrow_result_bounds(0.0, 0.0);    // not 0/1 value, result false
        return true;
      }
    }
    return false;
  }

  /// (Non)strict inequalities
  template <class PreprocessInfo, class Body, int kind>
  void PreprocessConstraint(
      ConditionalConstraint<
        AlgebraicConstraint< Body, AlgConRhs<kind> > >& cc,
      PreprocessInfo& prepro) {
    if (CheckEmptySubCon(cc, prepro))
      return;
    prepro.narrow_result_bounds(0.0, 1.0);
    prepro.set_result_type( var::INTEGER );
    assert(kind);
    auto& algc = cc.GetArguments();
    auto bnt = MPD(
        ComputeBoundsAndType(algc.GetBody()) );
    const double rhs0 = algc.rhs();          // as in the model
    PreprocessRoundRHS(algc, bnt);
    auto rhs = algc.rhs();
    const auto d = DecisionMargin(rhs, bnt);
    if (IfPreprocessDecidable<kind>(prepro, bnt, rhs, d, rhs0))
      return;
    if (IfPreprocessNormalize(cc, prepro))
      return;
    if (IfPreprocessVarBnd<kind>(algc.GetBody(), rhs, prepro)
        || IfPreprocessHole<kind>(algc.GetBody(), rhs, prepro))
      return;
    if (IfPreprocess2BndEq(cc, prepro, bnt, d))
      return;
    IfPreprocess2Related(cc, prepro, bnt);
  }

  /// Comparison  a*x (kind) rhs  inside a domain hole of x
  /// (cvt:pre:domsync bit 2, see var_bnd_impl.h):
  /// reuse the comparison x >= b or its negation.
  /// @return true if rewritten
  template <int kind, class Body, class PreprocessInfo>
  bool IfPreprocessHole(
      const Body& body, double rhs, PreprocessInfo& prepro) {
    if constexpr (std::is_same_v<Body, LinTerms>) {
      // Equality at a bound is left to the other rewrites: the result
      // x >= b is rewritten back to x == ub by IfPreprocess2BndEq(),
      // which would recurse endlessly.
      if (0 == kind || 1 != body.size() || !MPCD( IfPreproHoles() )
          || MPCD( IfPreproBoundsOnly() ))
        return false;
      const int x = body.var(0);
      const auto side = MPCD( GetVarDomainHoles() ).Classify(
            x, body.coef(0), kind, rhs, MPCD( lb(x) ), MPCD( ub(x) ));
      if (!side.side_)
        return false;
      const int r = MPD( AssignResultVar2Args(
                           CondLinConGE{ { {{1.0}, {x}}, side.b_ } }) );
      prepro.set_result_var(side.side_ > 0 ? r : MPD( MakeComplementVar(r) ));
      return true;
    }
    return false;
  }

  /// Comparison  a*x (kind) rhs  decided by variable-bound
  /// constraints on x (cvt:pre:domsync, see var_bnd_impl.h):
  /// reuse the binary or its negation.
  /// @return true if decided
  template <int kind, class Body, class PreprocessInfo>
  bool IfPreprocessVarBnd(
      const Body& body, double rhs, PreprocessInfo& prepro) {
    if constexpr (std::is_same_v<Body, LinTerms>) {
      if (1 != body.size() || !MPCD( IfPreproVarBnd() )
          || MPCD( IfPreproBoundsOnly() ))
        return false;
      const int x = body.var(0);
      const auto lit = MPCD( GetVarBinaryBounds() ).Decide(
            x, body.coef(0), kind, rhs, MPCD( lb(x) ));
      if (lit.var_ < 0)
        return false;
      prepro.set_result_var(
            lit.val_ ? lit.var_ : MPD( MakeComplementVar(lit.var_) ));
      return true;
    }
    return false;
  }

  /// (Non)strict inequalities
  /// @return true if was normalized
  /// @todo If decidable, avoid creating the fixed var?
  ///   E.g. in prepro, "reuseAssignResult()"?
  template <class PreprocessInfo, class Body, int kind>
  bool IfPreprocessNormalize(
      ConditionalConstraint<
          AlgebraicConstraint< Body, AlgConRhs<kind> > >& cc,
      PreprocessInfo& prepro) {
    if (!IsNormalized(cc) && !MPCD( IfPreproBoundsOnly() )) {
      auto arg1 = cc.GetArguments();
      arg1.negate();    // Negate the terms and sense
      prepro.set_result_var(   // Add the normalized one instead
            MPD( AssignResultVar2Args(
                   ConditionalConstraint<
                     AlgebraicConstraint< Body, AlgConRhs<
                   -kind> > > { {
                   std::move(arg1.GetBody()), arg1.rhs()
                 } } ) ));
      return true;
    }
    return false;
  }

  /// Integer rhs for an integer-valued body (cvt:pre:ineqrhs):
  /// the integer on the side the comparison allows, which is exact
  /// for integer values (x <= 2.5 is x <= 2, x < 3.0000001 is x < 4,
  /// i.e., x <= 3), as in release 20261029 and before. With cvt:pre:inteps > 0, an
  /// rhs within it of an integer becomes that integer first
  /// (x <= 0.3/0.1 then is x <= 3; by default x <= 2, as AMPL
  /// evaluates it). The constant itself is never moved by
  /// cvt:pre:ulps (NumericTolerances::DataIntTol()).
  template <class Body, int kind, class BndNType>
  void PreprocessRoundRHS(
      AlgebraicConstraint< Body, AlgConRhs<kind> >& algc,
      const BndNType& bnt) {
    auto rhs = algc.rhs();
    if (MPCD( IfPreproIneqRHS() )
        && var::INTEGER == bnt.get_result_type()
        && std::floor(rhs) != std::ceil(rhs)) {  // rhs not int
      const double k = MPCD( tolerances() ).SnapToInteger(rhs);
      if (k != rhs)  // within inteps > 0: x <= 0.3/0.1 is x <= 3
        algc.set_rhs( k );
      else if (1==kind)  // algc is >=
        algc.set_rhs( std::ceil(rhs) );
      else if (-1==kind)
        algc.set_rhs( std::floor(rhs) );
      else if (2==kind)  // algc is >
        algc.set_rhs( std::floor(rhs) ); // > floor(rhs)
      else {
        assert(-2==kind);
        algc.set_rhs( std::ceil(rhs) );
      }
    }
  }

  /// Decidable inequality?
  /// Decided only if the body's bounds lie on one side of the rhs,
  /// beyond the decision margin \a d (see DecideByBounds()).
  /// \a rhs0 is the rhs before rounding for an integer body.
  template <int kind, class PreprocessInfo, class BndNType>
  bool IfPreprocessDecidable(PreprocessInfo& prepro, const BndNType& bnt,
                             double rhs, double d, double rhs0) {
    if (MPCD( IfPreproIneqResBounds() )) {
      const int res = DecideByBounds<kind>(
            bnt.lb(), bnt.ub(), rhs, d, FPMargin(rhs));
      WarnIfDecisionWouldChange(
          res, bnt, rhs, [&](double d2, double m2) {
            return DecideByBounds<kind>(bnt.lb(), bnt.ub(), rhs, d2, m2); });
      if (res) {
        if (res < 0)
          WarnIfStrictFalseOnlyWithinTol<kind>(bnt, rhs0);
        const double val = res > 0 ? 1.0 : 0.0;   // FIX: TRUE / FALSE
        prepro.narrow_result_bounds(val, val);
        return true;
      }
    }
    return false;
  }

  /// Warn if the decision \a res of a comparison from computed body
  /// bounds would differ with the margin cvt:pre:ulpsmax (like AMPL's
  /// presolve_intepsmax): (x+1)/3 >= 2 at x <= 5 is decided false from
  /// AMPL's 0.333..*x + 0.333.., whose bound is 1.9999999999999998,
  /// while AMPL evaluates (5+1)/3 >= 2 as true. The decision is kept
  /// exact. Integer bodies with an integral rhs are exact: no check.
  /// \a decide(d, m) gives the decision with margins d and m.
  template <class BndNType, class Decide>
  void WarnIfDecisionWouldChange(int res, const BndNType& bnt,
                                 double rhs, Decide decide) {
    const auto& tol = MPCD( tolerances() );
    if (!tol.CheckUlpsMax() || MPCD( IfPreproBoundsOnly() )
        || (var::INTEGER == bnt.get_result_type() && is_integer(rhs)))
      return;
    const double m2 = tol.FPMarginMax(rhs);
    if (decide(std::max(tol.cmp_tol(), m2), m2) != res)
      MPD( AddWarning("ulps_decision", fmt::format(
                        "A comparison was decided from computed bounds "
                        "that miss its right-hand side by a rounding "
                        "error only, such as (x+1)/3 >= 2 at x <= 5 "
                        "(AMPL writes 0.333..*x + 0.333..); with "
                        "cvt:pre:ulps={} it would be left to the solver. "
                        "Use integer coefficients (x + 1 >= 6) or set "
                        "cvt:pre:ulps", tol.ulpsmax())) );
  }

  /// Decide the inequality  body (kind) rhs  from body bounds [L, U].
  /// By default d = m = 0: decided only if exact for all values in
  /// [L, U], as in release 20261029 and before (AMPL also evaluates exactly).
  /// A non-strict comparison holds up to the decision margin \a d
  /// (body >= c: TRUE if L >= c-d, FALSE if U < c-d).
  /// A strict one is FALSE as the negation of the opposite non-strict
  /// one (body > c: FALSE if U <= c+d), but TRUE only exactly, up to
  /// the floating-point margin \a m (body > c: TRUE if L > c+m):
  /// an undecided strict comparison gets the gap cvt:mip:eps.
  /// FALSE is tested first.
  /// @return 1: true, -1: false, 0: undecided
  template <int kind>
  static int DecideByBounds(
      double L, double U, double rhs, double d, double m) {
    static_assert(kind && kind*kind <= 4, "inequality kind expected");
    bool is_true {}, is_false {};
    if constexpr (1==kind) {          // >=
      is_true = L >= rhs - d;
      is_false = U < rhs - d;
    } else if constexpr (-1==kind) {  // <=
      is_true = U <= rhs + d;
      is_false = L > rhs + d;
    } else if constexpr (2==kind) {   // >
      is_false = U <= rhs + d;
      is_true = L > rhs + m;
    } else {                          // <
      is_false = L >= rhs - d;
      is_true = U < rhs - m;
    }
    return is_false ? -1 : (is_true ? 1 : 0);
  }

  /// Warn if a strict comparison is decided false only within the
  /// tolerances (cvt:pre:cmptol, cvt:pre:inteps; never by default):
  /// exactly, with the rhs \a rhs0 of the model, it could hold
  /// (x < 1e-7 at x >= 0 with cvt:pre:inteps=1e-6)
  template <int kind, class BndNType>
  void WarnIfStrictFalseOnlyWithinTol(const BndNType& bnt, double rhs0) {
    if constexpr (4==kind*kind) {
      if (MPCD( IfPreproBoundsOnly() ))   // a query, no model change
        return;
      const double m = FPMargin(rhs0);
      if (DecideByBounds<kind>(bnt.lb(), bnt.ub(), rhs0, m, m) >= 0)
        MPD( AddWarning("strict_cmp_tol",
                        "A strict comparison was decided false because "
                        "its right-hand side is within cvt:pre:cmptol "
                        "(or, for integer expressions, cvt:pre:inteps) "
                        "of a bound of its expression") );
    }
  }

  /// Margin d = max(cvt:pre:cmptol, cvt:pre:ulps ulp(rhs)), 0 by
  /// default (exact decisions), by which
  /// computed body bounds may cross the rhs of a comparison without
  /// deciding it. Bounds are computed in floating point: (5+1)/3 can
  /// give 1.9999999999999998 < 2 (NumericTolerances::DecisionMargin()).
  /// Undecided comparisons are left to the solver's tolerances.
  double DecisionMargin(double rhs) const {
    return MPCD( tolerances() ).DecisionMargin(rhs);
  }

  /// Decision margin for  body (cmp) rhs  with body bounds \a bnt.
  /// An integer-valued body with an integral rhs has integral bounds
  /// and no rounding error to absorb: d = cvt:pre:cmptol, also at
  /// magnitudes where the floating-point margin exceeds it. A margin
  /// of 1 or more (|rhs| from about 2.8e14 at 16 ulp) would decide
  /// x >= c TRUE at x >= c-1. Otherwise DecisionMargin(rhs).
  template <class BndNType>
  double DecisionMargin(double rhs, const BndNType& bnt) const {
    if (var::INTEGER == bnt.get_result_type() && is_integer(rhs))
      return MPCD( tolerances() ).cmp_tol();
    return DecisionMargin(rhs);
  }

  /// Floating-point margin of a compared constant (cvt:pre:ulps ulp)
  double FPMargin(double rhs) const {
    return MPCD( tolerances() ).FPMargin(rhs);
  }

  /// See if we can reuse "==LB/UB"
  template <class PreprocessInfo,
           class Body, int kind,
           class BndNType>
  bool IfPreprocess2BndEq(
      ConditionalConstraint<
          AlgebraicConstraint< Body, AlgConRhs<kind> > >& cc,
      PreprocessInfo& prepro, const BndNType& bnt, double d) {
    if (MPCD( IfPreproIneq2BndEq() ) && !MPCD( IfPreproBoundsOnly() )) {
      auto& algc = cc.GetArguments();
      auto convert = [&](double rhseq, bool fNegate=false) {
        auto res = MPD( AssignResultVar2Args(
            ConditionalConstraint<
                AlgebraicConstraint<
                    Body, AlgConRhs<
                        0 > > > { {         // equality
                std::move(algc.GetBody()),  // move is ok?
                rhseq
            } } ) );
        if (fNegate)
          res = MPD( AssignResultVar2Args(
              NotConstraint( {res} ) ) );
        prepro.set_result_var( res );
        return true;             // for convenience
      };
      auto rhs = algc.rhs();     // Is this ok for floats?
      // Continuous bodies: only within the decision margin d of a
      // bound (exactly at it by default); cvt:mip:eps would change the
      // comparison (x <= 5e-5 at x in [0, 1e-4] is not x == 0, and
      // not (x > 5e-5) at x in [0, 8e-5] is not x != 8e-5, which made
      // models infeasible in release 20261029 and before). Strict comparisons close to
      // a bound get a gap clipped to the range instead
      // (StrictOutputRhs()): x < 5e-5 at x >= 0 is true at x = 0.
      // Integer bodies: the step 1 (exact).
      const bool f_cont = var::INTEGER != bnt.get_result_type();
      const auto cmpEps = f_cont ? d : MPCD( ComparisonEps( bnt ) );
      // Non-strict continuous at d = 0 (default): expr >= ub stays an
      // inequality (rhs > ub is decided false before); an inclusive
      // test would make it expr == ub, which a solver can handle worse
      // at large magnitudes (x/3 >= 1.9e14 as an equality)
      if (1==kind && rhs>bnt.ub()-cmpEps)  // expr >= rhs > ub-eps
        return convert(bnt.ub());               // replace as expr==ub
      if (2==kind && rhs>=bnt.ub()-cmpEps) // expr > rhs >= ub-eps
        return convert(bnt.ub());               // replace as expr==ub
      if (-1==kind && rhs<bnt.lb()+cmpEps) // expr <= rhs < lb+eps
        return convert(bnt.lb());
      if (-2==kind && rhs<=bnt.lb()+cmpEps)// expr < rhs <= lb+eps
        return convert(bnt.lb());
      // The negations below (expr >= lb+1 is expr != lb) hold for
      // the integer step, and for strict comparisons within d of a
      // bound (x > 0 at x >= 0 is x != 0); a non-strict comparison
      // of a continuous body there is true within d instead
      if (f_cont && 1==kind*kind)
        return false;
      if (1==kind && rhs<=bnt.lb()+cmpEps) // expr >= rhs <= lb+eps
        return convert(bnt.lb(), true);         // replace as expr!=lb
      // Continuous strict: inclusive, so that with d = 0 (default)
      // expr > lb is expr != lb exactly (not a big-M with the gap)
      if (2==kind && (rhs<bnt.lb()+cmpEps
                      || (f_cont && rhs<=bnt.lb()+cmpEps)))
        return convert(bnt.lb(), true);         // replace as expr!=lb
      if (-1==kind && rhs>=bnt.ub()-cmpEps)// expr <= rhs >= ub-eps
        return convert(bnt.ub(), true);
      if (-2==kind && (rhs>bnt.ub()-cmpEps
                       || (f_cont && rhs>=bnt.ub()-cmpEps)))
        return convert(bnt.ub(), true);         // expr < ub is expr != ub
    }
    return false;
  }

  /// Try & reuse an inequality
  template <int kind, class PreprocessInfo, class Body>
  bool ReuseConditional(PreprocessInfo& prepro,
             const Body& body, double rhs, bool fNegate=false) {
    ConditionalConstraint<
        AlgebraicConstraint< Body, AlgConRhs<kind> > > con({body, {rhs}});
    auto i = MPD( MapFind(con) );
    if (i>=0) {
      auto& ck = MPCD( GetConstraintKeeper(&con) );
      auto resvar = ck.GetConstraint(i).GetResultVar();    // @todo dirty?
      if (fNegate)
        resvar = MPD( AssignResultVar2Args(
            NotConstraint( {resvar} ) ) );
      prepro.set_result_var(resvar);
      return true;
    }
    return false;
  }

  /// See if we can reuse a related inequality
  template <class PreprocessInfo,
           class Body, int kind,
           class BndNType>
  bool IfPreprocess2Related(
      ConditionalConstraint<
          AlgebraicConstraint< Body, AlgConRhs<kind> > >& cc,
      PreprocessInfo& prepro, const BndNType& bnt) {
    if (MPCD( IfPreproIneq2Related() ) && !MPCD( IfPreproBoundsOnly() )) {
      auto& algc = cc.GetArguments();
      auto rhs = algc.rhs();
      auto cmpEps = MPCD( ComparisonEps( bnt ) );
      auto isGEGT = (kind>0);
      auto isStrict = (1!=kind*kind);
      // rhs's for the opposite inequalities:
      // e.g. for cc being <=c it's <c+eps and vice versa,
      // for >c it's >=c+eps and vice versa
      auto rhsLo=rhs, rhsHi=rhs;
      if (isGEGT == isStrict)
        rhsHi += cmpEps;
      else
        rhsLo -= cmpEps;
      if (-2!=kind
          && ReuseConditional<-2>(
              prepro, algc.GetBody(), rhsHi, kind>0))
        return true;     // Reuse <rhsHi
      if (-1!=kind
          && ReuseConditional<-1>(
              prepro, algc.GetBody(), rhsLo, kind>0))
        return true;     // Reuse <=rhsLo
      if (1!=kind
          && ReuseConditional<1>(
              prepro, algc.GetBody(), rhsHi, kind<0))
        return true;     // Reuse <rhsHi
      if (2!=kind
          && ReuseConditional<2>(
              prepro, algc.GetBody(), rhsLo, kind<0))
        return true;     // Reuse <rhsHi
    }
    return false;
  }

  /// Dave experiments with logic presolve.
  ///
  /// @return true if constraint is empty
  /// and we should return the fixed result.
  template <class SubCon, class PreprocessInfo>
  bool CheckEmptySubCon(
      const ConditionalConstraint<SubCon>& cc,
      PreprocessInfo& prepro) {
    if (cc.GetConstraint().empty()) {
#ifndef NDEBUG
      MPD(AddWarning("empty_cmp",
                     "Empty comparison in a logical constraint of type '"
                     + std::string(cc.GetTypeName()) + "'"));
#endif
      auto res = ComputeValue(cc, std::vector<double>{});
      prepro.narrow_result_bounds(res, res);    // here should be ok
      return true;
    }
    return false;
  }

  template <class PreprocessInfo>
  void PreprocessConstraint(
      AndConstraint& con, PreprocessInfo& prepro) {
    prepro.narrow_result_bounds(0.0, 1.0);
    prepro.set_result_type( var::INTEGER );
    // Remove fixed variables for XPRESS (solvers/#61).
    auto n01 = count_fixed_01(con.GetArguments());
    if (n01.first) {               // AND = false
      prepro.narrow_result_bounds(0.0, 0.0);
      return;
    }
    if ((int)con.GetArguments().size() == n01.second) {
      prepro.narrow_result_bounds(1.0, 1.0);
      return;
    }
    if (n01.second) {
      std::vector<int> arg1;
      arg1.reserve(con.GetArguments().size() - n01.second);
      for (auto x: con.GetArguments()) {
        if (MPCD( lb(x) ) <= 0.0)    // not fixed
          arg1.push_back(x);
      }
      con.GetArguments() = arg1;
    }
    if (MPCD( IfPreproUnnest() & 1 ))
      IntegrateNested(con);            // flatten nested
    if (MPCD( IfPreproSortUnify() ))
      SortAndUnify(con.GetArguments());
    if (con.GetArguments().empty())
      prepro.narrow_result_bounds(1.0, 1.0);  // empty conjunction
    if (1 == con.GetArguments().size())
      prepro.set_result_var(con.GetArguments()[0]);
  }

  template <class PreprocessInfo>
  void PreprocessConstraint(
      OrConstraint& con, PreprocessInfo& prepro) {
    prepro.narrow_result_bounds(0.0, 1.0);
    prepro.set_result_type( var::INTEGER );
    // Remove fixed variables for XPRESS (solvers/#61).
    auto n01 = count_fixed_01(con.GetArguments());
    if (n01.second) {               // OR = true
      prepro.narrow_result_bounds(1.0, 1.0);
      return;
    }
    if ((int)con.GetArguments().size() == n01.first) {
      prepro.narrow_result_bounds(0.0, 0.0);
      return;
    }
    if (n01.first) {
      std::vector<int> arg1;
      arg1.reserve(con.GetArguments().size() - n01.first);
      for (auto x: con.GetArguments()) {
        if (MPCD( ub(x) ) >= 1.0)    // not fixed
          arg1.push_back(x);
      }
      con.GetArguments() = arg1;
    }
    if (MPCD( IfPreproUnnest() & 1 ))
      IntegrateNested(con);            // flatten nested
    if (MPCD( IfPreproSortUnify() ))
      SortAndUnify(con.GetArguments());
    if (con.GetArguments().empty())
      prepro.narrow_result_bounds(0.0, 0.0);  // empty disjunction
    if (1 == con.GetArguments().size())
      prepro.set_result_var(con.GetArguments()[0]);
  }

  /// Count N fixed binary vars
  template <class Vec>
  std::pair<int, int> count_fixed_01(const Vec& vec) const {
    std::pair<int, int> result {0, 0};
    for (auto x: vec) {
      // Contradictory bounds (lb > ub) are passed on with a warning
      // when cvt:pre:infeasvarbnd=0; such an argument counts once
      assert(MPCD( is_binary_var(x) ) || MPCD( lb(x) ) > MPCD( ub(x) ));
      if (MPCD( ub(x) ) <= 0.0)
        ++ result.first;
      else if (MPCD( lb(x) ) >= 1.0)
        ++ result.second;
    }
    assert(result.first + result.second <= (int)vec.size());
    return result;
  }

  /// Integrate nested constraints (And/Or)
  template <class Con>
  void IntegrateNested(Con& con) {
    bool fChanges = false;
    VarArray args_new;
    args_new.reserve(con.GetArguments().size());
    for (auto v: con.GetArguments()) {
      if (auto pNested = MPD( template
          GetInitExpressionOfType<Con>(v) )) {
        fChanges = true;
        const auto& args2 = pNested->GetArguments();
        args_new.insert(args_new.end(),
                        args2.begin(), args2.end());
        // Not any more #201 #266: now usage++ by FixAsTrue()
        // MPD( DecrementVarUsage(v) );
      } else {
        args_new.push_back(v);
      }
    }
    if (fChanges)
      con.GetArguments() = args_new;
  }

  template <class PreprocessInfo>
  void PreprocessConstraint(
      EquivalenceConstraint& , PreprocessInfo& prepro) {
    prepro.narrow_result_bounds(0.0, 1.0);
    prepro.set_result_type( var::INTEGER );
  }

  template <class PreprocessInfo>
  void PreprocessConstraint(
      AllDiffConstraint& c, PreprocessInfo& prepro) {
    if (MPCD( IfPreproSortUnify() ))
      Sort(c.GetArguments());        // @todo warn if duplicates
    prepro.narrow_result_bounds(0.0, 1.0);
    prepro.set_result_type( var::INTEGER );
  }

  template <class PreprocessInfo>
  void PreprocessConstraint(
      NumberofConstConstraint& con, PreprocessInfo& prepro) {
    if (MPCD( IfPreproSortUnify() ))
      Sort(con.GetArguments());
    prepro.narrow_result_bounds(0.0, (double)con.GetArguments().size());
    prepro.set_result_type( var::INTEGER );
  }

  template <class PreprocessInfo>
  void PreprocessConstraint(
      NumberofVarConstraint& con, PreprocessInfo& prepro) {
    auto& args = con.GetArguments();
    if (MPCD( IfPreproSortUnify() ) && args.size() > 2)
      std::sort(args.begin() + 1, args.end());  // keep the ref var first
    prepro.narrow_result_bounds(0.0,     // size()-1: 1st arg is the ref var
                                (double)con.GetArguments().size()-1);
    prepro.set_result_type( var::INTEGER );
  }

  template <class PreprocessInfo>
  void PreprocessConstraint(
      CountConstraint& con, PreprocessInfo& prepro) {
    if (MPCD( IfPreproSortUnify() ))
      Sort(con.GetArguments());
    prepro.narrow_result_bounds(0.0, (double)con.GetArguments().size());
    prepro.set_result_type( var::INTEGER );
  }

  template <class PreprocessInfo>
  void PreprocessConstraint(
      NotConstraint& nc, PreprocessInfo& prepro) {
    auto nfixed = count_fixed_01(nc.GetArguments());
    if (nfixed.first) {
      prepro.narrow_result_bounds(1.0, 1.0);
    } else if (nfixed.second) {
      prepro.narrow_result_bounds(0.0, 0.0);
    } else {
      prepro.narrow_result_bounds(0.0, 1.0);
      prepro.set_result_type( var::INTEGER );
    }
  }

  /// Warn if the domain [\a ly, \a uy] of a divisor in \a op
  /// contains 0: the divisor is then treated as nonzero in the whole
  /// model, also where the division is not evaluated.
  void WarnDivisorDomainContains0(double ly, double uy, const char* op) {
    if (ly <= 0.0 && uy >= 0.0 && ly < uy)
      MPD( AddWarning("divisor_domain_0", fmt::format(
        "The domain [{}, {}] of a divisor in '{}' contains 0. "
        "The divisor is treated as nonzero in the whole model, also "
        "where the division is not evaluated (for example, in an "
        "if-then-else branch not taken), which can cut off solutions. "
        "Bound the divisor away from 0 if this is not intended.",
        ly, uy, op)) );
  }

  /// Preprocess Div
  template <class PreprocessInfo>
  void PreprocessConstraint(
      DivConstraint& c, PreprocessInfo& prepro) {
    auto& m = MPD( GetModel() );
    auto v1 = c.GetArguments()[0], v2 = c.GetArguments()[1];
    const auto l1=m.lb(v1), u1=m.ub(v1), l2=m.lb(v2), u2=m.ub(v2);
    WarnDivisorDomainContains0(l2, u2, "/");
		if (l1 > MPD( PracticallyMinusInf() ) &&
				u1 < MPD( PracticallyInf() ) &&
				l2 > MPD( PracticallyMinusInf() ) &&
				u2 < MPD( PracticallyInf() ) &&
        l2 * u2 > 0.0) {
      auto l0 = std::numeric_limits<double>::max();
      auto u0 = std::numeric_limits<double>::lowest();
      {
        l0 = std::min(l0, l1 / l2);
        l0 = std::min(l0, l1 / u2);
        l0 = std::min(l0, u1 / l2);
        l0 = std::min(l0, u1 / u2);
        u0 = std::max(u0, l1 / l2);
        u0 = std::max(u0, l1 / u2);
        u0 = std::max(u0, u1 / l2);
        u0 = std::max(u0, u1 / u2);
      }
      prepro.narrow_result_bounds( l0, u0 );
    }
  }

  /// Preprocess Mul: bounds from the products of the argument bounds,
  /// integer if both arguments are
  template <class PreprocessInfo>
  void PreprocessConstraint(
      MulConstraint& c, PreprocessInfo& prepro) {
    auto& m = MPD( GetModel() );
    auto v1 = c.GetArguments()[0], v2 = c.GetArguments()[1];
    const double b1[] = {m.lb(v1), m.ub(v1)}, b2[] = {m.lb(v2), m.ub(v2)};
    if (b1[0] > MPD( PracticallyMinusInf() ) &&
        b1[1] < MPD( PracticallyInf() ) &&
        b2[0] > MPD( PracticallyMinusInf() ) &&
        b2[1] < MPD( PracticallyInf() )) {
      auto l0 = std::numeric_limits<double>::max();
      auto u0 = std::numeric_limits<double>::lowest();
      for (auto x1: b1)
        for (auto x2: b2) {
          l0 = std::min(l0, x1*x2);
          u0 = std::max(u0, x1*x2);
        }
      prepro.narrow_result_bounds( l0, u0 );
    }
    prepro.set_result_type(
          var::INTEGER==m.var_type(v1) && var::INTEGER==m.var_type(v2)
          ? var::INTEGER : var::CONTINUOUS );
  }

  /// Preprocess floor
  template <class PreprocessInfo>
  void PreprocessConstraint(
      FloorConstraint& c, PreprocessInfo& prepro) {
    PreprocessRounding(c, prepro, [](double v) { return std::floor(v); });
  }

  /// Preprocess ceil
  template <class PreprocessInfo>
  void PreprocessConstraint(
      CeilConstraint& c, PreprocessInfo& prepro) {
    PreprocessRounding(c, prepro, [](double v) { return std::ceil(v); });
  }

  /// Preprocess round
  template <class PreprocessInfo>
  void PreprocessConstraint(
      RoundConstraint& c, PreprocessInfo& prepro) {
    PreprocessRounding(c, prepro, [](double v) { return std::nearbyint(v); });
  }

  /// floor, ceil, round: the integer argument itself,
  /// otherwise its rounded bounds (monotone functions)
  template <class Con, class PreprocessInfo, class RoundFn>
  void PreprocessRounding(
      Con& c, PreprocessInfo& prepro, RoundFn rnd) {
    const auto x = c.GetArguments()[0];
    if (MPCD( is_var_integer(x) )) {
      prepro.set_result_var(x);
      return;
    }
    WarnIfRoundingWouldChange(MPCD( lb(x) ), -1, rnd);
    WarnIfRoundingWouldChange(MPCD( ub(x) ), 1, rnd);
    prepro.narrow_result_bounds( RoundBoundOutward(MPCD( lb(x) ), -1, rnd),
                                 RoundBoundOutward(MPCD( ub(x) ), 1, rnd) );
    prepro.set_result_type( var::INTEGER );
  }

  /// Warn if the rounded bound rnd(b) of a rounding result would
  /// change with the margin cvt:pre:ulpsmax (like AMPL's
  /// presolve_intepsmax): b may then be 1 ulp off an integer that the
  /// argument reaches, as for floor((2*x - y)/3) with the computed
  /// bound 3.9999999999999996, and the (hard) result bound can cut off
  /// a solution that AMPL accepts. The result is kept exact.
  template <class RoundFn>
  void WarnIfRoundingWouldChange(double b, int dir, RoundFn rnd) {
    const auto& tol = MPCD( tolerances() );
    if (!tol.CheckUlpsMax() || MPCD( IfPreproBoundsOnly() )
        || !std::isfinite(b) || b == std::floor(b))
      return;
    if (rnd(b + dir * tol.FPMarginMax(b)) != RoundBoundOutward(b, dir, rnd))
      MPD( AddWarning("ulps_round_bound", fmt::format(
                        "A bound of floor, ceil, round, trunc or div was "
                        "rounded from a computed argument bound near an "
                        "integer, such as 3.9999999999999996; with "
                        "cvt:pre:ulps={} it would differ and keep a "
                        "solution that AMPL may accept. Use integer "
                        "operations (div, integer coefficients) or set "
                        "cvt:pre:ulps", tol.ulpsmax())) );
  }

  /// Bound rnd(b) of a monotone rounding function's result,
  /// where b is a bound of its argument (dir=-1: lower, +1: upper).
  /// A computed bound can miss the exact one by a rounding error,
  /// e.g., (2/3)*5 + (1/3)*2 = 3.9999999999999996, so a fractional b
  /// is first moved outward by cvt:pre:ulps ulp(b), never by a
  /// feasibility tolerance: floor(x) at x <= 3.9999995 is at most 3.
  /// The result bound can be weaker, but never cuts off a solution.
  /// An integral b is taken as exact.
  template <class RoundFn>
  double RoundBoundOutward(double b, int dir, RoundFn rnd) const {
    if (!std::isfinite(b) || b == std::floor(b))
      return rnd(b);
    return rnd(b + dir * MPCD( tolerances() ).FPMargin(b));
  }

  /// Preprocess x div y = trunc(x/y)
  template <class PreprocessInfo>
  void PreprocessConstraint(
      IntDivConstraint& c, PreprocessInfo& prepro) {
    const auto x = c.GetArguments()[0], y = c.GetArguments()[1];
    const double lx=MPCD( lb(x) ), ux=MPCD( ub(x) ),
        ly=MPCD( lb(y) ), uy=MPCD( ub(y) );
    if (0.0==ly && 0.0==uy)
      MP_RAISE("Division by 0 in 'div'");
    WarnDivisorDomainContains0(ly, uy, "div");
    if (1.0==ly && 1.0==uy && MPCD( is_var_integer(x) )) {
      prepro.set_result_var(x);
      return;
    }
    prepro.set_result_type( var::INTEGER );
    if (!IsFiniteRange(lx, ux))
      return;
    if (IsFiniteRange(ly, uy) && (ly > 0.0 || uy < 0.0)) {
      // trunc is monotone: truncate the extreme quotients
      auto l0 = std::numeric_limits<double>::max();
      auto u0 = std::numeric_limits<double>::lowest();
      for (auto x1: {lx, ux})
        for (auto y1: {ly, uy}) {
          l0 = std::min(l0, x1 / y1);
          u0 = std::max(u0, x1 / y1);
        }
      auto trunc = [](double v) { return std::trunc(v); };
      WarnIfRoundingWouldChange(l0, -1, trunc);
      WarnIfRoundingWouldChange(u0, 1, trunc);
      prepro.narrow_result_bounds( RoundBoundOutward(l0, -1, trunc),
                                   RoundBoundOutward(u0, 1, trunc) );
    } else if (IsIntegerValued(y)) {          // |y| >= 1
      const auto m = std::max(std::fabs(lx), std::fabs(ux));
      prepro.narrow_result_bounds( -m, m );
    }
  }

  /// Preprocess x mod y = x - y*(x div y):
  /// |r| < |y|, |r| <= |x|, sign of x
  template <class PreprocessInfo>
  void PreprocessConstraint(
      ModConstraint& c, PreprocessInfo& prepro) {
    const auto x = c.GetArguments()[0], y = c.GetArguments()[1];
    const double lx=MPCD( lb(x) ), ux=MPCD( ub(x) ),
        ly=MPCD( lb(y) ), uy=MPCD( ub(y) );
    if (0.0==ly && 0.0==uy)
      MP_RAISE("Division by 0 in 'mod'");
    WarnDivisorDomainContains0(ly, uy, "mod");
    const bool f_int = IsIntegerValued(x) && IsIntegerValued(y);
    auto b = std::max(std::fabs(lx), std::fabs(ux));
    if (IsFiniteRange(ly, uy))
      b = std::min(b,
                   std::max(std::fabs(ly), std::fabs(uy)) - (f_int ? 1.0 : 0.0));
    prepro.narrow_result_bounds( lx >= 0.0 ? 0.0 : -b, ux <= 0.0 ? 0.0 : b );
    if (lx==ux && ly==uy && 0.0!=ly) {              // constant
      const auto v = lx - ly * std::trunc(lx / ly);
      prepro.narrow_result_bounds( v, v );
    }
    if (f_int)
      prepro.set_result_type( var::INTEGER );
  }

  /// Whether \a v is integer: integer type,
  /// or fixed at an integer value (constants are fixed variables)
  bool IsIntegerValued(int v) const {
    return MPCD( is_var_integer(v) )
        || (MPCD( is_fixed(v) ) && MPCD( fixed_value(v) )
            == std::round(MPCD( fixed_value(v) )));
  }

  /// Whether [l, u] is finite
  bool IsFiniteRange(double l, double u) const {
    return l > MPCD( PracticallyMinusInf() ) && u < MPCD( PracticallyInf() );
  }

  /// Preprocess IfThen
  template <class PreprocessInfo>
  void PreprocessConstraint(
      IfThenConstraint& c, PreprocessInfo& prepro) {
    const auto& args = c.GetArguments();
    prepro.narrow_result_bounds(
          std::min(MPD( lb(args[1]) ), MPD( lb(args[2]) )),
        std::max(MPD( ub(args[1]) ), MPD( ub(args[2]) )));
    prepro.set_result_type( MP_DISPATCH(GetModel()).
                            common_type( { args[1], args[2] } ) );
  }

  /// Preprocess IfThen
  template <class PreprocessInfo>
  void PreprocessConstraint(
      ImplicationConstraint& , PreprocessInfo& prepro) {
    prepro.narrow_result_bounds(0.0, 1.0); // no prepro yet
    prepro.set_result_type( var::INTEGER );
  }

  ////////////////////// NONLINEAR FUNCTIONS //////////////////////
  /// Result range of a monotone function f over the argument bounds
  /// [lb, ub], widened by the relative margin cvt:pre:funcbndtol.
  /// Infinite ends stay infinite.
  /// @return {lb, ub}, or {-Infty, Infty} if f is undefined (NaN),
  ///   if the range is degenerate (both ends at the same infinity,
  ///   e.g., log over [0, 0]: the solver finds such a model infeasible),
  ///   or if the margin is negative (the old behavior, no such bounds)
  template <class F>
  std::pair<double, double> MonotoneRange(F f, double lb, double ub) {
    const double tol = MPCD( FuncBoundTol() );
    const double r0 = f(lb), r1 = f(ub);
    const double rl = std::min(r0, r1), ru = std::max(r0, r1);
    if (tol < 0.0 || std::isnan(r0) || std::isnan(r1)
        || ru == -INFINITY || rl == INFINITY)
      return { MPD( MinusInfty() ), MPD( Infty() ) };
    const auto widen = [tol](double r, double dir) {  // 0*inf is NaN
      return (0.0 == tol || std::isinf(r)) ? r : r + dir * tol * std::fabs(r);
    };
    return { widen(rl, -1.0), widen(ru, 1.0) };
  }

  /// Bounds of the argument; the lower bound of a logarithm's argument
  /// is at least 0
  std::pair<double, double> LogArgBounds(int x) {
    return { std::max(0.0, MPD( lb(x) )), MPD( ub(x) ) };
  }

  /// Bound the result of exp(x): positive, and by the argument's bounds
  template <class PreprocessInfo>
  void PreprocessConstraint(
      ExpConstraint& c, PreprocessInfo& prepro) {
    const auto x = c.GetArguments()[0];
    const auto r = MonotoneRange(
        [](double v) { return std::exp(v); }, MPD( lb(x) ), MPD( ub(x) ));
    prepro.narrow_result_bounds(std::max(0.0, r.first), r.second);
  }

  /// Bound the result of a^x, a>0: positive, and by the argument's
  /// bounds. Not for a<=0: a^x is then not monotone (e.g., (-2)^x
  /// at integer x) and not always positive.
  template <class PreprocessInfo>
  void PreprocessConstraint(
      ExpAConstraint& c, PreprocessInfo& prepro) {
    const auto x = c.GetArguments()[0];
    const double a = c.GetParameters()[0];
    if (!(a > 0.0))
      return;
    const auto r = MonotoneRange(
        [a](double v) { return std::pow(a, v); }, MPD( lb(x) ), MPD( ub(x) ));
    prepro.narrow_result_bounds(std::max(0.0, r.first), r.second);
  }

  /// Narrow the argument of a logarithm to nonnegative (see
  /// cvt:pre:boundlogarg), and bound the result by the argument's bounds
  template <class PreprocessInfo>
  void PreprocessConstraint(
      LogConstraint& c, PreprocessInfo& prepro) {
    const auto x = c.GetArguments()[0];  // if no positive lb,
    if (MPCD( IfBoundLogArg() )) {
      MPD( NarrowVarBounds(x, 0.0, MPD( Infty() )) );
    } else {
      MPD( NarrowVarBestBounds(x, 0.0, MPD( Infty() )) );
    }
    const auto xb = LogArgBounds(x);
    const auto r = MonotoneRange(
        [](double v) { return std::log(v); }, xb.first, xb.second);
    prepro.narrow_result_bounds(r.first, r.second);
  }

  /// As for Log, with base a>0
  template <class PreprocessInfo>
  void PreprocessConstraint(
      LogAConstraint& c, PreprocessInfo& prepro) {
    const auto x = c.GetArguments()[0];
    if (MPCD( IfBoundLogArg() ))
      MPD( NarrowVarBounds(x, 0.0, MPD( Infty() )) );
    else
      MPD( NarrowVarBestBounds(x, 0.0, MPD( Infty() )) );
    const auto xb = LogArgBounds(x);
    const double a = c.GetParameters()[0];
    if (!(a > 0.0) || 1.0 == a)          // no logarithm to such a base
      return;
    const double la = std::log(a);
    const auto r = MonotoneRange(
        [la](double v) { return std::log(v) / la; }, xb.first, xb.second);
    prepro.narrow_result_bounds(r.first, r.second);
  }

  template <class PreprocessInfo>
  void PreprocessConstraint(
      SinConstraint& , PreprocessInfo& prepro) {
    prepro.narrow_result_bounds(-1.0, 1.0);
  }

  template <class PreprocessInfo>
  void PreprocessConstraint(
      CosConstraint& , PreprocessInfo& prepro) {
    prepro.narrow_result_bounds(-1.0, 1.0);
  }

  /// Preprocess Tan
  template <class PreprocessInfo>
  void PreprocessConstraint(
      TanConstraint& , PreprocessInfo& ) {
  }

  template <class PreprocessInfo>
  void PreprocessConstraint(
      AsinConstraint& , PreprocessInfo& prepro) {
    prepro.narrow_result_bounds(-MPD(Pi())/2, MPD(Pi())/2);
  }

  template <class PreprocessInfo>
  void PreprocessConstraint(
      AcosConstraint& , PreprocessInfo& prepro) {
    prepro.narrow_result_bounds(0.0, MPD(Pi()));
  }

  template <class PreprocessInfo>
  void PreprocessConstraint(
      AtanConstraint& , PreprocessInfo& prepro) {
    prepro.narrow_result_bounds(-MPD(Pi())/2, MPD(Pi())/2);
  }

  template <class PreprocessInfo>
  void PreprocessConstraint(
      SinhConstraint& , PreprocessInfo& ) {
  }

  template <class PreprocessInfo>
  void PreprocessConstraint(
      CoshConstraint& , PreprocessInfo& prepro) {
    prepro.narrow_result_bounds(1.0, MPD(Infty()));
  }

  /// Preprocess Tan
  template <class PreprocessInfo>
  void PreprocessConstraint(
      TanhConstraint& , PreprocessInfo& prepro) {
    prepro.narrow_result_bounds(-1.0, 1.0);
  }

  template <class PreprocessInfo>
  void PreprocessConstraint(
      AsinhConstraint& , PreprocessInfo& ) {
  }

  template <class PreprocessInfo>
  void PreprocessConstraint(
      AcoshConstraint& , PreprocessInfo& prepro) {
    prepro.narrow_result_bounds(0.0, MPD(Infty()));
  }

  template <class PreprocessInfo>
  void PreprocessConstraint(
      AtanhConstraint& , PreprocessInfo& ) {
  }

  /// Result bounds from the argument's domain.
  /// Without them, a PL of a PL (via linear expressions)
  /// would get an unbounded argument, see cvt:pl:domain.
  template <class PreprocessInfo>
  void PreprocessConstraint(
      PLConstraint& c, PreprocessInfo& prepro) {
    const auto range = PLResultRange(c);
    prepro.narrow_result_bounds(range.first, range.second);
  }

  /// Range of a PL's result over its argument's current bounds
  /// @return {lb, ub}, infinite if unknown
  std::pair<double, double> PLResultRange(const PLConstraint& c) {
    const auto x = c.GetArguments()[0];
    const auto lb = MPD( lb(x) ), ub = MPD( ub(x) );
    if (lb > ub)                       // infeasible, reported elsewhere
      return { -INFINITY, INFINITY };
    return c.GetParameters().GetPLPoints().Range(
          lb <= MPD( PracticallyMinusInf() ) ? -INFINITY : lb,
          ub >= MPD( PracticallyInf() ) ? INFINITY : ub);
  }

  template <class PreprocessInfo>
  void PreprocessConstraint(
      CallConstraint& , PreprocessInfo& ) {
  }

  template <class PreprocessInfo>
  void PreprocessConstraint(
      SDPDotProdConstraint& , PreprocessInfo& ) {
  }


  /// Static constraints.
  /// @return true iff the constraints has been presolved
  ///   into something different, no need to keep it.
  /// @note could accept non-const ref and modify the argument.
  template <class Con>
  bool PreprocessStaticConstraint(const Con& )
  { return false; }

  /// Preprocess Indicator
  /// @note Necessary for XPRESS 9.4.2
  template <class SubCon>
  bool PreprocessStaticConstraint(
      const IndicatorConstraint<SubCon>& indc) {
    if (MPCD( is_fixed(indc.get_binary_var()) )) {
      int fixed_var_val = MPCD( fixed_value(indc.get_binary_var()) );
      if (fixed_var_val == indc.get_binary_value()) {
        MPD( AddConstraint(indc.get_constraint()) );
      } else {
        // forget
      }
      return true;
    }
    return false;
  }

};

} // namespace mp

#endif // CONSTR_PREPRO_H

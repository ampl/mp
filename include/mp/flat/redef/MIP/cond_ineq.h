#ifndef COND_INEQ_H
#define COND_INEQ_H

#include "mp/flat/redef/redef_base.h"
#include "mp/flat/constr_std.h"
#include "mp/flat/redef/MIP/cond_literal.h"

namespace mp {

/// For an integer-valued body: the integer rhs of the strict
/// comparison  body > c  (\a kind_output 1: floor(c) + 1)
/// or  body < c  (-1: ceil(c) - 1), exact for integer values:
/// x < 3.0000001 is x <= 3, as in release 20261029 and before. Only with
/// cvt:pre:inteps > 0 is c first taken as an integer within it
/// (x < 3.0000001 would then be x <= 2: a reason why the default is
/// 0). For integral c: c+1, c-1.
template <class MC>
double IntStrictRhs(MC& mc, double c, int kind_output) {
  const double k = mc.tolerances().SnapToInteger(c);
  return kind_output > 0 ? std::floor(k) + 1.0 : std::ceil(k) - 1.0;
}

/// Output rhs of the strict comparison  body > c  (\a kind_output 1:
/// body >= c + eps) or  body < c  (-1: body <= c - eps) of a
/// continuous body with bounds \a bnt, eps = cvt:mip:eps, but not
/// beyond the bound on the strict side: where that bound is closer to
/// c than eps, the output rhs is the bound itself (exactly, not c
/// minus a difference, which can miss it by 1 ulp: 5e-5 - (5e-5 - 1e-5)
/// is below 1e-5). x < 5e-5 at x >= 0 is then x <= 0, not
/// x <= 5e-5 - 1e-4 < 0 (empty, so that b <==> x < 5e-5 forced b = 0).
/// This keeps the result of 20261029 and before, where such
/// comparisons were rewritten as x == 0 (cvt:pre:ineq2bndeq), without
/// that rewrite's error for negations (not (x > 5e-5) at x <= 8e-5
/// became x != 8e-5, infeasible). If the bound is closer to c than
/// the solver's feasibility tolerance, the two sides are not
/// separated within it.
template <class BndNType>
double StrictOutputRhs(double c, const BndNType& bnt,
                       int kind_output, double eps) {
  const double bnd = kind_output > 0 ? bnt.ub() : bnt.lb();
  const double room = kind_output * (bnd - c);
  return (room > 0.0 && room < eps) ? bnd : c + kind_output * eps;
}

/// Warn if the gap \a eps (cvt:mip:eps) of a strict comparison of a
/// continuous expression is not smaller than the range of the
/// expression (bounds \a bnt): its strict side is then reduced to a
/// bound (StrictOutputRhs()), e.g., 1e-6*x < 3e-6 for x in [0, 6] to
/// 1e-6*x <= 0
template <class MC, class BndNType>
void WarnIfStrictGapCoversRange(MC& mc, const BndNType& bnt, double eps) {
  if (eps > 0.0 && bnt.ub() - bnt.lb() <= eps)
    mc.AddWarning("strict_cmp_eps",
                  "The gap cvt:mip:eps of a strict comparison is not "
                  "smaller than the range of its expression: the strict "
                  "side is reduced to a bound of the expression. "
                  "Consider a smaller cvt:mip:eps or rescaling the "
                  "expression");
}

/// The rhs of the output inequality (<= or >=) of an indicator
/// implying conditional inequality \a cc, or its negation if \a f_neg.
/// Strict outputs exclude equality: for continuous bodies by
/// ComparisonEps() (cvt:mip:eps), clipped to the range
/// (StrictOutputRhs()); for integer bodies the output rhs
/// is the next integer, also when the rhs is fractional
/// (cvt:pre:ineqrhs=0): body < c becomes body <= ceil(c) - 1,
/// body > c becomes body >= floor(c) + 1 (IntStrictRhs()).
/// Non-strict outputs keep the rhs.
template <class MC, class AlgCon>
double CondIneqOutputRhs(
    MC& mc, const ConditionalConstraint<AlgCon>& cc, bool f_neg) {
  constexpr int kind_input = AlgCon::kind();
  const double c = cc.GetConstraint().rhs();
  const bool f_strict_output =                 // < or >, or negated <=, >=
      (kind_input==1 || kind_input==-1) == f_neg;
  if (!f_strict_output)
    return c;
  const int kind_output = (kind_input>0) != f_neg ? 1 : -1;
  const auto bnt = mc.ComputeBoundsAndType(cc.GetArguments());
  const auto type = bnt.get_result_type();
  if (var::INTEGER == type)
    return IntStrictRhs(mc, c, kind_output);
  const double eps = mc.ComparisonEps(type);
  WarnIfStrictGapCoversRange(mc, bnt, eps);
  return StrictOutputRhs(c, bnt, kind_output, eps);
}

/// Add (lit) ==> body (cmp) rhs_out, where (cmp) is <= or >=.
/// Handles an empty body and a fixed literal.
template <int kind, class MC, class AlgCon>
void AddIneqIndicator(MC& mc, const ConditionalConstraint<AlgCon>& cc,
                      CondLiteral lit, double rhs_out) {
  using AlgConOutput = AlgebraicConstraint<
    typename AlgCon::BodyType, AlgConRhs<kind> >;
  const auto& con = cc.GetConstraint();
  AlgConOutput con_out { con.GetBody(), rhs_out };
  if (con.empty()) {                         // empty body: 0 (cmp) rhs
    if (kind*rhs_out > 0.0)                  // violated
      ForbidTrigger(mc, lit);
  } else if (SurelyTriggers(mc, lit))
    mc.AddConstraint( std::move(con_out) );  // static constraint
  else if (CanTrigger(mc, lit))
    mc.AddConstraint( IndicatorConstraint< AlgConOutput >(
                        lit.var_, lit.val_, std::move(con_out) ));
}

/// Add the indicator (lit) ==> conditional inequality \a cc,
/// or (lit) ==> its negation if \a f_neg.
/// The output comparison is <= or >=, even for < or >.
/// Shared by Cond_LE_LT_GT_GE_Converter_MIP
/// (literal = result variable) and by disjunction absorption.
template <class MC, class AlgCon>
void AddCondIneqAsIndicator(
    MC& mc, const ConditionalConstraint<AlgCon>& cc,
    CondLiteral lit, bool f_neg) {
  constexpr int kind_pos = AlgCon::kind()>0 ? 1 : -1;
  const auto rhs_out = CondIneqOutputRhs(mc, cc, f_neg);
  if (f_neg)
    AddIneqIndicator<-kind_pos>(mc, cc, lit, rhs_out);
  else
    AddIneqIndicator<kind_pos>(mc, cc, lit, rhs_out);
}


/// Converts conditional <=, <, >, >= for MIP.
/// The comparison kind is given by con.GetConstraint().kind().
template <class ModelConverter, class AlgCon>
class Cond_LE_LT_GT_GE_Converter_MIP :
    public BasicFuncConstrCvt<
      Cond_LE_LT_GT_GE_Converter_MIP<ModelConverter, AlgCon>,
      ModelConverter> {
public:
  /// Base class
  using Base = BasicFuncConstrCvt<
    Cond_LE_LT_GT_GE_Converter_MIP<ModelConverter, AlgCon>,
    ModelConverter>;

  /// Constructor
  Cond_LE_LT_GT_GE_Converter_MIP(ModelConverter& mc) : Base(mc) { }

  /// Converted item type
  using ItemType = ConditionalConstraint< AlgCon >;

  /// Convert in positive context:
  /// resvar==1 --> (body) (cmp) (rhs)
  void ConvertCtxPos(const ItemType& cc, int ) {
    AddCondIneqAsIndicator(GetMC(), cc, {cc.GetResultVar(), 1}, false);
  }

  /// Convert in negative context:
  /// resvar==0 --> (body) (!cmp) (rhs)
  void ConvertCtxNeg(const ItemType& cc, int ) {
    AddCondIneqAsIndicator(GetMC(), cc, {cc.GetResultVar(), 0}, true);
  }


protected:
  /// Reuse the stored ModelConverter
  using Base::GetMC;
};


/// Specialize for linear constraint
template <class MC>
using CondLinLEConverter_MIP = Cond_LE_LT_GT_GE_Converter_MIP<MC, LinConLE>;

/// Specialize for quadratic constraint
template <class MC>
using CondQuadLEConverter_MIP = Cond_LE_LT_GT_GE_Converter_MIP<MC, QuadConLE>;

/// Specialize for linear constraint
template <class MC>
using CondLinGEConverter_MIP = Cond_LE_LT_GT_GE_Converter_MIP<MC, LinConGE>;

/// Specialize for quadratic constraint
template <class MC>
using CondQuadGEConverter_MIP = Cond_LE_LT_GT_GE_Converter_MIP<MC, QuadConGE>;



/// Specialize for linear constraint
template <class MC>
using CondLinLTConverter_MIP = Cond_LE_LT_GT_GE_Converter_MIP<MC, LinConLT>;

/// Specialize for quadratic constraint
template <class MC>
using CondQuadLTConverter_MIP = Cond_LE_LT_GT_GE_Converter_MIP<MC, QuadConLT>;


/// Specialize for linear constraint
template <class MC>
using CondLinGTConverter_MIP = Cond_LE_LT_GT_GE_Converter_MIP<MC, LinConGT>;

/// Specialize for quadratic constraint
template <class MC>
using CondQuadGTConverter_MIP = Cond_LE_LT_GT_GE_Converter_MIP<MC, QuadConGT>;

} // namespace mp

#endif // COND_INEQ_H

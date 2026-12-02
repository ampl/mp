#ifndef MUL_H
#define MUL_H

#include <cassert>
#include <cmath>
#include <initializer_list>
#include <utility>

#include "mp/error.h"
#include "mp/flat/redef/redef_base.h"
#include "mp/flat/constr_std.h"

namespace mp {

/// r = (functional constraint \a con), with mixed context:
/// converters creating expressions must give them a context
/// (asserted when explicified for expression-based solvers)
template <class MC, class FuncCon>
int AssignResultVarMixedCtx(MC& mc, FuncCon&& con) {
  const int r = mc.AssignResultVar2Args(std::forward<FuncCon>(con));
  mc.PropagateResultOfInitExpr(r, Context::CTX_MIX);
  return r;
}

/// r = (functional constraint \a con) with context \a ctx;
/// mixed context if \a ctx is not set.
/// Converters keep one-sided contexts where the factors of a product
/// already have them: a mixed context arriving later at a factor
/// converted one-sidedly would be an error (redefinition lost).
template <class MC, class FuncCon>
int AssignResultVarWithCtx(MC& mc, FuncCon&& con, Context ctx) {
  const int r = mc.AssignResultVar2Args(std::forward<FuncCon>(con));
  mc.PropagateResultOfInitExpr(r, ctx.IsNone() ? Context::CTX_MIX : ctx);
  return r;
}

/// Context of a term coef*r in an expression with context \a ctx
inline Context TermContext(double coef, Context ctx) {
  if (ctx.IsNone())
    return Context::CTX_MIX;
  return coef > 0.0 ? +ctx : -ctx;
}

/// Number of binary digits to represent 0..range
inline int NumBinaryDigits(double range) {
  int k=0;
  for ( ; range >= 1.0; range = std::floor(range / 2.0))
    ++k;
  return k;
}

/// The factor of x*y to expand in binary digits for an exact MIP
/// reformulation: an integer one with finite bounds and the smaller
/// range, needing at most cvt:mip:intprodbits binaries,
/// while the other factor has finite bounds (for the big-Ms).
/// @return -1 if none.
template <class MC>
int FactorToExpand(MC& mc, int x, int y) {
  int result = -1;
  double best = INFINITY;
  for (int v: {x, y}) {
    const int w = (v==x) ? y : x;
    if (!mc.is_var_integer(v)
        || mc.lb(w) <= mc.PracticallyMinusInf()
        || mc.ub(w) >= mc.PracticallyInf()
        || mc.lb(v) <= mc.PracticallyMinusInf()
        || mc.ub(v) >= mc.PracticallyInf())
      continue;
    // Original NL variable bounds need not be integral.
    const double range = std::floor(mc.ub(v)) - std::ceil(mc.lb(v));
    if (range >= 0.0 && range < best
        && NumBinaryDigits(range) <= mc.IntProdBits()) {
      best = range;
      result = v;
    }
  }
  return result;
}

/// c*x*y, y integer with finite domain [ly, uy]: binary expansion
/// y = ly + sum_j 2^j b_j, so that
/// x*y = ly*x + sum_j 2^j (b_j * x), each b_j*x an IfThen (exact).
/// For uy <= 0, y = uy - sum_j 2^j b_j instead: then all terms in x
/// have one sign whenever y has one, and x keeps the context
/// which the product gave it (PropagateResult2Product()).
/// See Gupte, Ahmed, Cheon, Dey (2013), SIAM J. Optim. 23(2).
/// @param ctx: context of the term c*x*y
template <class MC>
LinTerms ProductByBinaryExpansion(
    MC& mc, double c, int x, int y, Context ctx) {
  const double ly = std::ceil(mc.lb(y)), uy = std::floor(mc.ub(y));
  const double range = uy - ly;
  const bool from_ub = uy <= 0.0;
  const double base = from_ub ? uy : ly, dir = from_ub ? -1.0 : 1.0;
  assert(mc.is_var_integer(y));                 // see FactorToExpand()
  assert(ly > mc.PracticallyMinusInf() && mc.ub(y) < mc.PracticallyInf());
  assert(mc.lb(x) > mc.PracticallyMinusInf()    // big-Ms of the IfThens
         && mc.ub(x) < mc.PracticallyInf());
  assert(range >= 0.0 && NumBinaryDigits(range) <= 62);
  LinTerms link { {1.0}, {y} };          // y - dir * sum 2^j b_j = base
  LinTerms result;
  if (base)
    result.add_term(c*base, x);
  const int zero = int( mc.MakeFixedVar(0.0) );
  for (double w=1.0; w <= range; w *= 2.0) {
    const int b = int( mc.AddVar(0.0, 1.0, var::INTEGER) );
    link.add_term(-dir*w, b);
    const int z = AssignResultVarWithCtx(mc,   // z = b ? x : 0
          IfThenConstraint{ {b, x, zero} }, TermContext(c*dir, ctx));
    result.add_term(c*dir*w, z);
  }
  assert((int)link.size() == 1 + NumBinaryDigits(range)); // digits cover it
  mc.AddConstraint( LinConEQ( std::move(link), {base} ) );
  return result;
}

/// v^2 with context \a ctx, a part of a product's linearization.
/// The context is not propagated into v: the squares only compute
/// the product of the variables, and the factors already have the
/// contexts that the product gave them (PropagateResult2Product()).
/// The map can return a square stored before, e.g., the user's x^2
/// bounded from above. If that one is already converted for another
/// direction (piecewise-linearly), its context cannot be widened:
/// then square a copy of \a v, linked by an equality. The copy is
/// reused (mc.SquareArgCopies()); if its square is in conflict too,
/// a further copy is made.
template <class MC>
int SquareWithCtx(MC& mc, int v, Context ctx) {
  for (;;) {
    const int r = mc.AssignResultVar2Args(
          PowConstExpConstraint{ VarArray1{v}, {2.0} });
    if (!mc.HasActiveOrInactiveInitExpression(r))   // e.g., fixed
      return r;
    if (mc.IsBridgingToBeConsidered(mc.GetInitExpression(r))
        || ctx.IsSubsetOf(mc.GetInitExprContext(r))) {
      mc.AddInitExprContext_NoProp(r, ctx);
      return r;
    }
    mc.NoteLateContext();                // square converted narrower
    auto& copies = mc.SquareArgCopies();
    auto it = copies.find(v);
    if (copies.end() != it) {
      v = it->second;                    // check the copy's square
    } else {
      const int v1 = int( mc.AddVar(mc.lb(v), mc.ub(v), mc.var_type(v)) );
      mc.AddConstraint( LinConEQ( { {1.0, -1.0}, {v1, v} }, {0.0} ) );
      copies[v] = v1;
      v = v1;
    }
  }
}

/// Linear combination of squares (SquareWithCtx()) of variables:
/// sum_i coef_i * v_i^2, each square with the context of its term
/// in an expression with context \a ctx
template <class MC>
LinTerms SumOfSquares(MC& mc,
                      std::initializer_list<std::pair<int, double> > vc,
                      Context ctx) {
  LinTerms lt;
  for (const auto& v_coef: vc)
    lt.add_term(v_coef.second, SquareWithCtx(mc, v_coef.first,
                  TermContext(v_coef.second, ctx)));
  return lt;
}

/// Variable r = x + s*y (linear functional constraint)
template <class MC>
int LinearSum2(MC& mc, int x, double s, int y) {
  return mc.AssignResultVar2Args(
        LinearFunctionalConstraint{{ { {1.0, s}, {x, y} }, 0.0 }} );
}

/// c*x*y as a combination of squares, piecewise-linearly
/// approximated by MIP solvers (cvt:mip:prodsq):
/// 0: 0.5*c((x+y)^2-x^2-y^2): x^2 and y^2 are shared
///    with other products and uses, with the context opposite to
///    that of the product, so a user's x^2 bounded on one side
///    becomes two-sided;
/// 1 (default): 0.25*c((x+y)^2-(x-y)^2). Two squares of new expressions,
///    each with the context of its own term: a square of x used
///    elsewhere (the user's x^2) is not shared. Two squares instead
///    of three per product; larger, though, when many products share
///    their factors (whose squares 0 reuses), since the domains of
///    x+y and x-y are wider.
/// x*x is c*x^2 with 1.
/// @param ctx: context of the term c*x*y
template <class MC>
LinTerms ProductBySquares(MC& mc, double c, int x, int y, Context ctx) {
  if (mc.ProdSquares() && x == y)
    return SumOfSquares(mc, { {x, c} }, ctx);
  if (mc.ProdSquares())
    return SumOfSquares(mc, { {LinearSum2(mc, x, 1.0, y), 0.25*c},
                              {LinearSum2(mc, x, -1.0, y), -0.25*c} },
                        ctx);
  return SumOfSquares(mc, { {LinearSum2(mc, x, 1.0, y), 0.5*c},
                            {x, -0.5*c}, {y, -0.5*c} }, ctx);
}


/// Convert all quadratic terms in the body of a QC.
/// This is the most universal way,
/// in case some converter adds QC.
/// An alternative would be, when flattening, to replace
/// every multiplication by
/// a special new constraint, and convert only these.
template <class ModelConverter, class QuadCon, class LinCon>
class QCConverter_MIP :
    public BasicItemConverter<ModelConverter> {
public:
  /// Base class
  using Base = BasicItemConverter<ModelConverter>;
  /// Constructor
  QCConverter_MIP(ModelConverter& mc) : Base(mc) { }
  /// Converted item type
  using ItemType = QuadCon;

  /// Check whether the constraint
  /// needs to be converted despite being accepted by ModelAPI.
  bool IfNeedsConversion(const ItemType& , int ) {
		return !GetMC().IfPassQuadCon();
  }

  /// Keep for Convert2NL()? Assume QuadExpr accepted.
  /// Otherwise, not accepted QCs are linearized,
  /// also when the user lowered acc:quad...
  bool IfKeepUnconverted(const ItemType& , int ) {
    return GetMC().IfPassQuadConAsNL();
  }

  /// Conversion
  Context Convert(const ItemType& qc, int ) {
		LinearizeQPTerms(qc);
    return Context::CTX_MIX;
  }


protected:
  using Base::GetMC;

  void LinearizeQPTerms(const ItemType& qc) {
    const auto& body = qc.GetBody();
    // Copy lin terms
    auto lin_terms = body.GetLinTerms();
    // Convert quadratic terms
    const auto& qp_terms = body.GetQPTerms();
    const auto ctx = BodyContext(qc);
    for (int i=0; i<(int)qp_terms.size(); ++i) {
      auto c = qp_terms.coef(i);
      auto x = qp_terms.var1(i);
      auto y = qp_terms.var2(i);
      lin_terms.add( LinearizeQPTerm(c, x, y, ctx) );
    }
    // Sort linear body.
    lin_terms.sort_terms();
    // Not _AS_ROOT: see #248
    GetMC().AddConstraint( LinCon{
                             lin_terms, qc.GetRhsOrRange() } );
  }

  /// Context of the body of a static constraint, as in
  /// ConstraintPropagatorsDown::PropagateResult(AlgebraicConstraint)
  Context BodyContext(const ItemType& qc) {
    return qc.lb() <= GetMC().PracticallyMinusInf() ? Context::CTX_NEG
        : qc.ub() >= GetMC().PracticallyInf()
          ? Context::CTX_POS : Context::CTX_MIX;
  }

  /// @param ctx: context of the constraint body containing c*x*y
  LinTerms LinearizeQPTerm(double c, int x, int y, Context ctx) {
    if (GetMC().is_binary_var(x) ||
        GetMC().is_binary_var(y))
      return LinearizeProductWithBinaryVar(c, x, y);
    if (GetMC().UserAcceptsAndRecommends((MulConstraint*)nullptr)
        || FactorToExpand(GetMC(), x, y) >= 0)
      return ProductAsMul(c, x, y, ctx);         // see MulConverter_MIP
    if (x==y && (GetMC().MulFlatFlags() & 8))    // cvt:mip:mulflat:
      return { {c},                              // x^2, not via (2x)^2
               {SquareWithCtx(GetMC(), x, TermContext(c, ctx))} };
    return ProductBySquares(GetMC(), c, x, y, ctx);
  }

  /// c*x*y -> c*r, r = x*y, for solvers taking products natively
  /// (acc:mul), or to be expanded exactly by MulConverter_MIP.
  /// Equal products share r.
  /// r gets the context of the term c*r in a body with context
  /// \a ctx, so that factors converted one-sidedly for the
  /// quadratic constraint stay valid.
  /// An equal product can already be converted for a narrower
  /// context (e.g., created by the flattener, cvt:mip:mulflat):
  /// its context cannot be widened, so this term is linearized
  /// on its own (a late context, see cvt:chk:latectx).
  LinTerms ProductAsMul(double c, int x, int y, Context ctx) {
    if (y < x)
      std::swap(x, y);        // so that x*y and y*x are the same
    auto& mc = GetMC();
    const auto tctx = TermContext(c, ctx);
    const int r = mc.AssignResultVar2Args(MulConstraint{ {x, y} });
    if (mc.HasActiveOrInactiveInitExpression(r)
        && mc.IsBridged(mc.GetInitExpression(r))      // converted
        && !tctx.IsSubsetOf(mc.GetInitExprContext(r))) {
      mc.NoteLateContext();
      const int e = FactorToExpand(mc, x, y);
      return e >= 0
          ? ProductByBinaryExpansion(mc, c, e==x ? y : x, e, ctx)
          : ProductBySquares(mc, c, x, y, ctx);
    }
    if (mc.HasActiveOrInactiveInitExpression(r))
      mc.PropagateResultOfInitExpr(r, tctx);
    return { {c}, {r} };
  }

  LinTerms LinearizeProductWithBinaryVar(double c, int x, int y) {
    LinTerms lt;
    MP_ASSERT_ALWAYS(GetMC().is_binary_var(x) ||
                     GetMC().is_binary_var(y),
                     "Can only convert product with a binary variable");
    bool is_x_bin = GetMC().is_binary_var(x);
    auto i_bin = is_x_bin ? x : y;       // index of the (chosen) binary var
    auto i_other = is_x_bin ? y : x;                  // the other var index
    auto x_ifthen = GetMC().AssignResultVar2Args(
          IfThenConstraint {{      // no context as of now
                                   i_bin,
                                   i_other,
                                   int( GetMC().MakeFixedVar(0.0) )
                            }} );
    lt.add_term(c, x_ifthen);
    return lt;
  }
};


/// Typedef MulCvt<QuadConLE>
template <class MC>
using MulCvtLE_MIP = QCConverter_MIP<MC, QuadConLE, LinConLE>;

/// Typedef MulCvt<QuadConEQ>
template <class MC>
using MulCvtEQ_MIP = QCConverter_MIP<MC, QuadConEQ, LinConEQ>;

/// Typedef MulCvt<QuadConGE>
template <class MC>
using MulCvtGE_MIP = QCConverter_MIP<MC, QuadConGE, LinConGE>;


/// Converts r = x*y (MulConstraint) for MIP:
/// exactly by binary expansion of an integer factor
/// (cvt:mip:intprodbits), otherwise approximately via squares.
template <class ModelConverter>
class MulConverter_MIP :
    public BasicFuncConstrCvt<
      MulConverter_MIP<ModelConverter>, ModelConverter> {
public:
  /// Base class
  using Base = BasicFuncConstrCvt<
    MulConverter_MIP<ModelConverter>, ModelConverter>;
  /// Constructor
  MulConverter_MIP(ModelConverter& mc) : Base(mc) { }
  /// Converted item type
  using ItemType = MulConstraint;

  /// Convert in any context.
  /// The parts get the context of the product: they are monotone
  /// in a factor wherever the product is.
  /// @return the context used: a wider context arriving later
  ///   is then detected (an error when propagated, a late context
  ///   when added, see ProductAsMul()) instead of being dropped.
  Context Convert(const ItemType& mc, int ) {
    const int x = mc.GetArguments()[0], y = mc.GetArguments()[1];
    const auto ctx = mc.GetContext().IsNone()
        ? Context(Context::CTX_MIX) : mc.GetContext();
    LinTerms lt;
    if (GetMC().is_binary_var(x) || GetMC().is_binary_var(y)) {
      const bool fx = GetMC().is_binary_var(x);  // b*w = b ? w : 0
      lt.add_term(1.0, AssignResultVarWithCtx(GetMC(),
                    IfThenConstraint{ {fx ? x : y, fx ? y : x,
                                       int(GetMC().MakeFixedVar(0.0))} },
                    ctx));
    } else {
      const int e = FactorToExpand(GetMC(), x, y);
      lt = e >= 0
          ? ProductByBinaryExpansion(GetMC(), 1.0, e==x ? y : x, e, ctx)
          : ProductBySquares(GetMC(), 1.0, x, y, ctx);
    }
    lt.add_term(-1.0, mc.GetResultVar());        // r = lt
    GetMC().AddConstraint( LinConEQ( std::move(lt), {0.0} ) );
    return ctx;
  }

  /// Reuse the stored ModelConverter
  using Base::GetMC;
};


} // namespace mp

#endif // MUL_H

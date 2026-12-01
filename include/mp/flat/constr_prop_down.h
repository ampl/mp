#ifndef CONSTR_PROP_DOWN_H
#define CONSTR_PROP_DOWN_H

/*
 * Propagate flat constraints from result (result bounds & context)
 * "down", i.e., to the arguments.
 *
 * In the below methods, for functional constraints,
 * lb and ub are bounds on the result.
 *
 * For static constraints, they may be the constraint range.
 */

#include "mp/common.h"
#include "mp/flat/constr_std.h"
#include "mp/flat/nl_expr/constr_nl.h"

namespace mp {

/// A mix-in base class
/// providing "down propagators" of flat constraints, i.e.,
/// from result bounds & context to arguments.
///
/// @note According to cvt:pre:boundsbest, we propagate
///   "best-known" bounds only
template <class Impl>
class ConstraintPropagatorsDown {
public:

  /// By default, add mixed context for argument variables
  template <class Constraint>
  void PropagateResult(const Constraint& con, double lb, double ub, Context ctx) {
    internal::Unused(&con, lb, ub, ctx);
    con.AddContext(ctx);           // merge context
    PropagateResult2Args(con.GetArguments(),     // we don't know the constraint
                         MPD( MinusInfty() ), MPD( Infty() ), Context::CTX_MIX);
  }

  void PropagateResult(LinearFunctionalConstraint& con, double lb, double ub,
                       Context ctx) {
    MPD( NarrowVarBestBounds(con.GetResultVar(), lb, ub) );
    con.AddContext(ctx);
    const auto& ae = con.GetAffineExpr();
    const auto ct = ae.constant_term();
    PropagateResult2LinTerms(ae.GetLinTerms(),  // bounds: useful for
                             lb-ct, ub-ct, +ctx);  // fixed redefined Not
  }

  void PropagateResult(QuadraticFunctionalConstraint& con, double lb, double ub,
                       Context ctx) {
    MPD( NarrowVarBestBounds(con.GetResultVar(), lb, ub) );
    con.AddContext(ctx);
    const auto& args = con.GetArguments();
    PropagateResult2LinTerms(args.GetLinTerms(),
                             MPD( MinusInfty() ), MPD( Infty() ), +ctx);
    PropagateResult2QuadTerms(args.GetQPTerms(),
                              MPD( MinusInfty() ), MPD( Infty() ), +ctx);
  }

  /// Propagate a root algebraic range constraint
  template <class Body, class RangeOrRhs>
  void PropagateResult(const AlgebraicConstraint<Body, RangeOrRhs>& con) {
    PropagateResult(con, Context::CTX_ROOT);
  }

  /// Static algebraic con.
  /// But can be the argument of a conditional.
  template <class Body, class RngOrRhs>
  void PropagateResult(const AlgebraicConstraint< Body, RngOrRhs >& con,
                       Context ctx) {
    /// Distinguish bounds' finiteness for context
    auto ctx_new = con.lb()<=MPCD( PracticallyMinusInf() )
                   ? -ctx : (con.ub()>=MPCD( PracticallyInf() )
                          ? +ctx : Context::CTX_MIX);
    auto LB = MPCD( MinusInfty() );
    auto UB = MPCD( Infty() );
    if (ctx.IsRoot()) {             // not for conditional comparisons
      LB = con.lb();
      UB = con.ub();
    }
    PropagateResult2Args(con.GetBody(), LB, UB, ctx_new);
  }

  template <class Body, int sens>
  void PropagateResult(IndicatorConstraint<
                         AlgebraicConstraint< Body, AlgConRhs<sens> > >& con,
                       double lb, double ub, Context ctx) {
    internal::Unused(lb, ub);
    MPD( PropagateResultOfInitExpr(con.get_binary_var(),
                              MPD( MinusInfty() ), MPD( Infty() ),
                              1==con.get_binary_value() ?  // b==1 means b in CTX_NEG
                                Context::CTX_NEG : Context::CTX_POS) );
    PropagateResult(con.get_constraint(), Context::CTX_POS);      // implication
  }

  template <int type>
  void PropagateResult(SOS_1or2_Constraint<type>& con, double lb, double ub, Context ) {
    MPD( NarrowVarBestBounds(con.GetResultVar(), lb, ub) );
    MPD( PropagateResult2Vars(con.get_vars(),
                        MPD( MinusInfty() ), MPD( Infty() ), Context::CTX_MIX) );
  }

  /// Propagate root complementarity constraint
  template <class ExprBody>
  void PropagateResult(const ComplementarityConstraint<ExprBody>& con) {
    MPD( PropagateResult(con,
                         MPD(MinusInfty()), MPD(Infty()), Context::CTX_MIX) );
  }

  /// Not used?
  template <class ExprBody>
  void PropagateResult(const ComplementarityConstraint<ExprBody>& con,
                       double lb, double ub, Context ctx) {
    internal::Unused(ctx);
    MPD( PropagateResult2Args(con.GetExpression().GetBody(),
                         lb, ub, Context::CTX_MIX) );
    MPD( PropagateResultOfInitExpr(con.GetVariable(), lb, ub, Context::CTX_MIX) );
  }

  void PropagateResult(NotConstraint& con, double lb, double ub, Context ctx) {
    auto resvar = con.GetResultVar();
    MPD( NarrowVarBestBounds(resvar, lb, ub) );
    con.AddContext(ctx);
    if (lb==ub) {                         // result fixed
      if (!lb && ctx.HasNegative()) {     // result==0 && ctx-
        MPD( PropagateResultOfInitExpr(con.GetArguments()[0], 1.0, 1.0, -ctx) );
        MPD( MarkAsBridged_ThisOnly(  // #201. Actually MarkAsBridged_ThisOnly?
            MPCD( GetInitExpression(resvar) ) ) );
        return;
      } else if (lb && ctx.HasPositive()) { // result==1 && ctx+
        MPD( PropagateResultOfInitExpr(con.GetArguments()[0], 0.0, 0.0, -ctx) );
        MPD( MarkAsBridged_ThisOnly(       // #201
            MPCD( GetInitExpression(resvar) ) ) );
        return;
      }
    }
    MPD( PropagateResultOfInitExpr(con.GetArguments()[0], 0.0, 1.0, -ctx) );
  }

  void PropagateResult(AndConstraint& con, double lb, double ub, Context ctx) {
    MPD( NarrowVarBestBounds(con.GetResultVar(), lb, ub) );
    con.AddContext(ctx);
    if (lb>0.5 && ctx.HasPositive()) {                  // Remove, arguments are fixed
      MPD( PropagateResult2Vars(con.GetArguments(), lb, 1.0, +ctx) );
      MPD( MarkAsBridged_ThisOnly(       // #201
             MPCD( GetInitExpression(con.GetResultVar()) ) ) );
    } else
      MPD( PropagateResult2Vars(con.GetArguments(), 0.0, 1.0, +ctx) );  // in any ctx??
  }

  void PropagateResult(OrConstraint& con, double lb, double ub, Context ctx) {
    MPD( NarrowVarBestBounds(con.GetResultVar(), lb, ub) );
    con.AddContext(ctx);
    if (ub<0.5 && ctx.HasNegative()) {                 // Remove, arguments are fixed
      MPD( PropagateResult2Vars(con.GetArguments(), 0.0, ub, +ctx) );
      MPD( MarkAsBridged_ThisOnly(       // #201
             MPCD( GetInitExpression(con.GetResultVar()) ) ) );
    } else
      MPD( PropagateResult2Vars(con.GetArguments(), 0.0, 1.0, +ctx) );
  }

  void PropagateResult(IfThenConstraint& con, double lb, double ub, Context ctx) {
    MPD( NarrowVarBestBounds(con.GetResultVar(), lb, ub) );
    con.AddContext(ctx);
    auto& args = con.GetArguments();
    MPD( PropagateIfThenResultIntoCondition(args, ctx) );
    MPD( PropagateResultOfInitExpr(args[1], MPD( MinusInfty() ), MPD( Infty() ), +ctx) );
    MPD( PropagateResultOfInitExpr(args[2], MPD( MinusInfty() ), MPD( Infty() ), +ctx) );
  }

  /// Context of the condition in IfThen.
  /// @param args: [condition, then, else] result variables
  /// @param ctx: context of the overall expression
  template <class Array3>
  void PropagateIfThenResultIntoCondition(Array3 args, Context ctx) {
    Context ctx_cond = Context::CTX_MIX;
    if (ctx.IsPositive() || ctx.IsNegative()) {
      if (IfGeForCtx(args[1], args[2]))
        ctx_cond = +ctx;
      else if (IfGeForCtx(args[2], args[1]))
        ctx_cond = -ctx;
    }
    MPD( PropagateResultOfInitExpr(args[0], 0.0, 1.0, ctx_cond) );
  }

  void PropagateResult(ImplicationConstraint& con, double lb, double ub, Context ctx) {
    MPD( NarrowVarBestBounds(con.GetResultVar(), lb, ub) );
    con.AddContext(ctx);
    auto& args = con.GetArguments();
    MPD( PropagateResultOfInitExpr(args[0], 0.0, 1.0, Context::CTX_MIX) );
    MPD( PropagateResultOfInitExpr(args[1], 0.0, 1.0, +ctx) );
    MPD( PropagateResultOfInitExpr(args[2], 0.0, 1.0, +ctx) );
  }

  void PropagateResult(AllDiffConstraint& con, double lb, double ub, Context ctx) {
    MPD( NarrowVarBestBounds(con.GetResultVar(), lb, ub) );
    con.AddContext(ctx);
    MPD( PropagateResult2Vars(con.GetArguments(), MPD( MinusInfty() ), MPD( Infty() ),
                         Context::CTX_MIX) );
  }

  /// @todo Propagate CTX+/- into the conditional equalities
  void PropagateResult(NumberofConstConstraint& con, double lb, double ub, Context ctx) {
    MPD( NarrowVarBestBounds(con.GetResultVar(), lb, ub) );
    if ( !(MPCD( IfPropCtxCountNumberof() ) & 2) )
      ctx = Context::CTX_MIX;                     // #267
    con.AddContext(ctx);
    // The arguments are compared for equality: either direction
    // of their value can change the result
    MPD( PropagateResult2Vars(con.GetArguments(), MPD( MinusInfty() ), MPD( Infty() ),
                         Context::CTX_MIX) );
  }

  void PropagateResult(NumberofVarConstraint& con, double lb, double ub, Context ctx) {
    MPD( NarrowVarBestBounds(con.GetResultVar(), lb, ub) );
    if ( !(MPCD( IfPropCtxCountNumberof() ) & 4) )
      ctx = Context::CTX_MIX;                     // #267
    con.AddContext(ctx);
    // The arguments are compared for equality: either direction
    // of their value can change the result
    MPD( PropagateResult2Vars(con.GetArguments(), MPD( MinusInfty() ), MPD( Infty() ),
                         Context::CTX_MIX) );
  }

  void PropagateResult(CountConstraint& con, double lb, double ub, Context ctx) {
    MPD( NarrowVarBestBounds(con.GetResultVar(), lb, ub) );
    if ( !(MPCD( IfPropCtxCountNumberof() ) & 1) )
      ctx = Context::CTX_MIX;                     // #267
    con.AddContext(ctx);
    MPD( PropagateResult2Vars(con.GetArguments(),       // forward same context
                              MPD( MinusInfty() ), MPD( Infty() ), ctx) );
  }


  //////////////////////////// NONLINEAR /////////////////////////////

  /// \brief PropagateResult(PowConstraint)
  void PropagateResult(
      PowConstraint& con, double , double , Context ctx) {
    con.AddContext(ctx);           // merge context
    auto x = con.GetArguments()[0];
    auto y = con.GetArguments()[1];
    Context ctx_x, ctx_y;
    if (IfLbForCtx(x, 0.0)) {      // x >= 0
      ctx_x = IfLbForCtx(y, 0.0)
                  ? +ctx
                  : IfUbForCtx(y, 0.0)
                        ? -ctx: Context::CTX_MIX;
      ctx_y = IfUbForCtx(x, 1.0)     // 0<=x<=1
                  ? -ctx
                  : IfLbForCtx(x, 1.0)   // x>=1
                        ? +ctx
                        : Context::CTX_MIX;
    } else {
      ctx_x = ctx_y = Context::CTX_MIX;
    }
    VarArray1 xx {x};
    PropagateResult2Args(xx,
                         MPD( MinusInfty() ), MPD( Infty() ),
                         ctx_x);
    VarArray1 yy {y};
    PropagateResult2Args(yy,
                         MPD( MinusInfty() ), MPD( Infty() ),
                         ctx_y);
  }


  void PropagateResult(
      PowConstExpConstraint& con, double , double , Context ctx) {
    con.AddContext(ctx);           // merge context
    auto pwr = con.GetParameters()[0];
    auto arg = con.GetArguments()[0];
    Context ctx_new;
    bool is_pow_int = (MPD( is_integer_value(pwr) ));
    bool is_pow_odd = is_pow_int
        && !MPD( is_integer_value(pwr / 2.0) );
    bool is_pow_odd_pos = (pwr >= 0.0 && is_pow_odd);
    if (is_pow_odd_pos             // some monotone cases
        || ctx.IsMixed()) {
      ctx_new = +ctx;
    } else
      if (IfLbForCtx(arg, 0.0)) {      // arg >= 0
        ctx_new = (pwr >= 0.0) ? +ctx : -ctx;
      } else
        if (is_pow_int && IfUbForCtx(arg, 0.0)) {
          if (pwr >= 0.0)
            ctx_new = -ctx;          // arg<=0, pwr even >=0
          else                       // pwr < 0
            ctx_new = is_pow_odd ?
                          -ctx : +ctx;
        } else
          ctx_new.Add(Context::CTX_MIX);  // undecidable
    PropagateResult2Args(con.GetArguments(),
                         MPD( MinusInfty() ), MPD( Infty() ),
                         ctx_new);
  }

  /// x*y: monotone in a factor whose partner keeps its sign
  void PropagateResult(MulConstraint& con, double , double , Context ctx) {
    con.AddContext(ctx);           // merge context
    const auto& args = con.GetArguments();
    PropagateResult2Product(1.0, args[0], args[1], ctx);
  }

  void PropagateResult(LogConstraint& con, double , double , Context ctx) {
    con.AddContext(ctx);           // merge context
    PropagateResult2Args(con.GetArguments(),     // monotone
                         MPD( MinusInfty() ), MPD( Infty() ), +ctx);
  }

  void PropagateResult(LogAConstraint& con, double , double , Context ctx) {
    con.AddContext(ctx);           // merge context
    const double a = con.GetParameters()[0];
    Context ctx_new = a >= 1.0 ? +ctx               // monotone
        : a > 0.0 ? -ctx : Context(Context::CTX_MIX);  // a <= 0: not
    PropagateResult2Args(con.GetArguments(),
                         MPD( MinusInfty() ), MPD( Infty() ), ctx_new);
  }

  void PropagateResult(ExpConstraint& con, double , double , Context ctx) {
    con.AddContext(ctx);           // merge context
    PropagateResult2Args(con.GetArguments(),     // monotone
                         MPD( MinusInfty() ), MPD( Infty() ), +ctx);
  }

  void PropagateResult(ExpAConstraint& con, double , double , Context ctx) {
    con.AddContext(ctx);           // merge context
    const double a = con.GetParameters()[0];
    Context ctx_new = a >= 1.0 ? +ctx               // monotone
        : a > 0.0 ? -ctx : Context(Context::CTX_MIX);  // a <= 0: not
    PropagateResult2Args(con.GetArguments(),
                         MPD( MinusInfty() ), MPD( Infty() ), ctx_new);
  }


  //////////////////////////// ALGEBRAIC /////////////////////////////

  template <class Body, int kind>
  void PropagateResult(
      ConditionalConstraint<
        AlgebraicConstraint< Body, AlgConRhs<kind> > >& con,
      double lb, double ub, Context ctx) {
    MPD( NarrowVarBestBounds(con.GetResultVar(), lb, ub) );
    if ( kind!=0                                  // inequality
         && !MPCD( IfPropCtxCondIneq() ) )
      ctx = Context::CTX_MIX;                     // #267
    if ( kind==0                                  // (dis)equality
        && !MPCD( IfPropCtxCondEqBnd() ) ) {
      auto bnd = MPCD(  // Can have been preprocessed from <=lb etc.
          ComputeBoundsAndType( con.GetArguments().GetBody() ) );
      auto cmpeps = MPCD( ComparisonEps(bnd) );
      auto rhs = con.GetArguments().rhs();
      if (std::fabs(rhs - bnd.lb()) < cmpeps
          || std::fabs(rhs - bnd.ub()) < cmpeps)
        ctx = Context::CTX_MIX;                     // #267
    }
    con.AddContext(ctx);
    if (lb>0 && ctx.HasPositive()) {              // Is true
      if constexpr (kind*kind<=1) {               // == or <= or >=
        MPD( AddConstraint_AS_ROOT(con.GetConstraint()) );
             // #248: not MarkAsBridged()
             // see test_ineq_unify_01.mod
        MPD( DecrementVarUsage(con.GetResultVar()) );
      } else {
        // Strict < or > cannot be a static constraint here, it is
        // converted later (with the offset). Its argument expressions
        // still need their contexts: otherwise, e.g., the condition
        // of an if-then-else used here and in another place gets
        // only the other place's half of the reification.
        MPD( PropagateResult(con.GetConstraint(), ctx) );
      }
    } else {
      MPD( PropagateResult(con.GetConstraint(), ctx) );
    }
  }


  /// Propagate given bounds & context into arguments of a constraint.
  /// The default template assumes it just a vector of variables.
  /// @param lb, ub: bounds for each variable
  template <class Args>
  void PropagateResult2Args(
      const Args& vars, double lb, double ub, Context ctx) {
    PropagateResult2Vars(vars, lb, ub, ctx);
  }

  /// Specialize: propagate result into LinTerms
  void PropagateResult2Args(
      const LinTerms& lint, double lb, double ub, Context ctx) {
    PropagateResult2LinTerms(lint, lb, ub, ctx);
  }

  /// Specialize: propagate result into QuadAndLinTerms
  void PropagateResult2Args(
      const QuadAndLinTerms& qlt, double lb, double ub, Context ctx) {
    PropagateResult2QuadAndLinTerms(qlt, lb, ub, ctx);
  }

  /// Propagate result into QuadAndLinTerms
  void PropagateResult2QuadAndLinTerms(
      const QuadAndLinTerms& qlt, double lb, double ub, Context ctx) {
    auto LB_lt = MPD( MinusInfty() );
    auto UB_lt = MPD( Infty() );
    if (qlt.GetQPTerms().empty()) {
      LB_lt = lb;
      UB_lt = ub;
    }
    PropagateResult2LinTerms(qlt.GetLinTerms(),
                             LB_lt, UB_lt, ctx);
    PropagateResult2QuadTerms(qlt.GetQPTerms(),
                              MPD( MinusInfty() ), MPD( Infty() ), ctx);
  }

  /// Propagate result into LinTerms
  void PropagateResult2LinTerms(const LinTerms& lint,
                                double lb, double ub, Context ctx) {
    auto LB = MPD( MinusInfty() );
    auto UB = MPD( Infty() );
    if (1==lint.size()) {
      auto coef = lint.coef(0);
      if (coef > 0.0) {
        LB = lb / coef;
        UB = ub / coef;
      } else if (coef < 0.0) {
        LB = ub / coef;
        UB = lb / coef;
      }
    }
    for (auto i=lint.size(); i--; ) {
      if (0.0!=std::fabs(lint.coef(i))) {
        MPD( PropagateResultOfInitExpr(lint.var(i), LB, UB,
                                (lint.coef(i)>=0.0) ? +ctx : -ctx) );
      }
    }
  }

  /// Propagate given bounds & context into a vector of variables
  /// @param lb, ub: bounds for each variable
  template <class Vec>
  void PropagateResult2Vars(const Vec& vars, double lb, double ub, Context ctx) {
    for (auto v: vars) {
      MPD( PropagateResultOfInitExpr(v, lb, ub, ctx) );
    }
  }

  /// Propagate result into QuadTerms
  void PropagateResult2QuadTerms(const QuadTerms& quadt, double , double , Context ctx) {
    for (auto i=quadt.size(); i--; )
      PropagateResult2Product(quadt.coef(i),
                              quadt.var1(i), quadt.var2(i), ctx);
  }

  /// Propagate context \a ctx of coef*x*y into x and y.
  /// The product is monotone in a factor whose partner keeps
  /// its sign: increasing if the partner is >= 0, decreasing
  /// if it is <= 0. A factor whose partner can change sign
  /// gets the mixed context. The bounds deciding this are
  /// registered (IfLbForCtx(), IfUbForCtx()).
  /// For x==y (a square) this gives the PowConstExp rule.
  void PropagateResult2Product(double coef, int x, int y, Context ctx) {
    if (0.0==coef)
      return;
    const auto ctx12 = (coef>0.0) ? +ctx : -ctx;
    if (!ctx12.IsMixed())
      RegisterSameSignFactors(x, y);
    PropagateResult2Factor(x, y, ctx12);
    if (x!=y)
      PropagateResult2Factor(y, x, ctx12);
  }

  /// Factors keeping the same sign have their bounds submitted
  /// (IfLbForCtx(), IfUbForCtx()), also where a factor's context
  /// cannot matter (PropagateResult2Factor() skips it, and with it
  /// the partner's bounds): as before the per-factor rule, the
  /// solver receives the signs of both, e.g., abs(x) >= 0 in
  /// abs(x)*y >= 12 for a plain y >= 0. Without them, the result
  /// of abs() is free, and the product can be rejected as nonconvex.
  void RegisterSameSignFactors(int x, int y) {
    if (MPCD( lb(x) ) >= 0.0 && MPCD( lb(y) ) >= 0.0) {
      IfLbForCtx(x, 0.0);
      IfLbForCtx(y, 0.0);
    } else if (MPCD( ub(x) ) <= 0.0 && MPCD( ub(y) ) <= 0.0) {
      IfUbForCtx(x, 0.0);
      IfUbForCtx(y, 0.0);
    }
  }

  /// Propagate context \a ctx of a product into its factor \a x.
  /// A factor whose context cannot matter (IfContextCanMatter())
  /// gets none: then the partner's bounds are not required for it
  /// (IfLbForCtx()), and the formulation stays as before
  /// (RegisterSameSignFactors() keeps those of same-sign factors).
  void PropagateResult2Factor(int x, int partner, Context ctx) {
    if (MPCD( IfContextCanMatter(x) ))
      MPD( PropagateResultOfInitExpr(x, FactorContext(partner, ctx)) );
  }

  /// Context of a factor in a product with context \a ctx,
  /// given its \a partner factor
  Context FactorContext(int partner, Context ctx) {
    if (ctx.IsMixed())
      return ctx;                    // nothing to decide
    if (IfLbForCtx(partner, 0.0))
      return +ctx;
    if (IfUbForCtx(partner, 0.0))
      return -ctx;
    return Context::CTX_MIX;        // not decidable
  }

  /// Whether v >= c, for deciding a context, by the best-known
  /// bounds. A one-sided redefinition decided by this is valid only
  /// if the solver receives the bound: where the hard bound does not
  /// show it, the best-known bounds of v are submitted, whatever
  /// cvt:pre:boundsbest says (before, a point violating the model
  /// could be returned).
  bool IfLbForCtx(int v, double c) {
    if (MPCD( lb(v) ) < c)
      return false;
    if (MPCD( lb_hard(v) ) < c)
      MPD( GetModel() ).require_best_bounds_var(v);
    return true;
  }
  /// Whether v <= c, for deciding a context, see IfLbForCtx()
  bool IfUbForCtx(int v, double c) {
    if (MPCD( ub(v) ) > c)
      return false;
    if (MPCD( ub_hard(v) ) > c)
      MPD( GetModel() ).require_best_bounds_var(v);
    return true;
  }
  /// Whether v >= w, for deciding a context, see IfLbForCtx()
  bool IfGeForCtx(int v, int w) {
    if (MPCD( lb(v) ) < MPCD( ub(w) ))
      return false;
    if (MPCD( lb_hard(v) ) < MPCD( ub_hard(w) )) {
      MPD( GetModel() ).require_best_bounds_var(v);
      MPD( GetModel() ).require_best_bounds_var(w);
    }
    return true;
  }

  /// Do nothing
  inline void PropagateResult(NLConstraint& , double , double , Context ) { }
  /// Do nothing
  inline void PropagateResult(NLComplementarity& , double , double , Context ) { }
  /// Do nothing
  inline void PropagateResult(NLLogical& , double , double , Context ) { }
  /// Do nothing
  inline void PropagateResult(NLReifEquiv& , double , double , Context ) { }
  /// Do nothing
  inline void PropagateResult(NLReifImpl& , double , double , Context ) { }
  /// Do nothing
  inline void PropagateResult(NLReifRimpl& , double , double , Context ) { }

};

} // namespace mp

#endif // CONSTR_PROP_DOWN_H

#ifndef INDICATOR_GE_H
#define INDICATOR_GE_H

#include "mp/flat/redef/MIP/indicator_fixed_flag.h"
#include "mp/flat/constr_std.h"

namespace mp {

/// Convert IndicatorLinGE
/// b==val ==> c'x>=d
template <class ModelConverter>
class IndicatorLinGEConverter_MIP :
    public BasicIndicatorConverter_MIP<ModelConverter> {
public:
  /// Base class
  using Base = BasicIndicatorConverter_MIP<ModelConverter>;
  /// Constructor
  IndicatorLinGEConverter_MIP(ModelConverter& mc) : Base(mc) { }
  /// Converted item type
  using ItemType = IndicatorConstraintLinGE;

  /// Conversion
  Context Convert(const ItemType& indc, int ) {
    if (FoldIfFlagFixed(indc))
      return Context::CTX_ROOT;
    auto binvar=indc.get_binary_var();
    auto bnds = GetMC().ComputeBoundsAndType(
          indc.get_constraint().GetBody());
    ConvertImplicationGE(binvar, indc.get_binary_value(),
                         bnds.lb(), indc.get_constraint(), indc.GetName());
    return Context::CTX_ROOT;
  }

protected:
  using Base::GetMC;
  using Base::FoldIfFlagFixed;

  /// Linearize (b==val ==> c'x>=d) via big-M
  /// @param name: the indicator's name for a warning, can be empty
  void ConvertImplicationGE(int b, int val,
                   double body_lb, LinConGE con, const char* name = "") {
		if (body_lb <= GetMC().PracticallyMinusInf()) {
      if ( (body_lb = -GetMC().bigMDefault())>=0.0 )
        throw ConstraintConversionFailure( "IndicatorInfBound",
          "Set bounds on variables\n"
          "participating in logical expressions,\n"
          "or use option cvt:bigM (with caution).\n"
          "See more: mp.ampl.com/modeling-numerics.html");
    }
    if (body_lb == con.rhs()) {
      // Implied by the best-known bounds. Unless the solver
      // receives such bounds, keep the plain row (no big-M).
      if (GetMC().lb_subm_body(con.GetBody()) < con.rhs())
        GetMC().AddConstraint(con);
      return;
    }
    GetMC().WarnIfBigMLarge(body_lb, con.rhs(), name);
    if (0==val)                                // left condition is b==0
      con.GetBody().add_term(-body_lb+con.rhs(), b);
    else {
      con.GetBody().add_term(body_lb-con.rhs(), b);
      con.set_rhs(body_lb);
    }
    con.GetBody().sort_terms();
    GetMC().AddConstraint(con);                // Big-M constraint
  }

};

} // namespace mp

#endif // INDICATOR_GE_H

#ifndef INDICATOR_LE_H
#define INDICATOR_LE_H

#include "mp/flat/redef/MIP/indicator_fixed_flag.h"
#include "mp/flat/constr_std.h"

namespace mp {

/// Convert IndicatorLinLE
/// b==val ==> c'x<=d
template <class ModelConverter>
class IndicatorLinLEConverter_MIP :
    public BasicIndicatorConverter_MIP<ModelConverter> {
public:
  /// Base class
  using Base = BasicIndicatorConverter_MIP<ModelConverter>;
  /// Constructor
  IndicatorLinLEConverter_MIP(ModelConverter& mc) : Base(mc) { }
  /// Converted item type
  using ItemType = IndicatorConstraintLinLE;

  /// Conversion
  Context Convert(const ItemType& indc, int ) {
    if (FoldIfFlagFixed(indc))
      return Context::CTX_ROOT;
    auto binvar=indc.get_binary_var();
    auto bnds = GetMC().ComputeBoundsAndType(
          indc.get_constraint().GetBody());
    ConvertImplicationLE(binvar, indc.get_binary_value(),
                         bnds.ub(), indc.get_constraint(), indc.GetName());
    return Context::CTX_ROOT;
  }

protected:
  using Base::GetMC;
  using Base::FoldIfFlagFixed;

  /// Linearize (b==val ==> c'x<=d) via big-M
  /// @param name: the indicator's name for a warning, can be empty
  void ConvertImplicationLE(int b, int val,
                   double body_ub, LinConLE con, const char* name = "") {
    /// TODO fail if lb>0 +report .iis if requested
    /// TODO skip if ub<0
    if (body_ub >= GetMC().PracticallyInf()) {
      if ((body_ub = GetMC().bigMDefault())<=0.0)
        throw ConstraintConversionFailure(
            "IndicatorInfBound",
            "Set bounds on variables\n"
            "participating in logical expressions,\n"
            "or use option cvt:bigM (with caution).\n"
            "See more: mp.ampl.com/modeling-numerics.html");
    }
    if (body_ub == con.rhs()) {
      // Implied by the best-known bounds. Unless the solver
      // receives such bounds, keep the plain row (no big-M).
      if (GetMC().ub_subm_body(con.GetBody()) > con.rhs())
        GetMC().AddConstraint(con);
      return;
    }
    GetMC().WarnIfBigMLarge(body_ub, con.rhs(), name);
    if (0==val)                                // left condition is b==0
      con.GetBody().add_term(-body_ub+con.rhs(), b);
    else {
      con.GetBody().add_term(body_ub-con.rhs(), b);
      con.set_rhs(body_ub);
    }
    con.GetBody().sort_terms();
    GetMC().AddConstraint(con);                // Big-M constraint
  }

};

} // namespace mp

#endif // INDICATOR_LE_H

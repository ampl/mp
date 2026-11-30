#ifndef NUM_TOLERANCES_H
#define NUM_TOLERANCES_H

/**
 * Tolerances of the flat converter's own numeric decisions:
 * integrality of the model's constants (cvt:pre:inteps), a
 * floating-point margin for values the converter computes
 * (cvt:pre:ulps) and comparisons in logical expressions
 * (cvt:pre:cmptol). The converter sets them once, after option
 * parsing; the model (rounding of integer bounds), the preprocessors
 * and the MIP reformulations read them from one place.
 *
 * Defaults: all 0, i.e., exact. The converter then uses the numbers
 * AMPL wrote to the NL file, as MP did in release 20261029 and before:
 * a comparison is decided only if it holds exactly for all values in
 * the computed bounds of its expression, constants are never moved to
 * a nearby integer, and computed bounds are not widened. (AMPL's own
 * evaluation of the expression as written can differ: (x+1)/3 is
 * written as 0.333..*x + 0.333.., whose value at x = 5 is below 2.
 * cvt:pre:ulpsmax gives a warning where such a difference matters.) Users with data near
 * integers (p := 0.3/0.1, 3 + 1e-7) round them in the model, or set
 * cvt:pre:inteps; integer-valued expressions are best written with
 * integer coefficients (x + 1 >= 6, not (x+1)/3 >= 2; div for integer
 * division). The tolerances exist for models where that is not
 * possible; they are opt-in because no solver or AMPL decides the
 * truth of a condition within a tolerance.
 */

#include <cmath>
#include <algorithm>

namespace mp {

/// Tolerances of the converter's numeric decisions
class NumericTolerances {
public:
  /// Largest integrality tolerance: below 0.5, so that a value
  /// with fractional part 0.5 is never taken as an integer
  static constexpr double MaxIntEps() { return 0.49999999999999994; }
  /// Largest floating-point margin: well below the step 1 between
  /// integers. 16 ulp exceed 1 from |b| = 2^48 (about 2.8e14), where a
  /// margin would otherwise move bounds and decisions by whole
  /// integers (x == 2^49 decided true at x = 2^49 + 1).
  static constexpr double MaxFPMargin() { return 0.25; }
  /// Default integrality tolerance of constants (cvt:pre:inteps):
  /// 0, exact. Users round their data (see the file comment).
  static constexpr double DefaultIntEps() { return 0.0; }
  /// Default floating-point margin in ulp (cvt:pre:ulps): 0, none,
  /// so that computed bounds are used as computed (as in release 20261029 and before)
  static constexpr int DefaultUlps() { return 0; }
  /// Default margin, in ulp, up to which the converter checks whether
  /// its exact results would change (cvt:pre:ulpsmax), like AMPL's
  /// presolve_intepsmax: a warning names the option that would change
  /// them. 0: no check.
  static constexpr int DefaultUlpsMax() { return 16; }
  /// Default comparison tolerance (cvt:pre:cmptol): 0, exact,
  /// as AMPL's evaluation; no solver decides a condition's truth
  /// within a tolerance (relaxing a condition restricts its negation)
  static constexpr double DefaultCmpTol() { return 0.0; }

  /// Set all values.
  /// @param inteps: cvt:pre:inteps; 0 or negative: exact.
  /// @param ulps: cvt:pre:ulps; 0: no floating-point margin.
  /// @param cmptol: absolute comparison tolerance (cvt:pre:cmptol).
  void Set(double inteps, int ulps, double cmptol) {
    inteps_ = inteps;
    ulps_ = ulps;
    cmptol_ = cmptol;
  }

  /// Integrality tolerance as set (0 or negative: exact)
  double inteps() const { return inteps_; }
  /// Floating-point margin in units in the last place
  int ulps() const { return ulps_; }
  /// Absolute comparison tolerance
  double cmp_tol() const { return cmptol_; }

  /// Set cvt:pre:ulpsmax (0: no check)
  void SetUlpsMax(int u) { ulpsmax_ = u; }
  /// Whether results are checked against a larger margin
  /// (cvt:pre:ulpsmax above cvt:pre:ulps)
  bool CheckUlpsMax() const { return ulpsmax_ > ulps_; }
  /// cvt:pre:ulpsmax as set
  int ulpsmax() const { return ulpsmax_; }
  /// FPMargin() with cvt:pre:ulpsmax ulp: the margin to check against
  double FPMarginMax(double a) const {
    return std::isfinite(a)
        ? std::min(MaxFPMargin(), std::max(ulps_, ulpsmax_) * Ulp(a))
        : 0.0;
  }

  /// The spacing of doubles at |b|: the size of a rounding error
  static double Ulp(double b) {
    const double a = std::fabs(b);
    return std::nextafter(a, INFINITY) - a;
  }

  /// Floating-point margin of a value computed by the converter
  /// whose terms have magnitude up to \a a:
  /// cvt:pre:ulps units in the last place of \a a, at most
  /// MaxFPMargin(). 0 for infinite \a a and by default.
  /// Why: a bound computed from AMPL's coefficients can miss the true
  /// value by a rounding error, e.g., floor((2*x3 - x2)/3) with the
  /// coefficients 0.666.. and 0.333.. gets the upper bound
  /// 3.9999999999999996 although the argument is 4 at an integer
  /// point; with a margin, such a bound is widened, never narrowed.
  double FPMargin(double a) const {
    return std::isfinite(a)
        ? std::min(MaxFPMargin(), ulps_ * Ulp(a)) : 0.0;
  }

  /// Whether computed bounds of integer variables are rounded at all
  /// (RoundIntBound()). False by default (cvt:pre:inteps and
  /// cvt:pre:ulps 0): bounds stay as computed, as in release 20261029 and before;
  /// the solver applies its own integrality tolerance to them.
  /// (Rounding 168000006.99999997 exactly down would cut off
  /// 168000007, which the solver accepts.)
  bool CanRoundToInteger() const { return inteps_ > 0.0 || ulps_ > 0; }

  /// Integrality tolerance for a COMPUTED value \a b (bounds the
  /// converter derives): max(inteps, FPMargin(b)), at most MaxIntEps()
  double IntTol(double b) const {
    return std::min(MaxIntEps(), std::max(inteps_, FPMargin(b)));
  }

  /// Integrality tolerance for a CONSTANT of the model (rhs, compared
  /// values): inteps only, 0 if not positive. The floating-point
  /// margin is not applied to constants: the converter cannot tell
  /// p := 0.3/0.1 (data 1 ulp below 3) from a rounding error, and
  /// moving data to an integer changes both a comparison and its
  /// negation (x <= p as x <= 3 makes not(x <= p) x >= 4).
  /// (With cvt:pre:ulps > 0, an equality's rhs within the margin of a
  /// computed bound of its body is set to that bound:
  /// FlatConverter::SnapEqualityRhsToBound().)
  double DataIntTol() const {
    return std::min(MaxIntEps(), std::max(inteps_, 0.0));
  }

  /// Is the model's constant \a v within DataIntTol() of an integer?
  /// Exact integers always are; by default (inteps 0) only they are.
  bool IsNearInteger(double v) const {
    if (!std::isfinite(v))
      return false;
    if (std::trunc(v) == v)
      return true;
    return std::fabs(v - std::round(v)) <= DataIntTol();
  }

  /// The integer near the model's constant \a v if IsNearInteger(v),
  /// otherwise \a v. By default \a v itself (exact).
  double SnapToInteger(double v) const {
    return IsNearInteger(v) ? std::round(v) : v;
  }

  /// Margin d by which the computed bounds of a comparison's body may
  /// cross its right-hand side \a c without deciding the comparison:
  /// d = max(cmp_tol(), FPMargin(c)); 0 by default (exact decisions,
  /// as in release 20261029 and before). cmp_tol() is the comparison tolerance in the
  /// units of the body (cvt:pre:cmptol); FPMargin(c), from the compared
  /// constant only, absorbs rounding errors of computed bounds near c,
  /// e.g., 1.9999999999999998 for 2 from (x+1)/3 at x <= 5.
  double DecisionMargin(double c) const {
    return std::max(cmptol_, FPMargin(c));
  }

private:
  double inteps_ {DefaultIntEps()};
  int ulps_ {DefaultUlps()};
  double cmptol_ {DefaultCmpTol()};
  int ulpsmax_ {DefaultUlpsMax()};
};

} // namespace mp

#endif // NUM_TOLERANCES_H

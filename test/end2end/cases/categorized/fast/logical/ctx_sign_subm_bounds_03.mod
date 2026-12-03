# -------------------------------------------------------------
# ctx_sign_subm_bounds_03.mod
# Product of cubes of max() results. The context of max()
# relies on the factors being nonnegative; the cubes are
# passed as expressions, so the bound must reach max() itself.
# Optimum: one of x, y is 12^(1/3) = 2.2894, the other -3,
# objective -0.7106 (before: -6 at x = y = -3 on SCIP and
# through MP2NL).
# -------------------------------------------------------------

var x >= -3 <= 3;
var y >= -3 <= 3;

minimize o: x + y;

s.t. c: max(x, 1)^3 * max(y, 1)^3 >= 12;

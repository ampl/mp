# -------------------------------------------------------------
# ctx_sign_subm_bounds_01.mod
# The square of m = min(3*x2, 0.5*x4 - 3) decreases in m only
# while m <= 0. m <= -1 is a best-known bound, which is not
# submitted with the default cvt:pre:boundsbest=0. The one-sided
# conversion of m relies on it, so it is submitted (before: only
# m >= min(...) was generated, and m large and positive gave
# objective -4 at a point violating c2).
# Optimum: x2 = 1, x4 = 2 (m = -2), objective -2.
# -------------------------------------------------------------

var x2 integer >= 1 <= 2;
var x4 integer >= -2 <= 4;

minimize o: -x4;

s.t. c2: (min(3*x2, 0.5*x4 - 3))^2 > 3.5;

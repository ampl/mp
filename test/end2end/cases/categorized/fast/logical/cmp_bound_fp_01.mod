# -------------------------------------------------------------
# cmp_bound_fp_01.mod
# A reified comparison must not be decided false from a computed
# bound that misses the right-hand side by a rounding error:
# the upper bound of (x + 1)/3 is computed as 1.9999999999999998,
# but (x + 1)/3 >= 2 holds at x = 5, where y >= 3 is then required.
# Optimum -8 at x = 4, y = 0 (x = 5 needs y >= 3: -7), with
# cvt:pre:ulps=16. By default (exact, as in release 20261029 and before) the
# comparison is decided false from AMPL's 0.333..*x + 0.333..,
# whose value at x = 5 is 1.9999999999999998: -10 at x = 5, y = 0,
# and AMPL reports a violation. Write x + 1 >= 6 (cmp_int_coef_01).
# -------------------------------------------------------------
var x integer >= 0 <= 5;
var y integer >= 0 <= 5;

minimize o: y - 2*x;

s.t. c: (x + 1) / 3 >= 2 ==> y >= 3;

# -------------------------------------------------------------
# cmp_int_coef_01.mod
# cmp_bound_fp_01 written with integer coefficients, as the
# documentation recommends: x + 1 >= 6 instead of (x + 1)/3 >= 2.
# Exact without any tolerance. Optimum -8 at x = 4, y = 0.
# -------------------------------------------------------------
var x integer >= 0 <= 5;
var y integer >= 0 <= 5;

minimize o: y - 2*x;

s.t. c: x + 1 >= 6 ==> y >= 3;

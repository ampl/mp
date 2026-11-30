# -------------------------------------------------------------
# cmp_tol_bin_eq_01.mod
# 0.3*b == 0.1*3 for binary b: the right-hand side is
# 0.30000000000000004, above the bound 0.3 of 0.3*b. By default
# the comparison is false at b = 1, as AMPL evaluates it:
# optimum 1 (b = 1, z = 0). With cvt:pre:ulps=16, the rhs within
# rounding error of the bound is that bound, the comparison holds
# at b = 1: optimum 2 at b = z = 1 (z carries the converter's
# value; without the margin a reformulation could get a big-M
# of 5.6e-17).
# -------------------------------------------------------------
var b binary;
var z binary;

maximize o: b + z;

s.t. c: z = (if 0.3*b == 0.1*3 then 1 else 0);

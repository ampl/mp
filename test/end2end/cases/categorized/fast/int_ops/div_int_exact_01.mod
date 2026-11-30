# -------------------------------------------------------------
# div_int_exact_01.mod
# round_bnd_fp_02 written with integer division, as the
# documentation recommends: (2*x3 - x2) div 3 instead of
# floor((2*x3 - x2)/3). Exact without any tolerance.
# Optimum -7 at x2 = -2, x3 = 5, where the quotient is 4.
# -------------------------------------------------------------
var x2 integer >= -2 <= 0;
var x3 integer >= 1 <= 5;

minimize obj: x2 - x3;

s.t. c1: (2*x3 - x2) div 3 >= 4;

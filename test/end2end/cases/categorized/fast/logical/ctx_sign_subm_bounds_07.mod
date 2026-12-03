# -------------------------------------------------------------
# ctx_sign_subm_bounds_07.mod
# As ctx_sign_subm_bounds_03 with a sum of max() results (a
# linear expression) inside the first factor.
# Optimum -4.44638 (before: wrong results on SCIP and MP2NL).
# -------------------------------------------------------------

var x >= -3 <= 3;
var y >= -3 <= 3;
var z >= -3 <= 3;

minimize o: x + y + z;

s.t. c: (max(x, 1) + max(y, 1))^3 * max(z, 1)^3 >= 30;

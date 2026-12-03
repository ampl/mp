# -------------------------------------------------------------
# ctx_sign_subm_bounds_06.mod
# As ctx_sign_subm_bounds_03 with min() of two max() results
# inside the first factor.
# Optimum -3.7105715 (before: wrong results on SCIP and MP2NL).
# -------------------------------------------------------------

var x >= -3 <= 3;
var y >= -3 <= 3;
var z >= -3 <= 3;

minimize o: x + y + z;

s.t. c: min(max(x, 1), max(y, 2))^3 * max(z, 1)^3 >= 12;

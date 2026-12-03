# -------------------------------------------------------------
# ctx_sign_subm_bounds_05.mod
# As ctx_sign_subm_bounds_03 with a max() of three arguments:
# all arguments of an eliminated factor keep their bounds.
# Optimum -3.7105715 (before: wrong results on SCIP and MP2NL).
# -------------------------------------------------------------

var x >= -3 <= 3;
var y >= -3 <= 3;
var z >= -3 <= 3;

minimize o: x + y + z;

s.t. c: max(x, y, 1)^3 * max(z, 1)^3 >= 12;

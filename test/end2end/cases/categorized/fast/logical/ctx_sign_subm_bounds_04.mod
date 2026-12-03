# -------------------------------------------------------------
# ctx_sign_subm_bounds_04.mod
# As ctx_sign_subm_bounds_03 with logarithms: log(max(.,1))
# is nonnegative only if max() keeps its lower bound 1.
# Optimum: x = y = exp(sqrt(0.5)) = 2.0281, objective 4.0562
# (before: -6 at x = y = -3 on SCIP and through MP2NL).
# -------------------------------------------------------------

var x >= -3 <= 3;
var y >= -3 <= 3;

minimize o: x + y;

s.t. c: log(max(x, 1)) * log(max(y, 1)) >= 0.5;

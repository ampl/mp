# -------------------------------------------------------------
# ctx_sign_subm_bounds_02.mod
# Product of two max() results, both >= 1 by best-known bounds
# only. max(x,1)*max(y,1) <= 6 < 12 for x + y <= 5: infeasible
# (before: reported solved).
# -------------------------------------------------------------

var x integer >= -3 <= 5;
var y integer >= -3 <= 5;

minimize o: x + y;

s.t. c1: x + y <= 5;
s.t. c2: max(x, 1) * max(y, 1) >= 12;

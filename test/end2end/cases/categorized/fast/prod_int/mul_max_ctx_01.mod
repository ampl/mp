# -------------------------------------------------------------
# mul_max_ctx_01.mod
# Product of two max() results, both >= 1.
# Optimum: x = 3, y = 4 (or 4, 3), objective 7.
# -------------------------------------------------------------

var x integer >= -3 <= 5;
var y integer >= -3 <= 5;

minimize o: x + y;

s.t. c: max(x, 1) * max(y, 1) >= 12;

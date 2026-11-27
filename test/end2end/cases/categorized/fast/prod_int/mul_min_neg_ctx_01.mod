# -------------------------------------------------------------
# mul_min_neg_ctx_01.mod
# Product of two nonpositive factors: min(x,-1) <= -1, y <= 0.
# The integer factor y is expanded from its upper bound, so
# that all terms in min(x,-1) have one sign.
# Optimum: x = -3, y = -2, objective 7.
# -------------------------------------------------------------

var x >= -5 <= 5;
var y integer >= -4 <= 0;

minimize o: -x - 2*y;

s.t. c: min(x, -1) * y >= 6;

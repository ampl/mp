# -------------------------------------------------------------
# cmp_tol_decide_02.mod
# b <==> x >= 4 with x in [3.9999995, 3.9999999]: x >= 4 is
# false for every x, so b = 0, exactly as AMPL evaluates it.
# Optimum 0 (default; also in release 20261029). With
# cvt:pre:cmptol=1e-6 the comparison is decided true within the
# tolerance and b = 1 is forced: optimum 1.
# -------------------------------------------------------------
var x >= 3.9999995 <= 3.9999999;
var b binary;

minimize o: b;

s.t. c: b <==> x >= 4;

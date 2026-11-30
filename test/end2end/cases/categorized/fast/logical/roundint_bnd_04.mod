# -------------------------------------------------------------
# roundint_bnd_04.mod
# 1400000000/0.7 = 2000000000.0000002 in doubles: with
# cvt:pre:ulps=16 the derived bound rounds to 2000000000, and the
# optimum is 0 at x = 2000000000, y = 0. By default (exact, as
# in release 20261029 and before) x == 2000000000 is decided false: 10.
# AMPL presolve off: MP derives the bound (AMPL's presolve would
# round it with presolve_inteps).
# -------------------------------------------------------------
var x integer >= 1999999950 <= 2000000050;
var y binary;
s.t. dl: 0.7*x >= 1400000000;
s.t. c: x == 2000000000 or y >= 1;
minimize o: (x - 2000000000) + 10*y;

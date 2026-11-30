# -------------------------------------------------------------
# cmp_tol_int_strict_01.mod
# x < 3.0000001 for integer x is x <= 3, exactly: the integer
# below a fractional right-hand side, not a tolerance.
# Optimum 3 at x = 3, y = 0 (default; also in release 20261029).
# With cvt:pre:inteps=1e-6, 3.0000001 is taken as 3 first, and
# x < 3 is x <= 2: optimum 2 (why the tolerance is opt-in).
# -------------------------------------------------------------
var x integer >= 0 <= 5;
var y binary;

maximize o: x - 10*y;

s.t. c: x < 3.0000001 or y = 1;

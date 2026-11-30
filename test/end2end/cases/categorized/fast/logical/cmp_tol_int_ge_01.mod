# -------------------------------------------------------------
# cmp_tol_int_ge_01.mod
# x >= 3.0000001 for integer x is x >= 4: 1e-7 is data, not a
# rounding error. Optimum 4 at x = 4, y = 0 (default).
# With cvt:pre:inteps=1e-6 the rhs is taken as 3: optimum 3,
# although AMPL evaluates 3 >= 3.0000001 as false.
# -------------------------------------------------------------
var x integer >= 0 <= 5;
var y binary;

minimize o: x + 10*y;

s.t. c: x >= 3.0000001 or y = 1;

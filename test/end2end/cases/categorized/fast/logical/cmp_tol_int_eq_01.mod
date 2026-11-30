# -------------------------------------------------------------
# cmp_tol_int_eq_01.mod
# Integer x equal to p = 0.3/0.1 = 2.9999999999999996: by
# default exact, x == p is false (as AMPL evaluates it), y = 1,
# x = 5, optimum 5. With cvt:pre:inteps=1e-6, p is within it of 3,
# x == p holds at x = 3: optimum -3 at x = 3, y = 0.
# -------------------------------------------------------------
param p := 0.3/0.1;

var x integer >= 0 <= 5;
var y binary;

minimize o: 10*y - x;

s.t. c: x == p or y = 1;

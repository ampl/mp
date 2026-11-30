# -------------------------------------------------------------
# cmp_tol_int_rhs_01.mod
# Integer x compared with p = 0.3/0.1 = 2.9999999999999996:
# by default exact, as AMPL evaluates it: x <= p is x <= 2,
# optimum 2 (round such data in the model: round(0.3/0.1)).
# With cvt:pre:inteps=1e-6, p is within it of 3, x <= p allows
# x = 3, as it does as a bound or a row: optimum 3.
# -------------------------------------------------------------
param p := 0.3/0.1;

var x integer >= 0 <= 5;
var y binary;

maximize o: x - 10*y;

s.t. c: x <= p or y = 1;

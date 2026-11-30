# -------------------------------------------------------------
# cmp_tol_numberof_01.mod
# numberof p in (...) with p = 0.3/0.1 = 2.9999999999999996:
# by default exact, no integer equals p, the model is infeasible
# (as AMPL evaluates it; CP-SAT likewise). With
# cvt:pre:inteps=1e-6 it counts integer variables at 3:
# optimum 6, two variables at 3, one at 0.
# -------------------------------------------------------------
param p := 0.3/0.1;

var x {1..3} integer >= 0 <= 5;

minimize o: sum {i in 1..3} x[i];

s.t. c: numberof p in ({i in 1..3} x[i]) >= 2;

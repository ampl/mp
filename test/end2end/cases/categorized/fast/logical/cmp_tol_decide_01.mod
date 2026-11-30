# -------------------------------------------------------------
# cmp_tol_decide_01.mod
# x >= 4 with x <= 3.9999995 (data): by default the comparison
# is false, exactly as AMPL evaluates it: objective 0.
# With cvt:pre:cmptol=1e-6 the converter does not decide it false;
# the solver accepts y = 1 with x = 3.9999995, objective 10.
# -------------------------------------------------------------
var x >= 0 <= 3.9999995;
var y binary;

maximize o: 10*y;

s.t. c: y = 1 ==> x >= 4;

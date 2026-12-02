# -------------------------------------------------------------
# chk_condlin_bigrhs_01.mod
# b1 <==> x >= R, b2 <==> y >= R, b1 + b2 >= 1 with R = 2.4e6:
# the solver picks x = R, b1 = 1. With sol:chk:prec=1 the
# checked value of x is 2e6 < R, so b1 = 1 is wrong for the
# checked point. The check reports it although R is large
# (a wrong truth value is an absolute violation of 1).
# -------------------------------------------------------------
param R := 2.4e6;

var x >= 0, <= 1e7;
var y >= 0, <= 1e7;
var b1 binary;
var b2 binary;

minimize Obj: x + 2*y;

s.t. D1: b1 = 1 <==> x >= R;
s.t. D2: b2 = 1 <==> y >= R;
s.t. One: b1 + b2 >= 1;

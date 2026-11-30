# -------------------------------------------------------------
# cmp_dec_cont_01.mod
# Decimal data in a condition on a continuous variable:
# 0.7*3 is 2.0999999999999996 in doubles, below 2.1, so AMPL
# evaluates 0.7*x >= 2.1 as false at x = 3, the upper bound.
# MP decides it in the same way (exactly): b = 0.
# Optimum 3 at x = 3, b = 0.
# -------------------------------------------------------------
var x >= 0 <= 3;
var b binary;

maximize o: 10*b + x;

s.t. c: b ==> 0.7*x >= 2.1;

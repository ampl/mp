# -------------------------------------------------------------
# cmp_mid_dec_01.mod
# Medium values with decimal data: b ==> 0.1*x >= 1e7 for
# integer x <= 1e8. 0.1*1e8 is 1e7 in doubles, so the
# comparison holds at x = 1e8 (also in AMPL).
# Optimum 10 at b = 1, x = 1e8.
# -------------------------------------------------------------
var x integer >= 0 <= 1e8;
var b binary;

maximize o: 10*b - x/1e8 + 1;

s.t. c: b ==> 0.1*x >= 1e7;

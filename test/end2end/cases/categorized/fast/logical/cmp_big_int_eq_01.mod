# -------------------------------------------------------------
# cmp_big_int_eq_01.mod
# Large integers: b <==> x == 2^49 for integer x near 2^49.
# 16 ulp of 2^49 are 2: a margin of that size took x = 2^49 + 1
# as equal to 2^49. Exact by default; with cvt:pre:ulps=16 the
# margin is capped at 0.25. Optimum at x = 2^49, b = 1.
# -------------------------------------------------------------
param p := 2^49;                    # 562949953421312

var x integer >= p - 2 <= p + 1;   # CPLEX: integers up to ~2.1e9 only
var b binary;

maximize o: 10*b + (x - p);         # b = 1 needs x = p: 10

s.t. c: b <==> x == p;

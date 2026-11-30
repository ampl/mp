# -------------------------------------------------------------
# cmp_big_cont_ge_01.mod
# Large continuous values: b <==> x >= 1e15 with x in
# [1e15 - 1, 1e15 + 1]. x = 1e15 - 1 has b = 0. A margin of
# 16 ulp (2 at 1e15) decided x >= 1e15 true for all x and forced
# b = 1. Exact by default; with cvt:pre:ulps=16 the margin is
# capped at 0.25. Optimum 0 at b = 0.
# -------------------------------------------------------------
var x >= 1e15 - 1 <= 1e15 + 1;
var b binary;

minimize o: b;

s.t. c: b <==> x >= 1e15;

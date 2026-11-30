# -------------------------------------------------------------
# round_bnd_fp_03.mod
# Nested rounding: the floor() bound as in round_bnd_fp_02
# inside ceil(min(...)/2). Optimum -11 at x = (1, -2, 5),
# where t = 2.
# This optimum needs cvt:pre:ulps (for example 16). By default the
# floor bound 3 is passed as a hard bound: -10, with the warning
# ulps_round_bound (release 20261029 did not pass it: -11).
# The integer form (2*x3 - x2) div 3 is exact.
# -------------------------------------------------------------
var x1 integer >= 1 <= 1;
var x2 integer >= -2 <= 0;
var x3 integer >= 1 <= 5;

# ceil of half the smaller of two integer-valued terms
var t = ceil(min(max(2*x3, x1 - 2*x2),
                 floor((2*x3 - x2) / 3)) / 2);

minimize obj: -2*x1 + x2 - x3 - t;

s.t. c1: t >= 2;

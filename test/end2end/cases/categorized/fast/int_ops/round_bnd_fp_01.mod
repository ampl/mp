# -------------------------------------------------------------
# round_bnd_fp_01.mod
# Result bounds of ceil() from floating-point argument bounds:
# the lower bound of (-x - 1)/3 is computed as -1.9999999999999998,
# but ceil(-2) = -2 is attained at x = 5. Optimum -2 at x = 5.
# This optimum needs cvt:pre:ulps (for example 16). By default the
# result bound -1, rounded exactly from the computed bound, is
# passed as a hard bound and cuts off x = 5: -1, with the warning
# ulps_round_bound (release 20261029 did not pass it: -2). The
# integer form -((x + 1) div 3) is exact.
# -------------------------------------------------------------
var x integer >= 0 <= 5;

minimize o: ceil((-x - 1) / 3);

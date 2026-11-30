# -------------------------------------------------------------
# roundint_bnd_01.mod
# A large computed integer bound: 16800000.7/0.1 is
# 168000006.99999997 in doubles. By default it is passed as computed
# and the solver accepts 168000007, the optimum; with rounding
# (cvt:pre:roundintbnd=1e-6 or cvt:pre:ulps) it must round to
# 168000007, not down. AMPL presolve off: MP derives the bound.
# -------------------------------------------------------------
var x integer >= 0 <= 1e9;
s.t. c: 0.1*x <= 16800000.7;
s.t. d: x >= 168000007;
minimize obj: x;

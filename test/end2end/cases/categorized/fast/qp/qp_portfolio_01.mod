# -------------------------------------------------------------
# qp_portfolio_01.mod
# Convex QP: quadratic objective with squares x[i]^2, linear
# constraints only. Through MP2NL with gurobiasl, cplexasl or
# xpressasl, the squares were approximated piecewise-linearly
# (about -0.2405); they are now passed as quadratic terms.
# Optimum -0.383965464.
# -------------------------------------------------------------
param n := 20;
set I := 1..n;
param mu {i in I} := 1 + (i mod 5) / 4;

var x {I} >= 0, <= 1 := 0.05;

minimize risk:
  sum {i in I} (1 + i/10) * x[i]^2
  - 0.3 * sum {i in I} mu[i] * x[i];

subject to budget: sum {i in I} x[i] = 1;

subject to grp {k in 1..4}:
  sum {i in I: i mod 4 = k - 1} x[i] <= 0.4;

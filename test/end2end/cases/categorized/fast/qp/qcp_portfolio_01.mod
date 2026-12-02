# -------------------------------------------------------------
# qcp_portfolio_01.mod
# Convex QCP with linear rows: mean-variance portfolio, maximize
# the return subject to a variance budget with squares x[i]^2.
# Through MP2NL with gurobiasl or cplexasl, the squares were
# approximated piecewise-linearly (infeasible or rejected); they
# are now passed as quadratic terms. Optimum 1.9333203.
# -------------------------------------------------------------
param n := 20;
set I := 1..n;
param mu {i in I} := 1 + (i mod 5) / 4 + i / 40;
param v {i in I} := 0.5 + (i mod 3);

var x {I} >= 0, <= 0.3 := 0.05;

maximize ret: sum {i in I} mu[i] * x[i];

subject to budget: sum {i in I} x[i] = 1;

subject to grp {k in 1..4}:
  sum {i in I: i mod 4 = k - 1} x[i] <= 0.4;

subject to var:
  sum {i in I} v[i] * x[i]^2 + x[1]*x[2] <= 0.06;

# -------------------------------------------------------------
# nlcon_defvar_reuse_01.mod
# A defined variable e = sum of sines, used in several nonlinear
# terms, stays a variable; constraint c1 repeats its expression.
# Solvers receiving expressions must keep c1's direction for e
# (before: c1 was lost on SCIP and MP2NL, objective 13.8821).
# Optimum: objective 8.70133.
# -------------------------------------------------------------

param K default 12;

var x {1..K} in [0, 1.5];
var e = sum {i in 1..K} sin(x[i]);

maximize o: sqrt(e) + log(e) + e^0.3 + e^0.7 + 0.1*x[1];

s.t. c1: sum {i in 1..K} sin(x[i]) <= 5;

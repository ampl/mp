# -------------------------------------------------------------
# cmp_tol_eq_scaled_01.mod
# 1e-3*x == 1e-3*(3 + 1e-7), x integer: x == 3.0000001 after
# division by the coefficient. With cvt:pre:inteps=1e-6 that is
# within it of 3: the disjunction is true at the root, x is fixed
# at 3 (with rounding of integer bounds but without the
# snapping of the rhs: contradictory bounds [4, 3], infeasible).
# Optimum 3. By default (exact) the
# result depends on the solver's tolerance; AMPL: infeasible.
# -------------------------------------------------------------
var x integer >= 0 <= 6;
var z binary;

maximize o: x;

s.t. c: 1e-3*x == 1e-3*(3 + 1e-7) or z >= 1;
s.t. fz: z <= 0;

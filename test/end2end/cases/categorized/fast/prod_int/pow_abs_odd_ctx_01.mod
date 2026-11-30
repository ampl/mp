# -------------------------------------------------------------
# pow_abs_odd_ctx_01.mod
# Odd power of a mixed-sign integer expression with abs().
# The cube is monotone, so abs() is converted for one context;
# the exact product x * x^2 must not ask for the other one
# ("Part of expression redefinition could be lost").
# (|u| - 3)^3 >= 2 needs |u| = 5. Optimum: u = -5, objective -5.
# -------------------------------------------------------------

var u integer >= -5 <= 5;

minimize o: u;

s.t. c: (abs(u) - 3)^3 >= 2;

# -------------------------------------------------------------
# mul_abs_ctx_01.mod
# Product of abs() and a nonnegative integer variable.
# abs() is converted for the context of the product; the exact
# linearization of the product must keep that context
# (before: "Part of expression redefinition could be lost").
# Optimum: x = -3, y = 4, objective 1.
# -------------------------------------------------------------

var x integer >= -3 <= 5;
var y integer >= 0 <= 5;

minimize o: x + y;

s.t. c: abs(x) * y >= 12;

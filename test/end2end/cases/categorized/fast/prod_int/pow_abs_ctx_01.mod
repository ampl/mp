# -------------------------------------------------------------
# pow_abs_ctx_01.mod
# Square of abs(): without quadratic constraints, the power
# becomes a product of integer factors.
# Optimum: x = -3, objective -3.
# -------------------------------------------------------------

var x integer >= -3 <= 5;

minimize o: x;

s.t. c: abs(x)^2 >= 5;

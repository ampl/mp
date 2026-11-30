# -------------------------------------------------------------
# pow_abs_odd_ctx_02.mod
# Odd power of a nonpositive integer expression with abs().
# (-|u|)^3 >= -8 needs |u| <= 2. Optimum: u = -2, objective -2.
# -------------------------------------------------------------

var u integer >= -5 <= 5;

minimize o: u;

s.t. c: (-abs(u))^3 >= -8;

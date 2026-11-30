# -------------------------------------------------------------
# pow_var_abs_ctx_01.mod
# x^y with x >= 1 and an exponent of mixed sign with abs().
# x^y is increasing in y for x >= 1; the product y*log(x) of
# its conversion must keep that context.
# Optimum: u = -5 (exponent 2), x = sqrt(2), objective -3.5858.
# -------------------------------------------------------------

var x >= 1 <= 4 := 2;      # start: AMPL evaluates x^(-3) after a failure
var u >= -5 <= 5;

minimize o: x + u;

s.t. c: x^(abs(u) - 3) >= 2;

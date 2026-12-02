# -------------------------------------------------------------
# funcbnd_exp_bigm_01.mod: implication with exp(x), x <= 40.
#   The bound of exp(x) derived from x <= 40 is e^40 = 2.35e17,
#   and the big-M linearization of the implication uses it:
#   2.35e17*b + exp(x) <= 2.35e17, where the right-hand side 5
#   is lost to rounding (e^40 - 5 == e^40 in double precision).
#   The warning "BigMLarge" (cvt:bigM_max) says so. The true
#   optimum is ln(5) + 100 = 101.609438 (b = 1); solvers may
#   return wrong points with such a big-M.
# -------------------------------------------------------------
var x >= 0, <= 40;
var b binary;

maximize o: x + 100*b;

s.t. c: b = 1 ==> exp(x) <= 5;

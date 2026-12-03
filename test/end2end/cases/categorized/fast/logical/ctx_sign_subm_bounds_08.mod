# -------------------------------------------------------------
# ctx_sign_subm_bounds_08.mod
# A cube x^3 is an argument of log() and of max(x^3, 1), whose
# cube is a factor of a product. The product relies on the
# factors' signs; with expressions (e.g., through MP2NL), x^3,
# marked as an expression first, becomes a variable again when
# that requirement reaches it, since its bounds [0, 27] (from
# the log argument) are stronger than its expression's.
# Optimum -1.682019 (x = 12^(1/9), y = -3).
# -------------------------------------------------------------

var x >= -3 <= 3;
var y >= -3 <= 3;

minimize o: x + y;

s.t. d: log(x^3) >= -5;

s.t. c: max(x^3, 1)^3 * max(y, 1)^3 >= 12;

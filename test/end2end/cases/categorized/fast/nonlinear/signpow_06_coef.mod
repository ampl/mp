# -------------------------------------------------------------
# signpow_06_coef.mod
# signpow() recognition with coefficients in the squares:
# sqrt(4*x^2)*x = 2*x*|x|,  y^2/2*y*abs(y) = 0.5*y^3*|y|.
# Optimum: x = 1/3 (2/3), y = 1.1447 (-2.5756),
# objective -1.9089.
# (before: x = 0.5, y = -2, the coefficients 4 and 1/2 lost).
# -------------------------------------------------------------

var x >= -2 <= 3;
var y >= -2 <= 3;

minimize o:
   sqrt(4*x^2)*x + (x-1)^2
   + y^2/2*y*abs(y) - 3*y;

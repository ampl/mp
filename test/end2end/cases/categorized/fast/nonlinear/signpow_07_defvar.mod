# -------------------------------------------------------------
# signpow_07_defvar.mod
# signpow() recognition through a defined variable with a
# coefficient: d*u = 3*|u|^2*u.
# Optimum: u = 1, objective -6 (before: u = sqrt(3), 0).
# -------------------------------------------------------------

var u >= -1 <= 3;
var d = 3*abs(u)*abs(u);

minimize o: d*u - 9*u;

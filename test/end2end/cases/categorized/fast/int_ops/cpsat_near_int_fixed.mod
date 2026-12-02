# A continuous variable fixed at an integer only up to a rounding
# error: 2.3 - 0.3 evaluates to 1.9999999999999998. CP-SAT needs
# integer values in constraints, so this is an error (with
# AMPL's presolve, y is substituted and x <= 3).

var x integer >= 0, <= 5;
var y >= 2.3 - 0.3, <= 2.3 - 0.3;

maximize Total: x;

subject to Cap: x + y <= 5;

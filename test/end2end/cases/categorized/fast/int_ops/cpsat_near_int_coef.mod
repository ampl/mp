# A coefficient that is an integer only up to a rounding error:
# 0.1*3*10 evaluates to 3.0000000000000004. CP-SAT needs exact
# integer coefficients, so this is an error (use round() in the
# model if 3 is meant). With 3*x + 2*y <= 12 the optimum would be
# x = 4, y = 0.

param a := 0.1*3*10;

var x integer >= 0, <= 10;
var y integer >= 0, <= 10;

maximize Total: 2*x + y;

subject to Cap: a*x + 2*y <= 12;

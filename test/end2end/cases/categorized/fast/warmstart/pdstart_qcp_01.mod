# A convex QCP with a quadratic constraint and no linear one, with
# primal and dual initial values (as AMPL sends on a re-solve).
# There are no linear rows to give an LP start to; the primal values
# are passed as a start of the nonlinear solver.
# (The linear term x keeps the constraint quadratic: a pure sum of
# squares would be passed as a cone.)
# Optimum 1.3371173 at x = 0.7248, y = 0.6124.

var x >= 0, <= 10 := 0.5;
var y >= 0, <= 10 := 0.5;

maximize o: x + y;

s.t. q: x^2 + 2*y^2 + x <= 2;

let q := 0.7;               # dual initial value

# -------------------------------------------------------------
# pl_end_ray_03.mod
# Mirror of pl_end_ray_01: the argument lies before the first
# breakpoint, by a linear constraint.
# Needs AMPL presolve off and pl_linearize=0 to reach the solver.
# Optimum: x = -10, y = -10.
# -------------------------------------------------------------

var x <= 20;
var y;

s.t. e: y = <<0, 5; 1, -1, 1>> x;
s.t. c: x <= -10;                    # bound by a constraint

maximize o: y;

# -------------------------------------------------------------
# pl_end_ray_04.mod
# As pl_end_ray_01 with the argument from exactly the second-last
# breakpoint on (x >= 5 by a constraint): the term is its last
# segment, extended.
# Needs AMPL presolve off and pl_linearize=0 to reach the solver.
# Optimum: x = 5, y = -5.
# -------------------------------------------------------------

var x >= -20;
var y;

s.t. e: y = <<0, 5; 1, -1, 1>> x;
s.t. c: x >= 5;                      # bound by a constraint

minimize o: y;

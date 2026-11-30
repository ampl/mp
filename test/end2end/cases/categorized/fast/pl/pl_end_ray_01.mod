# -------------------------------------------------------------
# pl_end_ray_01.mod
# Nonconvex PL term whose argument lies beyond its last
# breakpoint, by a linear constraint (known to the converter
# only after the PL term): the term is linear there.
# Needs AMPL presolve off and pl_linearize=0 to reach the solver.
# Optimum: x = 10, y = 0
# (before: infeasible with native SOS2, x fixed at 6).
# -------------------------------------------------------------

var x >= -20;
var y;

s.t. e: y = <<0, 5; 1, -1, 1>> x;
s.t. c: x >= 10;                     # bound by a constraint

minimize o: y;

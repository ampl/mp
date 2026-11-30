# -------------------------------------------------------------
# pl_end_ray_02.mod
# As pl_end_ray_01 with the argument from the last breakpoint
# on, in the objective: no MIP reformulation needed, as the
# term is linear there.
# Optimum: x = 6, objective -4
# (before: "PLInfBound" error without native SOS2).
# -------------------------------------------------------------

var x >= -20;

s.t. c: x >= 6;                      # bound by a constraint

minimize o: <<0, 5; 1, -1, 1>> x;

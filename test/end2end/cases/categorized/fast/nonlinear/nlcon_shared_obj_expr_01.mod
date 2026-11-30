# -------------------------------------------------------------
# nlcon_shared_obj_expr_01.mod
# The same product in the objective (maximized) and in a
# constraint (bounded above): the shared expression needs
# both directions.
# Optimum: x*|x| = -0.97, x = -0.98489, objective -0.97
# (before: 0 at x = 0, violating c, on SCIP).
# -------------------------------------------------------------

var x >= -2 <= 0;

maximize o: x*abs(x);

s.t. c: x*abs(x) <= -0.97;

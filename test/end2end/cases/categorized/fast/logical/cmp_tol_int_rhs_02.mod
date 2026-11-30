# -------------------------------------------------------------
# cmp_tol_int_rhs_02.mod
# Integer x, x <= 3 - 1e-7 in a disjunction: by default exact,
# x <= 2, optimum 2 (as AMPL evaluates it). With
# cvt:pre:inteps=1e-6, the right-hand side within it of 3 is 3, as
# for the bound or the row (where the solver accepts x = 3 by its
# own tolerance): optimum 3.
# -------------------------------------------------------------
var x integer >= 0 <= 6;
var z binary;

maximize o: x;

s.t. c: x <= 3 - 1e-7 or z >= 1;
s.t. fz: z <= 0;

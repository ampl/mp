# -------------------------------------------------------------
# prod_squares_shared_pow_01.mod
# x*y linearized by squares, while x^2 is also used in a
# constraint of one direction: the square shared by both uses
# must be converted for both directions.
# Optimum: y = 3, x = 1/3, objective 3.3333
# (before: 4.344 at x*y = 4.03).
# -------------------------------------------------------------

var x >= -3 <= 3;
var y >= -3 <= 3;

maximize o: x + y;

s.t. c1: x^2 <= 8;
s.t. c2: x*y <= 1;

# An equality whose right-hand side is an integer only up to a
# rounding error: 0.07*100 evaluates to 7.000000000000001. Exact
# inward rounding of both bounds gives the empty range [8, 7]:
# infeasible. With cvt:pre:inteps=1e-9 the right-hand side is 7,
# and the only solution of 2*x + 3*y = 7 in the bounds is x = 2, y = 1.

var x integer >= 0, <= 10;
var y integer >= 0, <= 10;

minimize Total: x + y;

subject to Exact: 2*x + 3*y = 0.07*100;

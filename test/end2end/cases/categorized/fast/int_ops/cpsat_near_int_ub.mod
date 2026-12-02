# An upper row bound that is an integer only up to a rounding error:
# 4.35*100 evaluates to 434.99999999999994. Rounded down exactly,
# the row is x + 2*y <= 434. With cvt:pre:inteps=1e-9 it is
# x + 2*y <= 435.

var x integer >= 0, <= 1000;
var y integer >= 0, <= 1000;

maximize Total: x + 2*y;

subject to AtMost: x + 2*y <= 4.35*100;

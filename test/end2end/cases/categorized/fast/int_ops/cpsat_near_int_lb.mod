# A lower row bound that is an integer only up to a rounding error:
# 0.1*3*10 evaluates to 3.0000000000000004. Rounded up exactly, the
# row is x + y >= 4. With cvt:pre:inteps=1e-9 it is x + y >= 3.

var x integer >= 0, <= 10;
var y integer >= 0, <= 10;

minimize Total: x + y;

subject to AtLeast: x + y >= 0.1*3*10;

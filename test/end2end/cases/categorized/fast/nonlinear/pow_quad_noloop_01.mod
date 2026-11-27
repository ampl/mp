# x^2 in a quadratic constraint that the user does not accept
# (acc:quadge=0), with powers not accepted either.
# Optimum: x = 2, z = 0, objective -2.

var x >= -2 <= 2;
var z >= 0 <= 4;

minimize o: z - x;

s.t. c: x^2 + z >= 1;

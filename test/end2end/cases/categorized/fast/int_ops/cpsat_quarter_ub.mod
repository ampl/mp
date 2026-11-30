# A row bound at distance 0.25 from an integer: 2^50 + 0.75.
# Near 2^50 the integrality tolerance is capped at 0.25, which is
# excluded: the bound is rounded down, x <= 2^50
# (before: x = 2^50 + 1, violating the row).

var x integer >= 0, <= 2251799813685248;

maximize o: x;

subject to c: x <= 1125899906842624.75;

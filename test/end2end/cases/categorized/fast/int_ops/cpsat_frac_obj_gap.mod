# Fractional objective coefficients around 1e-6 (binary knapsack):
# CP-SAT's default absolute gap 1e-4 stopped the search early,
# reporting 8.2e-5 as optimal. Optimum: 9.3e-5.

param n := 30;
param v {i in 1..n} := 1e-6 * (1 + (i*7919 mod 13));
param w {i in 1..n} := 3 + (i*104729 mod 11);

var x {1..n} binary;

maximize o: sum {i in 1..n} v[i]*x[i];

subject to c: sum {i in 1..n} w[i]*x[i] <= 60;

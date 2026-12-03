AMPL driver for OR-Tools CP-SAT
===============================

The solver "cpsat" connects Google OR-Tools CP-SAT to AMPL, using the MP library.

CP-SAT works with integer variables and integer coefficients only. Besides
linear constraints, the following are passed natively to the solver:
alldiff, count, numberof, if-then-else, min, max, abs, logical and/or,
and indicator constraints. Other constraints are reformulated by MP when possible.

Model data are used exactly, as AMPL writes them:

- Coefficients of linear constraints, also inside logical and indicator
  constraints, must be integers below 4e18 in magnitude. A value such as
  0.1*3*10 = 3.0000000000000004 is not an integer: the solve stops with
  an error naming the constraint. Round such data in the model, e.g.,
  with round().
- Fractional bounds of integer variables and constraints are rounded
  inward exactly: x <= 0.3/0.1 (= 2.9999999999999996) means x <= 2.
  numberof counts only exact integer values. A positive cvt:pre:inteps
  (for example 1e-6) takes values within it of an integer as that integer.
  See "Data in logical expressions are used exactly" in the MP Modeling
  Guide:
  https://mp.ampl.com/modeling-numerics.html#data-in-logical-expressions-are-used-exactly

CP-SAT needs finite variable bounds. An infinite bound is replaced by
cvt:mip_max_bound (default 1e12), with the warning VARBOUND listing the
variables; VARBOUND_ACTIVE lists solution values at such a bound (the model
may be unbounded). Finite bounds beyond 4e18 are reduced to that limit,
with the warning VARBOUND_LIMIT. Give every variable finite bounds in the
model.

The absolute gap mip:gapabs defaults to 0 (CP-SAT's own default 1e-4 could
stop early with a suboptimal "optimal" solution when objective
coefficients are fractional).

With sol:stub or sol:count, the driver returns the improving solutions
found during the search, not all solutions of the model.

To select the solver:

  ampl: option solver cpsat;

and to set options:

  ampl: option cpsat_options 'timelim=60 threads=4 outlev=1';

Use "cpsat -=" to list all options.

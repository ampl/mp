Summary of recent updates to CP-SAT for AMPL
============================================

## unreleased
- Fix: with a fractional objective, such as one with coefficients
  around 1e-6, the solve could stop early and report a suboptimal
  solution as optimal: CP-SAT's default absolute gap 1e-4 applied.
  *mip:gapabs* now defaults to 0.
- Fix: each solve took up to 0.5 seconds longer than the solver itself
  (for example, 0.6 s instead of 0.1 s for a trivial model), also each
  pass of a multi-objective solve.
- Model data is used exactly: no value is rounded to a nearby integer.
  Linear constraint coefficients (also in logical and indicator
  constraints) must be integers of magnitude below `4e18`; any other
  coefficient is an error that shows its value with all digits and the
  constraint's name. This includes values that differ from an integer
  only by floating-point rounding, such as `0.1*3*10`
  (3.0000000000000004), and large ones such as `1e7 + 0.001`. Before,
  a coefficient within a relative `1e-9` of an integer was rounded. Use
  `round()` in the model if rounding is intended.
- Fractional bounds of integer variables and of integer-valued
  constraints are rounded inward, exactly: `x <= 0.3/0.1`
  (2.9999999999999996) means `x <= 2`, so with `x >= 3` the model is
  infeasible. Before, bounds within `1e-9` of an integer were taken as
  that integer. A positive *cvt:pre:inteps* (default 0) restores such
  rounding of bounds within that tolerance. The same exact rule applies
  to fixed values, power exponents and objective coefficients: an
  objective with a coefficient such as 3.0000000000000004 is solved as
  a floating-point objective.
- *numberof* values count only exact integers by default, as in the
  MIP drivers and in AMPL (`numberof 0.3/0.1 in (...)` counts nothing),
  or within a positive *cvt:pre:inteps*; before, values within 1e-6 of
  an integer were counted.
- Option *tech:varbound* is now called *cvt:mip_max_bound*;
  *tech:varbound* and *varbound* remain accepted.
- Finite constraint bounds of magnitude `1e18` and more are kept as given.
  A bound beyond the 64-bit integer range is no longer an error: an upper
  bound above the range (a lower bound below it) never binds; a lower bound
  above the range (an upper bound below it) makes the model infeasible.
- Fix: *cvt:mip_max_bound* (default `1e12`) now replaces infinite variable
  bounds only; finite bounds are passed as given. Before, a finite bound
  of that magnitude or more was replaced too: an objective constant such
  as in `x + y + 2e12`, or a lower bound such as `x >= 2e12`, made the
  model infeasible, and an upper bound such as `x <= 2e14` was silently
  lowered to `1e12`. An infinite bound opposite a finite one beyond
  *cvt:mip_max_bound* is set *cvt:mip_max_bound* beyond it.
- Warnings: "VARBOUND" lists the infinite bounds replaced by
  *cvt:mip_max_bound*, notes that the status found (including
  infeasibility) may be caused by them, and recommends finite bounds
  for all variables; "VARBOUND_ACTIVE" lists solution values at such a
  bound, where the result may depend on *cvt:mip_max_bound* (e.g., an
  unbounded model). "VARBOUND_LIMIT" lists finite variable bounds beyond
  `4e18`, the limit of CP-SAT, which are reduced to that limit: before,
  `var x integer <= 1e19; maximize x;` reported the optimum `4e18`
  without a warning.
- An objective with a non-integer constant (e.g., `x + y + 2.5`) is
  accepted; before, the solve failed with "variable N is continuous".
- Fix: a solve after another solver's solve in the same AMPL session
  failed with "solution hint contains duplicate variables".
- Fixed integer variables are kept integer (*cvt:pre:continuous_fixed_vars*
  is 0 by default for CP-SAT).
- Models with contradictory variable bounds, or with an integer variable
  fixed at a fractional value, are reported infeasible instead of failing
  with an error.

## 20261029
- First release of the CP-SAT driver.
- Exact products and integer powers of integer variables are supported
  natively (*acc:mul*, *acc:powc*).
- *div* and *mod* are passed natively (*acc:intdiv*, *acc:mod*).
- Initial variable values are passed as CP-SAT solution hints
  (*alg:start*).
- New option *tech:logfile*: appends the CP-SAT search log to a file,
  regardless of *tech:outlev* (which only controls whether the log is
  also written to stdout). Without it, behavior is unchanged.

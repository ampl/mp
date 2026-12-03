Summary of recent updates to CP-SAT for AMPL
============================================

## unreleased
- **Changed: model data is used exactly.** Linear coefficients (also in
  logical and indicator constraints) must be integers below `4e18` in
  magnitude; others, including rounding results such as `0.1*3*10`, are
  an error naming the constraint (use `round()` in the model).
  Fractional bounds of integer variables and constraints are rounded
  inward exactly (`x <= 0.3/0.1` means `x <= 2`), and *numberof* counts
  only exact integers (before: within 1e-9, *numberof* 1e-6); a positive
  *cvt:pre:inteps* rounds bounds and *numberof* values within it.
- **Changed: *mip:gapabs* defaults to 0**; CP-SAT's absolute gap 1e-4
  could stop fractional objectives early with a suboptimal "optimal".
- **Changed:** *tech:varbound* is now *cvt:mip_max_bound* (old names
  accepted) and replaces only infinite variable bounds; before, finite
  bounds of `1e12` or more were replaced too, making models infeasible
  or silently tighter. Warnings VARBOUND, VARBOUND_ACTIVE and
  VARBOUND_LIMIT (bounds beyond `4e18`) list affected variables.
- Solution pool: with *sol:stub* or *sol:count*, the improving
  solutions found during the search are returned (not all solutions).
- Fixes: each solve took up to 0.5 s longer than the solver; a solve
  after another solver's in the same session failed; fractional
  objective constants and huge constraint bounds gave errors, and
  contradictory or fractional fixed integer bounds gave errors
  instead of infeasibility.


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

Summary of recent updates to KNITROMP for AMPL
=============================================

## unreleased
- An incoming primal starting point (for example, from `let x := ...`)
  is now passed to Knitro also when AMPL sends no dual values.
  *alg:startpartial=0* restores the previous behavior.


## 20260714
- Updated to Knitro 16


## 20260426
- First commit
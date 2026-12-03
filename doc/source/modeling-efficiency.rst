
.. _efficiency:

Efficiency considerations
--------------------------

The goal of these extensions is to let you write models however you think about them,
relying on the MP interface to convert them to the forms required by solvers.
Nevertheless, there will be situations where one choice of formulation will
lead to better solver performance than another. Here we collect some examples
that are relevant to the current MP implementation.
Future versions may automate some of these reformulations.

A general treatment of this topic is provided in
*E. Klotz and A.M. Newman (2013).
Practical guidelines for solving difficult mixed integer linear programs.
Surveys in Operations Research and Management Science 18(1-2) 18-32*,
and related literature. Choosing between whole formulations of a model
(hand-written big-M, indicators, known reformulations) is covered in
:ref:`modeling-formulations`.


Simplification of logic
************************

Always think if your model can be simplified: certain variables, constraints
or logical conditions might not be needed.

Sometimes a given constraint can be equivalently reformulated,
leading to fewer logical conditions, which generally improves solving:

.. code-block:: ampl

    var Flow {PRODUCTS,ARCS} >= 0;

    minimize TotalCost:
       sum {p in PRODUCTS, (i,j) in ARCS} var_cost[p,i,j] * Flow[p,i,j] +
       sum {(i,j) in ARCS}
          if exists {p in PRODUCTS} Flow[p,i,j] > 0 then fix_cost[i,j];

Each term ``Flow[p,i,j] > 0`` is converted separately, involving
a separate binary variable and implication constraint. But for a given
``i`` and ``j``, there exists a positive ``Flow[p,i,j]`` if and only if the sum of
all ``Flow[p,i,j]`` is positive. Thus an alternative formulation is given by:

.. code-block:: ampl

    minimize TotalCost:
       sum {p in PRODUCTS, (i,j) in ARCS} var_cost[p,i,j] * Flow[p,i,j] +
       sum {(i,j) in ARCS}
          if sum {p in PRODUCTS} Flow[p,i,j] > 0 then fix_cost[i,j];

By taking advantage of the solver's ability to work with linear expressions,
this form enables a substantially more concise reformulation.


Creation of common subexpressions
**********************************

.. code-block:: ampl

    subject to Shipment_Limits {(i,j) in ARCS}:
       sum {p in PRODUCTS} Flow[p,i,j] = 0 or
       min_ship <= sum {p in PRODUCTS} Flow[p,i,j] <= capacity[i,j];

    minimize TotalCost:
       sum {p in PRODUCTS, (i,j) in ARCS} var_cost[p,i,j] * Flow[p,i,j] +
       sum {(i,j) in ARCS}
          if sum {p in PRODUCTS} Flow[p,i,j] > 0 then fix_cost[i,j];

The constraint implies that if ``sum {p in PRODUCTS} Flow[p,i,j]`` is positive, then it must be at least equal to min_ship. Thus ``> 0`` can be replaced by ``>= min_ship`` in the objective expression:

.. code-block:: ampl

    minimize TotalCost:
       sum {p in PRODUCTS, (i,j) in ARCS} var_cost[p,i,j] * Flow[p,i,j] +
       sum {(i,j) in ARCS}
          if sum {p in PRODUCTS} Flow[p,i,j] >= min_ship then fix_cost[i,j];

As a result of this change, ``sum {p in PRODUCTS} Flow[p,i,j] >= min_ship`` is a subexpression in both the constraint and the objective, simplifying the converson of the model.


.. _subexpression-bounds:

Bounds on subexpressions
*************************

.. code-block:: ampl

    var x {1..2} <= 2, >= -2;

    minimize Goldstein-Price:
       (1 + (x[1] + x[2] + 1)^2
          * (19 - 14*x[1] + 3*x[1]^2 - 14*x[2] + 6*x[1]*x[2] + 3*x[2]^2))
     * (30 + (2*x[1] - 3*x[2])^2
          * (18 - 32*x[1] + 12*x[1]^2 + 48*x[2] - 36*x[1]*x[2] + 27*x[2]^2));

Solver performance can often be improved by tightening bounds on the variables. In this example, the bounds on the variables also imply bounds on the subexpressions ``(x[1] + x[2] + 1)^2`` and ``(2*x[1] - 3*x[2])^2``. By defining auxiliary variables ``t1`` and ``t2`` equal to these subexpressions, their bounds can be communicated to the solver:

.. code-block:: ampl

    var t1 >= 0, <= 25;   subj to t1def: t1 = (x[1] + x[2] + 1)^2;
    var t2 >= 0, <= 100;  subj to t2def: t2 = (2*x[1] - 3*x[2])^2;

    minimize Goldstein-Price:
       (1 + t1
          * (19 - 14*x[1] + 3*x[1]^2 - 14*x[2] + 6*x[1]*x[2] + 3*x[2]^2))
     * (30 + t2
          * (18 - 32*x[1] + 12*x[1]^2 + 48*x[2] - 36*x[1]*x[2] + 27*x[2]^2));

These bounds are observed to substantially improve Gurobi's performance in this case.


.. _automatic-bounds-and-auxiliary-integrality:

Automatic bounds and auxiliary integrality
**********************************************

MP can infer bounds on variables and intermediate expression results. Supplying
those bounds to the solver can help some formulations and hinder others; test
the choice rather than assuming more bounds always improve performance.
The ``cvt:pre:boundsbest`` option controls which inferred bounds are submitted:

.. list-table::
   :header-rows: 1
   :widths: 12 88

   * - Value
     - Submitted bounds
   * - 0
     - Hard bounds only (general default).
   * - 1
     - Best-known bounds for all variables.
   * - 2
     - Best-known bounds except for result variables of smooth nonlinear
       expressions, such as products, divisions, powers, exp and log.
   * - 3
     - Best-known bounds only for those smooth-expression result variables.
   * - 4
     - Best-known bounds for a submitted model with no quadratic/nonlinear
       objectives or constraints; hard bounds otherwise.

MP2NL selects 4 in its nonlinear-subsolver configurations. Bounds that fix a
variable are always submitted. These settings do not replace necessary valid
model bounds; in particular, see :ref:`declared-bounds-bigm` for big-M sizing.
Explicit bounded auxiliary variables, as above, can expose modeling knowledge;
first check whether automatic handling already provides the needed information.

The separate option ``cvt:pre:auxint`` controls submission of auxiliary result
variables whose integrality follows from their defining constraints:

- 0 (general default): submit them as continuous, while MP retains their known
  integrality for its reformulations;
- 1: submit them as integer; this is the default for CP-SAT, which has no
  continuous variables.

This does not relax original integer variables or auxiliaries required to be
integer by a submitted constraint, such as indicator binaries. Inspect the
submitted model and compare fixed-budget solves if changing this control.


.. _reformulation-size-controls:

Reformulation size and simplification controls
************************************************

Some reformulation choices trade model size against structure. The
defaults suit most models; the options below restore earlier behavior or
help when a model grows too large:

- **Inlining of linear subexpressions.** A linear subexpression used in
  other expressions, such as a defined variable, is substituted into its
  uses (*cvt:pre:unnest*, which also controls other kinds of inlining),
  unless the substitution adds too many nonzeros:
  *cvt:pre:agglinfill* (default 10; negative: no limit) limits the fill,
  and *cvt:pre:aggquadfill* (default no limit) does the same for quadratic
  subexpressions. A subexpression not inlined stays a variable defined by a
  linear equality. ``cvt:pre:unnest=31 cvt:pre:agglinfill=-1`` gives the
  behavior of release 20261029 and before.
- **Unary encoding.** A comparison ``x == const`` of an integer variable
  uses one binary variable per value of ``x`` when its domain has at most
  *cvt:uenc:maxdom* values (default 10000; 0: never); larger domains get
  reified inequalities for each compared value instead.
- **Indicators with fixed binaries.** When the binary variable of an
  indicator constraint becomes fixed during the conversion, the indicator is
  replaced by its implied constraint, or dropped
  (*cvt:pre:indfixedflag*, default 1; 0: only indicators whose binary is
  fixed already when they are created).
- **Contradictory bounds.** With *cvt:pre:infeasvarbnd=1*, MP reports the
  model infeasible when the bounds of a variable become contradictory, also
  bounds that MP deduced from several constraints. With 0 (default; MP2NL:
  1), a warning is given and the bounds are passed on to the solver; an IIS
  (*iis:find*) or a feasibility relaxation (*alg:feasrelax*) then concerns
  the deduced bounds rather than those constraints.

Option help (``<solver> -=``) gives the details.


.. _declared-bounds-bigm:

Declared bounds set the big-M constants
******************************************

When MP linearizes a logical constraint for a solver
(see :ref:`tight_bounds`), it takes the big-M constant from the
**declared bounds of the variables in the constraint**, propagated through
the expression. Bounds implied by *other* constraints of the model are not
used. So the same implication can receive a loose or a tight constant
depending only on what the declarations say:

.. code-block:: ampl

    var Ship {i in I, j in J} >= 0, <= dem[j];

    # Loose: the only bound MP can derive for the sum is the total demand,
    # although a separate constraint limits it to cap[i]
    subject to Capacity {i in I}: sum {j in J} Ship[i,j] <= cap[i];
    subject to Use {i in I}: Open[i] = 0 ==> sum {j in J} Ship[i,j] <= 0;

    # Tight: name the sum and declare the bound that follows from the data
    var Out {i in I} >= 0, <= cap[i];
    subject to Out_Def {i in I}: Out[i] = sum {j in J} Ship[i,j];
    subject to Use {i in I}: Open[i] = 0 ==> Out[i] <= 0;

In the second form MP linearizes ``Use`` as ``Out[i] <= cap[i] * Open[i]``,
the classical strong form, instead of ``... <= (total demand) * Open[i]``.
In a small facility location instance this reduces the root gap from 32.5%
to 8.7%.

- A constraint on a **single variable** (``Out[i] <= cap[i]``) is a bound in
  disguise: AMPL presolve or MP turns it into one.
  A constraint on an **expression** (a sum, a difference) is not, and does
  not reach the big-M sizing. A limit on an expression needs its own
  variable with a bound.
- Typical candidates: start times declared on their earliest/latest-start
  window rather than on ``[0, horizon]``; flows on their capacity; a net
  quantity such as ``Charge - Discharge`` on what the device allows.
- A variable without a finite bound in a logical constraint stops the solve
  with "Set bounds on variables participating in logical expressions".
  The option *cvt:bigM* sets a default constant; a constant derived from
  the data is always better than a guessed one.

To check what MP generated, export the solver's model
(:ref:`explore-final-model`) and compare the coefficients of the binary
variables with what the data allows. To measure the effect, compare
root bounds (:ref:`root-bound-check`). Whether to keep such implications as
native indicators instead is discussed in :ref:`indicator-vs-bigm`. The
notebooks tagged
`big-m <https://colab.ampl.com/tags/big-m.html>`__ walk through these steps.



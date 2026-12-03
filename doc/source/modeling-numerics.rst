
.. _numerical_accuracy:

Numerical accuracy
------------------------

Mathematical Programming solvers typically work with finite-precision numbers, which
leads to concerns on numerical stability.
While general numerical stability is a well-established topic, below
we highlight some common points.


Tight coefficients
*****************************

Try & keep the model's coefficients
(constraint matrix, objective)
close to :math:`\pm1` by rescaling your data.


.. _tight_bounds:

Importance of tight bounds: "big-M" constraints
**************************************************

Try & keep your variable and constraint bounds tight.

For example, the MP library simplifies relational operators into "indicator" constraints.
Solvers natively supporting indicators, usually handle them in a numerically stable way.
This is about numerical stability, not speed: a big-M row with a tight
constant contributes LP relaxation strength that a native indicator may not,
so an indicator formulation is not automatically faster
(see :ref:`indicator-vs-bigm`).
Otherwise, they have to be linearized by the so-called "big-M" constraints, for example,
an implication

.. code-block:: ampl

      b==0 ==> x<=0;

may be linearized as

.. code-block:: ampl

      x <= upper_bound(x) * b;

with the big-M constant taken as the upper bound on :math:`x`. Moreover,
such a linearizaton can be performed to compute a continuous relaxation
of the MIP model, facilitating faster solving.

Thus, big-M constraints require finite bounds on participating variables.
These are the **declared** bounds, propagated through the expressions;
see :ref:`declared-bounds-bigm` for how to make a bound implied by other
constraints visible to MP.
They should be as tight as possible, ideally between :math:`\pm10^4`.
In any case, for numerical stability these bounds should
not exceed the reciprocal of the integrality tolerance
(:ref:`option <solver-options>` *inttol*). A default
big-M value can be set with the option *cvt:bigM* (use with caution).

MP warns (*BigMLarge*) when it linearizes an indicator constraint, also one
from a logical expression, with a big-M above *cvt:bigM_max* (default
:math:`10^6`; 0 switches the warning off). The solver's feasibility and
integrality tolerances are multiplied by the big-M, so it can accept wrong
points: with :math:`M = 10^7` and an integrality tolerance of
:math:`10^{-5}`, ``b = 0.99999`` relaxes the row by 100. A very large big-M
can also lose the constraint's right-hand side to rounding, which the warning
then shows. The conversion itself is not changed. Remedies are tighter bounds
of the variables involved, or native indicator constraints where the solver
accepts them (*acc:ind...* options).

Bounds are also derived for results of functions: ``exp(x)`` with
``x <= 40`` gets the upper bound :math:`e^{40} \approx 2.4 \cdot 10^{17}`,
``log(x)`` gets bounds from those of ``x``. This lets big-M linearizations
use such results, but large argument bounds give huge big-M values. These
derived bounds of ``exp``, ``a^x`` and ``log`` are widened by the relative
margin *cvt:pre:funcbndtol* (default :math:`10^{-12}`) to absorb rounding; a
negative value restores the previous bounds (``exp(x) >= 0``, none for
``log``).

In some cases, a different formulation can help automatic detection
of bounds. In the below example, the ``==> / else`` operator
cannot easily do this for variables ``DL``:

.. code-block:: ampl

    var DL {l in Lset, s in Sset};
    subject to setDL {l in Lset, s in Sset}:
       L[l,s] > K[l,s] ==> DL[l,s] = L[l,s] else DL[l,s] = 0;

Reformulating this constraint using ``if-then`` enables automatic
bound deduction:

.. code-block:: ampl

    subject to setDL {l in Lset, s in Sset}:
       DL[l,s] = if L[l,s] > K[l,s] then L[l,s];


.. _counting-continuous-changes:

Counting changes of a continuous variable
*******************************************

A variable declared in a finite set, such as ``var A {T} in TAPS``, is still
a continuous variable for the solver, returned only up to its feasibility
tolerance. Two periods at the same value can come back as ``1.025`` and
``1.0249994``, and an exact comparison ``A[t] != A[t-1]`` then counts a change
that did not happen. Compare the move with half a step of the value ladder
instead:

.. code-block:: ampl

    # not this
    subject to Few_Moves: atmost N {t in T: t > 1} (A[t] != A[t-1]);
    # but this: real moves are at least one step, noise is ~1e-6
    subject to Few_Moves: atmost N {t in T: t > 1} (abs(A[t] - A[t-1]) >= step/2);

``!=`` is safe on variables declared ``integer``.


.. _exact-data-in-logic:

Data in logical expressions are used exactly
***********************************************

MP decides comparisons in logical expressions (``==>``, ``if``,
``or``, ``count``, ``numberof``, ...) exactly, from the numbers AMPL
writes to the NL file; no tolerance is applied by default. These are
the numbers AMPL evaluates too, except where AMPL rewrites an
expression (see ``(x + 1)/3`` below). Numbers that look
integral in decimal often are not in binary, so write data near
integers as integers:

.. code-block:: ampl

    param p := 0.3/0.1;          # 2.9999999999999996, not 3
    var x integer >= 0 <= 5;
    var y binary;
    s.t. c: x <= p or y = 1;     # x = 3 needs y = 1
    # use: param p := round(0.3/0.1);

On integer quantities, use only operations whose results are integers:
sums and products with integer coefficients, ``div`` and ``mod``.
Dividing or multiplying an integer expression by a fractional number,
even where the value is mathematically an integer, such as
``(2*x - y)/3`` at ``x = 5, y = -2``, can give a value or a computed
bound 1 ulp away from that integer (3.9999999999999996), and
``floor``, ``ceil``, ``round`` or a comparison then take the wrong
side. ``(2*x - y) div 3`` is exact.

AMPL also moves constants: ``x + 0.13 <= 1.13`` reaches MP as
``x <= 0.9999999999999999``; inside a logical expression this excludes
``x = 1`` for an integer ``x`` (as a plain constraint the solver accepts
``x = 1`` within its tolerance); write ``x <= 1``. Write integer-valued expressions with
integer coefficients: ``x + 1 >= 6`` rather than ``(x + 1)/3 >= 2``, and
``(2*x - y) div 3`` rather than ``floor((2*x - y)/3)``. AMPL writes
``(x + 1)/3`` as ``0.333..*x + 0.333..``, whose value at ``x = 5`` is
1.9999999999999998, so ``(x + 1)/3 >= 2`` can be decided false there.

Options for models where this is not possible. All three are 0 by
default, and then they do nothing: no number of the model is moved,
no computed bound is widened, no comparison is decided within a
tolerance. They are also off with *cvt:pre:all=0* (which does not make
the solver's own tolerances exact).

- *cvt:pre:inteps* (for example ``1e-6``, like AMPL's
  *presolve_inteps*): data within this tolerance of an integer are
  taken as that integer where an integer is required: right-hand sides
  of comparisons of integer expressions (``x <= 0.3/0.1`` allows
  ``x = 3``), compared constants (``x == 3.0000001`` holds at ``x = 3``,
  *numberof*), and bounds of integer variables computed by MP. Note that
  this also moves the negation: with ``1e-6``, ``x < 3.0000001``
  becomes ``x <= 2``.
- *cvt:pre:ulps* (for example ``16``, at most 0.25 in absolute value):
  a margin of a few units in the last place for the bounds MP computes.
  It does not move constants to integers, but an equality's right-hand
  side within the margin of a bound of its expression becomes that
  bound, and computed bounds of integer variables are rounded. ``(x + 1)/3 >= 2`` at
  ``x = 5`` is then left to the solver instead of being decided false,
  ``floor((2*x - y)/3)`` keeps the attainable bound 4, a computed
  integer bound such as ``168000006.99999997`` is taken as
  ``168000007``, and ``0.3*b == 0.1*3`` holds at ``b = 1``. Comparisons
  within the margin then follow the solver's tolerance instead of
  AMPL's exact evaluation.
- *cvt:pre:cmptol* (for example ``1e-6``): a tolerance for deciding
  comparisons from the bounds of their expressions: ``x >= 4`` is not
  decided false at ``x <= 3.9999995``, ``b <==> x >= 4`` at ``x``
  in ``[3.9999995, 3.9999999]`` gives ``b = 1``, and ``x < 4`` there is
  decided false (warning *strict_cmp_tol*).

With the default *cvt:pre:ulpsmax=16* (like AMPL's
*presolve_intepsmax*), MP warns (*ulps_decision*, *ulps_round_bound*)
when a comparison or a bound of ``floor``, ``ceil``, ``round``,
``trunc`` or ``div`` would change with *cvt:pre:ulps* raised to 16; the
results stay exact.

Solvers accept solutions within their feasibility tolerances (usually
``1e-6``); AMPL then may report a logical constraint as violated where
the solver and MP's check (*sol:chk:logtol*) accept it. See
:ref:`solution-check`.


.. _pl-numerical-guidance:

Piecewise-linear functions
*****************************

Piecewise-linear expressions can be modeled in AMPL directly, or arise from
approximations of other functions. Solvers which support PL expressions,
usually handle them algorithmically in a numerically stable way. Otherwise,
if PL expressions are linearized, use tight, justified bounds on their
arguments/results and scale units to keep magnitudes moderate (roughly
:math:`\pm10^4` can be a useful scaling target, not a restriction on valid models).
Do not impose arbitrary bounds that change the feasible set. For
:ref:`approximated nonlinear functions <nonlinear-functions>`, approximation
controls may impose domain limits, by default up to :math:`\pm10^6`;
check that those domains cover the intended model.
For original AMPL PL expressions, MP's route is selected by the recommended
AMPL option ``pl_linearize=0``; AMPL's default ``pl_linearize=1`` linearizes them
before MP. See :ref:`original-pl-expressions` for the route comparison.
The MIP reformulation of a nonconvex PL expression without native SOS2
needs finite bounds on the argument: an unbounded argument is an error,
unless a limit is set with the option *cvt:pl:domain* (use with caution:
the solver's feasibility tolerance is amplified by up to this value,
which can lead to violated PL expressions). With native SOS2 support
in the solver, unbounded sides of the argument are modeled exactly
by ray variables. The stability can be improved
in some cases by decreasing integer tolerance, Gurobi's *intfocus* and
*numfocus* options, switching off presolve in the solver, and other tuning measures.


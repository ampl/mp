
.. _expressions_supported:

Expressions supported
---------------------

The MP solver interface library works with existing AMPL syntaxes, but allows
them to be used in more general ways, or with a greater variety of solvers.

In many cases, an extension results from allowing variables to appear in more
general contexts, such as with conditional, logical, or counting operators.
Other extensions are enabled by providing more powerful transformations,
particularly to linear or quadratic equivalents, and by providing support
for extensions that are native to some solvers. A few extensions are already
handled in the AMPL language translator, and are included here for completeness.

In the syntax summaries below, there are two main kinds of entities,
representing *numerical expressions* and *constraints:*

- **expr**
     represents any expression that evaluates to a number. Unless otherwise indicated,
     it may contain variables. It may be built from familiar arithmetic operators,
     but also from other operators or functions that return numerical values.

- **constr**
     represents a constraint of the model, which may evaluate to true or false
     depending on the values of variables that it contains. It may be built from the
     familiar relational operators `>(=)`, `<(=)`, and `=`, but also from other
     operators such as `or` and `alldiff` that create constraints.

The return value of an operator or function is also one of the above,
as indicated by *expr-valued* or *constr-valued* at the beginning of each syntax summary.
Thus it is possible to build up complex combinations of operators and functions
of various kinds; for example,

.. code-block:: ampl

        x<=0 or (y!=2  ==>
                 x<=-5 else
                       max((x+1)*x*z, y, y-z)<=3 and exp(y)<=12);

AMPL represents these combinations as expression trees,
which are sent to MP-based solver interfaces to be processed as solvers require,
or user desires.

Indexing over sets is a common feature of AMPL expressions.
The examples below use two kinds of indexing expressions,
which are represented in the syntax summaries as follows:

- { indexing }
    This is the regular sort of AMPL indexing expression, as used in defining
    numerous AMPL entities such as parameters, variables, constraints,
    and summations. It is described in the
    `AMPL book <https://ampl.com/resources/the-ampl-book/>`_ beginning with
    `Section 5.5 Indexing expressions <https://ampl.com/BOOK/CHAPTERS/08-sets1.pdf#page=7>`_
    and continuing with `Chapter 6. Compound Sets and Indexing <https://ampl.com/BOOK/CHAPTERS/09-sets2.pdf>`_.
    Followed by an *expr* or *constr*, an indexing expression specifies a list of expressions
    or constraints to which an operator applies; for example,
    ::

        max {n in NODE} weight[t,n] * Use[n]
        forall {p in PROD} Trans[i,j,p] = 0

- ( expr-list )
    This is a parenthesized, comma-separated list of entries that represent numerical values.
    Each entry may have the form *expr* or *{indexing} expr*, or recursively
    *{indexing} ( expr-list )*. For example,
    ::

        max (cost["BRO"],cost["CAU"],cost["BRU"])
        max ({f in FOOD} cost[f], 10.0)
        max ({n in NUTR} (lim_nutr[n], {f in FOOD} amt[n,f]))

As seen in the case of ``max`` above, certain operators can be used with either
the ``{indexing} expr`` or the ``(expr-list)`` form.

Due to the generality of the operators recognized by the MP interface,
it is possible to express constraints that do not define a closed feasible region.
For example,

.. code-block:: ampl

        x > 5
        not (x >= 5 and y >= 15)
        x = 0 ==> z = 0 else z = 1

An optimum is not guaranteed to exist over a non-closed region.
Thus where necessary, the MP interface constructs an approximate closed region by
use of a small tolerance. For example, if x is minimized subject to x > 5, then any
x value greater than 5 is not minimal, and any x value less than or equal to 5 is
not feasible. Thus, to insure that a minimum is well defined, the constraint must
be changed to x >= 5 + eps for some small constant eps. The value of the
eps constant can be adjusted through the :ref:`MP option setting <solver-options>`
``cvt:mip:eps``.

The reformulations performed by MP can be configured, as described
in :ref:`supported-constraints`. Those performed by AMPL itself,
can be configured by `AMPL options <https://dev.ampl.com/ampl/options.html>`_.


.. _conditional-operators:

Conditional operators
***********************************

- if *constr* then *expr1* [else *expr2*]
    *expr-valued:* When *constr* is true, takes the value of *expr1*.
    When *constr* is false, takes the value of *expr2*, or 0 if the ``else`` phrase is omitted.

In the special case where there are no variables in the *constr*, the value of this expression
can be determined as either *expr1* or *expr2* (or 0) before the problem is sent to the solver.
But in general, the value of expression depends upon how the solver assigns values to the
variables in the *constr*, and so AMPL must send the entire expression to the solver interface for processing.

.. code-block:: ampl

       minimize TotalCost:
          sum {j in JOBS, k in MACHINES}
             if MachineForJob[j] = k then cost[j,k];

.. code-block:: ampl

       subject to Balance {p in PROD, t in TIME}:
          Make[p,t] + (if t = 0 then inv0[p] else Inv[p,t-1])
             = Sell[p,t] + Inv[p,t];

- *constr1* ==> *constr2* [else *constr3*]
    *constr-valued:* Satistifed when *constr1* is true and *constr2* is true,
    or when *constr1* is false [and also *constr3* is true, if present].
- *constr2* <== *constr1*
    *constr-valued:* Satistifed when *constr1* is true and *constr2* is true,
    or when *constr1* is false.
- *constr1* <==> *constr2*
    *constr-valued:* Satisfied if *constr1* and *constr2* are both true or both false.

The conditional expression *constr1* ==> *constr2* can be thought of as saying that
*constr1* implies *constr2*, or equivalently that if *constr1* then *constr2*. In the
special case where *constr1* is of the form *binary-var* = 0 or *binary-var* = 1, these
are "indicator" constraints that can be handled natively by some solvers. Otherwise,
they are transformed to simpler constraints that use relational operators. The other
cases are treated similarly.

AMPL transmits *binary-var* = 1 ==> *constr2* to the solver as the disjunction
*binary-var* != 1 or *constr2*. MP recovers the indicator form: a disjunction
*literal* or *constr2*, where *constr2* is a comparison (or a conjunction of
comparisons) not used elsewhere, is converted into indicator(s) on the binary
variable, saving an auxiliary binary variable and a constraint per implication,
with the same LP relaxation. This applies when the solver does not accept
such comparisons natively, including MP2NL with full linearization (e.g.,
*config=knitro*). See option *cvt:pre:disj2ind*. Its further bits treat
a disjunct which is a conjunction of comparisons
(as in *(x <= 1 and y >= 2) or (x >= 5 and y <= 0) or z >= 3*)
with one binary variable per disjunct, as the standard big-M
formulation of a disjunction does, and distribute a static disjunction
over a conjunction of binary conditions. Whether an implication solves faster
as an indicator or as a big-M row depends on the model; see
:ref:`indicator-vs-bigm`.

For a variable declared as *var x in {0} union interval[L, U]*, AMPL adds
a binary variable *b* with *x >= L*b* and *x <= U*b*. A comparison of *x*
with a threshold in *[0, L]*, such as *x >= L/2* or *x = 0*, is then decided
by *b*, and MP uses *b* instead of a new binary variable
(option *cvt:pre:domsync*). The same holds for a variable restricted by
a disjunction such as *x = 0 or x >= L*: comparisons of *x* with
thresholds between *0* and *L* reuse the comparison *x >= L*.

.. code-block:: ampl

    subject to Multi_Min_Ship {i in ORIG, j in DEST}:
       sum {p in PROD} Trans[i,j,p] > 0 ==>
          minload <= sum {p in PROD} Trans[i,j,p] <= limit[i,j];

.. code-block:: ampl

    subject to Least_Use {j in SCHEDS}:
       Use[j] = 1 ==> Work[j] >= least_assign else Work[j] = 0;


Logical operators
***********************************

- *constr1* or *constr2*
    *constr-valued:* Satisfied when *constr1* is true or *constr2* is true.
- *constr1* and *constr2*
    *constr-valued:* Satisfied when *constr1* is true and *constr2* is true.
- not *constr*
    *constr-valued:* Satisfied when *constr* is false.

Solvers with native AND and OR constraints (Gurobi, Xpress, SCIP
and CP-SAT; see :ref:`native constructs by driver <full-cons-list>`) receive them directly. For other solvers, they are
transformed to simpler constraints that use relational operators.
Whether a solver accepts a construct natively is shown by the corresponding
:ref:`acceptance option <acceptance-options>` in its option list
(``<solver> -=``).

.. code-block:: ampl

    subj to NoPersonIsolated
             {l in TYPES['loc'], r in TYPES['rank'], j in 1..numberGrps}:
       sum {i in LOCRANK[l,r]} Assign[i,j] = 0 or
       sum {i in LOCRANK[l,r]} Assign[i,j] +
          sum {a in ADJACENT[r]} sum {i in LOCRANK[l,a]} Assign[i,j] >= 2;

.. code-block:: ampl

    subj to No_Conflict {i1 in JOBS, i2 in JOBS: ord(i1) < ord(i2)}:
       Start[i2] >= Start[i1] + t_offset[i1,i2]  or
       Start[i1] >= Start[i2] + t_offset[i2,i1];

.. code-block:: ampl

    subject to Least_Use {j in SCHEDS}:
       Work[j] = 0 or least_assign <= Work[j] <= max {i in SHIFT_LIST[j]} required[i];

.. code-block:: ampl

    subj to EntRem {t in 1..numTanks}:
       Entry[t] + minTime[t] <= Removal[t] and
       Entry[t] + maxTime[t] >= Removal[t];

- exists {indexing} *constr*
    *constr-valued:* Satisfied when at least one of the *constr* operands is true.
- forall {indexing} *constr*
    *constr-valued:* Satisfied when all of the *constr* operands are true.

The ``exists`` and ``forall`` operators are the iterated forms of ``or`` and ``and``, respectively.

.. code-block:: ampl

    minimize Total_Cost:
       sum {p in PRODUCTS, (i,j) in ARCS} var_cost[p,i,j] * Flow[p,i,j] +
       sum {(i,j) in ARCS} if exists {p in PRODUCTS} Flow[p,i,j] > 0 then fix_cost[i,j];

.. code-block:: ampl

    subject to Multi {i in ORIG, j in DEST}:
       forall {p in PROD} Trans[i,j,p] = 0  or
       minload <= sum {p in PROD} Trans[i,j,p] <= limit[i,j];

.. code-block:: ampl

    subj to HostNever {j in BOATS}:
       isH[j] = 1 ==> forall {t in TIMES} H[j,t] = j;


.. _piecewise_linear_modeling:

Piecewise-linear expressions
***********************************

- abs (*expr*)
    *expr-valued:* Equals *expr* when ≥ 0, or *-expr* when < 0.
- min {indexing} *expr*
    *expr-valued:* Equals the smallest value among the *expr* operands.
- min ( expr-list )
    *expr-valued:* Equals the smallest value among all of the operands in the *expr-list*.
- max {indexing} *expr*
    *expr-valued:* Equals the largest value among the *expr* operands.
- max ( expr-list )
    *expr-valued:* Equals the largest value among all of the operands in the *expr-list*.
- << *breakpoint-list*; *slope-list* >> var
    *expr-valued:* Computes a piecewise-linear function of a single variable; see
    `Chapter 17. Piecewise-Linear Programs <https://ampl.com/BOOK/CHAPTERS/20-piecewise.pdf>`_ in
    the `AMPL book <https://ampl.com/resources/the-ampl-book/>`_ for a complete description of the
    forms that AMPL recognizes.

ABS, MIN, MAX
^^^^^^^^^^^^^^^^^^^

Solvers with native support receive abs, min and max directly (abs:
Gurobi, Xpress, COPT, SCIP and CP-SAT; min and max: Gurobi, Xpress and CP-SAT;
see :ref:`native constructs by driver <full-cons-list>`).
For other solvers, they are transformed to simpler constraints
that use relational operators, and in particular are linearized where all of the operands are linear.

.. code-block:: ampl

    maximize Total_Profit:
       sum {p in PROD, t in 1..T} revenue[p,t]*Sell[p,t] -
       sum {t in 1..T} time_penalty[t] * abs(Use[t] - avail_min[t]);

.. code-block:: ampl

    minimize Max_Cost:
       max {i in PEOPLE} sum {j in PROJECTS} cost[i,j] * Assign[i,j];

.. code-block:: ampl

    maximize WeightSum:
       sum {t in TRAJ} max {n in NODE} weight[t,n] * Use[n];

.. _original-pl-expressions:

General piecewise-linear expressions
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A piecewise-linear expression
<< *breakpoint-list*; *slope-list* >> *var*
is defined by a list of ``n`` *breakpoints* and ``n+1``
*slopes*. The *var* must be a reference to a single variable.

We recommend the `AMPL option <https://dev.ampl.com/ampl/reference/options.html>`_
``option pl_linearize 0;`` for MP solvers. This passes original ``<<...>>``
expressions to MP instead of using AMPL's currently default linearization.
The processing route depends on both that option and the solver's capabilities:

.. list-table:: Original AMPL PL expressions
   :header-rows: 1
   :widths: 26 38 36

   * - Input/control
     - Treatment
     - Bounds and numerical guidance
   * - AMPL ``pl_linearize=1`` (current default)
     - AMPL sends its linearized formulation, adding binaries where necessary.
     - This bypasses MP's original-PL-expression reformulation path.
   * - AMPL ``pl_linearize=0``; native PL accepted
     - MP passes the PL expression to the solver's native handler.
     - Check the driver's ``acc:pl`` setting and solver capabilities.
   * - AMPL ``pl_linearize=0``; MP reformulates using native SOS2
     - MP uses SOS2; unbounded argument sides are represented by rays.
     - No artificial argument truncation is needed by default.
   * - AMPL ``pl_linearize=0``; no native SOS2
     - MP forms a MIP reformulation of a nonconvex PL expression.
     - Finite argument bounds are required; ``cvt:pl:domain`` explicitly permits
       domain restriction with a warning. Use cautiously.

These routes concern original AMPL PL expressions. MP's approximations of other
nonlinear functions are separate; see :ref:`nonlinear-pl-approx`. Do not confuse
``cvt:pl:domain`` with the approximation-domain option ``cvt:plapprox:domain``.

Use justified argument/result bounds and suitable units/scaling rather than
restricting feasible values merely to fit a numerical range. See
:ref:`Numerical accuracy -- Piecewise-linear functions <pl-numerical-guidance>`
for finite-bound requirements, truncation risk and tolerances.

A convex piecewise-linear cost charged only while a unit is on (a
semicontinuous variable) has a stronger linear formulation, the
:ref:`perspective <perspective>`.


.. code-block:: ampl

    maximize Total_Profit:
       sum {p in PROD, t in 1..T} (revenue[p,t]*Sell[p,t] -
          prodcost[p]*Make[p,t] - <<0; -backcost[p],invcost[p]>> Inv[p,t]) -
       sum {t in 1..T} <<avail_min[t]; 0,time_penalty[t]>> Use[t] -
       sum {p in PROD, t in 1..T}
          <<commit[p,t]; -100000,0>> (Sell[p,t],commit[p,t]);

.. code-block:: ampl

    minimize Total_Cost:
       sum {i in ORIG, j in DEST}
          <<{p in 1..npiece[i,j]-1} limit[i,j,p];
            {p in 1..npiece[i,j]} rate[i,j,p]>> Trans[i,j];


Counting operators
***********************************

- count {indexing} *constr*
    *expr-valued:* The number of members of the indexing set such that the *constr* is satisfied.

AMPL’s ``count`` operator examines an indexed collection of constraints, and returns the number of those constraints that are satisfied. The AMPL translator instantiates the specified constraint for each member of the indexing set, and communicates all of the instantiated constraints to the solver interface; then the solver interface transforms the counting operation to a form that the solver can accept.
Constraint programming solvers (CP-SAT) receive ``count`` and ``numberof`` natively
(see :ref:`native constructs by driver <full-cons-list>`).

.. code-block:: ampl

    subject to Min_Serve {i in ORIG}:
        count {j in DEST} (Ship[i,j] >= minload) >= minserve;

- atleast k {indexing} *constr*
    *constr-valued:* Satisfied when the *constr* is satisfied for at least ``k`` members of the indexing set.
- atmost k {indexing} *constr*
    *constr-valued:* Satisfied when the *constr* is satisfied for at most ``k`` members of the indexing set.
- exactly k {indexing} *constr*
    *constr-valued:* Satisfied when the *constr* is satisfied for exactly ``k`` members of the indexing set.

``k`` must be a constant arithmetic expression that evaluates to a nonnegative integer.
These operators provide easier-to-read alternatives for special cases of constraints that rely on ``count``.
Compare for example the ``Min_Serve`` constraint below to the one given previously using ``count``.

.. code-block:: ampl

    subject to Min_Serve {i in ORIG}:
        atleast minserve {j in DEST} (Ship[i,j] >= minload);

.. code-block:: ampl

    subj to CapacityOfMachine {k in MACHINES}:
        atmost cap[k] {j in JOBS} (MachineForJob[j] = k);

- numberof *expr* in ( *expr-list* )
    *expr-valued:* The number of items in the *expr-list* having the same value as *expr*.

This operator can provide an easier-to-read alternative for a special case of count.
Compare for example the ``CapacityOfMachine`` constraint below to the one given previously
using ``atmost``.

.. code-block:: ampl

    subj to CapacityOfMachine {k in MACHINES}:
        numberof k in ({j in JOBS} MachineForJob[j]) <= cap[k];

.. code-block:: ampl

    subj to MinInGrpDefn {j in 1..numberGrps}:
       MinInGrp <= numberof j in ({i in PEOPLE} Assign[i]);


Relational and comparison operators
***********************************

- expr1 > expr2, expr1 >= expr2
    *constr-valued:* Satisfied when *expr1* is strictly greater (or equal) than *expr2*.
- expr1 < expr2, expr1 <= expr2
    *constr-valued:* Satisfied when *expr1* is strictly less (or equal) than *expr2*.
- expr1 == expr2, expr1 != expr2
    *constr-valued:* Satisfied when *expr1* does (not) equal *expr2*.

Where possible, the MP interface transforms strict operations to ones involving ``>=`` and ``<=``,
so that optimization solvers can handle them. For example, this can be done when *expr1* and
*expr2* are integer-valued, or when an expression like ``if Flow[i,j] > 0 then fixed[i,j]``
expresses a fixed cost in an objective to be minimized. Where this is not possible, a small
gap is introduced, as described below. Relational operators
require careful modeling in regard to :ref:`numerical_accuracy`.

For a strict comparison of a continuous expression in a logical constraint
(``<``, ``>``, ``!=``, and the negation of ``<=``, ``>=``: with
``b = 1 <==> x <= 5``, ``b = 0`` means ``x > 5``), the strict side excludes
a gap of width *cvt:mip:eps* (default :math:`10^{-4}`): ``x < 5`` becomes
``x <= 5 - 1e-4``. Where a bound of the expression lies closer than this gap,
the strict side becomes that bound: ``x < 5e-5`` with ``x >= 0`` becomes
``x <= 0``. If the gap is not smaller than the whole range of the expression,
the warning *strict_cmp_eps* suggests a smaller *cvt:mip:eps* or rescaling
the expression. Keep *cvt:mip:eps* at least as large as the solver's
feasibility tolerance, otherwise the solver can accept both sides.
For integer-valued expressions, the next integer is used instead
(``x < 3`` is ``x <= 2``).


.. code-block:: ampl

    minimize TotalCost:
       sum {p in PRODUCTS, (i,j) in ARCS} var_cost[p,i,j] * Flow[p,i,j] +
       sum {(i,j) in ARCS}
          if sum {p in PRODUCTS} Flow[p,i,j] > 0 then fix_cost[i,j];

.. code-block:: ampl

    subject to Different_Colors {(c1,c2) in Neighbors}:
       Color[c1] != Color[c2];

- alldiff {indexing} *expr*
    *constr-valued:* Satisfied when *expr* takes a different value for every member of the indexing set.

- alldiff ( expr-list )
    *constr-valued:* Satisfied when all of the items in the *expr-list* take different values.

This operator provides a much more concise alternative to specifying ``!=`` between all pairs
in a specified collection of expressions. Constraint programming solvers (CP-SAT) receive it
natively; for other solvers, the interface transforms it to a representation in terms of simpler
constraints.

.. code-block:: ampl

    subject to OnePersonPerPosition:
       alldiff {i in 1..nPeople} Pos[i];

.. code-block:: ampl

    subject to Regions {I in 1..9 by 3, J in 1..9 by 3}:
       alldiff {i in I..I+2, j in J..J+2} X[i,j];


.. _complementarity:

Complementarity operator
***********************************

- *constr1* complements *constr2*
    *constr-valued:* Satisfied when both *constr1* and *constr2* are satisfied,
    and at least one of them holds with equality. Each of *constr1* and *constr2*
    must have the form *expr1 <= expr2* or *expr1 >= expr2* (and the trivial special case *expr1 = expr2* is also recognized).
- *expr* complements *constr*,  *constr* complements *expr*
     *constr-valued:* Satisfied when *constr* is satisfied, and when also
     if *expr* is positive then *constr* holds with equality at its lower bound,
     or if *expr* is negative then *constr* holds with equality at its upper bound.
     The *constr*  must have the form *lb <= expr <= ub* or *ub >= expr >= lb*
     where *lb* and *ub* are lower and upper bound expressions not involving variables.

The ``complements`` operator provides a convenient, streamlined way of expressing
a common kind of relationship between two single-inequality constraints, or between an expression and a double-inequality constraint. This relationship appears in the complementary slackness conditions necessary for optimality of certain optimization problems, and in equilibrium conditions for games and for various physical systems. See `Chapter 19. Complementarity Problems <https://ampl.com/BOOK/CHAPTERS/22-complement.pdf>`_ in the `AMPL book <https://ampl.com/resources/the-ampl-book/>`_ for a detailed presentation.

Certain nonlinear solvers, notably Knitro, handle complementarity constraints natively.
For MP-based solvers, the interface converts uses of ``complements`` to equivalent
constraints using logical operators or certain nonlinear functions,
see :ref:`solver options <ampl-solver-options>`
``cvt:compl``, ``cvt:compl:eps``; the available reformulations are listed in
:ref:`mp2nl-complementarity`.

.. code-block:: ampl

    subject to Pri_Compl {i in PROD}:
       Price[i] >= 0 complements
          sum {j in ACT} io[i,j] * Level[j] >= demzero[i] - demrate[i] * Price[i];

.. code-block:: ampl

    subject to Lev_Compl {j in ACT}:
       level_min[j] <= Level[j] <= level_max[j] complements
          cost[j] - sum {i in PROD} Price[i] * io[i,j];



.. _set-membership:

Set membership operator
**********************************

- var *var-name* in *set-expr* ;
    Defines a variable that must be a member of a specified AMPL set,
    as given by the expression *set-expr*. All members of the set must be numbers.

This is the simplest use of ``in`` to restrict the domain of a set; more
generally, the *in set-expr* phrase may appear in any ``var`` definition
that does not contain an *=* phrase.

.. admonition:: Work in Progress
   :class: warning

   The set membership feature is currently under rework. Until further notice,
   it is recommended to use disjunctive constraints instead,
   especially when the involved variables participate in logical
   expressions. Example:
   
   .. code-block:: ampl

       var grade in
           0..2 union {5}
           union interval[8.1,9]
           union interval[10,13.7];
       #
       # replace by
       #
       var grade >=0 <=13.7;
       s.t. GradeDomain:
           grade <= 0 || grade == 1 || grade == 2
               || grade == 5 || 8.1 <= grade <= 9
               || grade >= 10;

   Which of the two forms solves faster depends on the model and the solver;
   on two models with the same structure they won in opposite directions.
   Where performance matters, try both (:ref:`modeling-formulations`).


Before sending a problem to the solver interface, AMPL converts variable
definitions of this kind to alternative definitions that do not use the
``in`` operator. This may involve the definition of auxiliary binary
variables and additional constraints. In the usual case where *set-expr*
is a finite set, AMPL also defines suffixes ``.sos`` and ``.sosref`` which
can be used by the solver interface to recognize variables and constraints
that have been created to implement an ``in`` operator, and to support
solvers that handle arbitrary variable domains by means of
"special ordered sets of type 1". It is also possible to specify sets
that contain continuous intervals -- and hence are infinite -- by using
the AMPL expression *interval[expr1,expr2]*.

.. code-block:: ampl

    var Buy {f in FOODS} in {0,10,30,45,55};

.. code-block:: ampl

    var Ship {(i,j) in ARCS}
       in {0} union interval[min_ship,capacity[i,j]];



Quadratic and power operators
**********************************

- *expr1* * *expr2*
    *expr-valued:* Multiplication of *expr1* and *expr2*.
- *expr1* / *expr2*
    *expr-valued:* Division of *expr1* by *expr2*.
- *expr1* ^ *expr2*
    *expr-valued:* *expr1* raised to the *expr2* power.
    For *expr2* constant positive integer, the operator
    is passed to the solver natively if supported, otherwise
    decomposed into quadratic constraints if the solver supports them
    and none of ``acc:quadle``, ``acc:quadeq``, ``acc:quadge`` is 0,
    otherwise expanded exactly into products for a bounded integer
    *expr1* (``cvt:mip:intprodbits``),
    otherwise approximated by a piecewise-linear function.
    See :ref:`nonlinear-functions` for details.

For quadratic expressions of the form *linear \* linear* and *linear^2*, the operands
are multiplied out so that coefficients of individual quadratic terms can be extracted.
For example, :math:`(x-2)(y+3)` is multiplied out as :math:`xy-2y+3x-6`.
If the solver natively handles quadratic terms, then the quadratic coefficients are
passed to the solver, which decides whether and how to handle them. Otherwise, quadratic
terms are linearized where possible, or approximated:

- a product with a binary variable is linearized exactly;
- a product with an integer variable of finite bounds (the other factor being
  bounded too) is reformulated exactly by binary expansion of the integer factor
  with the smaller range: :math:`y = l_y + \sum_j 2^j b_j`, so that
  :math:`xy = l_y x + \sum_j 2^j (b_j x)` (Gupte, Ahmed, Cheon, Dey, 2013).
  Option ``cvt:mip:intprodbits`` limits the number of binary variables
  (default 30; 0 restores the approximation below);
  integer powers :math:`x^k` are built from such products;
- other products :math:`xy` are approximated as
  :math:`((x+y)^2 - (x-y)^2)/4` with piecewise-linear squares,
  see :ref:`product-linearization`.

Equal products share their reformulation. Constraint programming solvers
(CP-SAT) receive products and integer powers natively (``acc:mul``, ``acc:powc``;
see :ref:`native constructs by driver <full-cons-list>`).

Piecewise linearization allows handling of nonconvex QP and nonlinear models
by convex MIP solvers.
For convex MIQP solvers,
to apply linearization of quadratic expressions (it is the default for linear solvers only),
use options ``cvt:quadobj=0``, ``cvt:quadcon=0``.

Other expressions involving these operators are converted, where needed and possible, to simpler
quadratic expressions and equality constraints through the use of auxiliary variables;
then the resulting quadratic expressions and equality constraints are handled in ways
previously described. For example:

- ``(x-1)^3``, unless natively supported, is converted to ``(x-1) * y`` with
  the added constraint ``y = (x-1)^2``.
- ``x * max {j in 1..n} y[j]`` is converted to ``x * z`` with the added constraint
  ``z = max {j in 1..n} y[j]``.
- ``x / sum {j in 1..n} y[j]`` is converted to ``z`` with the added constraints
  ``z * t = x``, ``t = sum {j in 1..n} y[j]``, and ``t != 0``.

.. code-block:: ampl

    subj to Eq {i in J} :
       x[i+neq] / (b[i+neq] * sum {j in J} x[j+neq] / b[j+neq]) =
          c[i] * x[i] / (40 * b[i] * sum {j in J} x[j] / b[j]);


.. _product-linearization:

Linearized products and squares
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Products and squares are linearized when the solver does not accept
quadratic terms (for example HiGHS for constraints), or when this is
requested by ``cvt:quadcon=0``, ``cvt:quadobj=0`` or an ``acc:quad...=0``
option. The result is an approximation, so constraints and objective
values of the solution satisfy the original model only within the
accuracy of the piecewise-linear squares (see :ref:`nonlinear-pl-approx`);
the :ref:`solution check <solution-check>` reports larger deviations.

- A product :math:`xy` of variables becomes a new variable when the model
  is read, defined by two squares of its own,
  :math:`((x+y)^2 - (x-y)^2)/4`. Each square is approximated only
  from the side that the direction of the product's term needs.
- A square used in several places, such as a user's ``x^2`` that is also a
  factor of a product, is approximated once for all of its uses (both
  sides where needed), so that every constraint involving it holds within
  the approximation accuracy.
- Options restoring the previous forms: ``cvt:mip:prodsq=0`` uses
  :math:`((x+y)^2 - x^2 - y^2)/2`, which shares :math:`x^2` and
  :math:`y^2` between products and gives a smaller model when many
  products have the same factors; ``cvt:mip:mulflat=0`` linearizes
  products only when a quadratic constraint is converted;
  ``cvt:fullsweep=0`` selects the previous order of conversions.
  ``cvt:chk:latectx=1`` warns when an item converted for one direction
  was later needed for another one (a diagnostic of these options).


Rounding and integer division
**************************************

- floor( *expr* ), ceil( *expr* )
- round( *expr* [, *n* ] ), trunc( *expr* [, *n* ] )
    *expr-valued:* rounding to an integer, or to *n* decimal places
    (*n* a constant integer). ``round`` rounds ties to even, as AMPL does
    (``round(2.5) = 2``).
- *expr1* div *expr2*, *expr1* mod *expr2*
    *expr-valued:* truncated quotient ``trunc(expr1/expr2)`` and
    remainder ``expr1 - expr2 * (expr1 div expr2)``, which has the sign
    of *expr1*; also for real numbers (``7.5 mod 2 = 1.5``).

For an integer argument, ``floor``, ``ceil``, ``round`` and ``trunc``
return the argument itself. Otherwise, with an integer variable :math:`r`
and the tolerance :math:`\epsilon` of option ``cvt:mip:eps``:

- :math:`r = \lfloor x \rfloor`: :math:`r \le x \le r + 1 - \epsilon`;
  :math:`r = \lceil x \rceil` symmetrically;
- :math:`r = \mathrm{round}(x)`: :math:`r = 2m + p` with integer :math:`m`
  and binary :math:`p`, :math:`|x - r| \le 1/2 - \epsilon p`, so that a tie
  rounds to the even neighbor;
- ``trunc`` uses ``floor`` for nonnegative and ``ceil`` for nonpositive
  arguments;
- :math:`q = x \mathop{\rm div} y`: with the remainder
  :math:`\rho = x - yq`, :math:`|\rho| \le |y| - \epsilon` (1 for integer
  :math:`\rho`), :math:`\rho` has the sign of :math:`x`, and :math:`y \ne 0`,
  as in MiniZinc's linearization library. For a variable divisor, :math:`yq`
  is a product, reformulated exactly for bounded integer :math:`q`
  (see above); ``mod`` reuses the quotient.

Decimal values such as 0.15 are not exact in binary floating point, so ties
of ``round(x, n)`` with *n* > 0 can be resolved differently from AMPL's own
evaluation. AMPL's ``trunc(x, n)`` with negative *n* can differ from
the mathematical truncation that MP applies.

CP-SAT receives ``div`` and ``mod`` natively (``acc:intdiv``, ``acc:mod``;
see :ref:`native constructs by driver <full-cons-list>`).


Conic optimization
**************************************

Some solvers can handle conic constraints with tailored algorithms:
Mosek, Gurobi, COPT, SCIP, CPLEX, Xpress.
Note that general non-linear solvers accept them too,
but might not provide any specialized methods.
See `conic examples <https://colab.ampl.com/tags/conic.html>`__
at Google Colab.

.. _socp:

Second-order cone programming (SOCP)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

SOCP constraints (quadratic cones) are recognized by major commercial MIP solvers
from their algebraic representations. For some representations and solvers,
MP library provides additional conversion into solver-specific conic forms. Examples:

- Standard SOC:

  .. code-block:: ampl

     x[0] >= sqrt(x[1]^2 + ... + x[n]^2);
     -5*x[0]^2 <= -x[1]^2 - ... - x[n]^2,     where x[0] >= 0;
     0.04 >= abs(x[1]);


- Rotated SOC  (where x[0], x[1] >= 0):

  .. code-block:: ampl

     3*sqrt(5*x[0]*x[1]) >= 15*sqrt(10*x[2]^2 + ... + 80*x[n]^2);
     2*x[0]*x[1] >= x[2]^2 + ... + x[n]^2;


*Note:* Mosek cannot mix SOCP and general quadratic constraints,
complaining::

  MOSEK 10.0.43:  Error type 3, MSK_RES_ERR_MIXED_CONIC_AND_NL(1501):
    The problem contains both conic and nonlinear constraints.


In this case, change the model to use standard SOCP forms,
or consider playing with
the :ref:`options <solver-options>` ``cvt:socp`` and ``cvt:socp2qp``.


.. _redundant-convex-constraints:

Redundant convex constraints on lifted variables
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

MP recognizes a cone from its algebraic form, so the variables of the cone
must appear by name. Inline them and the structure is gone. This also
enables a useful technique: when the model's own definitions imply a convex
inequality, add it. It removes no feasible point, and can give a global
solver the convex bound it otherwise lacks. The classical example is the
lifted form of AC power flow (Jabr 2006):

.. code-block:: ampl

    var Wii {i in BUS} >= vmin[i]^2, <= vmax[i]^2;
    var Wc {(i,j) in LINE} >= wc_lo[i,j], <= wc_hi[i,j];
    var Ws {(i,j) in LINE} >= -ws_hi[i,j], <= ws_hi[i,j];
    subject to Wii_Def {i in BUS}: Wii[i] = V[i]^2;
    subject to Wc_Def {(i,j) in LINE}: Wc[i,j] = V[i]*V[j]*cos(Th[i]-Th[j]);
    subject to Ws_Def {(i,j) in LINE}: Ws[i,j] = V[i]*V[j]*sin(Th[i]-Th[j]);
    # an identity of the definitions, and a rotated second-order cone:
    subject to SOC {(i,j) in LINE}: Wc[i,j]^2 + Ws[i,j]^2 <= Wii[i]*Wii[j];

On an AC optimal power flow test with discrete transformer taps, this one
row took the medium instance from "not proven optimal in 60 seconds" to a
proof in under a second. The lifted variables must be variables with
declared bounds (not defined variables, which would be substituted back), and
the bounds should be tight. On meshed networks the cone is a cut, not an
exact relaxation (Kocuk, Dey & Sun 2016). To check that the solver received
the row as a cone, export its model (:ref:`explore-final-model`); for when to
keep a quantity as a named variable at all, see :ref:`substitute-or-name`.

*References:* R.A. Jabr (2006). Radial distribution load flow using conic
programming. *IEEE Trans. Power Syst.* 21(3). B. Kocuk, S.S. Dey, X.A. Sun
(2016). Inexactness of SDP relaxation and valid inequalities for optimal
power flow. *IEEE Trans. Power Syst.* 31(1).


Exponential cones
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

MOSEK and COPT natively handle exponential conic constraints (see :ref:`native constructs by driver <full-cons-list>`).
They are recognized by MP and passed to the solver via its API.
Example:

.. code-block:: ampl

   var q1;
   var q2 >= 0;
   var w >= 0;

   # conic constraints
   s.t. T1: 1 + b*w >= exp( q1 );
   s.t. T2: -1 + w +10*q2   <= -5 * q2 * exp( q1 / (q2*5) );

*Note:* Mosek cannot mix conic and general quadratic constraints.
Use :ref:`option <solver-options>` ``cvt:expcones=0`` to handle exponential conic
constraints in other ways, even if
the solver has native exponential conic API. For Mosek, they would be approximated
by :ref:`piecewise_linear_modeling`.

Exploring the solver's model
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

To explore the model received by the solver,
e.g., to see which constraints are received as conic vs quadratic,
see :ref:`explore-final-model`.


.. _nonlinear-functions:

General nonlinear functions
**********************************

How nonlinear functions reach the solver depends on its class; each solver's
page on AMPL Development lists what it receives natively:

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Solvers
     - Handling
   * - `Gurobi <https://dev.ampl.com/solvers/gurobi/index.html#features>`__, `Xpress <https://dev.ampl.com/solvers/xpress/index.html#features>`__, `SCIP <https://dev.ampl.com/solvers/scip/index.html#features>`__;
       `COPT <https://dev.ampl.com/solvers/copt/index.html#features>`__ with ``acc:_expr=1``
     - Passed natively as expression trees (:ref:`flat-vs-expressions`).
       Gurobi and SCIP solve globally, Xpress too if its license allows
       (otherwise, or with ``alg:nlpsolver=1``, locally); COPT solves locally.
   * - `Linear-quadratic solvers <https://dev.ampl.com/solvers/index.html#linear-and-mixed-integer-solvers>`__
       (CPLEX, HiGHS, MOSEK, CBC, GCG, cuOpt; COPT by default)
     - Approximated piecewise-linearly (:ref:`nonlinear-pl-approx`), so the
       solver optimizes the approximation.
   * - `NL solvers <https://dev.ampl.com/solvers/index.html#nonlinear-solvers>`__ through :ref:`MP2NL <mp2nl>`
       (e.g. `Knitro <https://dev.ampl.com/solvers/knitro/index.html#features>`__, `Ipopt <https://dev.ampl.com/solvers/ipopt/index.html#features>`__, `BARON <https://dev.ampl.com/solvers/baron/index.html#features>`__)
     - Passed in the NL file, after MP's reformulation of the other constructs.

For example, the Chichinadze test function has many local minima:

.. code-block:: ampl

    param pi := 4*atan(1);
    var x {1..2} >= -30, <= 30;
    minimize Chichinadze:
       x[1]^2 - 12*x[1] + 11 + 10*cos(pi*x[1]/2) +
          8*sin(pi*5*x[1]) - exp(-(x[2]-.5)^2/2)/sqrt(5);

.. tab-set::

   .. tab-item:: Python

      .. code-block:: python

         ampl.solve(solver="scip")            # or gurobi, xpress: global solvers
         print(ampl.obj["Chichinadze"].value(), ampl.var["x"].to_list())

   .. tab-item:: AMPL

      .. code-block:: ampl

         ampl: option solver scip;            # or gurobi, xpress: global solvers
         ampl: solve;
         SCIP 10.0.2: optimal solution; objective -43.31586211

Gurobi, Xpress and SCIP all prove the global minimum :math:`-43.3159` at
:math:`x \approx (5.9013, 0.5)`. A local solver can stop at one of the local
minima, and a linear-quadratic solver works with the piecewise-linear
approximation, whose accuracy depends on the bounds and on
``cvt:plapprox:reltol``.

For an interactive example of global optimization, see the Christmas tree
decorations app in our `Streamlit gallery <https://ampl.com/streamlit>`_.

Supported functions
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- log (*expr*), log10 (*expr*)
    *expr-valued:* The natural and base-10 logarithms of *expr*.
- exp (*expr*)
    *expr-valued:* The base of the natural logarithm (e) raised to the power *expr*.
- sin (*expr*), cos (*expr*), tan (*expr*), asin (*expr*), acos (*expr*), atan (*expr*)
    *expr-valued:* The sine, cosine, tangent of *expr* and the corresponding inverse functions.
- sinh (*expr*), cosh (*expr*), tanh (*expr*), asinh (*expr*), acosh (*expr*), atanh (*expr*)
    *expr-valued:* The hyperbolic sine, cosine, tangent of *expr* and the corresponding
    inverse functions.
- *expr1* ^ *expr2*
    *expr-valued:* *expr1* raised to the *expr2* power.
    For *expr1* and *expr2* both variable, the operator is passed
    to the solver natively if supported, otherwise
    reformulated as `exp(expr2 * log(expr1))`.
    For *expr1* constant positive, the operator is passed to the solver
    natively if supported, otherwise :ref:`nonlinear-pl-approx` is applied.
    For *expr2* constant positive integer, the operator
    is passed to the solver natively if supported, otherwise
    decomposed into quadratic constraints if the solver supports them
    and none of ``acc:quadle``, ``acc:quadeq``, ``acc:quadge`` is 0,
    otherwise expanded exactly into products for a bounded integer
    *expr1* (``cvt:mip:intprodbits``),
    otherwise approximated by a piecewise-linear function.
    To avoid using native handling
    of the ^ operator, set options ``acc:pow=0``, ``acc:expa=0``,
    or ``acc:powconstexp=0``,
    respectively.


Functions recognized from the model
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The following functions are recognized from the user input, for solvers that
accept them natively (Gurobi; see :ref:`native constructs by driver <full-cons-list>`); other solvers receive the original
expression:


Signpow function
~~~~~~~~~~~~~~~~~~~~~

- :math:`signpow(x, p) := sign(x) |x|^p, \quad p>1`.

The following forms are recognized:

.. code-block:: ampl

   abs(x+x*y+7)^0.5*(x+x*y+7)     # gives signpow(x+x*y+7, 1.5)
   sqrt(z^2)^2.3*z                # signpow(z, 3.3)
                                  # With a single-variable argument only

Set ``cvt:pre:signpow=0`` to skip recognition of :math:`signpow`.

When using `abs`, note that if `x+x*y+7` has deduced bounds of equal sign,
`abs` is eliminated and the result is `([-] (x+x*y+7))^0.5 * (x+x*x+7)`.
Using `sqrt` is better in this regard - it is always converted,
but less efficient
for other solvers where it's left as-is.


Logistic function
~~~~~~~~~~~~~~~~~~~~~~

- :math:`logistic(x) := \displaystyle\frac{1}{1 + e^{-x}}`.

The following forms are recognized:

.. code-block:: ampl

   0.9 / (1.0 + exp(-2*x - 1.5*y))     # gives 0.9*logistic(2*x + 1.5*y)

Set ``cvt:pre:logistic=0`` to skip recognition of :math:`logistic`.


.. _nonlinear-pl-approx:

Piecewise-linear approximation
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

For linear-quadratic MP-based solvers,
most of these nonlinear functions are handled by piecewise-linear approximation,
except products with binary variables.
The appoximation is constructed by the MP interface, using :ref:`options <solver-options>`
``cvt:plapprox:reltol`` and ``cvt:plapprox:domain``.

To reduce the approximation size and improve numerical properties,
set tight bounds on the variables, as described in
:ref:`piecewise_linear_modeling`.

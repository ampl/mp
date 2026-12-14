.. _features-guide:

Feature guide for MP-based AMPL solvers
****************************************

.. highlight:: ampl

The MP framework defines standard *solver features* that solvers might support;
these are usually characterized by a set of :ref:`solver-options` used to control the feature,
`AMPL options <https://dev.ampl.com/ampl/reference/options.html>`_ and
sometimes `AMPL suffixes <https://dev.ampl.com/ampl/reference/suffixes.html>`_
to pass required data and results, and may change the behaviour
of the solution process. Below, :ref:`important-features` lists the options and features used most often,
while :ref:`support-by-solvers` shows which solver supports which feature.

Furthermore, MP offers unified :ref:`solve-result-codes`.

This page presents the semantics of the most common solver features; for a development
reference see :ref:`howto`.



.. _important-features:

Important features
==================

This section lists the most important solver features and options,
grouped by purpose.
Which of them a solver offers, its algorithms and their essential controls
are described on the solver's page on
`AMPL Development <https://dev.ampl.com/solvers/index.html>`__.
Options are written by their full names, followed by short names
that most MP solvers accept as synonyms; ``<solver> -=`` lists them all.
Options that only some solvers have name those solvers.

.. tab-set::

   .. tab-item:: Python

      .. code-block:: python

         ampl.solve(solver="highs", highs_options="timelimit=60 mipgap=1e-4 threads=4")

   .. tab-item:: AMPL

      .. code-block:: ampl

         ampl: option solver highs;
         ampl: option highs_options 'timelimit=60 mipgap=1e-4 threads=4';
         ampl: solve;

.. dropdown:: Limits and gaps

   * ``lim:time`` (``timelimit``) - time limit in seconds.
     ``lim:soltime`` (Xpress, COPT) - time limit once a feasible solution is found.

   * ``mip:gap``, ``mip:gapabs`` (``mipgap``, ``mipgapabs``) - relative and absolute
     MIP optimality gaps at which the search stops.
     :ref:`mip:return_gap <returnMIPgap>` and :ref:`mip:bestbound <returnBestBound>`
     report the final gap and dual bound.

   * :ref:`plateauStop` (``mip:plateau:time``, ``mip:plateau:abstol``,
     ``mip:plateau:reltol``, ``mip:plateau:warmup``, plus the gap-based options of
     :ref:`plateauStopBound`) - stop a MIP search once the incumbent (and, optionally,
     the MIP gap) has not improved enough for a while.

.. dropdown:: Algorithm and search

   * ``alg:method`` (``method``) - algorithm for continuous problems (LP/QP) and the
     root relaxation of a MIP, which can have strong impact on solving time;
     ``mip:nodemethod`` (Gurobi, CPLEX, MOSEK) - the same for the MIP nodes.

   * ``bar:crossover`` (``crossover``) - whether a basic solution is computed after
     the barrier algorithm; turning it off can save significant time
     (MOSEK: ``bar:basis``).

   * ``tech:threads``, ``tech:seed`` (``threads``, ``seed``) - number of threads and
     random seed. A different seed can change a MIP search markedly; compare
     formulations or solvers over several seeds.

   * :ref:`warm-start` (``alg:start``) - start from the current variable values.
     :ref:`basisio` (``alg:basis``) and :ref:`fixedModel` (``mip:basis``) - pass and
     return LP bases.

   * ``alg:relax`` (``relax``) - the solver relaxes integrality after MP's
     reformulation, so the binaries MP introduces are relaxed too; AMPL option
     ``relax_integrality`` relaxes the model before it reaches MP.

   * Search emphasis, solver-specific: ``mip:focus`` (Gurobi; CPLEX ``mip:emphasis``),
     ``mip:heuremphasis`` (Xpress), ``mip:norelheurwork`` (Gurobi),
     ``alg:solutiontarget`` and ``alg:optimalitytarget`` (Gurobi; CPLEX ``qp:target``).

.. dropdown:: Numerics and tolerances

   * ``alg:feastol``, ``mip:inttol`` (``feastol``, ``inttol``) - feasibility and
     integrality tolerances; ``lp:opttol`` (``opttol``; Gurobi, Xpress, CPLEX) -
     reduced cost tolerance.

   * ``pre:solve`` (``presolve``), ``scale`` - solver presolve and scaling;
     ``alg:numericfocus`` (``numericfocus``; Gurobi, Xpress, CPLEX),
     ``mip:intfocus`` (Gurobi), ``alg:refineops`` (Xpress) - numerical emphasis.
     See :ref:`numerical_accuracy`.

.. dropdown:: Reformulation

   * ``cvt:bigM`` - universal bound on variables in logical expressions when they
     have none; relates to the modeling topic recommending
     :ref:`tight bounds on all variables <tight_bounds>`.

   * ``acc:...`` - which constructs the solver receives natively, and which MP
     reformulates (:ref:`acceptance-options`); ``cvt:...`` - how MP reformulates
     (:ref:`explore-reformulations`).

   * We recommend
     :ref:`original piecewise-linear expressions <piecewise_linear_modeling>`
     with MP solvers
     (`AMPL option <https://dev.ampl.com/ampl/reference/options.html>`_
     ``pl_linearize`` set to 0).

.. dropdown:: Checking and inspecting

   * ``tech:outlev`` (``outlev``) - :ref:`solver log <outlev>`;
     ``tech:timing`` (``timing``) - :ref:`solution times <report-times>`.

   * :ref:`solution-check` (``sol:chk:...``) - MP checks the solution against the
     original model, including its logical constraints, and reports violations.

   * :ref:`writeprob` (``tech:writeprob``, ``writeprob``) and :ref:`writesol`
     (``tech:writesolution``, ``writesol``) - write the model or the solution in
     the solver's formats.

   * Infeasible models: :ref:`iis` (``iis:find``) and
     :ref:`feasibilityrelaxation` (``alg:feasrelax``).

.. dropdown:: Several solutions and objectives

   * :ref:`multiplesolutions` (``sol:stub``, ``sol:count``, ``sol:poollimit``) -
     control exploration of alternative solutions.

   * :ref:`multipleObjectives` (``obj:multi``) - multi-objective solving, including
     hierarchical and blended objectives, as well as objective-specific options;
     ``obj:no`` selects a single objective.

.. dropdown:: Options for all MP solvers

   * AMPL option :ref:`mp_options <mp-options>` - options for every MP solver, read
     before ``<solver>_options``; ``tech:optionfile`` reads options from a file.


.. _solver-options:

Solver options
=================

Solver options are key-value pairs controlling a solver's behavior.
We distinguish between :ref:`ampl-solver-options` and :ref:`native-options`.


.. _ampl-solver-options:

AMPL/MP solver options
-----------------------------

AMPL/MP solver options provide a unified interface to
MP parameters, as well as underlying solver's configuration:

.. tab-set::

   .. tab-item:: Python

      .. code-block:: python

         ampl.solve(solver="highs", highs_options="outlev=1")   # verbose output

   .. tab-item:: AMPL

      .. code-block:: ampl

         ampl: option solver highs;
         ampl: option highs_options 'outlev=1';      ## verbose output
         ampl: solve;

Many of them are
`standardized across AMPL solvers <https://dev.ampl.com/solvers/index.html>`__.


List all available options
'''''''''''''''''''''''''''''''''''''''''''''

Run the AMPL solver executable with ``-=`` to list all options,
or with ``-=key`` to list all options containing ``key``:

.. code-block:: bash

    $ highs -=acc:
    .....
    acc: Options:

    acc:linrange (acc:linrng)
        Solver acceptance level for 'LinConRange', default 2

On the Web, options for AMPL solvers are published in 
`AMPL Development <https://dev.ampl.com/solvers/index.html>`_.


Option file
'''''''''''''''''''''''''''''''''''

It is possible to input a file with predefined AMPL solver options,
using ``tech:optionfile``:

.. tab-set::

   .. tab-item:: Python

      .. code-block:: python

         ampl.solve(solver="cbc", cbc_options='optionfile="options_experiment1.txt"')

   .. tab-item:: AMPL

      .. code-block:: ampl

         ampl: option cbc_options 'optionfile="options_experiment1.txt"';

For the underlying solver's native options see :ref:`native-options`.


.. _mp-options:

Solver-specific vs common MP options
''''''''''''''''''''''''''''''''''''''''''''''''

From AMPL, options can be passed to an MP solver in two ways.
Solver-specific options are passed
via AMPL option ``(solvername)_options``:

.. tab-set::

   .. tab-item:: Python

      .. code-block:: python

         ampl.solve(solver="highs", highs_options="iis=1")   # ask HiGHS to find an IIS

   .. tab-item:: AMPL

      .. code-block:: ampl

         ampl: option solver highs;
         ampl: option highs_options 'iis=1';         ## ask HiGHS to find an IIS
         ampl: solve;

If your solver executable has a different name, say ``gurobi25.exe``,
and you provide ``gurobi25_options``, they will be used instead.

Common options (for all MP solvers) can be passed via AMPL option
``mp_options``:

.. tab-set::

   .. tab-item:: Python

      .. code-block:: python

         ampl.option["mp_options"] = "lim:time=300"     # options for all MP solvers

   .. tab-item:: AMPL

      .. code-block:: ampl

         ampl: option mp_options 'lim:time=300';      ## Options for all MP solvers

The value of ``mp_options`` is parsed before ``(solvername)_options``.
Thus, ``mp_options`` allows setting parameters for all MP solvers,
with the possibility to override some of them for a specific solver.



Set options from command line
'''''''''''''''''''''''''''''''''''''''''''''''

When running from command line, there are two ways to pass options:
via the environment variable, or via arguments:

.. code-block:: bash

    mp_options='outlev=1 tech:writeprob=model.mps' gurobi.exe model.nl  ## Method 1
    gurobi.exe model.nl outlev=1 tech:writesol=model.sol                ## Method 2


Query option values
''''''''''''''''''''''''''''''''''''''

To query the value of an option (default, or set via other methods),
use '?' as argument:

.. tab-set::

   .. tab-item:: Python

      .. code-block:: python

         ampl.solve(solver="mosek", mosek_options="threads=?", verbose=True)

   .. tab-item:: AMPL

      .. code-block:: ampl

         ampl: option mosek_options 'threads=?';
         ampl: solve;

Output:

.. code-block:: text

    MOSEK 11.2.0:   tech:threads = 0
    MOSEK 11.2.0: optimal; objective 10



.. _native-options:

Native solver options
-------------------------

Some AMPL solvers allow passing native options to the underlying solver.
For example, to control Gurobi ``NumericFocus`` setting, there are two ways:

.. code-block:: ampl

    ampl: option gurobi_options 'alg:numericfocus 3';             ## standard way
    ampl: option gurobi_options 'tech:optionnative "NumericFocus 3"';   ## native
    gurobi.exe model.nl optnative="numericfocus 2" optnative="Seed 500" # cmdline

Additionally, for some solvers, native options can be read / written
from / to files using ``tech:optionnativeread`` and ``tech:optionnativewrite``.


.. _solve-result-codes:

Solve result codes
=================================

The result of the last solve in AMPL can be seen as follows.

.. tab-set::

   .. tab-item:: Python

      .. code-block:: python

         ampl.read("party2.mod")
         ampl.read_data("party2.dat")
         print(ampl.solve_result, ampl.get_value("solve_result_num"))    # ? -1
         ampl.solve(solver="gurobi", gurobi_options="lim:time=20")
         print(ampl.solve_result, ampl.get_value("solve_result_num"))    # limit 402
         print(ampl.get_value("solve_message"))

   .. tab-item:: AMPL

      .. code-block:: ampl

         ampl: model party2.mod
         ampl: data party2.dat
         ampl: display solve_result_num, solve_result;
         solve_result_num = -1
         solve_result = '?'

         ampl: option solver gurobi;
         ampl: option gurobi_options 'lim:time=20';
         ampl: solve;
         Gurobi 13.0.3:   lim:time = 20
         Gurobi 13.0.3: time limit, feasible solution; objective 21
         94305 simplex iterations
         1 branching node
         absmipgap=15, relmipgap=0.714286
         ampl: display solve_result_num, solve_result;
         solve_result_num = 402
         solve_result = limit

         ampl: option solve_result_table;
         option solve_result_table '\
         0       solved\
         100     solved?\
         200     infeasible\
         300     unbounded\
         400     limit\
         500     failure\
         ';

MP details the solve result codes as follows:

.. code-block:: ampl

    ampl: shell "mosek -!";
    Solve result table for MOSEK 10.2.0
        0- 99	solved: optimal for an optimization problem,
              feasible for a satisfaction problem
      100-199	solved? solution candidate returned but error likely
          150	solved? MP solution check failed (option sol:chk:fail)
      200-299	infeasible
      300-349	unbounded, feasible solution returned
      350-399	unbounded, no feasible solution returned
      400-449	limit, feasible: stopped, e.g., on iterations or Ctrl-C
      450-469	limit, problem is either infeasible or unbounded.
              Disable dual reductions or run IIS finder for definitive answer.
      470-499	limit, no solution returned
      500-999	failure, no solution returned
          550	failure: numeric issue, no feasible solution

Individual solvers may add more specific values in the corresponding ranges.
To list solver-specific codes, use command-line switch ``-!`` as above,
or visit `AMPL Development <https://dev.ampl.com/solvers/index.html>`_.
More information is in Chapter 14 of the
`AMPL Book <https://ampl.com/learn/ampl-book/>`_.
See also the roll cutting example on `AMPL Colab <https://colab.ampl.com>`_.

What a status means depends on the solver. For a local nonlinear solver on a
nonconvex model, ``solved`` means a locally optimal point, not a proof; a
``limit`` status can come with no improved point, so the variables may still
hold the starting values. See :ref:`reading-solver-results`.


.. _support-by-solvers:

Support by solvers
==================

.. |y| unicode:: U+2705 
   :trim:
  
.. |n| unicode:: U+274C
   :trim:

.. |e| unicode:: U+2713
   :trim:

This table summarizes the solver driver support for each solver feature; some features,
denoted by |e|, are supported through emulation (they are not available in the original
solver but are emulated by MP). For MP2NL, solver features also depend
on the subsolver. For more solver-specific information, click on the solver name,
or visit `AMPL Development solver page <https://dev.ampl.com/solvers/index.html>`__.

.. _Copt: https://dev.ampl.com/solvers/copt/
.. _CPLEX: https://dev.ampl.com/solvers/cplex/
.. _Gurobi: https://dev.ampl.com/solvers/gurobi/
.. _Mosek: https://dev.ampl.com/solvers/mosek/
.. _Xpress: https://dev.ampl.com/solvers/xpress/
.. _CBC: https://dev.ampl.com/solvers/cbc/
.. _GCG: https://dev.ampl.com/solvers/gcg/
.. _HiGHS: https://dev.ampl.com/solvers/highs/
.. _SCIP: https://dev.ampl.com/solvers/scip/
.. _CPSAT: https://dev.ampl.com/solvers/cpsat/
.. _cuOpt: https://dev.ampl.com/solvers/cuopt/
.. _BaronMP: https://dev.ampl.com/solvers/baron/
.. _MP2NL: https://dev.ampl.com/solvers/mp2nl/

.. rst-class:: solver-support

+------------------------------+-------+--------+---------+--------+---------+------+------+--------+-------+--------+--------+----------+--------+
| Feature                      | Copt_ | CPLEX_ | Gurobi_ | Mosek_ | Xpress_ | CBC_ | GCG_ | HiGHS_ | SCIP_ | CPSAT_ | cuOpt_ | BaronMP_ | MP2NL_ |
+==============================+=======+========+=========+========+=========+======+======+========+=======+========+========+==========+========+
| :ref:`writeprob`             | |y|   | |y|    | |y|     | |y|    | |y|     | |y|  | |y|  | |y|    | |y|   | |y|    | |n|    | |y|      | |n|    |
+------------------------------+-------+--------+---------+--------+---------+------+------+--------+-------+--------+--------+----------+--------+
| :ref:`writesol`              | |y|   | |y|    | |y|     | |y|    | |y|     | |n|  | |y|  | |y|    | |y|   | |n|    | |y|    | |y|      | |n|    |
+------------------------------+-------+--------+---------+--------+---------+------+------+--------+-------+--------+--------+----------+--------+
| :ref:`report-times`          | |y|   | |y|    | |y|     | |y|    | |y|     | |y|  | |y|  | |y|    | |y|   | |y|    | |y|    | |y|      | |y|    |
+------------------------------+-------+--------+---------+--------+---------+------+------+--------+-------+--------+--------+----------+--------+
| :ref:`feasibilityrelaxation` | |y|   | |y|    | |y|     | |n|    | |n|     | |n|  | |n|  | |y|    | |n|   | |n|    | |n|    | |n|      | |n|    |
+------------------------------+-------+--------+---------+--------+---------+------+------+--------+-------+--------+--------+----------+--------+
| :ref:`iis`                   | |y|   | |y|    | |y|     | |n|    | |y|     | |n|  | |n|  | |y|    | |y|   | |n|    | |n|    | |n|      | |n|    |
+------------------------------+-------+--------+---------+--------+---------+------+------+--------+-------+--------+--------+----------+--------+
| :ref:`basisio`               | |y|   | |y|    | |y|     | |y|    | |y|     | |y|  | |n|  | |y|    | |n|   | |n|    | |n|    | |n|      | |n|    |
+------------------------------+-------+--------+---------+--------+---------+------+------+--------+-------+--------+--------+----------+--------+
| :ref:`kappa`                 | |n|   | |y|    | |y|     | |n|    | |n|     | |n|  | |n|  | |n|    | |n|   | |n|    | |n|    | |n|      | |n|    |
+------------------------------+-------+--------+---------+--------+---------+------+------+--------+-------+--------+--------+----------+--------+
| :ref:`multiplesolutions`     | |y|   | |y|    | |y|     | |n|    | |y|     | |n|  | |y|  | |n|    | |y|   | |y|    | |n|    | |y|      | |n|    |
+------------------------------+-------+--------+---------+--------+---------+------+------+--------+-------+--------+--------+----------+--------+
| :ref:`multipleObjectives`    | |y|   | |y|    | |y|     | |e|    | |y|     | |e|  | |e|  | |e|    | |e|   | |e|    | |e|    | |e|      | |e|    |
+------------------------------+-------+--------+---------+--------+---------+------+------+--------+-------+--------+--------+----------+--------+
| :ref:`sensitivityAnalysis`   | |y|   | |y|    | |y|     | |y|    | |n|     | |n|  | |n|  | |y|    | |n|   | |n|    | |n|    | |n|      | |n|    |
+------------------------------+-------+--------+---------+--------+---------+------+------+--------+-------+--------+--------+----------+--------+
| :ref:`unboundedRays`         | |y|   | |y|    | |y|     | |y|    | |n|     | |n|  | |n|  | |y|    | |n|   | |n|    | |n|    | |n|      | |n|    |
+------------------------------+-------+--------+---------+--------+---------+------+------+--------+-------+--------+--------+----------+--------+
| :ref:`warm-start`            | |y|   | |y|    | |y|     | |y|    | |y|     | |y|  | |n|  | |y|    | |y|   | |y|    | |n|    | |y|      | |y|    |
+------------------------------+-------+--------+---------+--------+---------+------+------+--------+-------+--------+--------+----------+--------+
| :ref:`fixedModel`            | |y|   | |y|    | |y|     | |y|    | |y|     | |n|  | |n|  | |y|    | |y|   | |n|    | |n|    | |n|      | |n|    |
+------------------------------+-------+--------+---------+--------+---------+------+------+--------+-------+--------+--------+----------+--------+
| :ref:`lazyConstraints`       | |y|   | |n|    | |y|     | |n|    | |n|     | |n|  | |n|  | |n|    | |n|   | |n|    | |n|    | |n|      | |n|    |
+------------------------------+-------+--------+---------+--------+---------+------+------+--------+-------+--------+--------+----------+--------+
| :ref:`returnMIPgap`          | |y|   | |y|    | |y|     | |y|    | |y|     | |n|  | |y|  | |y|    | |y|   | |y|    | |y|    | |y|      | |n|    |
+------------------------------+-------+--------+---------+--------+---------+------+------+--------+-------+--------+--------+----------+--------+
| :ref:`returnBestBound`       | |y|   | |y|    | |y|     | |y|    | |y|     | |n|  | |y|  | |y|    | |y|   | |y|    | |y|    | |y|      | |n|    |
+------------------------------+-------+--------+---------+--------+---------+------+------+--------+-------+--------+--------+----------+--------+
| :ref:`varPriorities`         | |n|   | |n|    | |y|     | |n|    | |n|     | |n|  | |n|  | |n|    | |n|   | |n|    | |n|    | |n|      | |n|    |
+------------------------------+-------+--------+---------+--------+---------+------+------+--------+-------+--------+--------+----------+--------+
| :ref:`plateauStop`           | |n|   | |n|    | |y|     | |n|    | |n|     | |n|  | |n|  | |y|    | |n|   | |y|    | |n|    | |n|      | |n|    |
+------------------------------+-------+--------+---------+--------+---------+------+------+--------+-------+--------+--------+----------+--------+
| :ref:`plateauStopBound`      | |n|   | |n|    | |y|     | |n|    | |n|     | |n|  | |n|  | |y|    | |n|   | |y|    | |n|    | |n|      | |n|    |
+------------------------------+-------+--------+---------+--------+---------+------+------+--------+-------+--------+--------+----------+--------+


* |n| = Not supported
* |e| = Emulated
* |y| = Supported natively



General features
================


.. _outlev:

Output level
------------

All solvers print some information during the solution process. For the sake of clarity,
when using the solvers from AMPL the information is mostly ommitted, and only the ``solver message`` is
displayed, which describes the outcome of the optimization process.
The amount of information printed is controlled by the option ``outlev``::

    option <solver>_options 'outlev=1';

In case of repeated executions it is often desiderable to hide all solver output. The solver message 
can be suppressed by setting the option ``solver_msg`` to 0. The solver banner is displayed anyway; 
to suppress it a redirection is needed::

  option solver_msg 0;
  solve > NUL;

*Related option*: `tech:timing`.

.. list-table::
   :header-rows: 0

   * - **Option**
     - ``outlev``
   * - **Applicability**
     - All models
   * - **Values**
     - Values:

       * **0** - No (default)
       * **1** - Yes, print detailed execution log
       * **2, 3, ...** - Solver-dependent values


.. _writeprob:

Model export
------------

Most solvers can export the model before solving. This is usually
controlled by the option `writeprob`::

    option <solver>_options 'writeprob=/tmp/diet.lp';


The format is solver-dependent and determined by the file extension
('.lp' in the example). What to look for in the exported model when comparing
formulations is described in :ref:`before-benchmarking`.

.. admonition:: Exporting with names

   To pass variable, constraint and objective names to the solver,
   set `AMPL option <https://dev.ampl.com/ampl/reference/options.html>`_
   `<solver>_auxfiles rc` before the `solve` command, or option `auxfiles rc`
   before `write`, see
   `model export example <https://mp.ampl.com/modeling-troublesh.html#exporting-the-solver-model>`_.


.. list-table::
   :header-rows: 0

   * - **Option**
     - ``writeprob``
   * - **Applicability**
     - All models
   * - **Values**
     - Values:

       * **filename** - Filename for the exported model

.. admonition:: Explore model in AMPL

   If you only want to explore the expanded constraint list in AMPL,
   use command `expand [ConName] [>redirect_file.txt];`.
   Use `solexpand;` to see the AMPL presolved model as sent to
   the driver (set `option presolve 0;` to disable
   `AMPL presolve <https://dev.ampl.com/ampl/reference/options.html#presolve-options>`_).


.. _writesol:

Solution export
---------------

Many solvers can also write the solution in their own format, for example
to compare it with a run outside AMPL or to attach it to a support request.
The format is the solver's; the file extension may select among several::

    option <solver>_options 'writesol=/tmp/diet.sol';

The option can be repeated to write several files.

.. list-table::
   :header-rows: 0

   * - **Option**
     - ``tech:writesolution``, ``writesol``
   * - **Applicability**
     - All models
   * - **Values**
     - Values:

       * **filename** - Filename for the exported solution


.. _report-times:

Report solution time
--------------------

All solvers can measure the execution times of the solution process;
is this option is sset to 1 the solver will display and return via
problem suffixes this information. Setting it to 2 will give more granular
information. The reported times with the options set to 1 are: `time_solver` 
(the time taken by the solver itself to solve the model), `time_setup` (the time spent in the solver driver for
reading the model file, reformulating it and prepare all the memory structures)
and  `time` (=time_solver+time_setup, the total time spent in the driver). By setting
it to 2 `time_read`, `time_conversion` and `time_output` are also reported. Example::


    option <solver>_options 'timing=1';


.. list-table::
   :header-rows: 0

   * - **Option**
     - ``tech::timing``, ``tech:reporttimes``
   * - **Applicability**
     - All models
   * - **Input**
     - None
   * - **Output**
     - Suffixes (on problem):

       * ``time`` total time spent in the driver
       * ``time_setup`` time spent to read, reformulate and allocate the model
       * ``time_solver`` time spent solving the model
       * ``time_read`` time spent to read the NL file
       * ``time_conversion`` time spent in the reformulation process
       * ``time_output`` time spent reporting the results
   
   * - **Values**
     - Values:
  
       * **0** - No (default)
       * **1** - Yes, basic information
       * **2** - Yes, granular information 

   * - **Example**
     - Use :ref:`this model <nQueensModel>`

       Execute::

         option <solver>_options "tech:reporttimes=1";
         solve;

         display Initial.time, Initial.time_setup, Initial.time_solver;

       Output:

       .. code-block:: bash

          tech:reporttimes = 1
          Setup time:    0.0113952s
          Solution time: 0.0016453s

          suffix time OUT;
          suffix time_setup OUT;
          suffix time_solver OUT;

          Initial.time = 19.43
          Initial.time_setup = 0.88
          Initial.time_solver = 19.46


.. _warm-start:

Warm start
----------

Solution process can often benefit of a solution (a set of variable values) to start the algorithm. 
This is passed to supporting solver automatically if the option is activated and variables in AMPL
have a value assigned. Note that, for LP problems, also the dual values can be passed.

This option controls whether to use incoming primal (and dual, for LP) variable values in 
a warmstart.

When comparing formulations or solvers, give every run the same starting
values, derived from the data (for example the current operating state),
never from a solve of the same model: a start near the optimum flatters
whichever run receives it. See also :ref:`comparing-formulations`.

.. list-table::
   :header-rows: 0

   * - **Option**
     - ``alg:start``
   * - **Applicability**
     - LP and MIP models
   * - **Input**
     - Variable values
   * - **Output**
     - None
   * - **Values**
     - Values:

       * **0** - No
       * **1** - Yes (for LP: if there is no incoming alg:basis)
       * **2** - Yes (for LP: ignoring the incoming alg:basis, if any)
       * **3** - Yes (for LP: together with the incoming alg:basis, if any; default).
   * - **Example**
     - Use :ref:`this model <nQueensModel>`

       Execute::

         option <solver>_options "alg:start=1";
         let n:=250; # increase the size of the model to have noticeable solution times

         solve;
         printf "Solution without warm start took %fs\n", _solve_time;

         # Now an optimal solution is already present, we pass it to the solver
         # which would use it to start the solution process
         option reset_initial_guesses 0;    # Do not reset (the default)
         solve;
         printf "Solution with warm start took %fs\n", _solve_time;

       Output:

       .. code-block:: shell
 
            ...

            Solution without warm start took 2.89062s
            
            ...

            Solution with warm start took 0.671875s


.. _basisio:

Input and output basis
----------------------

A basis is a set of variable values representing a feasible and extreme solution.
Simplex solvers normally calculate this as part of the solution process, while
interior point methods must perform additional steps (crossover) to get it.
In a way similar to :ref:`warm start <warm-start>`, a basis can also be passed to the solver,
which will use it as starting point for searching for a solution.

This option controls whether to use or return a basis.

.. list-table::
   :header-rows: 0

   * - **Option**
     - ``alg:basis``
   * - **Applicability**
     - LP and MIP models
   * - **Input**
     - Suffixes:

       * ``status`` on variables and constraints
   * - **Output**
     - Suffixes:

       * ``status`` on variables and constraints
   * - **Values**
     - Values:

       * **0** - No
       * **1** - Use incoming basis (if provided)
       * **2** - Return final basis
       * **3** - Both (1 + 2, default).
   * - **Example**
     - Use :ref:`this model <multiObjectiveDiet>`

       Execute::

         solve;
         display Buy.status, Diet.status;   # display basis statuses

         option send_statuses 1;            # do send, already the default
         solve; # second solve should take much less although a solution is not provided

       In the solver logs, we can see the expected behaviour:

       .. code-block:: shell

          Gurobi 13.0.2: optimal solution; objective 74.27382022
          3 simplex iterations
          Objective = total_cost['A&P']
          ampl: display Buy.status, Diet.status;;
          :    Buy.status Diet.status    :=
          A          .      bas
          B1         .      bas
          B2         .      low
          BEEF   low            .
          C          .      bas
          CHK    low            .
          FISH   low            .
          HAM    low            .
          MCH    bas            .
          MTL    low            .
          SPG    low            .
          TUR    low            .
          ;

          ... # second solve:          

          Solved in 0 iterations and 0.00 seconds (0.00 work units)
          

.. _feasibilityrelaxation:

Feasibility Relaxation
----------------------

The feasibility relaxation functionality enables the solver to find a feasible
solution even if the original model is unfeasible without explicitly adding
slack variables to the constraints. It is also a way to check an "infeasible"
status that may be wrong, see :ref:`reading-solver-results`.
In the feasibility relaxation problem, 

#. Each variable :math:`x` can violate its bounds (:math:`lb \leq x \leq ub`):
  
   * Violation of lower bound :math:`lbv = max(0, lb-x)`
   * Violation of upper bund :math:`ubv = max(0, x-ub)`

#. Each constraint body :math:`c` can violate its bounds also (:math:`c \leq rhs`)

   * Constraint violation :math:`rhsv = max(0, c-rhs)`

The objective then becomes to minimize some function of the
violations (e.g. the number of violations, or their sum - possibly weighted by some
penalty values).
The penalty values (used in some kinds of feasibility relaxation problmes) can be 
controlled with macro defaults (e.g. option ``alg:ubpen`` sets the penalty weight for 
all upper buonds violations, and its default values is 1) or, with more granularity,
on each entity via suffix values (e.g. variable suffix ``ubpen`` on variables, default
value 0). 
Penaly weights < 0 are treated as Infinity, allowing no violation.

The penalties can be prices per unit of violation, so that the relaxation
answers how much has to give and where it is cheapest. Modes 4-6 also return
the best plan for the original objective among those with the least
penalized violation. To trade the violation against the original objective
at a given price, add a priced slack variable to the model instead.
To find which constraints conflict, see :ref:`iis`, and
`AMPL Colab notebooks on feasibility relaxation <https://colab.ampl.com/tags/feasibility-relaxation.html>`__.

.. list-table::
   :header-rows: 0

   * - **Option**
     - ``alg:feasrelax``
   * - **Applicability**
     - LP and MIP models
   * - **Input**
     -  * Options
  
          * ``alg:lbpen``: penalty for lower bound violations if suffix ``lbpen`` is not defined - default 1
          * ``alg:ubpen``: penalty for upper bound violations if suffix ``ubpen`` is not defined - default 1
          * ``alg:rhspen``: penalty for rhs violations if suffix ``rhspen`` is not defined - default 1

        * Suffixes

          * ``lbpen`` on variables - penalty for lower bound violations - default 0
          * ``ubpen`` on variables - penalty for upper bound violations - default 0
          * ``rhspen`` on constraints - penalty for rhs violations - default 0
   * - **Output**
     - None
   * - **Values**
     - Sum of:

       * **0** - No
       * **1** - Yes, minimizing the weighted sum of violations
       * **2** - Yes, minimizing the weighted sum of squared violations
       * **3** - Yes, minimizing the weighted count of violations
       * **4-6** - Same objective as 1-3, but also optimize the original objective, subject to the violation being minimized
   * - **Example**
     - Use :ref:`this model <infeasibleModel>`

       Solve the model changing the penalties to get different solutions
       (the values shown are from Gurobi 13; another solver can return a
       different solution with the same relaxation objective)::

          option <solver>_options "alg:feasrelax=1";
          option presolve 0;    # otherwise the model could be oversimplified

          solve; display x,y;

       Gives:

        .. code-block:: bash

          x = 1
          y = 1
        
       Now we want to force all variable lower bounds to be respected::

          option <solver>_options "alg:feasrelax=1 alg:lbpen=-1";
          solve; display x,y;

       Gives, as expected x=5 (it had a lower bound of 5):

        .. code-block:: bash

            x = 5
            y = 1
        
       Single violations can be controlled via suffixes; in this case we
       want to control the constraints violations::

          option <solver>_options "alg:feasrelax=1 alg:lbpen=1"; # allow lower bounds to be violated again

          suffix rhspen IN;
          let C1.rhspen := 1; # normal weight
          let C2.rhspen := -1; # C2 can NOT be violated
          let C3.rhspen := 10; # We'd rather not violate C3
          solve;
          display C1.slack, C2.slack, C3.slack;

       Gives:

        .. code-block:: bash

          C1.slack = -3
          C2.slack = 4
          C3.slack = 0

       C1 is violated - which makes sense as we specified that C2 cannot be violated
       and we gave a higher avoidance weight to C3. If we want to violate C1 instead,
       we can::

          let C1.rhspen := 10; # We'd rather not violate C1
          let C2.rhspen := 1; # C2 can be violated
          let C3.rhspen := 1; # Normal weight
          solve;
          display C1.slack, C2.slack, C3.slack;

       Which gives, as expected:

        .. code-block:: bash

          C1.slack = 18
          C2.slack = 2
          C3.slack = -1


.. _multiplesolutions:

Multiple solutions
------------------

More often than not, optimization problems have more than one optimal solution. It might be
important to explore various solutions, especially in the model design phase. During the
solution process, MIP solvers usually find sub-optimal solutions, which are normally discarded.
They can however be kept, and some solvers offer systematic enumeration of solution space.

The main (and generic) options that control the search are ``sol:stub`` amd ``sol:count``, which
control respectively the base-name for the files where additional solutions will be stored and
if to count additional solutions and return them in the ``nsol`` problem suffix.
Specifying a stub name automatically enables the solutions count; found solutions are written to 
files [``solutionstub1.sol'``,  ... ``solutionstub<nsol>.sol``]. Option ``sol:poollimit``
constrains the number of alternative solutions.

Pool solutions need not differ in the decisions that matter: they can differ
only in continuous variables, or be symmetric copies of one plan (identical
units swapped). For alternatives that differ on purpose, use *modeling to
generate alternatives* (MGA): keep the original objective within a budget,
maximize the distance from the plans found so far on the primary decisions,
and repeat. The budget can be a constraint on a defined variable that the
original objective also uses, or a :ref:`hierarchy <multipleObjectives>`
with ``.objreltol``. With symmetric units, measure the distance on aggregates
(for example, units on per type).
See `AMPL Colab notebooks on MGA <https://colab.ampl.com/tags/mga.html>`__.


.. list-table::
   :header-rows: 0

   * - **Option**
     - ``sol:stub``
   * - **Applicability**
     - MIP models
   * - **Input**
     - None
   * - **Output**
     - Suffixes ``nsol`` and ``npool`` on problem
   * - **Values**
     - The name used as base file name for the alternative solutions

   * - **Example**
     - Use :ref:`this model <nQueensModel>`

       Execute::

         option gurobi_options "sol:stub=queentake";
         solve;
         printf "I have found %d solutions\n", Initial.nsol;

         printf "Displaying solution 1";
         solution queentake1.sol;
         display X;

         printf "Displaying solution 2";
         solution queentake2.sol;
         display X;

       Output:

       .. code-block:: shell
 
            x-Gurobi 9.5.2: sol:stub=queentake
            x-Gurobi 9.5.2: optimal solution; objective 10
            355 simplex iterations
            23 branching nodes

            suffix nsol OUT;
            suffix npool OUT;

            I have found 10 solutions
            Displaying solution 1
            x-Gurobi 9.5.2: Alternative solution; objective 10
            X [*,*]
            :    1   2   3   4   5   6   7   8   9  10    :=
            1    0   0   0   0   0   0   1   0   0   0
            2    1   0   0   0   0   0   0   0   0   0
            3    0   0   0   1   0   0   0   0   0   0
            4    0   0   0   0   0   1   0   0   0   0
            5    0   0   0   0   0   0   0   0   1   0
            6    0   0   1   0   0   0   0   0   0   0
            7    0   0   0   0   0   0   0   0   0   1
            8    0   0   0   0   0   0   0   1   0   0
            9    0   1   0   0   0   0   0   0   0   0
            10   0   0   0   0   1   0   0   0   0   0;

            Displaying solution 2
            x-Gurobi 9.5.2: Alternative solution; objective 10
            X [*,*]
            :    1   2   3   4   5   6   7   8   9  10    :=
            1    0   0   1   0   0   0   0   0   0   0
            2    0   0   0   0   0   1   0   0   0   0
            3    0   0   0   0   0   0   0   0   1   0
            4    1   0   0   0   0   0   0   0   0   0
            5    0   0   0   1   0   0   0   0   0   0
            6    0   0   0   0   0   0   1   0   0   0
            7    0   0   0   0   0   0   0   0   0   1
            8    0   0   0   0   0   0   0   1   0   0
            9    0   1   0   0   0   0   0   0   0   0
            10   0   0   0   0   1   0   0   0   0   0


.. _sensitivityAnalysis:

Sensitivity analysis
--------------------

After an LP is solved to optimality with a basis (and for a MIP, after the fixed model is solved,
see :ref:`fixedModel`), sensitivity analysis tells how far a single piece of data can change
while the current optimal basis stays optimal. Solvers supporting this feature return three kinds
of ranges in suffixes:

* **Objective ranging**: the range of each variable's objective coefficient.
* **Right-hand side ranging**: the range of each constraint's right-hand side.
* **Bound ranging**: the range of each variable or constraint lower and upper bound.

The suffixes ``.down``, ``.current`` and ``.up`` are the same as those of the classic
CPLEX driver: on variables they hold the objective ranging, on constraints the right-hand
side ranging. For variables and for ``<=`` and ``>=`` constraints, a script that displays
them works with every solver supporting this feature (see :ref:`support-by-solvers`) once
``option solver`` and the solver's options string are changed, for example
``option gurobi_options 'alg:sens=1';``. For ``=`` and ranged constraints, see the note
under **Output**.

.. list-table::
   :header-rows: 0

   * - **Option**
     - ``alg:sens``
   * - **Applicability**
     - LP models. For MIP models, also set ``mip:basis=1`` (see :ref:`fixedModel`);
       without it, the suffixes are returned as 0.
   * - **Input**
     - None
   * - **Output**
     - Objective ranging, on variables:

       * ``sensobjlo`` (same as ``down``) smallest objective coefficient
       * ``sensobj`` (same as ``current``) current objective coefficient in the solver model
       * ``sensobjhi`` (same as ``up``) greatest objective coefficient

       Right-hand side ranging, on constraints:

       * ``sensrhslo`` (same as ``down``) smallest right-hand side
       * ``sensrhshi`` (same as ``up``) greatest right-hand side

       Bound ranging, on variables and constraints:

       * ``senslblo`` smallest lower bound
       * ``senslbhi`` greatest lower bound
       * ``sensublo`` smallest upper bound
       * ``sensubhi`` greatest upper bound

       AMPL represents every constraint as ``lb <= body <= ub``, and the bound ranging
       suffixes refer to ``lb`` and ``ub``. For a ``>=`` constraint only the ``senslb*`` pair
       is meaningful, and ``sensub*`` is returned as an infinite range. For a ``<=`` constraint
       it is the other way round. In practice, use ``sensrhslo``/``sensrhshi`` (or
       ``down``/``up``) on ``<=`` and ``>=`` constraints.

       .. note::

          Results for ``=`` constraints and for ranged constraints
          (``lo <= body <= hi`` with ``lo < hi`` both finite) currently differ between
          solvers. With Gurobi and CPLEX, an ``=`` constraint gets its right-hand side
          range in ``sensrhslo``/``sensrhshi`` and in both bound pairs. On a ranged
          constraint, Gurobi, CPLEX, HiGHS and COPT return in ``senslb*`` and ``sensub*``
          the range of each side while the other side stays fixed, but
          ``sensrhslo``/``sensrhshi`` do not have the same meaning for all solvers.

       Infinite limits are returned as the solver's infinity, which depends on the
       solver, e.g., ``1e+100`` for Gurobi and ``1e+20`` for CPLEX.

   * - **Values**
     - Sum of:

       * **0** - No (default)
       * **1** - Yes

   * - **Example**
     - Use :ref:`multiObjectiveDiet`

       Execute::

          option <solver>_options "alg:sens=1";
          option presolve 0;  # disable model transformations in AMPL
          solve;

       Objective ranging on the variables::

          display Buy, Buy.sstatus, Buy.down, Buy.current, Buy.up;

       Gives (Gurobi 14):

       .. code-block:: bash

          :        Buy    Buy.sstatus     Buy.down    Buy.current      Buy.up       :=
          BEEF    2         low               1.45337     3.19      1e+100
          CHK    10         upp         -1e+100           2.59           3.44337
          FISH    2         low               2.03472     2.29      1e+100
          HAM     2         low               2.19124     2.89      1e+100
          MCH     2         low               1.64343     1.89      1e+100
          MTL     6.23596   bas               1.79273     1.99           2.11415
          SPG     5.25843   bas               1.84075     1.99           2.31879
          TUR     2         low               2.14652     2.49      1e+100
          ;

       For example, the cost of MTL can move between 1.79273 and 2.11415 without
       changing the optimal basis.

       Right-hand side ranging on the ``>=`` constraints::

          display diet_min.body, diet_min.dual, diet_min.down, diet_min.up;

       Gives:

       .. code-block:: bash

          :   diet_min.body diet_min.dual diet_min.down diet_min.up    :=
          A       1013.98     0              -1e+100       1013.98
          B1       605        0              -1e+100        605
          B2       492.416    0              -1e+100        492.416
          C        700        0.00670787         627.5      801.892
          CAL    16000        0.00447191       15246      16670
          ;

       The binding requirements C and CAL have nonzero duals and finite ranges.
       For the others, the requirement can drop without limit and can rise up to
       the current body value before it becomes binding.

.. _kappa:

Kappa
-----

Kappa is the condition number for the current LP basis matrix. 
It is a measure of the stability of the current solution :math:`Ax=b`
measuring the rate at which the solution :math:`x` will change with respect to a 
change in :math:`b`. 
It is only available for basic solutions, therefore it is not available for barrier method
if crossover is not applied.

.. list-table::
   :header-rows: 0

   * - **Option**
     - ``alg:kappa``
   * - **Applicability**
     - LP and MIP models with optimal basis
   * - **Input**
     - None
   * - **Output**
     - Additional text in ``solve_message`` and suffix:

       * ``kappa`` on objective and problem
   * - **Values**
     - Sum of:

       * **0** - No
       * **1** - Report kappa in solve_message
       * **2** - Return kappa in the solver-defined suffix ``kappa``
   * - **Example**
     - Use :ref:`multiObjectiveDiet`

       Solve the model and report kappa::

          option <solver>_options "alg:kappa=3";
          solve;

          display Initial.kappa, total_number.kappa;
 
       Gives:

       .. code-block:: bash

        x-Gurobi 9.5.2: optimal solution; objective 30.92537313
        kappa value: 53.5399
        5 simplex iterations

        suffix kappa OUT;

        Initial.kappa = 53.5399
        total_number.kappa = 53.5399


.. _unboundedRays:

Unbounded rays
--------------

When a model is unbounded, a vector :math:`r` (unbounded ray)  can be found such that
when added to any feasible solution :math:`x`, the resulting vector is a feasible solution
with an improved objective value.
When a model is infeasible, the dual solution is unbounded and the same as above can be applied
to constraints.
This option controls whether to return suffix ``unbdd`` if the objective is unbounded
or suffix ``dunbdd`` if the constraints are infeasible.

.. list-table::
   :header-rows: 0

   * - **Option**
     - ``alg:rays``
   * - **Applicability**
     - Unbounded/unfeasible LP and MIP linear models
   * - **Input**
     - None
   * - **Output**
     - Suffixes:

       * ``unbdd`` on variables if the problem is unbounded
       * ``dunbdd`` on constraints if the problem is infeasible
   * - **Values**
     - Sum of:

       * **0** - Do not calculate or return unbounded rays
       * **1** - Return only ``unbdd``
       * **2** - Return only ``dunbdd``
       * **3** - Return both (default)
   * - **Example**
     - Use :ref:`this model <iisModel>`

       Solve the (infeasible) model and report the ``dunbdd`` rays::

          option <solver>_options "alg:rays=3"; # it is default already
          option presolve 0;  # else the model could be oversimplified
          solve;
          display c1.dunbdd, c2.dunbdd, c3.dunbdd, c4.dunbdd;

       Output (HiGHS 1.15.1; the sign convention of the ray depends on the
       solver):

       .. code-block:: shell

          HiGHS 1.15.1:   alg:rays = 3
          HiGHS 1.15.1: infeasible problem

          suffix dunbdd OUT;

          c1.dunbdd = 1
          c2.dunbdd = -1
          c3.dunbdd = -1
          c4.dunbdd = 0


.. _multipleObjectives:

Multiple objectives
-------------------

Many real-world problems have multiple objectives; often this scenario
is tackled by blending all the objectives
by linear combination when formulating the model, or by minimizing
unwanted objective deviations from a pre-specified goal.

Alternatively, if some constraints are 'soft', they can be modeled
by penalties included in the primary or secondary objectives.
Consult the :ref:`multiobjective modeling guide <multiple-objectives>`.

Many solvers can facilitate the formulation; the available
functionalities are solver-specific. For all solvers,
MP can :ref:`emulate the blended and hierarchical mutliple-objective capability <multiple-objectives>`
and :ref:`objective-specific solver options <objective-specific-options>`.
Consult the ``obj:multi``
:ref:`option <solver-options>` documentation
for the functionalities available in your solver
and `Multi-objective AMPL Colab notebooks <https://colab.ampl.com/tags/multi-objective.html>`_
for examples.

.. list-table::
   :header-rows: 0

   * - **Option**
     - ``obj:multi``
   * - **Applicability**
     - LP and MIP models
   * - **Input**
     - None
   * - **Output**
     - All objectives are reported in ``solve_message``

   * - **Values**
     - Values:

       * **0** - No (default)
       * **1** - Yes, natively supported if available, otherwise emulated.
         Most solvers only support linear objectives natively.
       * **2** - Yes, emulated
   * - **Example**
     - Use :ref:`multiObjectiveDiet`

       Execute::

          option <solver>_options "obj:multi=1"; 
          solve;

       Output:

       .. code-block:: shell

          x-Gurobi 9.5.1: obj:multi=1
          x-Gurobi 9.5.1: optimal solution; objective 74.27382022
          Individual objective values:
            _sobj[1] = 74.27382022
            _sobj[2] = 75.01966292
            _sobj[3] = 79.59719101
            _sobj[4] = 31.49438202


.. _iis:
   
Irreducible Inconsistent Subset (IIS)
------------------------------------------

Given an infeasible model, it is useful to know where the infeasibility comes from, that is, which
bounds and/or constraints are incompatible.
An IIS is a subset of constraints and variables that is still infeasible and where if a member is removed
the subsystem becaomes feasible. Note that an infeasible model can have more than one IIS.

This options controls whether to perform the additional computational steps required to find an IIS.
Before acting on an "infeasible" status of a hard nonconvex or numerically
difficult model, see also :ref:`reading-solver-results`.

.. list-table::
   :header-rows: 0

   * - **Option**
     - ``alg:iisfind``, ``iisfind``,  ``iis``
   * - **Applicability**
     - LP and MIP models
   * - **Input**
     - None
   * - **Output**
     - Suffix ``iis`` on variables and constraints

   * - **Values**
     - Values:

       * **0** - No (default)
       * **1** - Yes
   * - **Example**
     - Use :ref:`this model <iisModel>`

       Execute::

        option <solver>_options "iisfind=1";
        option presolve 0;  # else the model could be oversimplified
        solve;
        display c1.iis, c2.iis, c3.iis, c4.iis;

       Output (HiGHS 1.15.1):

       .. code-block:: shell

          HiGHS 1.15.1:   iis:find = 1
          HiGHS 1.15.1: infeasible problem

          suffix iis symbolic OUT;

          c1.iis = mem
          c2.iis = mem
          c3.iis = mem
          c4.iis = non

       AMPL's presolve runs before the solver sees the model. It can fix
       variables and remove constraints that it resolves, and these
       deductions are not part of the IIS: an IIS of the presolved model
       can look smaller than the conflict in the model as written.
       ``option presolve 0;`` gives an IIS in terms of the original
       constraints and bounds.

An IIS shows which constraints conflict, not by how much. To measure the
violation, or to choose which constraints should give way, use a
:ref:`feasibility relaxation <feasibilityrelaxation>` with penalties.
See `AMPL Colab notebooks on IIS <https://colab.ampl.com/tags/iis.html>`__.


MIP-only features
=================


.. _returnMIPgap:

Return MIP gap
--------------

The MIP gap describes how far the reported solution for the MIP model is from the
best bound found. It is defined as:

:math:`absgap = | objective - bestbound |`

:math:`relmipgap = absgap / | objective |``

It gives a measure of how far the current solution is from the
theoretical optimum.
The AMPL option controls whether to return mipgap suffixes or include mipgap values 
in the solve_message. Returned suffix values are ``+Infinity`` if no integer-feasible 
solution has been found, in which case no mipgap values are reported in the solve_message.

.. list-table::
   :header-rows: 0

   * - **Option**
     - ``mip:return_gap``
   * - **Applicability**
     - MIP models
   * - **Input**
     - None
   * - **Output**
     - Additional text in ``solve_message`` and suffixes:

       * ``relmipgap`` on objective and problem
       * ``absmipgap`` on objective and problem
   * - **Values**
     - Sum of:

       * **0** - Do not report gaps
       * **1** - Return .relmipgap suffix (relative to ``|obj|``)
       * **2** - Return .absmipgap suffix (absolute mipgap)
       * **4** - Suppress mipgap values in solve_message
   * - **Example**
     - Use :ref:`this model <nQueensModel>`

       Execute::

         # 3 = return both absolute and relative MIP gap, and also report them
         # in the solve_message
         option <solver>_options "return_mipgap=3";
         solve;

         display max_queens.relmipgap, max_queens.absmipgap;
         display Initial.relmipgap, Initial.absmipgap;

       Output:

       .. code-block:: bash

          x-Gurobi 9.5.2: mip:return_gap=3
          x-Gurobi 9.5.2: optimal solution; objective 10

          suffix absmipgap OUT;
  
          max_queens.relmipgap = 0
          max_queens.absmipgap = 0
          Initial.relmipgap = 0
          Initial.absmipgap = 0



.. _returnBestBound:

Return best dual bound
----------------------

The best dual bound (on the objective) represents what is the currently 
proven best value that the objective value can assume. Usually solvers terminate
when the current solution is close enough to the best bound.

This option controls whether to return suffix .bestbound for the best known MIP dual
bound on the objective value. The returned value is -Infinity for minimization
problems and +Infinity for maximization problems if there are no integer 
variables or if a dual bound is not available.

.. list-table::
   :header-rows: 0

   * - **Option**
     - ``mip:bestbound``
   * - **Applicability**
     - MIP models
   * - **Input**
     - None
   * - **Output**
     - Suffix:

       * ``bestbound`` on objective
   * - **Values**
     - Sum of:

       * **0** - No (default)
       * **1** - Yes
   * - **Example**
     - Use :ref:`this model <nQueensModel>`

       Execute::

            option <solver>_options "mip:bestbound=3";
            solve;
            display max_queens.bestbound, Initial.bestbound;

       Output:

       .. code-block:: shell

            x-Gurobi 9.5.2: mip:bestbound=1
            x-Gurobi 9.5.2: optimal solution; objective 10
            
            max_queens.bestbound = 10
            Initial.bestbound = 10

.. _lazyConstraints:

Lazy constraints and user cuts
------------------------------

The solution process of a MIP model can be helped by further specifying its structure.
Specifically, constraints can be marked as ``lazy`` or as ``user cuts``.
Such constraints are not included initially, then:

``Lazy constraints`` are pulled in when a feasible solution is found; if the solution violates
them, it is cut off. They are integral part of the model, as they can cut off integer-feasible 
solutions.

``User cuts`` are pulled in also, but they can only cut off relaxation solutions; they are
consider redundant in terms of specifying integer feasibility.

This option controls whether to recognize the suffx ``lazy`` on constraints, which should then be 
positive to denote a lazy constraint and negative to mark a contraint as a user cut.


.. list-table::
   :header-rows: 0

   * - **Option**
     - ``mip:lazy``
   * - **Applicability**
     - MIP models
   * - **Input**
     - Suffix:

       * ``lazy`` on constraints (>0 for lazy constraint, <0 for user cuts) 
   * - **Output**
     - None
  
   * - **Values**
     - Sum of:

       * **0** - No
       * **1** - Accept >0 values to denote lazy constraints
       * **2** - Accept <0 values to denote user cuts
       * **3** - Accept both (default)
   * - **Example**
     - For the model

       .. code-block:: ampl

            var x integer >= 0, <= 10;
            var z >= 0, <= 10;
            maximize Profit: 5*x + 4*z;
            subject to c1: 6*x + 4*z <= 24;
            subject to c2: x + 2*z <= 7;
            subject to c3: x + z <= 8;     # redundant: implied by c1 and the bounds

       mark ``c1`` as a lazy constraint and the redundant ``c3`` as a user cut
       (a user cut must be redundant, since it might never be pulled in):

       .. tab-set::

          .. tab-item:: Python

             .. code-block:: python

                ampl.option["presolve"] = 0   # keep AMPL from removing c3
                ampl.eval("suffix lazy IN; let c1.lazy := 1; let c3.lazy := -1;")
                ampl.solve(solver="gurobi", gurobi_options="mip:lazy=3")

          .. tab-item:: AMPL

             .. code-block:: ampl

                option presolve 0;  # keep AMPL from removing c3
                suffix lazy IN;
                let c1.lazy := 1;   # lazy constraint
                let c3.lazy := -1;  # user cut
                option gurobi_options 'mip:lazy=3';
                solve;

       Output:

       .. code-block:: text

            Gurobi 13.0.3: optimal solution; objective 21
            2 simplex iterations
            1 branching node



.. _varPriorities:

Variable priorities
-------------------

Solution of MIP models via branch and bound can often be helped by providing
preferences on which variables to branch on. Those can be specified in AMPL via the suffix 
``priority``.

This option controls whether to read those values and use them in the solution process.

.. list-table::
   :header-rows: 0

   * - **Option**
     - ``mip:priorities``
   * - **Applicability**
     - MIP models
   * - **Input**
     - Suffix:

       * ``priority`` on variables 
   * - **Output**
     - None
   * - **Values**
     - Values:

       * **0** - Ignore priorities
       * **1** - Read priorities (default)
   * - **Example**
     - For the model shown under :ref:`lazyConstraints`, give ``x`` a higher
       branching priority (the suffix must be declared first):

       .. tab-set::

          .. tab-item:: Python

             .. code-block:: python

                ampl.eval("suffix priority IN; let x.priority := 5;")
                ampl.solve(solver="gurobi", gurobi_options="mip:priorities=1")

          .. tab-item:: AMPL

             .. code-block:: ampl

                suffix priority IN;
                let x.priority := 5;
                option gurobi_options 'mip:priorities=1';
                solve;

       Output:

       .. code-block:: text

            Gurobi 13.0.3: optimal solution; objective 21
            2 simplex iterations
            1 branching node




.. _fixedModel:

Fixed model (return basis for MIP)
----------------------------------

At the end of the solution process for a MIP model, a continuous relaxation of the model
with all the integer variables fixed at their integer-optimum value. Some continuous variables
can also be fixed to satisfy SOS or general constraints.
The model can therefore be solved without these types of restrictions to calculate a basis,
dual values or sensitivity information that wouldn't normally be available for MIP problems.

This option controls if to generate and solve the fixed model after solving the integer problem.

COPT, MOSEK, HiGHS, and SCIP emulate this operation for linear algebraic
models by fixing all integer columns to an integer-feasible incumbent and
solving a separate continuous model. The incumbent need not be proven optimal.
SOS, piecewise-linear, logical, and nonlinear inputs are not supported by
this initial emulation. Duals describe the fixed continuous problem and are
not MIP shadow prices. Basis statuses can differ across solvers, especially
for fixed variables and degenerate solutions. Sensitivity is available only
when supported by the driver and requested with ``alg:sens``.

The supplementary solve preserves the MIP status, bounds, gaps, pool, and
statistics. If successful, the reported primal and objective values correspond
to the fixed solution; continuous variables may move. If unsuccessful, the
MIP solution is retained, supplementary duals/basis/sensitivity are omitted,
and the solve message explains the failure.

``mip:basis:timelimit`` specifies a separate time limit in seconds, and
``mip:basis:iterlimit`` specifies a separate iteration limit. Both default
to -1 (independent solver defaults). For emulation, zero skips the fixed solve.
COPT uses simplex by default; an explicit iteration limit selects barrier
with crossover and counts barrier iterations. HiGHS, MOSEK, and SCIP use
simplex. These options also apply to native fixed-model solves in Gurobi,
CPLEX, and Xpress.

.. list-table::
   :header-rows: 0

   * - **Option**
     - ``mip:basis``
   * - **Applicability**
     - MIP models
   * - **Input**
     - None

   * - **Output**
     - Suffixes:
  
       * Constraint dual values
       * ``sstatus`` on variables and constraints
       * See :ref:`sensitivityanalysis` if requested
  
   * - **Values**
     - Values

       * **0** - No (default)
       * **1** - Yes
   * - **Example**
     - For the model shown under :ref:`lazyConstraints`, solve the MIP, then the
       fixed model, and read its duals and basis status:

       .. tab-set::

          .. tab-item:: Python

             .. code-block:: python

                ampl.solve(solver="gurobi", gurobi_options="mip:basis=1")
                print(ampl.get_output("display c1.dual, c2.dual, c3.dual, x.sstatus, z.sstatus;"))

          .. tab-item:: AMPL

             .. code-block:: ampl

                option gurobi_options 'mip:basis=1';
                solve;
                display c1.dual, c2.dual, c3.dual, x.sstatus, z.sstatus;

       Output:

       .. code-block:: text

            c1.dual = 1
            c2.dual = 0
            c3.dual = 0
            x.sstatus = low
            z.sstatus = bas


.. _plateauStop:

Plateau stop (stall-based MIP termination)
-------------------------------------------

For long-running MIP searches it is often useful to give up once the
solver is spending a lot of time without making meaningful progress,
rather than waiting for a hard time or gap limit. This feature stops
the MIP search once the incumbent objective has not improved by at
least ``mip:plateau:abstol`` (absolute) or ``mip:plateau:reltol``
(relative to the current incumbent) for ``mip:plateau:time`` seconds.

The check only starts after an initial grace period of
``mip:plateau:warmup`` seconds after the solve begins, so that the
absence of a first (or an early) incumbent does not immediately count
as a plateau. (Solvers that also support :ref:`plateauStopBound` offer
a second, gap-based way to end this grace period early -- see below.)

For the algorithm behind this option see :ref:`plateauStopTheory`.

.. list-table::
   :header-rows: 0

   * - **Option**
     - ``mip:plateau:time``, ``mip:plateau:abstol``, ``mip:plateau:reltol``,
       ``mip:plateau:warmup``, ``mip:plateau:log``
   * - **Applicability**
     - MIP models, for solvers that support it (see :ref:`support-by-solvers`)
   * - **Input**
     - None
   * - **Output**
     - None; the solve terminates early, similarly to a time or gap limit.
       If ``mip:plateau:log=1``, a status line is also printed to stdout
       on every native callback report.
   * - **Values**
     - * ``mip:plateau:time`` - seconds without sufficient improvement
         before stopping; **0** (default) disables the feature
       * ``mip:plateau:abstol`` - minimum absolute objective improvement
         counted as progress; default **0** (any improvement, however
         small, counts)
       * ``mip:plateau:reltol`` - minimum relative objective improvement
         (fraction of the current incumbent) counted as progress;
         default **0**
       * ``mip:plateau:warmup`` - grace period in seconds before the
         plateau: check starts; default **0**
       * ``mip:plateau:log`` - **0** (default, silent) or **1**: print
         the current plateau status (value, baseline, time since last
         progress, whether the report counted as progress) on every
         callback report used by ``mip:plateau:time``
   * - **Example**
     - .. admonition:: mip:plateau:abstol and mip:plateau:reltol combine with OR, not AND

          Progress is counted if *either* tolerance is cleared
          (``absDelta > abstol || relDelta > reltol``). Since
          ``mip:plateau:abstol`` defaults to **0**, leaving it unset while
          only setting ``mip:plateau:reltol`` does **not** enforce the
          relative threshold: any nonzero absolute change already
          clears ``absDelta > 0``, so the relative tolerance never
          becomes the binding condition. To make a relative threshold
          actually bind, also raise ``mip:plateau:abstol`` above the
          absolute-improvement floor you're willing to ignore.

       ::

          option <solver>_options "mip:plateau:time=30 mip:plateau:abstol=1e-6 mip:plateau:reltol=0.001";
          solve;

       Stops the search if the incumbent has not improved by at least
       0.1% (or, failing that, by at least ``1e-6`` in absolute terms)
       for 30 seconds -- here ``mip:plateau:abstol`` is set small enough
       that it only matters near-zero objectives, so
       ``mip:plateau:reltol`` is effectively the binding criterion for
       any incumbent of realistic magnitude.

       ::

          option <solver>_options "mip:plateau:time=30 mip:plateau:log=1";
          solve;

       With both tolerances left at their default of 0 (any improvement
       at all resets the timer), prints a line like the following on
       every reported incumbent::

          MP Plateau [incumbent]: current=145.2 previous=150 progress=no elapsed=8.1s (limit=30.0s)


.. _plateauStopBound:

Plateau stop including MIP gap progress
-------------------------------------------

By default, :ref:`plateauStop` only considers new incumbent solutions
as progress. Some solvers can also report the current MIP gap from the
same (or an additional) native callback; for those,
``mip:plateau:absgaptol`` and ``mip:plateau:relgaptol`` each
independently add a *gap* progress channel: if set to a value greater
than 0, the plateau timer also resets whenever the absolute /
relative MIP gap shrinks by at least that amount, even while the
incumbent stays fixed. Unlike ``mip:plateau:abstol``/``mip:plateau:reltol``
(whose default of **0** means "any change counts"), both gap options
are opt-in: **0** (the default) means that channel isn't tracked at
all. Set one, the other, or both; whichever channels are active
(incumbent, absolute gap, relative gap) contribute to the same shared
timer via a logical OR -- any one of them making sufficient progress
resets it, not a requirement that all of them advance together.

These solvers also get a second, gap-based way to end the
:ref:`plateauStop` warmup grace period early, via
``mip:plateau:warmup:relgap``/``mip:plateau:warmup:absgap``: the grace
period ends as soon as *either* the time-based ``mip:plateau:warmup``
elapses *or* the reported gap first reaches one of these two
thresholds, whichever comes first. Solvers that only support
:ref:`plateauStop` (not this feature) never see a live gap value at
all, so these two options only exist, and only ever matter, alongside
the two gap-progress options above.

All four of these options, and the feature that makes them available
at all, are only valid for solvers that support it -- see
:ref:`support-by-solvers`.

.. list-table::
   :header-rows: 0

   * - **Option**
     - ``mip:plateau:warmup:relgap``, ``mip:plateau:warmup:absgap``,
       ``mip:plateau:absgaptol``, ``mip:plateau:relgaptol``
   * - **Applicability**
     - MIP models, for solvers that support it (see :ref:`support-by-solvers`)
   * - **Input**
     - None
   * - **Output**
     - None
   * - **Values**
     - * ``mip:plateau:warmup:relgap`` / ``mip:plateau:warmup:absgap`` -
         relative / absolute MIP gap at which the :ref:`plateauStop`
         warmup grace period ends early; default **0** (disabled --
         only the time-based ``mip:plateau:warmup`` applies)
       * ``mip:plateau:absgaptol`` - **0** (default, disabled) or a value
         greater than 0: also treat an absolute-gap decrease of at
         least this amount (in raw objective units, matching
         ``mip:bestbound``'s units) as progress
       * ``mip:plateau:relgaptol`` - **0** (default, disabled) or a value
         greater than 0: also treat a relative-gap decrease of at
         least this amount as progress
   * - **Example**
     - ::

          option <solver>_options "mip:plateau:time=30 mip:plateau:abstol=15 mip:plateau:relgaptol=0.01";
          solve;

       Stops the search if the incumbent has not improved by at least
       15 (in raw objective units) *and* the relative gap has not
       narrowed by more than 0.01 (one percentage point) for 30
       seconds -- here ``mip:plateau:abstol=15`` is set explicitly (its
       default of 0 would otherwise make any incumbent change at all
       count as progress, per the OR-not-AND note above); the
       incumbent and the relative-gap channels are both live, and
       either can independently reset the timer.


* Round


Reference models
================
.. toctree::
   :maxdepth: 2

    Reference models <models>


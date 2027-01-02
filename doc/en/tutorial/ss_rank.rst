.. _tutorialssrank:

How many states does a probe see? (C and Python, Sakurai-Sugiura method)
-------------------------------------------------------------------------

With several right-hand sides the Sakurai-Sugiura method returns a degenerate eigenvalue several times,
and the weights of these copies are meaningful only as a sum (:ref:`tutorialss`, :ref:`tutorialblock`).
``komega_ss_diagnose`` (reference: :ref:`ssdiagnose`; background: :ref:`ssalgorithm`)
takes this sum and gives its singular values and its rank:
the number of states of the eigenvalue which the chosen vectors see.
The example ``example/c/residue_rank.c`` (installed to ``install_dir/share/komega/example/c/``)
and its Python counterpart ``example/python/residue_rank.py`` apply it to a case where the answer is known
and check every number against a dense diagonalization.

The model is the antiferromagnetic Heisenberg ring of 8 sites
(:math:`S = 1/2`, :math:`J = 1`, periodic, total :math:`S^z = 0`: 70 states).
Its excitation at :math:`E - E_0 = 1.1923549` is doubly degenerate.
For a selection of sites :math:`i_1, i_2, \ldots` (counted from 0) the vectors are

.. math::

   {\boldsymbol v}_a = {\hat S}^z_{i_a} | {\rm gs} \rangle ,

the same on both sides (:math:`{\boldsymbol u}_a = {\boldsymbol v}_a`), so that the residue of the doublet is
:math:`R = V^\dagger {\hat P}_E V`. The circle has the center 1.19 and the radius 0.1 in :math:`E - E_0`
and contains only the doublet.

Building and running
~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   $ cp -r install_dir/share/komega/example/c work
   $ cd work
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas LAPACK_LIBS= run_rank

(see :ref:`tutorialss` for ``LAPACK_LIBS``).
``make check`` in the build directory of the library also builds and runs this example.
The output is

.. code-block:: none

   dimension 70, E0 = -3.6510934089, 2 eigenvalues inside the circle at E - E0 = 1.1923549

   # sites  poles clusters rank  singular values of the summed residue  |R - R_ref|  rank of the input  weight in the circle / total
   {0}          1        1    1  1.847577e-02                   3.8e-16          1               0.073903
   {0,1}        2        1    2  3.154012e-02 5.411429e-03      8.8e-16          2               0.073903
   {0,4}        1        1    1  3.695155e-02 8.064391e-19      5.9e-16          2               0.073903

   # sites {0,1}:  nq nmom    tol  Hankel rank  poles  rank   |E - E_ref|   |tr R - tr R_ref|
                   8    2  1e-12            4      2   (2 clusters)
                   8    4  1e-12            8      2     2       3.9e-12             2.7e-08
                  16    4  1e-12            7      2     2       2.6e-14             2.8e-15
                  32    8  1e-12            4      2     2       2.7e-14             1.1e-15
                  64   16  1e-12            2      2     2       2.6e-14             8.6e-16
                  32    8  1e-06            2      2     2       2.7e-14             1.1e-15
                  32    8  1e-02            2      2     2       2.7e-14             1.1e-15
   OK

(measured with gfortran / gcc 13 and OpenBLAS on aarch64; on x86-64 the numbers agreed to the digits shown
except for those at the rounding level: the columns of the differences and the second singular value of {0,4}).
The program ends with ``OK`` and the exit status 0 only if, for each selection,
there is one cluster at the reference energy with the expected rank
and its summed residue agrees with the reference within :math:`10^{-8}`.

The reference
~~~~~~~~~~~~~

The Hamiltonian is built as a dense matrix, and all its eigenvalues and eigenvectors are computed
in the example itself by Jacobi rotations (no library routine, so that the reference is independent of
the libraries under test; the Python version uses ``numpy.linalg.eigh``).
This gives :math:`E_0`, the ground state, the two states inside the circle and the reference
:math:`R_{\rm ref} = V^\dagger {\hat P}_E V`.

.. literalinclude:: ../../../example/c/residue_rank.c
   :language: c
   :start-after: [model]
   :end-before: [model-end]

The response matrix and the diagnosis
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``g`` is computed as in :ref:`tutorialss`, with one run of the shifted BiCG solver for each right-hand side,
all the quadrature points at once:

.. literalinclude:: ../../../example/c/residue_rank.c
   :language: c
   :start-after: [response]
   :end-before: [response-end]

``komega_ss_eig`` gives the poles and ``komega_ss_diagnose`` the clusters.
The two tolerances of the diagnosis are separate numbers, to be reported with the result:
``dist`` (here :math:`10^{-6}`, in the units of the energy) decides which poles are summed,
``rank_tol`` (here :math:`10^{-6}`, relative to the largest singular value) decides the rank of the sum.

.. literalinclude:: ../../../example/c/residue_rank.c
   :language: c
   :start-after: [diagnose]
   :end-before: [diagnose-end]

Reading the first table
~~~~~~~~~~~~~~~~~~~~~~~

.. csv-table::
   :header: "sites", "poles", "rank of the residue", "singular values of :math:`R`", "rank of the input :math:`V^\\dagger V`"

   {0}, 1, 1, 0.018476, 1
   "{0, 1}", 2, 2, "0.031540, 0.0054114", 2
   "{0, 4}", 1, 1, "0.036952, (0)", 2

-  **{0}**: one vector can see one combination of the two states only. The rank is 1 although the degeneracy is 2.
-  **{0, 1}**: both states are seen. ``komega_ss_eig`` returns two poles at the same energy;
   each of them alone has a residue of rank 1 which depends on rounding errors,
   and only their sum has the two singular values of the reference.
-  **{0, 4}**: the two vectors are independent (the Gram matrix :math:`V^\dagger V` has the singular values
   0.2997 and 0.2003), but their projections onto the doublet are proportional: the rank at this pole is 1.
   The fall of the rank comes from this pole, not from a dependence of the input.
   The last but one column of the output separates the two cases.
-  The rank is a lower bound of the degeneracy (1, 2, 1 for the degeneracy 2).
   With other probes it could also be 0. An example is the level at :math:`E - E_0 = 0.9514653`:
   it lies outside the circle used here, but it would not be found with a circle around it either,
   and it does not enter the moments from outside, because :math:`{\hat S}^z_i | {\rm gs} \rangle`
   has no component in it (in the reference diagonalization).
-  **Sum rule.** The last column is :math:`{\rm tr}\, R / {\rm tr}\, V^\dagger V = 0.0739`:
   the doublet carries 7.4 % of the total weight
   :math:`\sum_a \langle {\rm gs} | ({\hat S}^z_{i_a})^2 | {\rm gs} \rangle = n_l / 4`. The number refers to the circle :math:`|E - E_0 - 1.19| < 0.1`;
   the remaining 92.6 % belong to eigenvalues outside it.

Dependence on the parameters
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The second table repeats the calculation of {0, 1} with other numbers of quadrature points ``nq``
and of moments ``nmom`` and other cut-offs ``tol`` of ``komega_ss_eig``.

.. literalinclude:: ../../../example/c/residue_rank.c
   :language: c
   :start-after: [sensitivity]
   :end-before: [sensitivity-end]

-  ``nq = 8, nmom = 2``: **a wrong answer with a status of 0.** Two clusters of rank 1 appear in place of one of rank 2
   (at 1.1922952 and 1.1923553: the degenerate level looks like a pair split by :math:`6 \times 10^{-5}`;
   the sum of the two residues still agrees with the reference within :math:`10^{-6}`).
   The visible levels outside the circle (1.5059450 and 0.5226743, at 3.2 and 6.7 radii from the center)
   are not damped enough by 8 points, and the Hankel matrix of size 4 has no room for them:
   its rank equals its size, which is the only warning.
-  ``nq = 8, nmom = 4``: one cluster of rank 2, but only just. Its position (the pole with the largest residue)
   agrees with the reference to :math:`4 \times 10^{-12}`, while the second pole is :math:`7 \times 10^{-7}` away,
   just below ``dist`` (this is ``spread``), and the weight is wrong by :math:`3 \times 10^{-8}`;
   the rank of the Hankel matrix again equals its size (8).
-  From ``nq = 16`` on, position and weight agree with the reference to :math:`10^{-13}` or better,
   and the rank of the Hankel matrix falls towards 2 as the poles outside are damped.
-  The cut-off ``tol`` of ``komega_ss_eig`` between :math:`10^{-12}` and :math:`10^{-2}` changed nothing here:
   the two singular values of the Hankel matrix which belong to the doublet are far above it.

In an application there is no reference: repeat the calculation with other ``nq``, ``nmom`` and ``tol``
and compare positions, summed residues and ranks.

What the diagnosis cannot tell
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The Python version prints two more tables (same machine):

.. code-block:: none

   # sites {0,1}, one bond 1 + delta, dist = 1e-06:
   #   delta   true splitting  poles  clusters  ranks   spread        gap
       0e+00        1.332e-15      2         1  2       3.4e-14        inf
       1e-08        2.451e-10      2         1  2       2.5e-10        inf
       1e-06        2.451e-08      2         1  2       2.5e-08        inf
       1e-05        2.451e-07      2         1  2       2.5e-07        inf
       1e-04        2.446e-06      2         2  1 1     0.0e+00    2.4e-06
       1e-03        2.393e-05      2         2  1 1     0.0e+00    2.4e-05

   # sites {0,4}:  threshold of the solver  poles  sv(2)/sv(1)   rank with tol = 1e-6, 1e-9, 1e-12
                                   1e-13      1      3.7e-17   1, 1, 1
                                   1e-06      1      4.8e-17   1, 1, 1
                                   1e-04      2      2.5e-08   1, 2, 2

-  **Close but different eigenvalues.** Changing one bond to :math:`1 + \delta` splits the doublet.
   ``komega_ss_eig`` resolved the two poles down to a splitting of :math:`2 \times 10^{-10}`,
   but with ``dist`` :math:`= 10^{-6}` every pair closer than that is one cluster of rank 2,
   exactly as the degenerate doublet. Only ``spread`` differs (the splitting, against :math:`3 \times 10^{-14}`).
   A rank of 2 therefore means "two states within ``dist``", not "a doubly degenerate level".
   For larger splittings the two clusters have the rank 1 and ``gap`` is the splitting.
-  **A rank threshold below the noise.** For {0, 4} the exact second singular value is 0.
   With a convergence threshold of :math:`10^{-4}` in the solver it is :math:`2.5 \times 10^{-8}` of the first one
   (and a second pole appears): ``rank_tol`` :math:`= 10^{-6}` still gives the rank 1,
   :math:`10^{-9}` and :math:`10^{-12}` give 2. Nothing signals it; look at the singular values.
   With a threshold of :math:`10^{-2}` the same calculation returned 13 poles, all with a status of 0.
-  **Position of the circle.** Moving the circle so that the doublet lies at 0.9, 0.99 and 0.999 radii from the center
   did not change the result (errors below :math:`3 \times 10^{-12}` with ``nq = 16, nmom = 4``);
   at 1.001 radii it is outside and no pole is returned. The weight in the circle therefore jumps
   when the boundary crosses an eigenvalue: do not let it pass close to one.

Python
~~~~~~

``komega.ss_diagnose`` is the same routine (``member`` is counted from 0, ``gap`` is ``inf`` without another cluster):

.. literalinclude:: ../../../example/python/residue_rank.py
   :language: python
   :start-after: [diagnose]
   :end-before: [diagnose-end]

.. code-block:: bash

   $ python3 install_dir/share/komega/example/python/residue_rank.py

It needs Python 3 with NumPy and the shared libraries
(``KOMEGA_LIB``, ``KOMEGA_BLAS`` and ``KOMEGA_LAPACK`` select them as in :ref:`tutorialpython`).
The script takes ``komega.py`` from ``install_dir/share/komega/python``, relative to its own location;
for a copy of the script elsewhere set ``PYTHONPATH=install_dir/share/komega/python``.
It prints the two tables of the C program and the two above.

Summary
~~~~~~~

-  Sum the residues of the copies of a pole before looking at ranks; ``komega_ss_diagnose`` does it.
-  Report ``dist`` and the rank threshold with the result, and check ``spread`` :math:`\ll` ``dist`` :math:`\ll` ``gap``.
-  The rank is a lower bound of the degeneracy and depends on the probes;
   compare it with the rank of the Gram matrix of the probes.
-  A rank of 2 or more does not prove a degeneracy: it is compatible with different eigenvalues closer than ``dist``.
-  The numbers are as good as ``g`` and as the poles of ``komega_ss_eig``:
   tight convergence in the solver, a Hankel rank below ``nl*nmom``, and a repetition with other parameters.

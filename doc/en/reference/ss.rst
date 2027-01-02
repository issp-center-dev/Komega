.. _ss:

Sakurai-Sugiura method (libkomega_ss)
-------------------------------------

The following two routines compute the eigenvalues of :math:`{\hat H}` inside a circle
on the complex plane and their weights
from the projected solutions of the shifted solvers (see :ref:`ssalgorithm`).
A third one, ``komega_ss_diagnose`` (:ref:`ssdiagnose`), sums the weights of the copies of each eigenvalue
and gives the rank of the sum.
They are in a separate library, ``libkomega_ss``, which has to be linked
in addition to ``libkomega`` (``-lkomega_ss -lkomega``) and which needs LAPACK.
The Fortran module is ``komega_ss``; the prototypes for C/C++ are in ``komega.h``.
These routines keep no internal state and do not communicate:
they can be called at any time and, in an MPI program, on any process
(the input ``g`` must be the globally reduced projection).

The procedure is as follows.

#. Get the quadrature points ``z(1:nq)`` on the circle with ``komega_ss_points``.
#. Solve :math:`(z_j - {\hat H}) {\boldsymbol x}_j = {\boldsymbol v}_b` for all the points at once
   with ``komega_bicg_*`` or ``komega_cocg_*`` (``nz = nq``, the shifts are ``z``),
   with the projection ``r_l(a)`` :math:`= {\boldsymbol u}_a^\dagger {\boldsymbol r}` (``a = 1, ..., nl``).
   For the block version (``nl > 1``) repeat this for the right-hand sides
   :math:`{\boldsymbol v}_1, \ldots, {\boldsymbol v}_{nl}`.
   The projected solutions ``x(1:nl,1:nq)`` are ``g(1:nl,b,1:nq)``.
#. Call ``komega_ss_eig``.
#. Optionally call ``komega_ss_diagnose`` with the result.

komega_ss_points
~~~~~~~~~~~~~~~~

Syntax

   Fortran

   .. code-block:: fortran

       CALL komega_ss_points(nq, center, radius, z)

   C/C++

   .. code-block:: c

       komega_ss_points(&nq, &center, &radius, z);

Parameters

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nq
   ..

      The number of the quadrature points; 16 - 32 when the eigenvalues are well separated
      from the circle, more (e.g. 64 - 128) when many eigenvalues lie close to it.
      More points do not increase the number of the matrix-vector products per iteration of the solver
      (see :ref:`tutorialss`).

   .. code-block:: fortran

      COMPLEX(8),INTENT(IN) :: center
      REAL(8),INTENT(IN) :: radius
   ..

      The center :math:`\gamma` and the radius :math:`\rho` of the circle.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: z(nq)
   ..

      The quadrature points
      :math:`z_j = \gamma + \rho \exp[2 \pi i (j - 1/2) / n_q]`.

komega_ss_eig
~~~~~~~~~~~~~

Syntax

   Fortran

   .. code-block:: fortran

       CALL komega_ss_eig(nq, nl, center, radius, g, nmom, tol, neig, eig, weight, status)

   C/C++

   .. code-block:: c

       komega_ss_eig(&nq, &nl, &center, &radius, g, &nmom, &tol, &neig, eig, weight, status);

Parameters

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nq
      COMPLEX(8),INTENT(IN) :: center
      REAL(8),INTENT(IN) :: radius
   ..

      The same values as those given to ``komega_ss_points``.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nl
   ..

      The number of the projection vectors and of the right-hand sides.
      ``1`` is the ordinary method. With ``nl > 1`` (block version),
      eigenvalues up to ``nl``-fold degeneracy are resolved.

   .. code-block:: fortran

      COMPLEX(8),INTENT(IN) :: g(nl,nl,nq)
   ..

      ``g(a,b,j)`` :math:`= {\boldsymbol u}_a^\dagger (z_j - {\hat H})^{-1} {\boldsymbol v}_b`.
      In C/C++ (indices from 0) this element is ``g[a + nl*(b + nl*j)]``,
      and ``weight(a,b,i)`` below is ``weight[a + nl*(b + nl*i)]``.

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nmom
   ..

      The number of the (block) moments. The size of the Hankel matrices is ``nl*nmom``,
      which must be larger than the number of the eigenvalues inside and near the circle.
      ``2*nmom`` must not exceed ``nq``.

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: tol
   ..

      The singular values of the Hankel matrix which are not larger than
      ``tol`` times the largest one are dropped (:math:`0 \le` ``tol`` :math:`< 1`; e.g. ``1d-12``).
      The Hankel matrix is that of ``g(a,b,:)`` multiplied by :math:`2^{p_a + q_b}`.
      The integers :math:`p_a`, :math:`q_b` are chosen so that the non-zero elements are of the order one
      (they minimize the sum of :math:`(\log_2 |g_{ab}| + p_a + q_b)^2`,
      :math:`|g_{ab}|` being the largest element of ``g(a,b,:)``, and are rounded to integers).
      Therefore the result does not depend on the lengths of
      :math:`{\boldsymbol u}_a` and :math:`{\boldsymbol v}_b`.
      Whatever ``tol`` is, the singular values which are not larger than
      ``nl*nmom`` :math:`\times` ``(2*nmom+2)`` :math:`\times \varepsilon \times g_{\rm max}`
      are dropped as well (:math:`\varepsilon`: the machine epsilon,
      :math:`g_{\rm max}`: the largest element of the scaled ``g``).
      This is the level of the rounding error of the moments: ``tol = 0`` means this level.
      If all the moments are below it (for example when ``g`` is a constant),
      the rank and ``neig`` are 0;
      an eigenvalue outside the circle which is not negligible (see Remarks) still counts in the rank.
      A pole whose residue is below this level relative to the other elements
      of the scaled ``g`` cannot be found.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: neig
   ..

      The number of the eigenvalues found inside the circle.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: eig(nl*nmom)
   ..

      The eigenvalues (the first ``neig`` elements) in the ascending order of the real part.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: weight(nl,nl,nl*nmom)
   ..

      ``weight(a,b,i)`` is the residue of ``g(a,b)`` at ``eig(i)``;
      for a Hermitian :math:`{\hat H}` it is
      :math:`\langle {\boldsymbol u}_a | \phi_i \rangle \langle \phi_i | {\boldsymbol v}_b \rangle`
      with the eigenvector :math:`\phi_i`.
      A degenerate eigenvalue appears as many times as it is resolved
      (once with ``nl = 1``), and only the sum of the weights of its copies is meaningful.
      ``komega_ss_diagnose`` (:ref:`ssdiagnose`) computes this sum and its rank.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: status(2)
   ..

      ``status(1)``: ``0`` for success, ``1`` if an argument is invalid,
      ``2`` if LAPACK failed or a result overflowed, and ``3`` if NaN or Inf is in the input.
      ``neig`` is 0 unless ``status(1)`` is 0.

      ``status(2)``: the numerical rank of the Hankel matrix.
      If it equals ``nl*nmom``, the Hankel matrix may be too small
      and ``nmom`` (or ``nl``) should be increased.

Remarks

-  An eigenvalue outside the circle at the scaled distance
   :math:`|\xi| = |\lambda - \gamma| / \rho > 1` still enters the moments
   with the factor :math:`1 / (1 + \xi^{n_q})`.
   Those close to the circle therefore use up a part of the ``nl*nmom`` dimensions;
   they are computed as well and then discarded.
   Choose the circle so that its boundary does not pass close to an eigenvalue.
-  The eigenvectors are not computed.
-  The accuracy is limited by that of ``g``: use a tight convergence threshold in the solver.
-  No error code tells that ``nmom`` or ``nq`` is too small.
   The result must not be trusted when ``status(2)`` equals ``nl*nmom``;
   compare the eigenvalues obtained with other ``nmom`` and ``nq``.
   :ref:`tutorialss` shows this with an example.
-  **The accuracy can fall with the number of eigenvalues inside the circle, and nothing signals it.**
   The following numbers were measured for a model given exactly,

   .. math::

      g_{ab}(z) = \sum_i \frac{a^{(i)}_a a^{(i)*}_b}{z - \lambda_i},

   on the circle of center 0 and radius 1 with ``nq`` = 128, ``nmom`` = 32 and ``tol`` = :math:`10^{-12}`,
   for real :math:`\lambda_i` at equal distances from -0.8 to 0.8.
   For ``nl`` = 1 all the weights are 1; for ``nl`` > 1 the components of :math:`{\boldsymbol a}^{(i)}`
   are independent complex normal random numbers of unit variance, and the median of five sets is given.
   The table shows the largest error of the eigenvalues in units of the radius,
   against the number of eigenvalues per channel (their number divided by ``nl``).
   These are measurements for this model, not bounds for other problems.

   .. csv-table::
      :header: "eigenvalues per channel", "``nl`` = 1", "``nl`` = 2", "``nl`` = 3", "``nl`` = 4"

      2, 4e-16, 1e-15, 1e-15, 4e-15
      4, 8e-15, 2e-13, 1e-12, 2e-13
      6, 1e-12, 2e-11, 5e-11, 8e-11
      8, 1e-10, 5e-09, 5e-09, 2e-08
      10, 2e-08, 6e-07, 2e-06, 4e-06

   In these runs:

   -  the error grew by about one digit for each further eigenvalue per channel;
   -  the relative errors of the weights were 1 to 40 times the errors of the eigenvalues;
   -  ``status(1)`` was 0, and the rank ``status(2)`` was the number of eigenvalues, below ``nl*nmom``;
   -  the pairs (``nq``, ``nmom``) = (32, 8), (64, 16), (64, 32), (128, 64) and (256, 64)
      (those with ``nl*nmom`` larger than the number of eigenvalues) gave the same medians within a factor of 4.
      With ``nmom`` = 64, one of the 40 eigenvalues of the last row for ``nl`` = 4 was not returned
      in two of the five sets (rank 39, error of 4e-02).

   With ``nl`` = 1, 12 eigenvalues gave 3e-06; with 14 and 16 eigenvalues only 13 and 14 were returned
   (errors of 6e-02 and 7e-02).
   Variations of the case of 8 eigenvalues with ``nl`` = 1 (1e-10 in the table):

   -  eigenvalues from :math:`-s` to :math:`s`: 4e-09 for :math:`s` = 0.6, 1e-06 for 0.4, 3e-02 for 0.2;
   -  weights :math:`10^{-d u_i}` with random :math:`u_i` uniform in [0, 1],
      the first weight 1 and the last :math:`10^{-d}` (median of five sets):
      4e-10, 3e-08, 2e-06 and 2e-01 for :math:`d` = 2, 4, 6 and 8;
   -  random positions, uniform in [-0.85, 0.85] with distances of at least 0.3 / (number of eigenvalues):
      median of 20 sets 2e-08 and worst 1e-06 (9e-07 and 2e-02 with 10 eigenvalues);
   -  other parameters: for ``nq`` = 32 to 512, ``nmom`` = 9 to 128 and ``tol`` = 0 to :math:`10^{-8}`
      the error stayed between 3e-11 and 5e-10.
      Increasing ``nq`` or ``nmom`` or changing ``tol`` did not recover the accuracy;
      these parameters still decide the quadrature error and the rank as described in the preceding remarks;
   -  one to four additional eigenvalues outside the circle at 1.05 to 3 (weight 1): 1e-10 to 4e-10
      (well separated from those inside, and with ``nq`` = 128 and ``nmom`` = 32, which leave room for them).

   A status of 0, a rank below ``nl*nmom`` and the agreement of the results of different ``nmom`` and ``nq``
   (preceding remark) can therefore all fail to reveal this loss.
   What helped in these experiments:

   -  fewer eigenvalues in the circle, which fill it (several small circles in place of a large one);
   -  more channels, provided that their vectors are independent.
      For 24 eigenvalues in one circle the error was 5e-02 for ``nl`` = 1 (16 eigenvalues returned),
      4e-02 for ``nl`` = 2, 5e-09 for ``nl`` = 3 and 8e-11 for ``nl`` = 4 (medians as in the table).
      A second channel with the same or a proportional vector changed nothing
      (1e-10 for 8 eigenvalues, against 2e-13 with an independent random vector).
      The right-hand sides can be solved together with :ref:`block`;
   -  as a test, the same eigenvalues from a second circle with another center and radius.
      This was tried with the center 0.07 and the radius 1.05 (same ``nq`` and ``nmom``) for the models above
      (4 to 12 eigenvalues for ``nl`` = 1, 8 to 40 for ``nl`` = 2 to 4),
      matching each computed eigenvalue with the nearest one of the second circle.
      For 91 % of the 1289 eigenvalues with a true error above :math:`10^{-13}`,
      the difference between the two estimates of the same eigenvalue was between 1/10 and 10 times the true error;
      for 4 % of them the true error was more than 10 times the difference, 9e+03 times at most.
      It is an indication, not a bound.
      The difference of the weights is a weaker test (between 1/10 and 10 times the true error for 90 %,
      but the true error was up to 2e+07 times larger).

   A reason is given in :ref:`ssalgorithm`.

.. _ssdiagnose:

komega_ss_diagnose
~~~~~~~~~~~~~~~~~~

This routine post-processes the output of ``komega_ss_eig``.
It gathers the poles which lie together into clusters, sums the residues of each cluster and
gives the singular values and the numerical rank of each sum,
together with two numbers which tell whether the clusters are well defined.
``komega_ss_eig`` and the meaning of its ``status`` are not changed by it.
It is the tool for the following question: *how many states of this eigenvalue do my vectors see?*
What its numbers mean, and what they do not prove, is explained in the remarks below and in :ref:`ssalgorithm`;
:ref:`tutorialssrank` is a worked example.

Syntax

   Fortran

   .. code-block:: fortran

       CALL komega_ss_diagnose(nl, neig, eig, weight, dist, tol, ncl, ceig, cweight, &
       &                       member, sv, rank, spread, gap, status)

   C/C++

   .. code-block:: c

       komega_ss_diagnose(&nl, &neig, eig, weight, &dist, &tol, &ncl, ceig, cweight,
                          member, sv, rank, spread, gap, status);

Parameters

   .. code-block:: fortran

      INTEGER,INTENT(IN) :: nl, neig
      COMPLEX(8),INTENT(IN) :: eig(neig), weight(nl,nl,neig)
   ..

      The output of ``komega_ss_eig`` (``nl`` as given to it). ``neig = 0`` is allowed and gives ``ncl = 0``.

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: dist
   ..

      The tolerance of the clusters, in the units of :math:`{\hat H}` (``dist`` :math:`\ge 0`).
      Two poles belong to the same cluster if their distance :math:`|` ``eig(i) - eig(j)`` :math:`|`
      is not larger than ``dist``, or if a chain of such pairs joins them.
      With ``dist = 0`` only identical poles are gathered.

   .. code-block:: fortran

      REAL(8),INTENT(IN) :: tol
   ..

      The threshold of the rank (:math:`0 \le` ``tol`` :math:`< 1`).
      The rank of a cluster is the number of the singular values of its summed residue which are larger than
      :math:`\max(` ``tol`` :math:`, n_l \varepsilon)` times the largest one
      (:math:`\varepsilon`: the machine epsilon). ``tol = 0`` therefore means the level of the rounding error
      of the singular values, which is below the accuracy of the residues in practice:
      choose ``tol`` above the relative accuracy of ``g`` (see Remarks).
      ``dist`` and ``tol`` are separate: the first one decides which poles are summed,
      the second one the rank of the sum.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: ncl
   ..

      The number of the clusters (:math:`\le` ``neig``).
      The following arrays must have room for ``neig`` clusters; the first ``ncl`` entries are set
      and the entries up to ``neig`` are zero.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: ceig(neig)
   ..

      The positions of the clusters. The position of a cluster is its pole with the largest residue
      (Frobenius norm of ``weight(:,:,i)``; the first one among equal ones, hence the first pole
      if all the residues of the cluster vanish). It is a copy of that element of ``eig``:
      no average is taken, and ``spread`` tells how far the other poles of the cluster are from it at most.
      The clusters are numbered in the order of their first poles.

   .. code-block:: fortran

      COMPLEX(8),INTENT(OUT) :: cweight(nl,nl,neig)
   ..

      ``cweight(a,b,c)``: the sum of ``weight(a,b,i)`` over the poles ``i`` of the cluster ``c``
      (``cweight[a + nl*(b + nl*c)]`` in C/C++).
      For a Hermitian :math:`{\hat H}` it is
      :math:`{\boldsymbol u}_a^\dagger {\hat P}_c {\boldsymbol v}_b`,
      where :math:`{\hat P}_c` projects onto the eigenspaces of the eigenvalues in the cluster.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: member(neig)
   ..

      ``member(i)``: the number of the cluster of the pole ``i``, from 1 to ``ncl``
      (also in C/C++; the Python function ``komega.ss_diagnose`` counts from 0).

   .. code-block:: fortran

      REAL(8),INTENT(OUT) :: sv(nl,neig)
   ..

      ``sv(1:nl,c)``: the singular values of ``cweight(:,:,c)``, the largest first
      (``sv[k + nl*c]`` in C/C++).
      They are those of the residues as they are given and depend on the lengths of
      :math:`{\boldsymbol u}_a` and :math:`{\boldsymbol v}_b`.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: rank(neig)
   ..

      ``rank(c)``: the numerical rank of ``cweight(:,:,c)`` with the threshold ``tol``; 0 if the sum vanishes.

   .. code-block:: fortran

      REAL(8),INTENT(OUT) :: spread(neig), gap(neig)
   ..

      ``spread(c)``: the largest distance between two poles of the cluster ``c``
      (0 for a cluster of one pole).
      ``gap(c)``: the smallest distance between a pole of the cluster ``c`` and a pole of another cluster;
      the largest number of the type (``HUGE(1d0)``, ``DBL_MAX`` in C; ``inf`` in Python) if there is no other cluster.
      ``dist`` separates the clusters clearly only if
      ``spread(c)`` :math:`\ll` ``dist`` :math:`\ll` ``gap(c)`` for all of them.

   .. code-block:: fortran

      INTEGER,INTENT(OUT) :: status(2)
   ..

      ``status(1)``: ``0`` for success, ``1`` if an argument is invalid,
      ``2`` if LAPACK failed or a result overflowed, and ``3`` if NaN or Inf is in the input
      (the same meanings as in ``komega_ss_eig``).
      Unless it is 0, ``ncl`` is 0 and the output arrays are zero
      (they are not written if ``nl < 1`` or ``neig < 0``).

      ``status(2)``: the number of the clusters whose ``spread`` is larger than ``dist``.
      Such a cluster was formed through a chain of poles, and ``dist`` does not describe its size.

Remarks

-  **What the rank is.** For a Hermitian :math:`{\hat H}` the summed residue of an eigenvalue :math:`E` is
   :math:`U^\dagger {\hat P}_E V` with :math:`U = ({\boldsymbol u}_1, \ldots, {\boldsymbol u}_{n_l})`,
   :math:`V = ({\boldsymbol v}_1, \ldots, {\boldsymbol v}_{n_l})`.
   Its rank is the number of states of the eigenspace which the vectors of both sides see together.
   It is at most the degeneracy and at most :math:`n_l`:
   **it is a lower bound of the degeneracy, not the degeneracy**.
   A state to which the vectors are orthogonal (for example by a symmetry) is not counted,
   and an eigenvalue none of whose states is seen does not appear at all.
-  **Three different numbers.**
   The rank of the Hankel matrix (``status(2)`` of ``komega_ss_eig``) counts
   the poles inside *and* the non-negligible poles outside the circle, each as many times as it is resolved;
   it is a property of the whole circle and of ``nq``, ``nmom`` and ``tol``.
   The rank of the summed residue belongs to one cluster.
   The degeneracy belongs to :math:`{\hat H}` and is not an output of this method.
-  **The vectors and the rank.** Independent right-hand sides do not guarantee a full rank:
   the rank falls when the projections of the vectors onto the eigenspace are dependent,
   although the vectors are not. To tell the two cases apart, compare with the rank of the Gram matrix
   :math:`V^\dagger V` of the input (and of :math:`U^\dagger U` when :math:`U \ne V`;
   :ref:`tutorialssrank`: two independent vectors, rank 1 at the pole).
-  **A cluster is not a proof of a degeneracy.** Two different eigenvalues closer than ``dist`` are summed,
   and the rank of their sum is that of both together: 2 if the vectors see an independent combination
   in each of them (and ``nl`` :math:`\ge 2`), exactly as for a doublet; 1 if their residues are proportional or ``nl = 1``.
   ``spread`` is the only sign: for an exactly degenerate eigenvalue it was of the order of the rounding error
   (:math:`3 \times 10^{-14}` in the example), for a split pair it was the splitting.
   Conversely ``dist`` below the scatter of the copies of one eigenvalue leaves them apart;
   the residue of each copy then has the rank 1 as far as the residues are accurate
   (its other singular values are at the level of their errors, to be compared with ``tol``).
   Check ``spread`` and ``gap``, and repeat with another ``dist``.
-  **The rank threshold and the noise of the input.**
   The residues are as accurate as ``g``. In the example of :ref:`tutorialssrank`,
   a convergence threshold of :math:`10^{-4}` in the solver gave a second singular value of
   :math:`2.5 \times 10^{-8}` times the first one where the exact value is 0:
   ``tol`` :math:`= 10^{-6}` gave the rank 1, ``tol`` :math:`= 10^{-9}` the wrong rank 2, with a status of 0.
   Look at the singular values themselves: a clear gap between those kept and those dropped is needed.
-  **The routine inherits every error of** ``komega_ss_eig``.
   Too few quadrature points or moments give wrong poles and wrong residues with a status of 0
   (an example with ``status(2) = nl*nmom`` of ``komega_ss_eig`` is in :ref:`tutorialssrank`: two clusters of rank 1 in place of one of rank 2).
   Repeat the calculation with other ``nq``, ``nmom`` and ``tol`` and compare positions, summed residues and ranks;
   the loss of accuracy with the number of eigenvalues in the circle described above applies as well.
-  **Sum rules.** The trace of ``cweight`` summed over the clusters is the weight inside the circle only.
   With :math:`U = V` the total weight is :math:`{\rm tr}\, V^\dagger V`; the difference is the weight of the
   eigenvalues outside the circle, and of those inside which were missed.
   State the circle together with any such number.
-  For a non-Hermitian :math:`{\hat H}` the summed residue is
   :math:`U^\dagger {\hat P}_c V` with the spectral projector :math:`{\hat P}_c`
   if the eigenvalues of the cluster are semi-simple; a defective eigenvalue
   (a Jordan block) gives a pole of higher order, which ``komega_ss_eig`` does not represent.
-  The routine has no internal state and does not communicate. Its cost is of the order of
   ``neig**2`` distances and ``ncl`` singular value decompositions of size ``nl``.

.. _ss:

Sakurai-Sugiura method (libkomega_ss)
-------------------------------------

The following two routines compute the eigenvalues of :math:`{\hat H}` inside a circle
on the complex plane and their weights
from the projected solutions of the shifted solvers (see :ref:`ssalgorithm`).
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


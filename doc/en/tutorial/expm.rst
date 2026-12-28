.. _tutorialexpm:

Time evolution (C, Krylov-subspace method)
------------------------------------------

``example/c/evolve_chain.c`` (installed to ``install_dir/share/komega/example/c/``) is an example of
the routines of ``libkomega_expm`` (reference: :ref:`expm`; algorithm: :ref:`expmalgorithm`).
A particle is put on one site of a Hermitian tight-binding chain of 200 sites, and

#. the wave function at later times,
   :math:`|\psi(t + \Delta t)\rangle = \exp(-i {\hat H} \Delta t) |\psi(t)\rangle`, and
#. the imaginary-time evolution :math:`\exp(-\tau {\hat H}) |\psi(0)\rangle`,
   which goes towards the ground state,

are computed and compared with the analytic solution of the chain.
The solvers of the other tutorials are not used.

Building and running
~~~~~~~~~~~~~~~~~~~~

``install_dir`` stands for the absolute path of the installation prefix.

.. code-block:: bash

   $ cp -r install_dir/share/komega/example/c work
   $ cd work
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas LAPACK_LIBS= run_expm

The link line is ``-lkomega_expm -lkomega $(LAPACK_LIBS) $(BLAS_LIBS)``
(``libkomega_expm`` needs LAPACK as ``libkomega_ss`` does).
The default of this ``Makefile`` is ``LAPACK_LIBS=-llapack``;
it is empty above only because OpenBLAS contains LAPACK.
With separate libraries give both, e.g. ``BLAS_LIBS=-lblas LAPACK_LIBS=-llapack``.
``make check`` in the build directory of the library also builds and runs this example.

The output is

.. code-block:: none

   1. Real time, dt = 2, mmax = 30, tol = 1e-10

   #  t    products sub-steps  P(site0)      P (exact)      width      |psi|^2 - 1
     2.0      18       1   0.1577279715  0.1577279715    2.82843    0.0e+00
     4.0      18       1   0.0294639996  0.0294639996    5.65685    0.0e+00
     6.0      18       1   0.0022742704  0.0022742704    8.48528   -3.3e-16
    ...
    20.0      18       1   0.0000542711  0.0000542711   28.28427   -3.3e-16
   180 products H v in all; max |psi - psi_exact| = 1.02e-10

   2. Imaginary time, tau = 20: 58 products, 2 sub-steps
      energy -1.9874604394 (exact -1.9874604394; ground state -1.9997557139)
      max |psi - psi_exact| / |psi| = 5.54e-12
   OK

(the last digits depend on the compiler and on BLAS).
The probability at the starting site is :math:`J_0(2t)^2` for a long chain,
and the width of the wave packet grows as :math:`\sqrt{2} t`.

Step 1: the matrix as a callback function
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Only the product :math:`{\hat H} {\boldsymbol v}` is needed (no :math:`{\hat H}^\dagger`: the matrix must be Hermitian).

.. literalinclude:: ../../../example/c/evolve_chain.c
   :language: c
   :start-after: [model]
   :end-before: [model-end]

Step 2: describing the problem
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/evolve_chain.c
   :language: c
   :start-after: [params]
   :end-before: [params-end]

.. literalinclude:: ../../../example/c/evolve_chain.c
   :language: c
   :start-after: [setup]
   :end-before: [setup-end]

``mmax`` is the largest dimension of the Krylov subspace (the memory is ``mmax`` + 2 vectors),
``tol`` the tolerance for the error estimate of one call, relative to the norm of the result,
and ``itermax`` the largest number of products in one call.

Step 3: real time
~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/evolve_chain.c
   :language: c
   :start-after: [realtime]
   :end-before: [realtime-end]

One call of ``komega_expm_apply`` replaces ``psi`` by :math:`\exp(c {\hat H}) \psi`,
here with :math:`c = -i \Delta t`. The return value must be checked:
with any value other than ``KOMEGA_EXPM_FINISHED`` the vector is *not* the requested one
(with ``KOMEGA_EXPM_ITERMAX`` it is the vector at the part ``res.done`` of the interval; see :ref:`expm`).

The column ``|psi|^2 - 1`` is at the level of the rounding errors.
This is a property of the method (each sub-step is unitary) and does not show that the result is accurate;
the accuracy is controlled by ``tol``.
The errors of successive calls add up: after 10 calls with ``tol`` :math:`= 10^{-10}`
the difference from the exact wave function is :math:`1.0 \times 10^{-10}` here.

Step 4: imaginary time
~~~~~~~~~~~~~~~~~~~~~~

.. literalinclude:: ../../../example/c/evolve_chain.c
   :language: c
   :start-after: [imagtime]
   :end-before: [imagtime-end]

The only difference is the coefficient, :math:`c = -\tau`.
The norm of the result is not one: it is :math:`\langle \psi | e^{-2 \tau {\hat H}} | \psi \rangle^{1/2}`,
which grows or decays exponentially with :math:`\tau` and can overflow (``KOMEGA_EXPM_NONFINITE``)
or underflow for a long interval. In such a case divide the interval and normalize the vector in between,
or shift :math:`{\hat H}` by a constant.

Step 5: choosing ``mmax``, ``tol`` and the time step
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The parameters can be changed when compiling
(``make`` does not notice a change of ``CFLAGS``, hence the ``clean``):

.. code-block:: bash

   $ make clean
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas LAPACK_LIBS= CFLAGS="-O2 -DMMAX=10" run_expm

The numbers of products for the real-time part (10 steps of :math:`\Delta t = 2`, ``tol`` :math:`= 10^{-10}`) are

.. list-table::
   :header-rows: 1

   * - ``MMAX``
     - products
     - sub-steps per step
     - max. error
   * - 4
     - 93640
     - 2341
     - :math:`1.5 \times 10^{-10}`
   * - 6
     - 4440
     - 74
     - :math:`1.3 \times 10^{-10}`
   * - 10
     - 600
     - 6
     - :math:`8.0 \times 10^{-11}`
   * - 20
     - 180
     - 1
     - :math:`1.0 \times 10^{-10}`
   * - 30
     - 180
     - 1
     - :math:`1.0 \times 10^{-10}`

-  A small ``mmax`` works but is expensive: the sub-steps become very short.
   Once one sub-step covers the whole step (18 dimensions here), a larger ``mmax`` changes nothing:
   the dimension actually used is decided by the error estimate.
-  With ``mmax = 30`` and ``tol`` :math:`= 10^{-6}`, :math:`10^{-10}` and :math:`10^{-13}`, the 10 steps take 140, 180 and 210 products
   and the errors are :math:`4.6 \times 10^{-7}`, :math:`1.0 \times 10^{-10}` and :math:`1.1 \times 10^{-13}`:
   a tighter tolerance is cheap. (With ``-DTOL=1e-6`` the program ends with ``FAILED``,
   because its own check against the exact solution requires :math:`10^{-8}`.)
-  A longer step is not a problem for the library, which divides it:
   one step of :math:`\Delta t = 20` (``-DDT=20.0 -DNSTEP=1``) with ``mmax = 30`` takes 118 products in 4 sub-steps,
   fewer than the 180 products of the 10 steps of :math:`\Delta t = 2`,
   because all the 30 dimensions are used.
   Choose the step by the times at which the wave function is needed.

In Fortran, or when the vectors are distributed with MPI without the wrapper,
call ``komega_expm_init`` and ``komega_expm_update`` directly (:ref:`expm`).


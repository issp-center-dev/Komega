.. _top:

Kω manual
=========

:math:`K\omega` is a library to solve the shifted linear equation within the Krylov subspace.
Since version 3.0.0 it also contains four methods which are built on the same
matrix-vector products supplied by the caller: the library never sees the matrix itself.
This manual covers the library and its sample program ShiftK.

Where to start
--------------

.. grid:: 1 2 2 3
   :gutter: 2

   .. grid-item-card:: Green's function at many frequencies

      Shifted CG, COCG and BiCG methods.

      * :ref:`Tutorial in C <tutorialgreen>`
      * :ref:`Tutorial in Fortran <tutorialfortran>`
      * :ref:`Vectors distributed over MPI processes <tutorialmpi>`
      * :ref:`Product on a GPU (OpenMP target) <tutorialgpu>`
      * :ref:`Reference of the shifted solvers <usage>`

   .. grid-item-card:: Eigenvalues inside a circle

      Sakurai-Sugiura method.

      * :ref:`Tutorial of the Sakurai-Sugiura method <tutorialss>`
      * :ref:`Rank of the residue of a degenerate eigenvalue <tutorialssrank>`
      * :ref:`Reference of libkomega_ss <ss>`

   .. grid-item-card:: Density of states

      Kernel polynomial method.

      * :ref:`Tutorial of the kernel polynomial method <tutorialkpm>`
      * :ref:`Reference of the kernel polynomial method <kpm>`

   .. grid-item-card:: Time evolution

      Krylov-subspace method for :math:`\exp(c{\hat H}){\boldsymbol v}`.

      * :ref:`Tutorial of the time evolution <tutorialexpm>`
      * :ref:`Reference of libkomega_expm <expm>`

   .. grid-item-card:: Several right-hand sides

      Shifted block BiCG method.

      * :ref:`Tutorial of the block solver <tutorialblock>`
      * :ref:`Reference of libkomega_block <block>`

   .. grid-item-card:: A calculation without writing a program

      The sample program ShiftK, from the command line or from Python.
      Its library can also be called from C.

      * :ref:`ShiftK from Python <shiftkpython>`
      * :ref:`Manual of ShiftK <shiftk>`

Which method needs which library is listed in :ref:`overview`,
and how to build and link them in :ref:`install`.

First run
---------

After the installation (:ref:`install`), the first example is built and run as follows.
``install_dir`` stands for the absolute path of the installation prefix.

.. tab-set::

   .. tab-item:: C

      .. code-block:: bash

         $ cp -r install_dir/share/komega/example/c work
         $ cd work
         $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas run

      ``BLAS_LIBS`` is the BLAS library of your system (the default of the example ``Makefile`` is ``-lblas``).
      For a library built with MPI, add ``FC=mpif90``.
      The program is explained in :ref:`tutorialgreen`.

   .. tab-item:: Fortran

      .. code-block:: bash

         $ cp -r install_dir/share/komega/example/fortran work_fortran
         $ cd work_fortran
         $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas run

      ``BLAS_LIBS`` is the BLAS library of your system (the default of the example ``Makefile`` is ``-lblas``).
      For a library built with MPI, add ``FC=mpif90``.
      The program is explained in :ref:`tutorialfortran`.

   .. tab-item:: Python

      .. code-block:: bash

         $ cp -r install_dir/share/komega/sample/chain_complex . ; cd chain_complex
         $ python3 install_dir/share/komega/python/shiftk.py namelist.def

      This needs Python 3 and NumPy.
      This runs the sample program ShiftK and is explained in :ref:`shiftkpython`.

Contents
--------

.. toctree::
   :maxdepth: 1
   :caption: Getting started

   overview
   install
   tutorial/index

.. toctree::
   :maxdepth: 1
   :caption: Reference

   reference/index
   algorithm
   app/index

.. toctree::
   :maxdepth: 1
   :caption: Development

   development/index

.. toctree::
   :maxdepth: 1
   :caption: About

   release_notes
   license
   contact
   references

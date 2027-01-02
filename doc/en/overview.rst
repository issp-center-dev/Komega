.. _overview:

Overview
========

This document is a manual for :math:`K\omega` which is the library to
solve the shifted linear equation within the Krylov subspace.
This library provides routines to solve the following shifted linear equation
(with the projection),

.. _shiftedeq:

.. math::

   \begin{align}
     G_{i j}(z) = \langle i | (z {\hat I} -{\hat H})^{-1}| j \rangle \equiv 
     {\boldsymbol \varphi}_i^{*} \cdot (z{\hat I}-{\hat H})^{-1} {\boldsymbol \varphi}_j.
     \end{align}

The source codes of :math:`K\omega` is written in FORTRAN.
The shifted solvers and the kernel polynomial method (the library ``libkomega``) require only BLAS;
the libraries of the other three methods below require LAPACK as well (:ref:`install`).

Since version 3.0.0 the library also contains four methods which are built on the same
matrix-vector products supplied by the caller (the library never sees the matrix itself):

.. list-table::
   :header-rows: 1
   :widths: 40 38 22
   :class: methods-table

   * - What it computes
     - Method and where to read about it
     - Library
   * - Green's function above at many :math:`z` at once
     - shifted CG, COCG, BiCG

       | Reference: :ref:`usage`
       | Tutorial: :ref:`tutorialgreen`, :ref:`tutorialfortran`, :ref:`tutorialmpi`, :ref:`tutorialgpu`
     - ``libkomega``

       | needs BLAS
       | MPI: yes
   * - Eigenvalues inside a circle of the complex plane, and their weights
     - Sakurai-Sugiura method (a post-processing of the solutions of the shifted solvers)

       | Reference: :ref:`ss`
       | Tutorial: :ref:`tutorialss`, :ref:`tutorialssrank`
     - ``libkomega_ss``

       | needs LAPACK
       | MPI: not needed
   * - Density of states and Green's function over the whole spectrum, with a number of products fixed in advance
     - kernel polynomial method

       | Reference: :ref:`kpm`
       | Tutorial: :ref:`tutorialkpm`
     - ``libkomega``

       | needs BLAS
       | MPI: yes
   * - :math:`\exp(c{\hat H}){\boldsymbol v}` (real- and imaginary-time evolution) with an error estimate
     - Krylov-subspace method

       | Reference: :ref:`expm`
       | Tutorial: :ref:`tutorialexpm`
     - ``libkomega_expm``

       | needs LAPACK
       | MPI: yes
   * - Green's functions of several right-hand sides in one Krylov process
     - shifted block BiCG

       | Reference: :ref:`block`
       | Tutorial: :ref:`tutorialblock`
     - ``libkomega_block``

       | needs LAPACK
       | MPI: yes

With MPI the vectors are distributed by the caller, and the library reduces the inner products
over the processes. ``libkomega_ss`` works only on the projected solutions,
which are small arrays held by one process; it needs no MPI and can be called from an MPI program as it is.
How to link each library is described in :ref:`install`.


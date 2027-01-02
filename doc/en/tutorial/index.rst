.. _tutorial:

Tutorial
========

Each page walks through one complete example program.
The first one is a C program which uses the library
through ``komega_wrap.h`` (:ref:`cwrapper`), and the second one does the same calculation in Fortran,
which calls the routines of the library directly.
The third one runs it with the vectors distributed over MPI processes.
The fourth one computes two Green's functions in one process with the solver objects (experimental).
The following pages take one method each; one shows a matrix-vector product computed on a GPU,
then one computes Green's functions from Python (an experimental interface),
and the last one how to connect the library to an existing program (:ref:`tutorialintegration`).

.. toctree::
   :maxdepth: 1
   :caption: Library

   green_c
   green_fortran
   green_mpi
   objects
   ss
   ss_rank
   kpm
   expm
   block
   gpu
   python
   integration

The sample program ShiftK (:ref:`shiftk`) has its own walk-throughs.

.. toctree::
   :maxdepth: 1
   :caption: Sample program ShiftK

   shiftk_python
   shiftk_restart
   shiftk_c

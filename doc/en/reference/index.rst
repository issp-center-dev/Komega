.. _reference:

Library reference
=================

The routines of each library, with their arguments, status codes and limits.
The shifted solvers come first; the convenience layer for C/C++ and the four methods
added in version 3.0.0 have one page each.
The solver objects of the shifted BiCG method (several solves in one process) are an experimental addition after 3.0.0,
and so is the Python interface built on them.

.. toctree::
   :maxdepth: 1

   solvers
   workflow
   cwrapper
   objects
   python
   ss
   kpm
   expm
   block

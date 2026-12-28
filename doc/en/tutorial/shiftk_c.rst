.. _shiftkc:

ShiftK: calling the library from C
----------------------------------

``example/c/shiftk_green.c`` computes the Green's function of a spin chain at
five frequencies and compares it with a direct solution.
The Hamiltonian is set by its parameters, and the vector is given as an array:

.. literalinclude:: ../../../example/c/shiftk_green.c
   :language: c
   :start-after: [setup]
   :end-before: [setup-end]

Every function returns 0 or an error code; ``check`` of the example stops at
the first error. All the arguments are passed by reference.
The Green's function at all the frequencies is obtained by one call:

.. literalinclude:: ../../../example/c/shiftk_green.c
   :language: c
   :start-after: [green]
   :end-before: [green-end]

For the comparison the example gets the matrix by applying the Hamiltonian of
the library to the unit vectors (``shiftk_ham_prod``), and ends the
calculation with ``shiftk_finalize``:

.. literalinclude:: ../../../example/c/shiftk_green.c
   :language: c
   :start-after: [check]
   :end-before: [check-end]

Compile the program with the C compiler and link it with the Fortran compiler
which built the library (it adds the Fortran run-time libraries):

.. code-block:: bash

   $ cc -O2 -Iinstall_dir/include -c shiftk_green.c
   $ gfortran -fopenmp -o shiftk_green shiftk_green.o \
       -Linstall_dir/lib -lshiftk -lkomega -llapack -lblas -lm
   $ LD_LIBRARY_PATH=install_dir/lib:$LD_LIBRARY_PATH ./shiftk_green
   # dimension 64, BiCG, 43 iterations
   ...
   max |G - G_direct| = 2.943e-11

``install_dir`` stands for the absolute path of the installation prefix.
``install_dir/lib`` must be in ``LD_LIBRARY_PATH`` at run time as above
(or link with ``-Wl,-rpath,install_dir/lib``) unless it is a system directory.
The ``Makefile`` in ``install_dir/share/komega/example/c`` does both steps:
copy that directory to a writable place and type
``make KOMEGA=install_dir BLAS_LIBS=... LAPACK_LIBS=... run_shiftk``
(``shiftk_green`` instead of ``run_shiftk`` only builds);
``make check`` in the build directory of the library also builds and runs this example.
The header can be included from C++ as well.


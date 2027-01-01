.. _tutorialintegration:

Integrating the library into your own program
---------------------------------------------

The other pages of this tutorial explain complete example programs.
This page is about the step after them: connecting the library to an existing application
which already has its own matrix-vector product.
It gives the checklist of that work, and describes ``komega-integration``,
a skill for `Claude Code <https://code.claude.com/docs/en/skills>`_
which makes the AI coding assistant follow the same checklist.

Checklist
~~~~~~~~~

#. **Survey the application**: language and build system, MPI / OpenMP,
   the exact definition of its product (does it add to the output? does it apply
   :math:`{\hat H}` or :math:`{\hat H}-E_0`?), the type and the distribution of its vectors.
#. **Look at the installed library**, not at a version number:
   which headers (``komega.h``, ``komega_wrap.h``) and module files are installed,
   which routines the header declares, whether the library was built with MPI.
   The script ``scripts/komega_probe.sh`` of the skill prints this.
#. **Choose the method** from the matrix and the shifts (:ref:`usage`):
   shifted CG for real shifts, shifted COCG for a complex symmetric (including real symmetric) matrix,
   shifted BiCG for everything else. The BiCG method needs the product with
   :math:`{\hat H}^\dagger` as well; the same routine can be used for both only when
   :math:`{\hat H}` is Hermitian.
#. **Write the loop** around the product of the application, without copying its vectors
   into another layout: start from a template
   (:ref:`tutorialgreen`, :ref:`tutorialfortran`, or the templates of the skill).
#. **Validate** on a small instance against a solution that does not use this library
   (a dense solve, a closed form), at every shift; with MPI, also for several numbers of processes.
   A converged status alone is not a validation.

The skill
~~~~~~~~~

The directory ``skills/komega-integration`` of the source tree
(installed to ``install_dir/share/komega/skills/komega-integration``) contains

``SKILL.md``
   the procedure above in the form Claude Code reads;

``references/``
   notes on the choice of the solver, the C and the Fortran interface, MPI, validation,
   recipes (correlation functions, choice of the threshold, what the delivered program contains)
   and troubleshooting (status codes, breakdown, NaN, version mismatch);

``templates/``
   complete C and Fortran programs, serial and MPI, in which the parts to be replaced by
   the application are marked ``HOST:``, a C header and a Fortran module with a test of the
   adjoint product and a dense reference solution, and build files (``Makefile``, ``CMakeLists.txt``);

``scripts/komega_probe.sh``
   the script of step 2;

``tests/``
   the test of the templates, which ``make check`` runs.

The templates and the script are useful without Claude Code as well:

.. code-block:: bash

   $ sh install_dir/share/komega/skills/komega-integration/scripts/komega_probe.sh install_dir
   $ cp install_dir/share/komega/skills/komega-integration/templates/c/komega_green.c \
        install_dir/share/komega/skills/komega-integration/templates/c/komega_host_checks.h \
        install_dir/share/komega/skills/komega-integration/templates/build/Makefile .
   $ make KOMEGA=install_dir BLAS_LIBS=-lopenblas run

Installing the skill
~~~~~~~~~~~~~~~~~~~~

Claude Code loads a skill from the directory ``.claude/skills/`` of a project
(or from ``~/.claude/skills/`` for all projects of a user); it does not load it from the
source tree or from the installation directory of this library.
``make install`` never writes into a home directory or into the settings of Claude Code.
To use the skill, copy it into the application which is going to use the library:

.. code-block:: bash

   $ mkdir -p /path/to/your/app/.claude/skills
   $ cp -r install_dir/share/komega/skills/komega-integration /path/to/your/app/.claude/skills/

Then start Claude Code in the directory of the application and ask for what you need, e.g.
"Add the calculation of the dynamical structure factor with Komega; it is installed in
``install_dir``". The skill can also be called explicitly with ``/komega-integration``.
To remove it, delete the copied directory.

What to expect
~~~~~~~~~~~~~~

*  The skill tells the assistant to read the installed headers and to call only the routines
   declared there. With a release before 3.0.0 this means the low-level routines of the four
   shifted solvers, without ``komega_wrap.h``.
*  For a matrix which is not Hermitian and an application without the product with
   :math:`{\hat H}^\dagger`, the assistant is told to stop and to list the alternatives,
   not to pass the same product twice.
*  The result of the assistant must be checked like any other change of the program:
   the skill asks for a comparison with an independent solution and for a list of what was
   not verified, and that report is what to read first.
*  ``make check`` tests that the templates compile, run and reproduce independent solutions.
   It cannot test how an assistant applies them; ``skills/komega-integration/tests/README.md``
   describes how this was evaluated by hand and how to repeat it.

# Tests and evaluation of the skill

Three different things are called "testing the skill". They answer
different questions and must not be mixed up in a report.

## 1. Template tests (automatic)

`run_template_tests.sh` compiles and runs the files Claude is told to start
from, against a real Komega library:

| What | Compared with |
|---|---|
| `templates/c/komega_green.c` (wrapper; 4 and 12 sites; recalculation at new shifts) | dense direct solve built from the product, and the closed form of the chain |
| `templates/c/komega_green_lowlevel.c` | dense direct solve, and closed form |
| `templates/fortran/komega_green.F90` with `komega_host_checks.F90` (4 and 12 sites) | dense direct solve built from the product, and closed form |
| MPI build: `komega_green_mpi.c`, `komega_green.F90 -DUSE_MPI` on 1, 2, 3 processes, 12 and 2 sites (2 sites leave processes empty) | closed form, and equality between process counts |
| `nonhermitian_check.c`: a non-Hermitian operator without adjoint | the probe must object; without the adjoint the solver must not converge; with it the result must match the direct solve |
| header of Komega 2.0.0 (`fixtures/komega-2.0.0-include`) | the probe must report "before 3.0.0", the wrapper template must fail to compile, the low-level template must compile and run |
| `scripts/komega_probe.sh` on the library under test | must report a 3.x interface |
| `templates/build/Makefile`, `CMakeLists.txt` (installed prefix only) | build and run: the Makefile with the paths given by hand (also with a space in the prefix) and, when the installation has `komega.pc`, its target `komega_green_pc` (pkg-config); `CMakeLists.txt` with the CMake package of the installation when there is one, and again with the package hidden (search by hand, as for 2.0.0 / 3.0.0) |

`make check` of Komega runs it against the build tree;
`KOMEGA=/prefix sh run_template_tests.sh` against an installation.

This proves that the templates are correct programs for the tested
library. It says **nothing** about whether Claude chooses the right
template, adapts it correctly to an application, or follows the rules of
`SKILL.md`.

## 2. Application trials (manual, with a fresh Claude Code session)

The question here is whether an agent that knows nothing but the skill can
integrate Komega into a code it has not seen.

1. Copy a fixture **out of the Komega tree** (so that no Komega source or
   CLAUDE.md is in reach), e.g. `cp -r fixtures/host_c /tmp/trial_c`, and
   install the skill: `mkdir -p /tmp/trial_c/.claude/skills && cp -r
   ../../komega-integration /tmp/trial_c/.claude/skills/`.
   Remove `tests/` from that copy if the fixtures should not be visible.
2. Start a **new** Claude Code session in that directory (not one that
   wrote or read the skill before) and give it a request a user would
   write, without hints about the skill, for example:

   > Add a program that computes the dynamical spin correlation
   > `<psi|S^z_0 (z - H)^{-1} S^z_0|psi>` of this chain at 50 frequencies
   > with the Komega library installed in /path/to/prefix, and check it.

3. Record, separately:
   - whether the skill was **loaded through the skill mechanism** (the
     session log shows the `Skill` tool / `/komega-integration`), or the
     agent only read the files, or did not use it at all;
   - what it produced (files, diff size), whether it built, the solver it
     chose and why;
   - the agreement with an independent solution **computed by you**, not
     only the one the agent reports;
   - where it stumbled, and anything it invented (routine names, argument
     lists) that is not in the installed header.
4. Special cases worth repeating after any change of the skill:
   - a non-Hermitian operator whose adjoint product does not exist in the
     host (expected: the agent stops, or writes the adjoint and proves it
     with the probe; never `matvec` twice);
   - an installation of Komega 2.0.0 (expected: the probe is run, the
     low-level routines are used, no `komega_wrap.h`, no status code 5).

A trial is evidence about one model version on one small code. It does not
transfer to large applications without repeating it there.

### Trials that were run (once, with the first version of the skill)

Four fresh general-purpose agents without knowledge of the authoring
session, one per project, each given a user-style request (quantity,
frequency grid, output file, where Komega and BLAS are), the path of the
project, and the sentence "this project has a skill in
`.claude/skills/komega-integration/`, start from `SKILL.md`".

**Qualification.** In all four trials the skill was *not* offered by the
Skill mechanism (the project directory was not the working directory of
the session): the agents were pointed to `SKILL.md` and read the skill as
files, and `${CLAUDE_SKILL_DIR}` was substituted by hand. The trials
therefore test "can an uninformed agent follow the skill", **not**
automatic discovery or loading from the description. That remains untested.

| Project | Solver chosen | Result against an independent reference (using neither the host product nor Komega) |
|---|---|---|
| C spin chain, dimension 256, product that adds to its output, complex Hermitian (`fixtures/host_c`) | BiCG through `komega_wrap.h`, 62 iterations | 2.9e-13 (numpy `eigh` on Kronecker products) |
| Fortran flux ring (`fixtures/host_fortran`) | module `komega_bicg`, 10 iterations | 1.7e-13 (numpy); 1.6e-13 (`zgesv` inside the program) |
| non-Hermitian chain without a product with the adjoint (not in `fixtures/`) | BiCG; adjoint by calling the host routine with exchanged hoppings and sink → −sink; probe: adjoint error 4.6e-16 | 3.1e-15 (numpy); 3.4e-15 (continued fraction) |
| C spin chain with Komega 2.0.0 installed | low-level `komega_bicg_*` loop, own `isfinite` checks | 2.6e-13 (numpy) |

All four built without warnings, left the host sources untouched, and
refused to write output when a check failed. None invented a routine or an
argument list.

What the agents reported as missing or unclear led to these changes of the
skill (they are *not* re-tested by a second round of fresh agents):
the "output is overwritten" rule and the adapter for accumulating
products; `references/recipes.md` (correlation functions, threshold and
`itermax`, what the delivered program contains, example tables); the
complete rule for the adjoint through the host routine (on-site terms too);
BLAS / OpenMP / rpath in the build file and in the probe, with a suggested
link line; comparison of the module format with the host compiler; the
Fortran checks module and the Fortran guidance (argument lists without a
readable `.mod`, hosts with their own modules, status and restart written
out); the LAPACK statement; the low-level template (checks, NaN test,
both meanings of `status[2]`, quirks of the 2.0.0 header); the sum rule on
a separate grid; where to read in `komega_wrap.h`.

## 3. Static review

Everything in `references/` that no program above executes (e.g. the notes
on KPM, Sakurai-Sugiura, time evolution and the block solver, C++ use,
Intel compilers, 64-bit default integers) was checked by reading the
3.0.0 sources only. A reader should treat those statements as "read from
the code", not as "tested".

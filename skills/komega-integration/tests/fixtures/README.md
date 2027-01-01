# Fixtures of the skill evaluation

- `host_c/`, `host_fortran/`: two small "host applications" as they are
  **before** Komega is integrated. Each has a matrix-vector product, its own
  Makefile and a program that only applies the product once; nothing in them
  mentions Komega. They are the starting point of the manual evaluation
  described in `../README.md` (copy one out of the repository, install the
  skill into its `.claude/skills/`, and ask Claude Code for a Green's
  function). `run_template_tests.sh` only checks that they still build and
  run.
  - `host_c`: a spin-1/2 XXZ chain in a staggered field, complex Hermitian
    because of a Dzyaloshinskii-Moriya term; C, vectors of
    `double _Complex`, the product **adds** to its output.
  - `host_fortran`: a tight-binding ring with a complex hopping phase
    (flux), Fortran module, `COMPLEX(8)` vectors.
- `komega-2.0.0-include/komega.h`: the header of the release 2.0.0,
  unchanged (LGPL, like the library), used to test that the skill's probe
  and templates recognise an older installation.

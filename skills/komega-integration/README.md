# komega-integration: a Claude Code skill

A [Claude Code skill](https://code.claude.com/docs/en/skills) that guides
Claude through connecting an existing C, C++ or Fortran application to the
Komega library: surveying the application, finding out what the installed
Komega provides, choosing the solver, writing the reverse-communication
loop around the application's own matrix-vector product, and validating
the result against an independent solution.

(日本語: [README_ja.md](README_ja.md))

## What is in this directory

| Path | Content |
|---|---|
| `SKILL.md` | the procedure Claude follows (the entry point of the skill) |
| `references/` | solver selection, C and Fortran interface, MPI, validation, recipes, troubleshooting; read by Claude when a step needs them |
| `templates/c/`, `templates/fortran/` | complete programs (4-site chain, compared with the exact Green's function) whose `HOST:` parts are replaced by the application's product |
| `templates/build/` | `Makefile` and `CMakeLists.txt` for a consumer of an installed Komega |
| `scripts/komega_probe.sh` | prints what an installation provides (headers, modules, libraries, MPI, release level) |
| `tests/` | tests of the templates (run by `make check` of Komega) and the fixtures of the manual evaluation |

## This directory is the distribution, not an installation

Claude Code does **not** load a skill from here. It loads skills from

- `<your project>/.claude/skills/<name>/SKILL.md` (project skill, shared
  with everyone who works on that project), or
- `~/.claude/skills/<name>/SKILL.md` (personal skill, all your projects),

and a few other places (plugins, `--add-dir`); see the
[documentation](https://code.claude.com/docs/en/skills#where-skills-live).
Inside the Komega source tree itself the skill is therefore inactive.

## Installing the skill into an application

Copy (or symlink) the whole directory into the application that is going to
use Komega. From the Komega source tree:

```sh
mkdir -p /path/to/your/app/.claude/skills
cp -r skills/komega-integration /path/to/your/app/.claude/skills/
```

or, after `make install` of Komega, from the installed copy:

```sh
mkdir -p /path/to/your/app/.claude/skills
cp -r PREFIX/share/komega/skills/komega-integration /path/to/your/app/.claude/skills/
```

Nothing is installed into your home directory or into any Claude settings
by Komega's `make install`; where the skill becomes active is your
decision. To remove it, delete the copied directory.

Then start Claude Code in the application's directory. `/skills` lists
`komega-integration`; it is used automatically when you ask for something
it covers, e.g.

> Add the calculation of the dynamical spin structure factor with Komega.
> Komega is installed in /opt/komega.

or invoke it explicitly with `/komega-integration`.

## What the skill will and will not do

- It reads the installed `komega.h` / `komega_wrap.h` and writes calls only
  to routines declared there. With a release before 3.0.0 it falls back to
  the low-level routines and says what is missing.
- It keeps the application's data layout and matrix-vector product, and
  aims at a small diff (one new source file, a few build lines).
- It validates on a small instance against a direct solution and reports
  the numbers, and what it did not verify.
- It does not edit your home directory or Claude settings, does not
  install software system-wide, and does not commit or push.
- It refuses to use the BiCG solver for a non-Hermitian matrix without a
  product with the adjoint, and lists the alternatives instead.

## Testing the templates

```sh
KOMEGA=/path/to/prefix BLAS_LIBS=-lopenblas sh tests/run_template_tests.sh
```

compiles and runs every template against that installation (add
`KI_MPI=1 FC=mpif90 MPICC=mpicc` for an MPI build). `make check` of Komega
runs the same script against the library in the build tree. These tests
check the templates and the probe script; they cannot check how well
Claude applies the skill. How that was evaluated, and how to repeat it, is
described in [tests/README.md](tests/README.md).

## Compatibility

Written for Komega 3.0.0 and Claude Code skills as documented at
<https://code.claude.com/docs/en/skills> (frontmatter fields `name` and
`description` only, which are also valid for the Agent Skills format,
<https://agentskills.io>). The templates and `scripts/komega_probe.sh` are in the
public domain (CC0), so that they can be copied into any application; the
fixture `tests/fixtures/komega-2.0.0-include/komega.h` is the LGPL header
of Komega 2.0.0.

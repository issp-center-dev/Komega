#!/bin/sh
#
# Install the Python module of Komega with pip in a new virtual environment
# and run it there:
#
#   1. python3 -m venv, then "pip install numpy <package>" (needs the network:
#      numpy and setuptools are downloaded);
#   2. the module must be the installed copy, not a file of the source tree;
#   3. "python -m komega" (self test against numpy.linalg.solve);
#   4. example/python/green_chain.py (several frequencies and projections
#      against numpy.linalg.solve, and against the output of the C example
#      example/c/green_chain.c when KOMEGA_C_OUTPUT names it);
#   5. python/test_green.py.
#
# usage: test_install.sh [PACKAGE_DIR [EXAMPLE]]
#   PACKAGE_DIR  directory with pyproject.toml and komega.py (default: the
#                directory of this script; it is copied, nothing is written
#                into it)
#   EXAMPLE      path of green_chain.py (default: ../example/python/ from
#                this script)
# The installed module is no longer next to the libraries, so one of these
# is needed: KOMEGA_LIB (path of libkomega.so / .dylib, e.g. src/.libs/ of a
# built tree), PKG_CONFIG_PATH (PREFIX/lib/pkgconfig of an installation), or
# a libkomega which the system loader finds. KOMEGA_BLAS as usual.
# KOMEGA_C_OUTPUT and the paths of KOMEGA_LIB / KOMEGA_BLAS may be relative
# to the current directory (a KOMEGA_LIB / KOMEGA_BLAS without "/" which is
# not a file there is left to the loader). PKG_CONFIG_PATH must be absolute.
# PYTHON selects the interpreter.
# The last line of the output is "PASS ..." or "FAIL ...".
here=$(cd "$(dirname "$0")" && pwd) || exit 1
pkg=${1:-${here}}
example=${2:-${here}/../example/python/green_chain.py}
PYTHON=${PYTHON:-python3}

# the script changes its directory below: relative paths become absolute
for var in KOMEGA_LIB KOMEGA_BLAS KOMEGA_C_OUTPUT; do
  eval "val=\${${var}:-}"
  case "${val}" in
    ''|/*) continue ;;
    */*) ;;
    *) [ "${var}" = KOMEGA_C_OUTPUT ] || [ -e "${val}" ] || continue ;;
  esac
  eval "${var}=\$(pwd)/\${val}"
  export "${var}"
done
# only the new environment is to be used, also by pip
unset PYTHONPATH

tmp=$(mktemp -d "${TMPDIR:-/tmp}/komega_venv.XXXXXX") || exit 1
trap 'rm -rf "${tmp}"' EXIT
trap 'exit 1' HUP INT TERM
die() {
  echo "FAIL python/test_install.sh: $1"
  exit 1
}

mkdir "${tmp}/pkg" "${tmp}/run" || die "cannot write to ${tmp}"
cp "${pkg}/pyproject.toml" "${pkg}/komega.py" "${tmp}/pkg/" || die "no package in ${pkg}"
cp "${example}" "${here}/test_green.py" "${tmp}/run/" || die "example or test not found"

"${PYTHON}" -m venv "${tmp}/venv" >"${tmp}/log" 2>&1 || {
  tail -n 5 "${tmp}/log"; die "${PYTHON} -m venv failed"; }
vpy="${tmp}/venv/bin/python"
"${vpy}" -m pip install --disable-pip-version-check numpy "${tmp}/pkg" >"${tmp}/log" 2>&1 || {
  tail -n 20 "${tmp}/log"; die "pip install failed"; }

# From here on a working directory without komega.py.
cd "${tmp}/run" || die "cd"
versions=$("${vpy}" -c '
import os, sys
import numpy, komega
f = os.path.realpath(komega.__file__)
if not f.startswith(os.path.realpath(sys.prefix) + os.sep):
    sys.exit("komega was imported from %s, not from the virtual environment" % f)
print("Python %s, NumPy %s" % (sys.version.split()[0], numpy.__version__))
') || die "the installed module is not the one imported"

"${vpy}" -m komega || die "python -m komega"
if [ -n "${KOMEGA_C_OUTPUT}" ]; then
  "${vpy}" green_chain.py --compare "${KOMEGA_C_OUTPUT}" >example.log 2>&1
else
  "${vpy}" green_chain.py >example.log 2>&1
fi
rc=$?
cat example.log
[ ${rc} -eq 0 ] && [ "$(tail -n 1 example.log)" = "OK" ] || die "green_chain.py"
"${vpy}" test_green.py >test.log 2>&1 || { tail -n 40 test.log; die "test_green.py"; }
grep -e '^Ran ' -e '^OK' test.log

echo "PASS python/test_install.sh: new virtual environment (${versions}), $(grep '^Ran ' test.log), example$(grep 'G_C' example.log | sed 's/^max/: max/')"
exit 0

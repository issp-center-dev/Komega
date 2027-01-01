#!/bin/sh
# Build and run the experiments of the design note "State of the solvers".
#
#   sh run_experiments.sh PREFIX [BLAS_LIBS]
#
# PREFIX is an installation of Komega (serial build); BLAS_LIBS defaults to
# "-llapack -lblas". Set CC / FC to choose the compilers. The cases which end
# with a run-time error of the library are expected to do so: the exit status
# of each case is printed, and this script itself ends with 0.
set -u
PREFIX=${1:?usage: sh run_experiments.sh PREFIX [BLAS_LIBS]}
# the programs are built in a temporary directory: make PREFIX absolute first
PREFIX=$(cd "$PREFIX" && pwd) || exit 1
BLAS_LIBS=${2:-"-llapack -lblas"}
CC=${CC:-cc}
FC=${FC:-gfortran}
here=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d) || exit 1
trap 'rm -rf "$work"' EXIT
cd "$work" || exit 1
LD_LIBRARY_PATH="$PREFIX/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export LD_LIBRARY_PATH
OMP_NUM_THREADS=1
export OMP_NUM_THREADS

$CC -O1 -g -I"$PREFIX/include" -c "$here/state_exp.c" -o state_exp.o || exit 1
# shellcheck disable=SC2086
$FC state_exp.o -o state_exp -L"$PREFIX/lib" -lkomega_expm -lkomega_block -lkomega \
    $BLAS_LIBS -lm || exit 1
for c in twice bicg_cocg cgr_bicg bicg_block finalize_only nested \
         fail_then_solve fail_lowlevel with_kpm_expm; do
  echo "=== $c"
  ./state_exp "$c" 2>&1 | grep -v -e '^#[0-9]' -e '^$' -e 'Backtrace' -e '^ *at ' -e '0x'
  ./state_exp "$c" > /dev/null 2>&1
  echo "exit status $?"
done

echo "=== handle_roundtrip"
$FC -O1 -g -fcheck=all -c "$here/handle_roundtrip.F90" -o handle_f.o || exit 1
$CC -O1 -g -c "$here/handle_roundtrip.c" -o handle_c.o || exit 1
$FC handle_c.o handle_f.o -o handle_roundtrip || exit 1
./handle_roundtrip
echo "exit status $?"

# The same program under valgrind: no invalid access, nothing left allocated
# ("ERROR SUMMARY: 0 errors", "All heap blocks were freed" or no "definitely
# lost" line). Skipped when valgrind is not installed.
echo "=== handle_roundtrip under valgrind"
if command -v valgrind >/dev/null 2>&1; then
  valgrind --error-exitcode=9 --leak-check=full --errors-for-leak-kinds=definite,indirect \
    ./handle_roundtrip > valgrind.out 2>&1
  status=$?
  grep -e 'ERROR SUMMARY' -e 'All heap blocks were freed' -e 'definitely lost' \
       -e 'indirectly lost' valgrind.out | sed 's/^==[0-9]*== //'
  echo "exit status ${status}"
else
  echo "valgrind not found: skipped"
fi
exit 0

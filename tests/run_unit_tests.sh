#!/usr/bin/env bash
# Unit tests of version 2.1: tests/test_parse.f90 (number parser = READ, bit for bit);
# tests/test_hist.f90 with the OpenMP build and with
# the MPI build on 1, 2 and 4 ranks (2 OpenMP threads per rank).
set -uo pipefail
HERE=$(cd "$(dirname "$0")/.." && pwd)
B=$HERE/tests/build;  mkdir -p "$B/omp" "$B/mpi" "$B/work"
FC=${FC:-gfortran};  MPIFC=${MPIFC:-mpif90}
rc=0
"$FC" -fopenmp -O2 -fcheck=bounds -J "$B/omp" -o "$B/test_hist_omp" \
   "$HERE/bs_mpi.F90" "$HERE/bs_parse.f90" "$HERE/bs_hist.f90" "$HERE/tests/test_hist.f90" || exit 2
"$MPIFC" -fopenmp -O2 -fcheck=bounds -DUSE_MPI -J "$B/mpi" -o "$B/test_hist_mpi" \
   "$HERE/bs_mpi.F90" "$HERE/bs_parse.f90" "$HERE/bs_hist.f90" "$HERE/tests/test_hist.f90" || exit 2
"$FC" -fopenmp -O2 -J "$B/omp" -o "$B/test_parse" "$HERE/bs_parse.f90" "$HERE/tests/test_parse.f90" || exit 2
echo "== parser"; "$B/test_parse" || rc=1
echo "== OpenMP build";  "$B/test_hist_omp" "$B/work" || rc=1
for np in 1 2 4; do
   echo "== MPI, $np rank(s)"
   OMP_NUM_THREADS=2 mpirun --oversubscribe -np $np "$B/test_hist_mpi" "$B/work" || rc=1
done
(( rc == 0 )) && echo "unit tests: all passed" || echo "unit tests: FAILED"
exit $rc

#!/usr/bin/env bash
# Build and/or run bucket_reweight_nobias (version 2.1).
#
#   ./run_bucket_reweight_nobias.sh build      OpenMP build          -> ./bucket_reweight_nobias
#   ./run_bucket_reweight_nobias.sh mpi        MPI + OpenMP build    -> ./bucket_reweight_nobias_mpi
#   ./run_bucket_reweight_nobias.sh debug      debug OpenMP build    -> ./bucket_reweight_nobias_dbg
#   ./run_bucket_reweight_nobias.sh all        all three
#   ./run_bucket_reweight_nobias.sh run [inp] [root]       build (if needed) and run (OpenMP)
#   ./run_bucket_reweight_nobias.sh mpirun N [inp] [root]  build (if needed) and run on N MPI ranks
#
# Environment: FC (default gfortran), MPIFC (default mpif90), OMP_NUM_THREADS
# (threads per process; with MPI choose ranks x threads <= cores).
set -euo pipefail
cd "$(dirname "$0")"

FC=${FC:-gfortran}
MPIFC=${MPIFC:-mpif90}
# Sources in dependency order.
SRCS=(bs_mpi.F90 bs_parse.f90 bs_hist.f90 bs_gfit.f90 bucket_reweight_nobias.f90)
BUILD_DIR=build

compile() {   # $1 = compiler, $2 = output binary, $3 = module dir, rest = flags
   local fc=$1 out=$2 moddir=$3; shift 3
   mkdir -p "$moddir"
   "$fc" -fopenmp "$@" -J "$moddir" -I "$moddir" -o "$out" "${SRCS[@]}"
   echo "Built $out"
}

build() { compile "$FC"    bucket_reweight_nobias     "$BUILD_DIR/opt" -O3; }
mpi()   { compile "$MPIFC" bucket_reweight_nobias_mpi "$BUILD_DIR/mpi" -O3 -DUSE_MPI; }
debug() { compile "$FC"    bucket_reweight_nobias_dbg "$BUILD_DIR/dbg" \
            -O0 -g -fcheck=all -ffpe-trap=invalid,zero,overflow -fbacktrace; }

case "${1:-run}" in
   build) build ;;
   mpi)   mpi ;;
   debug) debug ;;
   all)   build; mpi; debug ;;
   mpirun)
      shift; np=${1:?number of ranks}; shift
      mpi
      mpirun -np "$np" ./bucket_reweight_nobias_mpi "${1:-bucketsampling.inp}" "${2:-.}"
      ;;
   *)
      [[ "${1:-}" == run ]] && shift
      build
      ./bucket_reweight_nobias "${1:-bucketsampling.inp}" "${2:-.}"
      ;;
esac

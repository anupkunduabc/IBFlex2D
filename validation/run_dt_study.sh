#!/bin/bash
# Time-step / coupling-stiffness separation study for FSI2 (ny = 128).
# The feedback gains scale as alpha ~ ca/dt^2 and beta ~ cb/dt, so:
#   cfl=0.15 (default gains)          -> half time step, 4x alpha, 2x beta
#   cfl=0.15, ca=0.25, cb=0.75        -> half time step, SAME alpha and beta as the baseline
#   cfl=0.075 (default gains)         -> quarter time step, 16x alpha, 4x beta
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
R=validation/runs
mkdir -p $R
run() { local name=$1; shift; python3 -m ibflex2d run "$@" --out $R/$name > $R/$name.log 2>&1 || echo "FAILED: $name"; }
run FSI2_ny128_dthalf FSI2 --ny 128 --filter 10 --set cfl=0.15
run FSI2_ny128_dthalf_samegain FSI2 --ny 128 --filter 10 --set cfl=0.15 --set ca=0.25 --set cb=0.75
run FSI2_ny128_dtquarter FSI2 --ny 128 --filter 10 --set cfl=0.075
# marker retraction sensitivity (half time step)
run FSI2_ny128_dthalf_retract03 FSI2 --ny 128 --filter 10 --set cfl=0.15 --set retract=0.3
run FSI2_ny128_dthalf_retract05 FSI2 --ny 128 --filter 10 --set cfl=0.15 --set retract=0.5

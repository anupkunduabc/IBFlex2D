#!/bin/bash
# Sensitivity of the free-flag case to the domain size (L/dx = 48 in every run).
# Outputs in validation/runs/domain_study/; tabulated in the lower part of Table "tab:flag".
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
R=validation/runs/domain_study
mkdir -p $R
run() { local name=$1; shift; python3 -m ibflex2d run "$@" --window 10 --out $R/$name > $R/$name.log 2>&1 || echo "FAILED: $name"; }
small="--set Lx=7 --set Ly=4 --set xc=1.5 --set yc=2"
run FLAG-H07_ny192      FLAG-H07 --ny 192 $small                                   # 7 x 4, inlet 1.5 L
run FLAG-H07_L48_Ly8    FLAG-H07 --ny 384 --set Lx=7 --set Ly=8 --set xc=1.5 --set yc=4   # 7 x 8, inlet 1.5 L
run FLAG-H07_ny192_up4  FLAG-H07 --ny 192 --set Lx=10 --set Ly=4 --set xc=4 --set yc=2    # 10 x 4, inlet 4 L
run FLAG-H07_ny192_up8  FLAG-H07 --ny 192 --set Lx=14 --set Ly=4 --set xc=8 --set yc=2    # 14 x 4, inlet 8 L
run FLAG-H07_ny192_EA1e4 FLAG-H07 --ny 192 $small --set EA=1e4                      # stiffer in tension

#!/bin/bash
# Rerun every case reported in the CPC paper, then the reference test runs.
# Three parallel queues (written for a 4-core machine), followed by a timing pair run alone.
# Afterwards:  python validation/verify_taylor_green.py && python validation/make_tables.py
#              python validation/make_figures.py setup fsi2 lockin flowfield shapes flag
# The flag domain study (validation/runs/domain_study/) is rerun by validation/run_domain_study.sh.
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
R=validation/runs
mkdir -p $R
run() {  # run <out-name> <ibflex2d run arguments...>
  local name=$1; shift
  python3 -m ibflex2d run "$@" --out $R/$name > $R/$name.log 2>&1 || echo "FAILED: $name"
}
qA() {
  run FSI3_ny128 FSI3 --ny 128 --filter 25
  run FSI2_ny128 FSI2 --ny 128 --filter 10 --set field_dt=0.02 --set field_from=11
  run FSI2_ny128_gainhalf FSI2 --ny 128 --filter 10 --set ca=0.5 --set cb=0.75
  run K17-rho5_ny128 K17-rho5 --ny 128
  run K17-Re200_ny128 K17-Re200 --ny 128
  for n in 64 96 128 160; do run ST-2D2_ny$n ST-2D2 --ny $n; done
}
qB() {
  bash validation/run_dt_study.sh
}
qC() {
  run FSI2_ny160 FSI2 --ny 160 --filter 10
  run K17-lockin_ny128 K17-lockin --ny 128 --window 6 --set field_dt=0.02 --set field_from=19
  # steady reference for the lock-in comparison: same length (25 s) and window as the pulsatile run
  run FSI2_ny128_T25 FSI2 --ny 128 --window 6 --set T_end=25
  run FSI1_ny128 FSI1 --ny 128 --window 1
  # free flag (Huang et al. 2007): grid and time-step study in the default 12 L x 8 L domain
  run FLAG-H07_ny256 FLAG-H07 --ny 256 --window 10
  run FLAG-H07_ny384 FLAG-H07 --ny 384 --window 10 --set field_dt=0.05 --set field_from=22
  run FLAG-H07_ny384_dthalf FLAG-H07 --ny 384 --window 10 --set cfl=0.15
  run FLAG-H07_ny512 FLAG-H07 --ny 512 --window 10
  run FLAG-H07_ny768 FLAG-H07 --ny 768 --window 10
}
qA & qB & qC &
wait

# cost of the plate: the same 976x160 grid and 2.5 m channel with and without the plate (3 s each), run alone
run TIME_FSI2_ny160_plate FSI2 --ny 160 --set T_end=3
run TIME_FSI2_ny160_noplate FSI2 --ny 160 --set T_end=3 --set plate=none

# reference test runs (test_run/): exactly the commands given in test_run/README.md
python3 -m ibflex2d run ST-2D2 --ny 64 --out test_run/quick > test_run/quick.log 2>&1
python3 -m ibflex2d run FSI2 --ny 128 --filter 10 --out test_run/full > test_run/full.log 2>&1
rm -f test_run/quick.log test_run/full.log
echo ALL_DONE

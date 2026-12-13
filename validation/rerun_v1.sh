#!/bin/bash
# Rerun every plate case after the v1 changes (tip-face marker spacing 1.25 dx, flag case).
# Resumable: a run is skipped if its summary.json is newer than validation/runs/.rerun_marker.
# Usage: bash validation/rerun_v1.sh A   (or B). Cases without a plate are unaffected and not rerun.
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
R=validation/runs
run() {
  local name=$1; shift
  if [ -f $R/$name/summary.json ] && [ $R/$name/summary.json -nt $R/.rerun_marker ]; then return; fi
  python3 -m ibflex2d run "$@" --out $R/$name > $R/$name.log 2>&1 || echo "FAILED: $name"
  echo "done $name"
}
case $1 in
A)
  run FSI1_ny128 FSI1 --ny 128 --window 1
  run FSI2_ny128 FSI2 --ny 128 --filter 10 --set field_dt=0.02 --set field_from=11
  run FSI2_ny128_gainhalf FSI2 --ny 128 --filter 10 --set ca=0.5 --set cb=0.75
  run K17-rho5_ny128 K17-rho5 --ny 128
  run K17-Re200_ny128 K17-Re200 --ny 128
  run FLAG-H07_ny256 FLAG-H07 --ny 256 --window 10
  run FLAG-H07_ny384 FLAG-H07 --ny 384 --window 10 --set field_dt=0.05 --set field_from=22
  run FLAG-H07_ny384_dthalf FLAG-H07 --ny 384 --window 10 --set cfl=0.15
  run FLAG-H07_ny512 FLAG-H07 --ny 512 --window 10
  run FLAG-H07_ny768 FLAG-H07 --ny 768 --window 10
  run K17-lockin_ny128 K17-lockin --ny 128 --window 6 --set field_dt=0.02 --set field_from=19
  run FSI3_ny128 FSI3 --ny 128 --filter 25
  ;;
B)
  run FSI2_ny128_dthalf FSI2 --ny 128 --filter 10 --set cfl=0.15
  run FSI2_ny128_dtquarter FSI2 --ny 128 --filter 10 --set cfl=0.075
  run FSI2_ny160 FSI2 --ny 160 --filter 10
  run FSI2_ny128_dthalf_samegain FSI2 --ny 128 --filter 10 --set cfl=0.15 --set ca=0.25 --set cb=0.75
  run FSI2_ny128_T25 FSI2 --ny 128 --window 6 --set T_end=25
  run FSI2_ny128_dthalf_retract03 FSI2 --ny 128 --filter 10 --set cfl=0.15 --set retract=0.3
  run FSI2_ny128_dthalf_retract05 FSI2 --ny 128 --filter 10 --set cfl=0.15 --set retract=0.5
  run TEST_full FSI2 --ny 128 --filter 10
  ;;
esac
echo QUEUE_$1_FINISHED

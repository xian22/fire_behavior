#!/bin/bash
#
#################################################
#
# Purpose: Restart I/O round trip across a change of decomposition.
#          A checkpoint written on N ranks, read back on M ranks and
#          immediately re-saved, must reproduce the checkpoint fields
#          exactly. This is what gathering to rank 0 on write and
#          scattering from rank 0 on read has to guarantee; continuing
#          the integration across a decomposition change is NOT required
#          to be bitwise (upstream notes at least one fast-sweeping path
#          is not).
#
#          Usage: test_restart_mpi_xdecomp.s <exe> <nwrite> <nread> [case]
#
#################################################
#
file_exe=$1
nwrite=${2:-2}
nread=${3:-4}
case_id=${4:-8}

file_exe=$(readlink -f "$file_exe")
casedir=test${case_id}
nml=$(readlink -f ./${casedir}/namelist.fire)
datadir=$(readlink -f ./${casedir})

workdir=$(mktemp -d ./xdecomp.XXXXXX)
cd $workdir
mkdir runW runR
for d in runW runR
do
  ln -s $datadir/wrf.nc $d/ 2>/dev/null
  ln -s $datadir/geo_em.d01.nc $d/ 2>/dev/null
done

# Write a checkpoint at 5 s on nwrite ranks
sed 's/end_second = 10/end_second = 5/' $nml > runW/namelist.fire
( cd runW && mpirun -n $nwrite $file_exe > log.txt 2>&1 ) || { echo "write run failed"; tail -20 runW/log.txt; exit 1; }

cp runW/fire_output_2012-06-25_18:00:05.nc runR/fire_restart.nc

# Read it back on nread ranks and let the driver's initial save re-emit it
sed -e 's/end_second = 10/end_second = 5/' \
    -e "s/fire_num_ignitions = 1,/fire_num_ignitions = 1,\n fire_restart = .true.,\n fire_restart_file = 'fire_restart.nc',/" \
    $nml > runR/namelist.fire
( cd runR && mpirun -n $nread $file_exe > log.txt 2>&1 ) || { echo "read run failed"; tail -20 runR/log.txt; exit 1; }

python3 - <<'PYEOF'
import sys
import numpy as np
from netCDF4 import Dataset
a = Dataset('runR/fire_restart.nc')
b = Dataset('runR/fire_output_2012-06-25_18:00:05.nc')
ok = True
# uf, vf, fire_t2, fire_q2, fire_psfc and fire_rain are deliberately not
# compared: Interpolate_vars_atm_to_fire reassigns exactly those six from the
# WRF file when the initialisation-time atmospheric update is due, so the
# re-saved file legitimately holds freshly interpolated forcing rather than
# what the checkpoint carried. Verified to be unrelated to decomposition --
# the same differences appear for a 1 -> 1 round trip.
names = ['lfn', 'tign_g', 'fuel_frac', 'fmc_g', 'fire_area',
         'fgrnhfx', 'fgrnqfx', 'emis_smoke', 'lfn_hist',
         'fire_psfc_old', 'fire_rain_old', 'fire_t2_old', 'fire_q2_old']
names += [v for v in a.variables if v.startswith('fmc_gc_') or v.startswith('fmep_')]
for v in names:
    if v not in a.variables or v not in b.variables:
        continue
    xa = np.array(a.variables[v][:]); xb = np.array(b.variables[v][:])
    same = np.array_equal(xa, xb)
    if not same:
        print("  %s: DIFFERS (max diff %g)" % (v, np.nanmax(np.abs(xa - xb))))
    ok &= same
sys.exit(0 if ok else 1)
PYEOF
status=$?
cd ..
rm -rf $workdir

if [ $status -eq 0 ]
then
  echo "XDECOMP (case $case_id, write $nwrite -> read $nread): SUCCESS - round trip exact"
  exit 0
else
  echo "XDECOMP (case $case_id, write $nwrite -> read $nread): FAILED"
  exit 1
fi

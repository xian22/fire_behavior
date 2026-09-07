#!/bin/bash
#
#################################################
#
# Purpose: Warm start (restart) test. Running 0->10 s in one segment must
#          equal running 0->5 s, restarting from the 5 s output, and
#          continuing 5->10 s -- bit for bit.
#
#          $1 selects the case: 7 (default, no fuel moisture model) or
#          8 (fmoist_run = .true., which additionally exercises restoring
#          the moisture model's own class-wise state).
#
#################################################
#
file_exe=${1:-../install/bin/fire_behavior.exe}
case_id=${2:-7}

if [ ! -f "$file_exe" ]
then
  echo 'Please compile the code first'
  exit 1
fi
file_exe=$(readlink -f "$file_exe")

casedir=test${case_id}
nml=../${casedir}/namelist.fire

workdir=$(mktemp -d ./test9_run.XXXXXX)
cd $workdir

mkdir runA runB
for d in runA runB
do
  ln -s ../../${casedir}/wrf.nc $d/ 2>/dev/null
  ln -s ../../${casedir}/geo_em.d01.nc $d/ 2>/dev/null
done

# Run A: one segment, 0 -> 10 s
cp $nml runA/namelist.fire
( cd runA && $file_exe > log.txt 2>&1 ) || { echo "run A failed"; cat runA/log.txt; exit 1; }

# Run B1: 0 -> 5 s
sed 's/end_second = 10/end_second = 5/' $nml > runB/namelist.fire
( cd runB && $file_exe > log1.txt 2>&1 ) || { echo "run B1 failed"; cat runB/log1.txt; exit 1; }

# Keep the checkpoint out of the way: the driver saves at initialisation and
# would otherwise overwrite the very file it is restarting from.
cp runB/fire_output_2012-06-25_18:00:05.nc runB/fire_restart.nc

# Run B2: warm start from the 5 s state, 5 -> 10 s
sed -e "s/fire_num_ignitions = 1,/fire_num_ignitions = 1,\n fire_restart = .true.,\n fire_restart_file = 'fire_restart.nc',/" \
    $nml > runB/namelist.fire
( cd runB && $file_exe > log2.txt 2>&1 ) || { echo "run B2 failed"; cat runB/log2.txt; exit 1; }

# Compare the 10 s states bit for bit
python3 - <<'PYEOF'
import sys
import numpy as np
try:
    from netCDF4 import Dataset
except ImportError:
    from scipy.io import netcdf_file as Dataset
a = Dataset('runA/fire_output_2012-06-25_18:00:10.nc')
b = Dataset('runB/fire_output_2012-06-25_18:00:10.nc')
ok = True
names = ['lfn', 'tign_g', 'fuel_frac', 'fmc_g', 'fire_area', 'fgrnhfx', 'fgrnqfx',
         'lfn_hist', 'emis_smoke']
names += [v for v in a.variables if v.startswith('fmc_gc_') or v.startswith('fmep_')]
for v in names:
    if v not in a.variables or v not in b.variables:
        continue
    xa = np.array(a.variables[v][:])
    xb = np.array(b.variables[v][:])
    same = np.array_equal(xa, xb)
    if same:
        print("  %s: identical" % v)
    else:
        print("  %s: DIFFERS (max diff %g)" % (v, np.abs(xa - xb).max()))
    ok &= same
sys.exit(0 if ok else 1)
PYEOF
status=$?

cd ..
rm -rf $workdir

if [ $status -eq 0 ]
then
  echo "TEST 9 (case $case_id): SUCCESS - restart is bit-for-bit exact"
  exit 0
else
  echo "TEST 9 (case $case_id): FAILED - restarted run differs from continuous run"
  exit 1
fi

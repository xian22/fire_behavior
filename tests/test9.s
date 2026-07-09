#!/bin/bash
#
#################################################
#
# Purpose: Warm start (restart) test. Running 0->10 s in one segment must
#          equal running 0->5 s, restarting from the 5 s output, and
#          continuing 5->10 s -- bit for bit.
#          Uses the test7 case (real wildland fire driven by WRF data).
#
#################################################
#
file_exe=${1:-../install/bin/fire_behavior.exe}

if [ ! -f "$file_exe" ]
then
  echo 'Please compile the code first'
  exit 1
fi
file_exe=$(readlink -f "$file_exe")

workdir=$(mktemp -d ./test9_run.XXXXXX)
cd $workdir

mkdir runA runB
for d in runA runB
do
  ln -s ../../test7/wrf.nc $d/
  ln -s ../../test7/geo_em.d01.nc $d/
done

# Run A: one segment, 0 -> 10 s
cp ../test7/namelist.fire runA/
( cd runA && $file_exe > log.txt 2>&1 ) || { echo "run A failed"; exit 1; }

# Run B1: 0 -> 5 s
sed 's/end_second = 10/end_second = 5/' ../test7/namelist.fire > runB/namelist.fire
( cd runB && $file_exe > log1.txt 2>&1 ) || { echo "run B1 failed"; exit 1; }

# Run B2: warm start from the 5 s state, 5 -> 10 s
sed -e "s/fire_num_ignitions = 1,/fire_num_ignitions = 1,\n fire_restart = .true.,\n fire_restart_file = 'fire_output_2012-06-25_18:00:05.nc',/" \
    ../test7/namelist.fire > runB/namelist.fire
( cd runB && $file_exe > log2.txt 2>&1 ) || { echo "run B2 failed"; exit 1; }

# Compare the 10 s states bit for bit
python3 - <<'EOF'
import sys
import numpy as np
try:
    from netCDF4 import Dataset
except ImportError:
    from scipy.io import netcdf_file as Dataset
a = Dataset('runA/fire_output_2012-06-25_18:00:10.nc')
b = Dataset('runB/fire_output_2012-06-25_18:00:10.nc')
ok = True
for v in ['lfn', 'tign_g', 'fuel_frac', 'fmc_g', 'fire_area', 'fgrnhfx', 'fgrnqfx']:
    xa = np.array(a.variables[v][:])
    xb = np.array(b.variables[v][:])
    same = np.array_equal(xa, xb)
    print(f"  {v}: {'identical' if same else 'DIFFERS (max diff %g)' % np.abs(xa - xb).max()}")
    ok &= same
sys.exit(0 if ok else 1)
EOF
status=$?

cd ..
rm -rf $workdir

if [ $status -eq 0 ]
then
  echo "TEST 9: SUCCESS - restart is bit-for-bit exact"
  exit 0
else
  echo "TEST 9: FAILED - restarted run differs from continuous run"
  exit 1
fi

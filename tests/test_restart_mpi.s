#!/bin/bash
#
#################################################
#
# Purpose: Warm start (restart) test under MPI. For a given rank count,
#          running 0->10 s in one segment must equal running 0->5 s,
#          restarting from the 5 s state, and continuing 5->10 s --
#          bit for bit, at that same rank count.
#
#          Usage: test_restart_mpi.s <exe> <nranks> [case_id]
#          case_id 7 (default, no fuel moisture model) or 8 (fmoist_run).
#
#          Bit-for-bit is required for identical execution topology only.
#          Continuing across a change of decomposition is not required to
#          be bitwise; see test_restart_mpi_xdecomp.s for what is.
#
#################################################
#
file_exe=$1
nranks=${2:-2}
case_id=${3:-7}

if [ ! -f "$file_exe" ]
then
  echo 'Please compile the code first'
  exit 1
fi
file_exe=$(readlink -f "$file_exe")
casedir=test${case_id}
nml=$(readlink -f ./${casedir}/namelist.fire)
datadir=$(readlink -f ./${casedir})

workdir=$(mktemp -d ./mpirestart.XXXXXX)
cd $workdir

mkdir runA runB
for d in runA runB
do
  ln -s $datadir/wrf.nc $d/ 2>/dev/null
  ln -s $datadir/geo_em.d01.nc $d/ 2>/dev/null
done

# Run A: continuous 0 -> 10 s
cp $nml runA/namelist.fire
( cd runA && mpirun -n $nranks $file_exe > log.txt 2>&1 ) || { echo "run A failed"; tail -20 runA/log.txt; exit 1; }

# Run B1: 0 -> 5 s
sed 's/end_second = 10/end_second = 5/' $nml > runB/namelist.fire
( cd runB && mpirun -n $nranks $file_exe > log1.txt 2>&1 ) || { echo "run B1 failed"; tail -20 runB/log1.txt; exit 1; }

cp runB/fire_output_2012-06-25_18:00:05.nc runB/fire_restart.nc

# Run B2: restart 5 -> 10 s
sed -e "s/fire_num_ignitions = 1,/fire_num_ignitions = 1,\n fire_restart = .true.,\n fire_restart_file = 'fire_restart.nc',/" \
    $nml > runB/namelist.fire
( cd runB && mpirun -n $nranks $file_exe > log2.txt 2>&1 ) || { echo "run B2 failed"; tail -20 runB/log2.txt; exit 1; }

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
    xa = np.array(a.variables[v][:]); xb = np.array(b.variables[v][:])
    same = np.array_equal(xa, xb)
    if not same:
        print("  %s: DIFFERS (max diff %g)" % (v, np.abs(xa - xb).max()))
    ok &= same
sys.exit(0 if ok else 1)
PYEOF
status=$?

cd ..
rm -rf $workdir

if [ $status -eq 0 ]
then
  echo "MPI RESTART (case $case_id, $nranks ranks): SUCCESS - bit-for-bit exact"
  exit 0
else
  echo "MPI RESTART (case $case_id, $nranks ranks): FAILED"
  exit 1
fi

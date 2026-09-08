#!/bin/bash
#
#################################################
#
# Purpose: lfn_hist must hold a defined value on a cold start.
#
#          It stages an observed fire perimeter and is only copied into
#          lfn when fire_is_real_perim is set, so with no perimeter
#          supplied it has no meaningful value -- but it is allocated and
#          written to every output file, so "no meaningful value" must
#          still mean "defined". Before it was initialised, this test
#          caught 1.3e38 and NaN.
#
#          A bit-for-bit restart comparison would not catch this on its
#          own: stable finite garbage compares equal to itself.
#
#          Usage: test_lfn_hist_init.s <exe> [nranks]
#
#################################################
#
file_exe=$(readlink -f "$1")
nranks=${2:-1}
if [ "$nranks" -gt 1 ]; then RUN="mpirun -n $nranks"; else RUN=""; fi

datadir=$(readlink -f ./test7)
nml=$(readlink -f ./test7/namelist.fire)

workdir=$(mktemp -d ./lfnhist.XXXXXX)
cd $workdir
ln -s $datadir/wrf.nc . 2>/dev/null
ln -s $datadir/geo_em.d01.nc . 2>/dev/null
sed 's/end_second = 10/end_second = 1/' $nml > namelist.fire
$RUN $file_exe > log.txt 2>&1 || { echo "run failed"; tail -20 log.txt; cd ..; rm -rf $workdir; exit 1; }

python3 - <<'PYEOF'
import sys, glob
import numpy as np
from netCDF4 import Dataset
ok = True
for f in sorted(glob.glob('fire_output_*.nc')):
    d = Dataset(f)
    if 'lfn_hist' not in d.variables:
        print("  %s: lfn_hist absent" % f); ok = False; continue
    x = np.array(d.variables['lfn_hist'][:])
    lfn = np.array(d.variables['lfn'][:])
    if not np.all(np.isfinite(x)):
        print("  %s: lfn_hist has %d non-finite values" % (f, (~np.isfinite(x)).sum())); ok = False
    elif not np.all(x > 0):
        print("  %s: lfn_hist has non-positive values (min %g) -- a zero contour is a fire front"
              % (f, x.min())); ok = False
    elif x.min() != x.max():
        print("  %s: lfn_hist is not uniform (%g..%g) with no perimeter supplied"
              % (f, x.min(), x.max())); ok = False
    elif x.max() < lfn.max():
        print("  %s: lfn_hist sentinel %g is closer in than the lfn no-fire value %g"
              % (f, x.max(), lfn.max())); ok = False
sys.exit(0 if ok else 1)
PYEOF
status=$?
cd ..
rm -rf $workdir

if [ $status -eq 0 ]; then
  echo "LFN_HIST INIT ($nranks rank(s)): SUCCESS - defined, positive, uniform"
  exit 0
else
  echo "LFN_HIST INIT ($nranks rank(s)): FAILED"
  exit 1
fi

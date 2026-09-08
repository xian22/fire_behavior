#!/bin/bash
#
#################################################
#
# Purpose: A restart must refuse a file it cannot honour, promptly and
#          with a clear message -- never silently continue, and never
#          hang. Under MPI a validation that only some ranks perform
#          would deadlock at the first collective, so each case is run
#          under a timeout and a timeout is a failure.
#
#          Usage: test_restart_reject.s <exe> [nranks]
#
#################################################
#
file_exe=$(readlink -f "$1")
nranks=${2:-1}
timeout_s=60

nml=$(readlink -f ./test7/namelist.fire)
nml8=$(readlink -f ./test8/namelist.fire)
datadir=$(readlink -f ./test7)
datadir8=$(readlink -f ./test8)

workdir=$(mktemp -d ./reject.XXXXXX)
cd $workdir

if [ "$nranks" -gt 1 ]; then RUN="mpirun -n $nranks"; else RUN=""; fi

# Build one good checkpoint (test7 case, so no fuel moisture state)
mkdir gen && cd gen
ln -s $datadir/wrf.nc . 2>/dev/null; ln -s $datadir/geo_em.d01.nc . 2>/dev/null
sed 's/end_second = 10/end_second = 5/' $nml > namelist.fire
$RUN $file_exe > log.txt 2>&1 || { echo "checkpoint generation failed"; exit 1; }
cd ..
cp gen/fire_output_2012-06-25_18:00:05.nc good.nc

n_tests=0
n_passed=0

# $1 = label, $2 = directory holding namelist.fire + fire_restart.nc
run_case () {
  local label="$1" dir="$2"
  n_tests=$(expr $n_tests + 1)
  ( cd $dir && timeout $timeout_s $RUN $file_exe > log.txt 2>&1 )
  local rc=$?
  if [ $rc -eq 124 ]; then
    echo "  $label: FAIL (timed out after ${timeout_s}s -- probable deadlock)"
  elif [ $rc -eq 0 ]; then
    echo "  $label: FAIL (accepted a file it should have rejected)"
  elif grep -q "STOP:" $dir/log.txt; then
    echo "  $label: ok (rejected: $(grep -m1 'STOP:' $dir/log.txt | cut -c1-90))"
    n_passed=$(expr $n_passed + 1)
  else
    echo "  $label: FAIL (exited $rc with no STOP: message)"
  fi
}

# Each case: a directory with a restart namelist and a doctored checkpoint
setup () {
  local dir="$1" src="$2" basenml="${3:-$nml}" datasrc="${4:-$datadir}"
  mkdir -p $dir
  ln -sf $datasrc/wrf.nc $dir/ 2>/dev/null
  ln -sf $datasrc/geo_em.d01.nc $dir/ 2>/dev/null
  sed -e "s/fire_num_ignitions = 1,/fire_num_ignitions = 1,\n fire_restart = .true.,\n fire_restart_file = 'fire_restart.nc',/" \
      $basenml > $dir/namelist.fire
  [ -n "$src" ] && cp $src $dir/fire_restart.nc
}

echo "RESTART REJECTION TESTS ($nranks rank(s)):"

# 1. file missing entirely
setup c_missing ""
run_case "missing file           " c_missing

# 2-5. doctored attributes
for spec in "start:simulation_start:2011-06-25_18:00:00" \
            "dt:dt:0.25" \
            "nx:nx:79" \
            "version:restart_format_version:99"
do
  name=${spec%%:*}; rest=${spec#*:}; att=${rest%%:*}; val=${rest#*:}
  setup c_$name good.nc
  python3 - "$att" "$val" "c_$name/fire_restart.nc" <<'PYEOF'
import sys
from netCDF4 import Dataset
att, val, path = sys.argv[1], sys.argv[2], sys.argv[3]
d = Dataset(path, 'a')
cur = d.getncattr(att)
d.setncattr(att, type(cur)(val) if not isinstance(cur, str) else val)
d.close()
PYEOF
  run_case "wrong $name$(printf '%*s' $((16-${#name})) '')" c_$name
done

# 6. a required field removed
setup c_novar good.nc
python3 - c_novar/fire_restart.nc <<'PYEOF'
import sys
from netCDF4 import Dataset
src = Dataset(sys.argv[1])
import os
tmp = sys.argv[1] + '.tmp'
dst = Dataset(tmp, 'w')
for n, d in src.dimensions.items():
    dst.createDimension(n, len(d))
dst.setncatts({k: src.getncattr(k) for k in src.ncattrs()})
for n, v in src.variables.items():
    if n == 'tign_g':
        continue
    o = dst.createVariable(n, v.datatype, v.dimensions)
    o[:] = v[:]
dst.close(); src.close()
os.replace(tmp, sys.argv[1])
PYEOF
run_case "missing variable       " c_novar

# 7. fmoist_run = .true. restarting from a file with no moisture state
setup c_nofmc good.nc $nml8 $datadir8
run_case "no fmc state for fmoist" c_nofmc

cd ..
rm -rf $workdir

echo ""
if [ $n_passed -eq $n_tests ]; then
  echo "RESTART REJECTION ($nranks rank(s)): SUCCESS - $n_passed of $n_tests"
  exit 0
else
  echo "RESTART REJECTION ($nranks rank(s)): FAILED - $n_passed of $n_tests"
  exit 1
fi

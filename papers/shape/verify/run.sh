#!/usr/bin/env bash
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d)
echo "Temporary directory $work"
cd "$work"
trap 'rm -rf -- "$work"' EXIT
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
python3 -c "if not __debug__: raise SystemExit('Enable assertions')"
mkdir qgrid
for name in moments gamma make disks grid; do
    g++ -O3 -std=c++17 -fopenmp "$src/$name.cpp" -o "$name" -lflint -lgmp
done
./gamma 3600 18000 g3600 &
gamma_pid=$!
./moments 3600 30000 b3600
wait "$gamma_pid"
./make 3600 17900 g3600 b3600 m3600
./disks 17300 m3600 4 240 2.8 d1
./disks 17300 m3600 4.8 65 2.35 d2
./disks 17300 m3600 5.5 20 2 d3
OMP_NUM_THREADS=${OMP_NUM_THREADS:-16} ./grid >grid.log
for name in constants rup ratio bounds central cert mode phase positive leftsigns panels roots; do
    echo "Checking $name"
    python3 "$src/$name.py"
done
echo "All finite checks passed."

#!/bin/sh
# Run from any directory. All checks except the optional diagnostic use the standard library.
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
python3 -c 'assert __debug__'
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
check () {
    python3 "$1" > "$d/out"
    diff -u "results/$2.txt" "$d/out"
    echo "PASS $1"
}
check scripts/check_cumulant.py cumulant
check scripts/check_kernel.py kernel
check code/certify_multipivot.py multipivot
check code/symbol_variance.py symbol-variance
check code/adaptive_check.py adaptive-check
check code/equal_keys_check.py equal-keys
check code/limited_independence_check.py limited-independence
check code/transport_check.py transport
check scripts/audit_right_tail_mass.py right-tail-mass
if [ "${1-}" = "--numeric" ]; then
    OPENBLAS_NUM_THREADS=1 python3 code/shape.py
fi

#!/bin/sh
# Run from any directory. All checks except the optional diagnostic use the standard library.
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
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
check code/check_leaf_thresholds.py leaf-thresholds
check code/symbol_variance.py symbol-variance
check code/adaptive_check.py adaptive-check
check code/equal_keys_check.py equal-keys
check code/limited_independence_check.py limited-independence
check code/transport_check.py transport
check scripts/audit_right_tail_mass.py right-tail-mass
check scripts/check_roots.py roots
check code/symbol_integral_check.py symbol-integral-check
check code/variant_checks.py variant-checks
check code/adaptive_noise_audit.py adaptive-noise-audit
check scripts/check_bands.py bands
check scripts/check_signs.py signs
check code/pivot_progress_check.py pivot-progress
check code/noise_domination.py noise-domination
check code/symbol_residual_check.py symbol-residual
python3 scripts/check_paper2.py --tex papers/sign-changes/main.tex --compare > "$d/out"
python3 scripts/check_paper2_cross.py >> "$d/out"
diff -u results/paper2.txt "$d/out"
echo "PASS paper 2 manuscript certificates and cross-checks"
if [ "${1-}" = "--numeric" ]; then
    OPENBLAS_NUM_THREADS=1 python3 code/shape.py
    OPENBLAS_NUM_THREADS=1 python3 code/shape_orders.py
fi

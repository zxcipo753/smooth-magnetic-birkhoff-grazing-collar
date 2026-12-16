#!/bin/sh
# Local algebra, trajectory, and proof-structure checks. No network calls.
set -eu
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0
unset PYTHONOPTIMIZE
case $# in
    0) ;;
    1) [ "$1" = "--tex" ] || { echo "Usage: ./verify.sh [--tex]" >&2; exit 2; } ;;
    *) echo "Usage: ./verify.sh [--tex]" >&2; exit 2 ;;
esac
test -s ../main.tex || { echo "Cannot find ../main.tex." >&2; exit 1; }
python3 -B - <<'PY'
import sys, os, sympy, mpmath
assert __debug__ and os.getenv('OMP_NUM_THREADS') == '1'
print("Python %s  SymPy %s  mpmath %s" % (sys.version.split()[0],sympy.__version__,mpmath.__version__))
print("OMP_NUM_THREADS=%s, assertions enabled" % os.environ['OMP_NUM_THREADS'])
PY
for f in probes.py threshold_probe.py near_threshold_probe.py row_probe.py chart_probe.py momentum_probe.py action_series.py incidence_probe.py endpoint_probe.py branch_probe.py analytic_probe.py frozen_probe.py polygon_probe.py mixed_probe.py variable_probe.py
do
    printf '\n--- %s ---\n' "$f"
    python3 -B -u "$f"
done
printf '\n--- Manuscript structure and references ---\n'
python3 -B proof_checks.py "$@"
printf '\nAll listed checks passed. Finite examples and symbolic identities do not certify the general analytic proof.\n'

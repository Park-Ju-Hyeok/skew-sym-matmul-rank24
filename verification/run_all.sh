#!/usr/bin/env bash
# Runs every verification script (Python standard library only; no numpy/mpmath needed).
# The two scan scripts need SymPy (optional; skipped with a notice if it is missing).
# Logs go to verification/logs/.  Total < 15 seconds.
set -u
cd "$(dirname "$0")/code"; mkdir -p ../logs
{ date -u +%FT%TZ; python3 --version; } | tee ../logs/environment.txt
rc=0
run() { n=$(echo "$*" | tr ' .' '__'); echo "== $*"; ( time python3 "$@" ) > "../logs/$n.log" 2>&1; e=$?; echo "   exit=$e"; [ $e -ne 0 ] && rc=1; }
run verify_rational.py                 # 960 identities over Q + 2000 random exact products
run verify_Qsqrt6.py                   # 960 identities over Q(sqrt 6) (intermediate solution)
run derive_rational_from_Qsqrt6.py     # isotropy rescaling reproduces the rational file exactly
run koszul_lower_bound.py              # single-factor Koszul flattening: R >= 17
run multi_koszul_18.py                 # multi-factor Koszul flattening K_(5,7,0): rank 615 > 17*36  =>  R >= 18
if python3 -c "import sympy" 2>/dev/null; then
  run multi_koszul_exact_scan.py       # exact-over-Q scan of all multi-Koszul flattenings: best bound 18 (needs SymPy)
  run multi_koszul_scan15.py           # same scan on the concise form 6x10x15: best bound 18, none >= 19 (needs SymPy)
else
  echo "== SymPy not installed: skipping multi_koszul_exact_scan.py and multi_koszul_scan15.py"
fi
run jacobian_gauge.py                  # local rigidity: dim ker J = 63 (all vars), 51 (zero pattern frozen)
echo "== scripts/sanity_check.py (floating point, not a certificate)"
( cd ../../scripts && python3 sanity_check.py ) > ../logs/sanity_check_py.log 2>&1; cat ../logs/sanity_check_py.log
[ $rc -eq 0 ] && echo "ALL CHECKS PASSED" || echo "SOME CHECK FAILED"
exit $rc

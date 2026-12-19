#!/usr/bin/env bash
# Runs every verification script (Python standard library only; no numpy/mpmath needed).
# Logs go to verification/logs/.  Total < 15 seconds.
set -u
cd "$(dirname "$0")/code"; mkdir -p ../logs
{ date -u +%FT%TZ; python3 --version; } | tee ../logs/environment.txt
rc=0
run() { n=$(echo "$*" | tr ' .' '__'); echo "== $*"; ( time python3 "$@" ) > "../logs/$n.log" 2>&1; e=$?; echo "   exit=$e"; [ $e -ne 0 ] && rc=1; }
run verify_rational.py                 # 960 identities over Q + 2000 random exact products
run verify_Qsqrt6.py                   # 960 identities over Q(sqrt 6) (intermediate solution)
run derive_rational_from_Qsqrt6.py     # isotropy rescaling reproduces the rational file exactly
run koszul_lower_bound.py              # Koszul flattening: R >= 17
run jacobian_gauge.py                  # local rigidity: dim ker J = 63 (all vars), 51 (zero pattern frozen)
echo "== scripts/sanity_check.py (floating point, not a certificate)"
( cd ../../scripts && python3 sanity_check.py ) > ../logs/sanity_check_py.log 2>&1; cat ../logs/sanity_check_py.log
[ $rc -eq 0 ] && echo "ALL CHECKS PASSED" || echo "SOME CHECK FAILED"
exit $rc

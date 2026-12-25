#!/bin/sh
# Runs all programs and checks the result lines. Exit code 1 if anything is wrong. Needs Python 3 and numpy.
cd "$(dirname "$0")/programs" || exit 1
PY=${PYTHON:-python3}
OUT=$(for a in "check_formulas.py" "check_formulas.py control" "limit_branch.py" "block_rates.py" "slope.py" "charges.py"; do $PY $a 2>&1; done)
echo "$OUT"
[ "$(echo "$OUT" | grep -c '^RESULT')" -eq 6 ] && [ "$(echo "$OUT" | grep -c '^RESULT.*PASSED$')" -eq 6 ] && { echo "ALL PASSED"; exit 0; }
echo "SOMETHING IS WRONG"; exit 1

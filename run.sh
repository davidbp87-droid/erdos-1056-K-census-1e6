#!/bin/sh
# Reproduce: census + independent reflection implementation to 10^5,
# Python brute/witness/negative checks.  FULL=1 also reruns census to 10^6.
set -e
cd "$(dirname "$0")"
gcc -O3 -march=native -fopenmp -o census census.c
gcc -O3 -march=native -o verify2 verify2.c -lm
OMP_NUM_THREADS=2 nice -n 10 ./census 100000 > census-1e5.out 2>/dev/null
nice -n 10 ./verify2 100000 > verify2-1e5.out 2>/dev/null
diff census-1e5.out verify2-1e5.out
cat census-1e5.out
nice -n 10 python3 verify.py
if [ "$FULL" = 1 ]; then
  rm -f checkpoint.txt highK.txt
  OMP_NUM_THREADS=2 nice -n 10 ./census 1000000 > census-1e6.out 2>/dev/null
  cat census-1e6.out
  diff census-1e6.out results.txt
fi
echo RUN_OK

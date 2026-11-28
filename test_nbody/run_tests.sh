#!/usr/bin/env bash
# Runs all N-body known-answer tests (IAS15 and RK5) in parallel, then
# makes the figures.
#
# Usage: ./run_tests.sh [nDT] [jobs]
#   nDT   number of output intervals DT = 6.28318 (one year each) to
#         integrate. Default 1000000 (1 Myr, about 1.66e8 hydro steps,
#         the length of a production run). Use e.g. 10000 for a quick check.
#   jobs  number of runs in parallel. Default: number of CPUs.
#
# Wall time for the default nDT on a 12-core laptop: about 15 minutes.
# Each IAS15 run takes 2.5-4.5 us per hydro step, each RK5 run 1-3.5 us.

set -euo pipefail
cd "$(dirname "$0")"

NDT="${1:-1000000}"
JOBS="${2:-$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 4)}"

make

mkdir -p results
rm -f results/*.txt results/*.err

# name  arguments
CASES=(
  "kepler_a0.6_e0.05  -s kepler -a 0.6 -e 0.05"
  "kepler_a0.8_e0.05  -s kepler -a 0.8 -e 0.05"
  "kepler_a1.0_e0.05  -s kepler -a 1.0 -e 0.05"
  "kepler_a1.5_e0.05  -s kepler -a 1.5 -e 0.05"
  "kepler_a2.0_e0.05  -s kepler -a 2.0 -e 0.05"
  "kepler_a3.0_e0.05  -s kepler -a 3.0 -e 0.05"
  "kepler_a3.0_e0.9   -s kepler -a 3.0 -e 0.9"
  "oss                -s oss"
)

echo "Running ${#CASES[@]} systems x 2 integrators, nDT=${NDT}, ${JOBS} in parallel..."
for c in "${CASES[@]}"; do
  read -r name args <<< "$c"
  for integ in ias15 rk5; do
    echo "./build/nbody_test -i ${integ} ${args} -n ${NDT} > results/${name}_${integ}.txt 2> results/${name}_${integ}.err && echo done: ${name}_${integ}"
  done
done | xargs -P "${JOBS}" -I CMD sh -c CMD

# Report anything unexpected the integrators printed (e.g. REBOUND warnings).
if grep -il "warning\|error" results/*.err > /dev/null 2>&1; then
  echo "WARNING: messages from the integrators (see results/*.err):"
  grep -i "warning\|error" results/*.err
fi

echo "All runs finished. Making figures..."
python3 plot_tests.py results figures

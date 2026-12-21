#!/bin/bash
# Build the GO26 pilot binaries, from the repository root:
#     bash go26_pilot/build.sh
#  fargo3d_gpu  GPU build of setup go26 (the production runs, run_job.sh)
#  fargo3d_cpu  CPU build of the same code (reference for smoke_test.sh)
# Both link REBOUND for IAS15: REBOUND_DIR is a REBOUND source tree with
# librebound.so built in src/ (default ~/rebound). Takes a few minutes.
set -e
cd "$(dirname "$0")/.."
module load cuda
export REBOUND_DIR=${REBOUND_DIR:-$HOME/rebound}
if [ ! -f "$REBOUND_DIR/src/librebound.so" ]; then
    echo "build.sh: no librebound.so in $REBOUND_DIR/src" >&2
    exit 1
fi
# REBOUND_DIR has to come from the environment: FARGO3D's make.py fails
# on unknown variables given on the make command line.
make clean > /dev/null
make SETUP=go26 PARALLEL=0 GPU=1
mv fargo3d fargo3d_gpu
make clean > /dev/null
make SETUP=go26 PARALLEL=0 GPU=0
mv fargo3d fargo3d_cpu
echo "build.sh: built fargo3d_gpu and fargo3d_cpu (git $(git rev-parse --short HEAD), REBOUND_DIR=$REBOUND_DIR)"

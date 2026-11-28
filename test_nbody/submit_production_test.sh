#!/bin/bash
#SBATCH -p cca
#SBATCH -n 4
#SBATCH -t 24:00:00
#SBATCH --job-name=ias15_production_test
#
# Production comparison: the same production run with IAS15 and RK5, each
# at the parameter file's CFL number and at half of it (4 runs, one core
# each). Submit from the repository root, after building FARGO3D with
# REBOUND (export REBOUND_DIR=...; make clean; make SETUP=fargo) and
# writing the four parameter files and the task file:
#
#   python3 test_nbody/fargo_tests.py production --par 724_IM_system01_pn.par --ntot 1500
#   sbatch test_nbody/submit_production_test.sh
#
# --ntot 1500 is 1500 yr, about 290 orbits of a planet at 3 AU. The half-CFL
# runs take twice as long. When the runs are done:
#
#   python3 test_nbody/fargo_tests.py production-plot
#
disBatch test_nbody/fargo_runs/production/tasks

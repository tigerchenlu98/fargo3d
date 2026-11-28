#!/bin/bash
#SBATCH -p cca
#SBATCH -n 8
#SBATCH -t 01:00:00
#SBATCH --job-name=ias15_mpi_test
#
# MPI consistency of IAS15: only needed for MPI builds of FARGO3D
# (PARALLEL=1). Submit from the repository root after building with
#   export REBOUND_DIR=...; make clean; make SETUP=fargo PARALLEL=1
#
python3 test_nbody/fargo_tests.py mpi --exe ./fargo3d --mpirun "srun -n" --nprocs "${SLURM_NTASKS}"

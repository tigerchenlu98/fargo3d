#!/bin/bash
# GO26 pilot smoke test, about 10 minutes on one GPU. From the repository
# root, after 'bash go26_pilot/build.sh':
#     sbatch go26_pilot/smoke_test.sh
# Summary (one PASS/FAIL line per check):
#     go26_pilot/logs/smoke_<jobid>/summary.txt
#
#  1. GPU timing at full resolution: P06 and P10 (1 and 10 MJ), 40 DT
#     each; wall time per DT between outputs 1 and 2, projected to 1 Myr.
#  2. GPU vs CPU on a coarse 398x274 mesh, P06 and P10, 10 DT with an
#     output every DT. Density and velocity fields, disc mass, edge fluxes,
#     floor mass and planet positions after 1 DT, where the two builds
#     differ only by round-off (~1e-13). Later outputs drift apart as the
#     flow near the planets amplifies round-off; that drift is reported,
#     not tested.
#  3. GPU restart: coarse P06 stopped at output 5, prepared with
#     restart_prep.py and continued with -S 5, against the straight run
#     1 DT after the restart.
#  4. IAS15 known-answer tests (test_nbody/, 20000 yr) against the REBOUND
#     library found here.
#  5. Job-script plumbing: 'sbatch --test-only' of the resubmission that
#     run_job.sh makes, and the job's PreemptTime readable with scontrol.
#
# The runs use the production P06 and P10 inputs (make_runs.py) with only
# the mesh, the length and the output directory changed. Outputs go to
# $GO26_SMOKE_ROOT/<jobid>/ (default below), away from the production runs.
#
#SBATCH --job-name=go26smoke
#SBATCH --partition=gpupreempt
#SBATCH --qos=gpupreempt
#SBATCH --gres=gpu:1
#SBATCH --constraint=a100-80gb|h100|h200
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --output=go26_pilot/logs/smoke_%j.out

cd "${SLURM_SUBMIT_DIR:?submit with sbatch}" || exit 1
module load cuda python
export REBOUND_DIR=${REBOUND_DIR:-$HOME/rebound}
LOG=go26_pilot/logs/smoke_$SLURM_JOB_ID
OUT=${GO26_SMOKE_ROOT:-/mnt/home/tlu10/ceph/fargo_outputs/go26_smoke}/$SLURM_JOB_ID
RUNS=$LOG/runs
mkdir -p "$RUNS" "$OUT"
for b in fargo3d_gpu fargo3d_cpu; do
    [ -x "$b" ] || { echo "smoke_test: missing ./$b, run go26_pilot/build.sh" >&2; exit 1; }
done
{
    echo "host $(hostname), job $SLURM_JOB_ID, partition $SLURM_JOB_PARTITION, qos ${SLURM_JOB_QOS:-unset}"
    nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv,noheader
    echo "git $(git rev-parse --short HEAD)$(git diff --quiet HEAD -- src std setups || echo +dirty)"
    ldd fargo3d_gpu | grep -i "rebound\|cudart"
} > "$LOG/env.txt" 2>&1

# Run files.
python3 go26_pilot/make_runs.py --only P06 P10 --runs-dir "$RUNS/base" --output-root "$OUT" \
    > "$LOG/make_runs.txt" 2>&1 || { cat "$LOG/make_runs.txt"; exit 1; }
variant() {   # name base nx ny ntot ninterm diag_every profile_every
    sed -e "s#^OutputDir[[:space:]].*#OutputDir\t\t$OUT/$1/#" \
        -e "s/^Nx[[:space:]].*/Nx\t\t\t$3/" -e "s/^Ny[[:space:]].*/Ny\t\t\t$4/" \
        -e "s/^Ntot[[:space:]].*/Ntot\t\t\t$5/" -e "s/^Ninterm[[:space:]].*/Ninterm\t\t\t$6/" \
        -e "s/^Go26DiagEvery[[:space:]].*/Go26DiagEvery\t\t$7/" \
        -e "s/^Go26ProfileEvery[[:space:]].*/Go26ProfileEvery\t$8/" \
        "$RUNS/base/$2/$2.par" > "$RUNS/$1.par"
}
variant P06f  P06 1990 1368  40 20 20 200
variant P10f  P10 1990 1368  40 20 20 200
variant P06cg P06  398  274  10  1  1  10
variant P06cc P06  398  274  10  1  1  10
variant P10cg P10  398  274  10  1  1  10
variant P10cc P10  398  274  10  1  1  10
variant P06rs P06  398  274   5  1  1  10

# CPU work in the background: reference runs and the IAS15 tests.
./fargo3d_cpu "$RUNS/P06cc.par" > "$LOG/P06cc.log" 2>&1 &
./fargo3d_cpu "$RUNS/P10cc.par" > "$LOG/P10cc.log" 2>&1 &
( cd test_nbody && ./run_tests.sh 20000 4 && cp figures/summary.md "../$LOG/ias15_summary.md" ) \
    > "$LOG/ias15.log" 2>&1 &

# GPU runs, one after the other.
gpu() {   # name args...
    local name=$1 s=$SECONDS; shift
    ./fargo3d_gpu "$@" > "$LOG/$name.log" 2>&1
    echo "$name exit=$? wall=$((SECONDS - s))s" >> "$LOG/gpu_runs.txt"
}
gpu P06f  "$RUNS/P06f.par"
gpu P10f  "$RUNS/P10f.par"
gpu P06cg "$RUNS/P06cg.par"
gpu P10cg "$RUNS/P10cg.par"
gpu P06rs_a "$RUNS/P06rs.par"
sed "s/^Ntot[[:space:]].*/Ntot\t\t\t10/" "$RUNS/P06rs.par" > "$RUNS/P06rs.tmp" && mv "$RUNS/P06rs.tmp" "$RUNS/P06rs.par"
STATE=$(python3 go26_pilot/restart_prep.py "$RUNS/P06rs.par" 2> "$LOG/restart_prep.txt")
echo "restart_prep: $STATE" >> "$LOG/gpu_runs.txt"
gpu P06rs_b -S "${STATE#RESTART }" "$RUNS/P06rs.par"

# Job-script plumbing.
sbatch --test-only --begin=now+60 --array=6 -p "$SLURM_JOB_PARTITION" \
    ${SLURM_JOB_QOS:+--qos=$SLURM_JOB_QOS} go26_pilot/run_job.sh > "$LOG/sbatch_test.txt" 2>&1
echo "exit=$?" >> "$LOG/sbatch_test.txt"
scontrol show job "$SLURM_JOB_ID" | grep -o "PreemptTime=[^ ]*\|Requeue=[^ ]*" > "$LOG/scontrol.txt"

wait
python3 go26_pilot/smoke_check.py "$LOG" "$OUT" | tee "$LOG/summary.txt"

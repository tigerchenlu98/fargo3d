#!/bin/bash
# GO26 pilot: one run per Slurm array task. The task ID is the run number
# (P06 -> 6, i.e. line 6 of go26_pilot/runs/runs.txt).
#
# Submit from the repository root (fargo3d has to start there):
#   sbatch --array=1,6,11,16 go26_pilot/run_job.sh             # the 1 MJ runs
#   sbatch --array=2-5,7-10,12-15,17-20 go26_pilot/run_job.sh  # the rest
#
# Preemptible, on rusty's gpupreempt partition, where a preempted job is
# CANCELLED (QOS gpupreempt, PreemptMode=CANCEL), not requeued. So the job
# resubmits itself:
#  - preemption (TERM, and Slurm has set the job's PreemptTime): stop
#    fargo3d, submit a new job for the same run, exit;
#  - 10 min before the wall-time limit (USR1): the same;
#  - scancel by you (TERM, no PreemptTime): stop fargo3d, no resubmission;
#  - fargo3d exits with an error: no resubmission (no crash loops);
#  - <OutputDir>/STOP exists: never resubmit.
# Every start runs restart_prep.py, which picks the last complete snapshot
# (FRESH / RESTART N / DONE) and trims the time series to it: at most one
# output interval (2000 DT, ~1470 yr) of work is redone per interruption.
# A lock file stops two jobs from running the same run at once. Exception:
# a job outside gpupreempt that finds the run held by a gpupreempt job
# cancels that job, waits for it to stop, and takes the run over (so a
# copy submitted to the gpu partition can replace a preemptible one).
# Each start and stop is logged to <OutputDir>/go26_segments.log.
#
# Extra sbatch options for the resubmissions: put them in GO26_SBATCH_OPTS
# at submission (e.g. GO26_SBATCH_OPTS="--constraint=h100" sbatch ...).
#
#SBATCH --job-name=go26
#SBATCH --partition=gpupreempt
#SBATCH --qos=gpupreempt
#SBATCH --gres=gpu:1
#SBATCH --constraint=a100-80gb|h100|h200
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=7-00:00:00
#SBATCH --no-requeue
#SBATCH --open-mode=append
#SBATCH --signal=B:USR1@600
#SBATCH --output=go26_pilot/logs/go26_%A_%a.out

BIN=${GO26_BIN:-./fargo3d_gpu}           # GPU build of the go26 setup
CLEANUP_EVERY=${GO26_CLEANUP_EVERY:-1800} # s between snapshot prunes
MAX_SEGMENTS=${GO26_MAX_SEGMENTS:-100}    # safety stop on resubmissions

cd "${SLURM_SUBMIT_DIR:?run this through sbatch}" || exit 1
if [ ! -d setups/go26 ] || [ ! -x "$BIN" ]; then
    echo "go26: start from the repository root, with the binary $BIN built" >&2
    exit 1
fi
command -v module > /dev/null && module load cuda

TASK=${SLURM_ARRAY_TASK_ID:?submit as an array job}
RUN=$(sed -n "${TASK}p" go26_pilot/runs/runs.txt)
PAR=go26_pilot/runs/$RUN/$RUN.par
[ -n "$RUN" ] && [ -f "$PAR" ] || { echo "go26: no run for array task $TASK" >&2; exit 1; }
OUTDIR=$(awk '$1 == "OutputDir" {print $2}' "$PAR")
mkdir -p "$OUTDIR"
SEGLOG=$OUTDIR/go26_segments.log
LOCK=$OUTDIR/go26.lock
T0=$(date +%s)
SEG=$(grep -c " START " "$SEGLOG" 2> /dev/null); SEG=${SEG:-0}

seglog() { echo "$(date '+%F %T') job=$SLURM_JOB_ID seg=$SEG $*" >> "$SEGLOG"; }
elapsed() { echo "$(( $(date +%s) - T0 )) s"; }

# One job per run at a time.
if [ -f "$LOCK" ]; then
    OTHER=$(cat "$LOCK")
    if [ "$OTHER" != "$SLURM_JOB_ID" ] && squeue -h -j "$OTHER" -t R,CG 2> /dev/null | grep -q .; then
        OTHERPART=$(squeue -h -j "$OTHER" -o %P 2> /dev/null | head -1)
        if [ "$OTHERPART" = "gpupreempt" ] && [ "$SLURM_JOB_PARTITION" != "gpupreempt" ]; then
            seglog "TAKEOVER: cancelling gpupreempt job $OTHER running $RUN"
            scancel "$OTHER"
            for _ in $(seq 60); do   # up to 5 min (KillWait is 60 s)
                squeue -h -j "$OTHER" 2> /dev/null | grep -q . || break
                sleep 5
            done
            if squeue -h -j "$OTHER" 2> /dev/null | grep -q .; then
                seglog "NOT STARTED: job $OTHER still running after scancel"
                exit 1
            fi
        else
            seglog "NOT STARTED: job $OTHER is running $RUN"
            exit 1
        fi
    fi
fi
echo "$SLURM_JOB_ID" > "$LOCK"
unlock() { [ "$(cat "$LOCK" 2> /dev/null)" = "$SLURM_JOB_ID" ] && rm -f "$LOCK"; }

if [ "$SEG" -ge "$MAX_SEGMENTS" ]; then
    seglog "NOT STARTED: $SEG segments already (GO26_MAX_SEGMENTS)"
    unlock; exit 1
fi

STATE=$(python3 go26_pilot/restart_prep.py "$PAR") || { seglog "restart_prep failed"; unlock; exit 1; }
GPU=$(nvidia-smi --query-gpu=name --format=csv,noheader 2> /dev/null | head -1)
seglog "START $RUN $STATE host=$(hostname) gpu='$GPU' partition=$SLURM_JOB_PARTITION" \
       "git=$(git rev-parse --short HEAD 2> /dev/null)$(git diff --quiet HEAD -- src std setups 2> /dev/null || echo +dirty)" \
       "bin_md5=$(md5sum "$BIN" | cut -c1-12)"
echo "go26: $RUN segment $SEG: $STATE"

case $STATE in
    DONE)      seglog "DONE"; unlock; exit 0 ;;
    FRESH)     ARGS=("$PAR") ;;
    RESTART*)  ARGS=(-S "${STATE#RESTART }" "$PAR") ;;
    *)         seglog "unexpected restart_prep output: $STATE"; unlock; exit 1 ;;
esac

FPID=""; CPID=""
stop_children() {
    [ -n "$CPID" ] && kill "$CPID" 2> /dev/null
    if [ -n "$FPID" ] && kill -0 "$FPID" 2> /dev/null; then
        kill -TERM "$FPID"; wait "$FPID" 2> /dev/null
    fi
}
resubmit() {
    if [ -e "$OUTDIR/STOP" ]; then
        seglog "$OUTDIR/STOP exists: not resubmitting"; return
    fi
    local NEW
    NEW=$(sbatch --parsable --begin=now+60 --array="$TASK" -p "$SLURM_JOB_PARTITION" \
                 ${SLURM_JOB_QOS:+--qos=$SLURM_JOB_QOS} $GO26_SBATCH_OPTS go26_pilot/run_job.sh 2>&1)
    seglog "RESUBMITTED as job $NEW"
}
on_usr1() {
    stop_children
    seglog "STOP wall-time limit after $(elapsed)"
    unlock; resubmit; exit 0
}
on_term() {
    stop_children
    local PT
    PT=$(scontrol show job "$SLURM_JOB_ID" 2> /dev/null | grep -o "PreemptTime=[^ ]*" | cut -d= -f2)
    if [ -n "$PT" ] && [ "$PT" != "None" ]; then
        seglog "STOP preempted (PreemptTime=$PT) after $(elapsed)"
        unlock; resubmit
    else
        seglog "STOP cancelled (TERM, not a preemption) after $(elapsed): not resubmitting"
        unlock
    fi
    exit 143
}
trap on_usr1 USR1
trap on_term TERM INT

# Prune old snapshots while the run goes (keeps the newest two complete ones).
( while sleep "$CLEANUP_EVERY"; do python3 go26_pilot/restart_prep.py "$PAR" --cleanup; done ) &
CPID=$!

"$BIN" "${ARGS[@]}" &
FPID=$!
wait "$FPID"
RC=$?
kill "$CPID" 2> /dev/null

[ "$RC" -eq 143 ] && on_term   # fargo3d got Slurm's TERM before this shell did
python3 go26_pilot/restart_prep.py "$PAR" --cleanup
unlock
if [ "$RC" -ne 0 ]; then
    seglog "FAIL fargo3d exit code $RC after $(elapsed): not resubmitted"
    exit "$RC"
fi
FINAL=$(python3 go26_pilot/restart_prep.py "$PAR" --dry-run)
seglog "END fargo3d exit 0 after $(elapsed): $FINAL"
[ "$FINAL" = "DONE" ] || exit 1

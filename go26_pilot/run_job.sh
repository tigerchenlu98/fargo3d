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
#  - <OutputDir>/STOP exists: never resubmit, and later jobs exit at once.
# Every start runs restart_prep.py, which picks the last complete snapshot
# (FRESH / RESTART N / DONE) and trims the time series to it: at most one
# output interval (2000 DT, ~1470 yr) of work is redone per interruption.
# A lock file stops two jobs from running the same run at once. Exception:
# a job outside gpupreempt that finds the run held by a gpupreempt job
# cancels that job, waits for it to stop, and takes the run over (so a
# copy submitted to the gpu partition can replace a preemptible one).
# Each start and stop is logged to <OutputDir>/go26_segments.log.
#
# Instability: a watcher reads <OutputDir>/go26events.dat every
# GO26_WATCH_EVERY s. After the first close encounter (pair within one
# mutual Hill radius) or a planet leaving the mesh, the run continues for
# GO26_GRACE_YR years (default 10 kyr) to record the outcome, then ends
# for good: STOP_UNSTABLE (the event) and STOP are written, nothing is
# resubmitted, and later jobs for the run exit at once.
# Failures: fargo3d exiting with an error is retried (resubmitted after
# 10 min) up to GO26_MAX_FAILS consecutive times; after an instability
# event a failure ends the run like the watcher does.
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
MAX_SEGMENTS=${GO26_MAX_SEGMENTS:-5000}   # safety stop on resubmissions
WATCH_EVERY=${GO26_WATCH_EVERY:-300}      # s between instability checks
GRACE_YR=${GO26_GRACE_YR:-10000}          # yr run after the first instability event
MAX_FAILS=${GO26_MAX_FAILS:-3}            # consecutive fargo3d failures retried
STOP_EVENTS="PAIR_WITHIN_1_MUTUAL_HILL|OFF_MESH_INNER|OFF_MESH_OUTER"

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

# A run that has ended (instability) or was stopped by hand never restarts.
if [ -e "$OUTDIR/STOP_UNSTABLE" ] || [ -e "$OUTDIR/STOP" ]; then
    seglog "NOT STARTED: $( [ -e "$OUTDIR/STOP_UNSTABLE" ] && echo "ended after instability" || echo "STOP file" )"
    exit 0
fi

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

FPID=""; CPID=""; WPID=""
stop_children() {
    [ -n "$CPID" ] && kill "$CPID" 2> /dev/null
    [ -n "$WPID" ] && kill "$WPID" 2> /dev/null
    if [ -n "$FPID" ] && kill -0 "$FPID" 2> /dev/null; then
        kill -TERM "$FPID"; wait "$FPID" 2> /dev/null
    fi
}
first_event() {   # earliest stopping event in go26events.dat, or nothing
    grep -v "^#" "$OUTDIR/go26events.dat" 2> /dev/null | grep -E "$STOP_EVENTS" | sort -g | head -1
}
end_unstable() {   # $1: why; writes the markers
    { echo "first instability event (t code units, event, planets, value): $(first_event)"
      echo "run ended $(date '+%F %T') by job $SLURM_JOB_ID: $1"; } > "$OUTDIR/STOP_UNSTABLE"
    touch "$OUTDIR/STOP"
}
resubmit() {   # $1: delay in s before the new job may start
    if [ -e "$OUTDIR/STOP" ]; then
        seglog "$OUTDIR/STOP exists: not resubmitting"; return
    fi
    local NEW
    NEW=$(sbatch --parsable --begin=now+"${1:-60}" --array="$TASK" -p "$SLURM_JOB_PARTITION" \
                 ${SLURM_JOB_QOS:+--qos=$SLURM_JOB_QOS} $GO26_SBATCH_OPTS go26_pilot/run_job.sh 2>&1)
    seglog "RESUBMITTED as job $NEW"
}
on_usr1() {
    stop_children
    seglog "STOP wall-time limit after $(elapsed)"
    # On a non-preemptible partition the new job may start at once, so it
    # keeps its slot ahead of low-priority (--nice) copies of other runs.
    unlock; resubmit "$( [ "$SLURM_JOB_PARTITION" = gpupreempt ] && echo 60 || echo 0 )"; exit 0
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

# Instability watcher: ends the run GRACE_YR after the first stopping event.
( while sleep "$WATCH_EVERY"; do
      EV=$(first_event); [ -n "$EV" ] || continue
      TNOW=$(tail -1 "$OUTDIR/bigplanet0.dat" 2> /dev/null | awk '{print $9}')
      if awk -v a="$TNOW" -v b="$(echo "$EV" | awk '{print $1}')" -v g="$GRACE_YR" \
             'BEGIN {exit !(a != "" && a + 0 >= b + g*6.283185307179586)}'; then
          end_unstable "$GRACE_YR yr after the event (t = $TNOW)"
          kill -TERM "$FPID" 2> /dev/null
          exit 0
      fi
  done ) &
WPID=$!

wait "$FPID"
RC=$?
kill "$CPID" "$WPID" 2> /dev/null

if [ -e "$OUTDIR/STOP_UNSTABLE" ]; then
    python3 go26_pilot/restart_prep.py "$PAR" --cleanup
    seglog "END unstable after $(elapsed): $(tail -1 "$OUTDIR/STOP_UNSTABLE")"
    unlock; exit 0
fi
[ "$RC" -eq 143 ] && on_term   # fargo3d got Slurm's TERM before this shell did
python3 go26_pilot/restart_prep.py "$PAR" --cleanup
unlock
if [ "$RC" -ne 0 ]; then
    if [ -n "$(first_event)" ]; then
        end_unstable "fargo3d exit code $RC after the event"
        seglog "END unstable: fargo3d exit code $RC after an instability event"
        exit 0
    fi
    seglog "FAIL fargo3d exit code $RC after $(elapsed)"
    NFAIL=$(awk '/ FAIL /{n++} / (STOP|END) /{n=0} END{print n+0}' "$SEGLOG")
    if [ "$NFAIL" -lt "$MAX_FAILS" ]; then
        seglog "RETRY $NFAIL of $MAX_FAILS consecutive failures"
        resubmit 600
    else
        seglog "$NFAIL consecutive failures: not resubmitted"
    fi
    exit "$RC"
fi
FINAL=$(python3 go26_pilot/restart_prep.py "$PAR" --dry-run)
seglog "END fargo3d exit 0 after $(elapsed): $FINAL"
[ "$FINAL" = "DONE" ] || exit 1

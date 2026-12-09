#!/bin/bash
# ---------------------------------------------------------------------------
# Column-merge the per-filter m8 partials into the combined
# ..._resbgsub_m8.fits and de-duplicate it -> ..._resbgsub_m8_dedup.fits.
# afterok on all the per-filter submit_cataloging_m8_partial jobs.  Refuses to
# write a half-merged m8 if a partial is missing (no silent band fallback).
# ---------------------------------------------------------------------------
#SBATCH --job-name=catalog_m8merge
#SBATCH --account=astronomy-dept
#SBATCH --qos=astronomy-dept-b
#SBATCH --partition=hpg-default
#SBATCH --cpus-per-task=1
#SBATCH --mem=32gb
#SBATCH --time=01:00:00
#SBATCH --output=/orange/adamginsburg/jwst/logs/catalog_%x_%j.out

# No core dumps.  A python SIGBUS in a 60+ GB reduction writes a core file
# the size of the process (43 GiB measured, 2026-08-06) into the working
# directory, and /orange runs at 97% full.  HiPerGator sets
# PropagateResourceLimits=NONE, so a `ulimit -c 0` in the submitting shell
# does NOT reach the compute node -- it has to be set here, inside the batch
# script itself (jwst-gc-pipeline#428).
ulimit -c 0

source ~/.bash_profile 2>/dev/null
export TMPDIR="${SLURM_TMPDIR:-/blue/adamginsburg/adamginsburg/tmp}"; export TMP="$TMPDIR" TEMP="$TMPDIR"; mkdir -p "$TMPDIR"

TARGET=${TARGET:-sickle}
MODULES=${MODULES:-nrcb}
# Refuse a comma-valued --export variable that sbatch truncated: MODULES=nrca,nrcb
# in the --export list arrives as MODULES=nrca and the job exits rc=0 on ONE
# module.  SLURM_EXPORT_ENV still holds the untruncated string, so the helper
# compares the two (_refuse_truncated_export.sh).  Same locator fallback as
# _pipe_root.sh below: sbatch runs a COPY of this script from a spool dir.
_RTE_H=""
# Last candidate: the directory of the path this job was SUBMITTED by (scontrol
# Command=) -- covers `sbatch /abs/path/scripts/reduction/x.sbatch` from outside the
# repo with PIPE_ROOT unset, where every other candidate misses.
_RTE_CMD=""
if [ -n "${SLURM_JOB_ID:-}" ]; then
    _RTE_CMD=$(timeout 20 scontrol show job "$SLURM_JOB_ID" 2>/dev/null | sed -n 's/^ *Command=\([^ ]*\).*/\1/p' | head -1) || _RTE_CMD=""
fi
for _d in "${GC_SCRIPTS_DIR:-}" "$(dirname "$(readlink -f "${BASH_SOURCE[0]:-$0}")")" \
          "${PIPE_ROOT:-}/scripts/reduction" "${SLURM_SUBMIT_DIR:-}/scripts/reduction" \
          "${_RTE_CMD:+$(dirname "$_RTE_CMD")}"; do
    [ -n "$_d" ] && [ -r "$_d/_refuse_truncated_export.sh" ] && { _RTE_H="$_d/_refuse_truncated_export.sh"; break; }
done
if [ -n "$_RTE_H" ]; then . "$_RTE_H"
else echo "[refuse-truncated-export] WARNING: _refuse_truncated_export.sh not found; an sbatch --export truncation of MODULES/EACH_SUFFIX would NOT be caught" >&2; fi
FILTERS=${FILTERS:-"F187N F210M F335M F470N F480M"}
CATDIR=${CATDIR:-/orange/adamginsburg/jwst/${TARGET}/catalogs}
M7=${M7:-}
MERGE_EXTRA=${MERGE_EXTRA:-}

PIPE_ROOT=${PIPE_ROOT:-}
# Locate the helper.  sbatch COPIES the batch script to a spool dir, so
# ${BASH_SOURCE[0]} at runtime need not be the repo copy -- hence the ordered
# fallback.  If PIPE_ROOT is set and the helper cannot be found we STOP: a
# missing pin is the failure this exists to prevent, so it must not be skipped.
_PR_H=""
for _d in "${GC_SCRIPTS_DIR:-}" "$(dirname "$(readlink -f "${BASH_SOURCE[0]:-$0}")")" \
          "${PIPE_ROOT:-}/scripts/reduction" "${SLURM_SUBMIT_DIR:-}/scripts/reduction"; do
    [ -n "$_d" ] && [ -r "$_d/_pipe_root.sh" ] && { _PR_H="$_d/_pipe_root.sh"; break; }
done
if [ -n "$_PR_H" ]; then . "$_PR_H"
elif [ -n "${PIPE_ROOT:-}" ]; then
    echo "[pipe-root] PIPE_ROOT=$PIPE_ROOT set but _pipe_root.sh not found -- refusing" >&2
    exit 2
fi
PY=${PYTHON:-/blue/adamginsburg/adamginsburg/miniconda3/envs/python313/bin/python}
# Locate m8_merge_partials.py robustly.  Under `sbatch` SLURM copies the batch
# script to a spool dir, so ${BASH_SOURCE[0]} points there and $HERE/<sibling>.py
# does not exist (silent rc=2 merge failure, w51 m8).  Resolve via the pipeline
# repo root instead: PIPE_ROOT if given, else the installed package location.
if [ -n "$PIPE_ROOT" ] && [ -f "$PIPE_ROOT/scripts/reduction/m8_merge_partials.py" ]; then
    MERGE_PY="$PIPE_ROOT/scripts/reduction/m8_merge_partials.py"
else
    REPO="$("$PY" -c 'import jwst_gc_pipeline,os;print(os.path.dirname(os.path.dirname(jwst_gc_pipeline.__file__)))' 2>/dev/null)"
    MERGE_PY="$REPO/scripts/reduction/m8_merge_partials.py"
fi
if [ ! -f "$MERGE_PY" ]; then
    echo "FATAL: cannot locate m8_merge_partials.py (tried PIPE_ROOT and package root '$REPO'); set PIPE_ROOT to the repo." >&2
    exit 66
fi

# See submit_cataloging_m8_partial.sbatch: only rename a bare submission.
if [ "${SLURM_JOB_NAME:-catalog_m8merge}" = "catalog_m8merge" ] && [ -n "${SLURM_JOB_ID:-}" ]; then
    scontrol update JobId="$SLURM_JOB_ID" \
        JobName="${TARGET}${PROPOSAL}-o${FIELD}-m8-merge" 2>/dev/null || true
fi

FILT_CSV=$(echo "$FILTERS" | tr ' ' ',')

echo "M8_MERGE start $(date -u +%FT%TZ) NODE=$(hostname) target=$TARGET filters=$FILT_CSV modules=$MODULES"
if [ -n "$M7" ]; then
    "$PY" "$MERGE_PY" --m7="$M7" --filters="$FILT_CSV" --execute $MERGE_EXTRA
    rc=$?
else
    # MODULES is the same list the partials ran over (e.g. "nrca,nrcb,merged"),
    # and each module has its own m7 anchor and its own partials.  Passing the
    # whole list as one --module token derived an anchor named
    # basic_nrca,nrcb,merged_..._m7.fits, which never exists (w51 m8, 2026-10-15).
    rc=0
    for MOD in $(echo "$MODULES" | tr ',' ' '); do
        echo "M8_MERGE module=$MOD"
        "$PY" "$MERGE_PY" --catdir="$CATDIR" --module="$MOD" --obs="$FIELD" \
            --filters="$FILT_CSV" --execute $MERGE_EXTRA
        mrc=$?
        echo "M8_MERGE module=$MOD rc=$mrc"
        [ $mrc -ne 0 ] && rc=$mrc
    done
fi
echo "M8_MERGE_DONE rc=$rc $(date -u +%FT%TZ)"
# Propagate the real exit code: a trailing echo previously masked a failed merge
# as SLURM COMPLETED (the merge could silently not run and the job still passed).
exit $rc

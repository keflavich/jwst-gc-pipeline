#!/bin/bash
# ---------------------------------------------------------------------------
# Cataloging SLURM submitter (refactored jwst_gc_pipeline).
#
# Runs the ACTIVE per-exposure manual photometry pipeline
# (crowdsource_catalogs_long.py --each-exposure: m-phases m12/m3..m7).
# This is module-importable, so it is run via `python -m` (unlike the
# reduction entry point). Array over filters: one task per filter.
#
# Run this AFTER submit_reduction.sbatch has produced the *_crf.fits.
#
# Usage:
#   sbatch --array=0-7 scripts/reduction/submit_cataloging.sbatch
#   sbatch --array=0-3 --export=ALL,PROPOSAL=2221,FIELD=001,TARGET=brick,\
#          FILTERS="F405N F410M F466N F212N" scripts/reduction/submit_cataloging.sbatch
# ---------------------------------------------------------------------------
# NOTE: not all targets are in the Galactic Center -- the job is renamed to
# "<target>-catalog" at runtime (below) once TARGET is known.  This static
# default only shows until the job starts.
# JOB NAMING (STANDING RULE -- do not submit with the generic name):
#   ALWAYS pass a descriptive name at submit time:
#     sbatch --job-name=<target><program>-o<obsid>-cat[-FILTER] ...
#     e.g. --job-name=brick2221-o001-cat-F182M
#   Pending jobs show ONLY this static name; the runtime rename fires at START.
#SBATCH --job-name=catalog
#SBATCH --account=astronomy-dept
#SBATCH --qos=astronomy-dept-b
#SBATCH --partition=hpg-default
#SBATCH --cpus-per-task=32
#SBATCH --mem=128gb
#SBATCH --time=48:00:00
#SBATCH --output=/orange/adamginsburg/jwst/logs/catalog_%x_%A_%a.out

# No core dumps.  A python SIGBUS in a 60+ GB reduction writes a core file
# the size of the process (43 GiB measured, 2026-08-06) into the working
# directory, and /orange runs at 97% full.  HiPerGator sets
# PropagateResourceLimits=NONE, so a `ulimit -c 0` in the submitting shell
# does NOT reach the compute node -- it has to be set here, inside the batch
# script itself (jwst-gc-pipeline#428).
ulimit -c 0

# ~/.bash_profile sources ~/.bashrc, which exports CRDS_PATH and STPSF_PATH on
# this account -- so sourcing it OVERWRITES whatever the caller set, and a bare
# ${VAR:-default} below would then read .bashrc's value rather than the caller's.
# Remember what the caller passed, first.
_caller_CRDS_PATH=${CRDS_PATH:-}
_caller_CRDS_SERVER_URL=${CRDS_SERVER_URL:-}
source ~/.bash_profile 2>/dev/null
export CRDS_PATH=${_caller_CRDS_PATH:-${CRDS_PATH:-/orange/adamginsburg/jwst/crds}}
# Run guard (jwst_gc_pipeline.versioning.tags.assert_runnable_version): the
# imaging/cataloging entry points HARD-BLOCK an untagged or dirty tree.  The live
# reduction runs from the working tree (a development run), so permit it by
# default -- it stamps a dev tag, so its products can never masquerade as a
# release.  A RELEASE run should check out a release tag: a tagged, clean tree
# passes as production regardless of this flag.  Set GC_ALLOW_DEV=0 to force the
# block (e.g. to guarantee a run is on a tagged checkout).
export GC_ALLOW_DEV="${GC_ALLOW_DEV:-1}"
export CRDS_SERVER_URL=${_caller_CRDS_SERVER_URL:-${CRDS_SERVER_URL:-https://jwst-crds.stsci.edu}}
# CRDS transient-outage retries.  The client's own defaults are ONE attempt with
# a ZERO-second delay (crds.core.config.get_client_retry_count/_delay_seconds),
# so a single 504 from jwst-crds.stsci.edu kills the whole job -- even when the
# reference it wants is already in CRDS_PATH.  Observed 2026-08-06 across three
# consecutive campaign cycles:
#
#   cloudc  4 of 4 merged reduces   FileNotFoundError .../pars-tweakregstep_0051.asdf
#   sgrc    4 of 8 reduce tasks     ClientResponseError 504 .../_0039.asdf
#   sgrb2   3 of 11 reduce tasks    504 / FileNotFoundError .../_0041,_0056,_0035.asdf
#
# Every one of those files was already cached; the server was answering its root
# at 200 while timing out on file GETs, and recovered within minutes each time.
# Retrying is provenance-neutral -- same context, same files, same bytes -- so
# this changes nothing about what a product is calibrated against.  It is NOT a
# reason to pin CRDS_CONTEXT or set CRDS_READONLY_CACHE; both of those DO change
# provenance and neither is needed to survive a blip.
export CRDS_CLIENT_RETRY_COUNT=${CRDS_CLIENT_RETRY_COUNT:-8}
export CRDS_CLIENT_RETRY_DELAY_SECONDS=${CRDS_CLIENT_RETRY_DELAY_SECONDS:-20}

# Scratch on node-local SLURM_TMPDIR, never /tmp (fills node root fs).
export TMPDIR="${SLURM_TMPDIR:-/blue/adamginsburg/adamginsburg/tmp}"
export TMP="$TMPDIR" TEMP="$TMPDIR"
mkdir -p "$TMPDIR"

# Guard: these four travel together. Overriding SOME of them silently runs the
# requested filters against the DEFAULT target's paths (2026-07-11: a brick
# F466N submission without TARGET ran as target=sgrc/o012 and crashed).
if [ -n "${PROPOSAL:-}${FIELD:-}${TARGET:-}${EACH_SUFFIX:-}${MODULES:-}" ]; then
    for v in PROPOSAL FIELD TARGET EACH_SUFFIX MODULES; do
        if [ -z "${!v:-}" ]; then
            echo "FATAL: $v not set but other target env vars are -- set ALL of PROPOSAL/FIELD/TARGET/EACH_SUFFIX together." >&2
            exit 64
        fi
    done
fi
PROPOSAL=${PROPOSAL:-4147}
FIELD=${FIELD:-012}
TARGET=${TARGET:-sgrc}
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
EACH_SUFFIX=${EACH_SUFFIX:-destreak_o012_crf}
FILTERS=${FILTERS:-"F115W F162M F182M F212N F360M F405N F470N F480M"}

# Per-filter suffix override, e.g.
# EACH_SUFFIX_OVERRIDES="F187N:destreak_o007_crf,F210M:destreak_o007_crf".
# A field whose destreak policy splits by wavelength (sickle: SW destreaks, LW
# stays on the aligned copy -- reduction/destreak_policy.py) has no single
# EACH_SUFFIX that serves every filter, and the filters on the other side of
# the split glob ZERO inputs at m1.  run_pipeline sets this for the sbatch path
# (`_job_environment`); without it read here the override was dropped and every
# filter ran on the one EACH_SUFFIX.  Optional, so it is NOT part of the
# travel-together guard above.
EACH_SUFFIX_OVERRIDES=${EACH_SUFFIX_OVERRIDES:-}
EACH_SUFFIX_OVERRIDES_ARG=""
[ -n "$EACH_SUFFIX_OVERRIDES" ] && \
    EACH_SUFFIX_OVERRIDES_ARG="--each-suffix-overrides=$EACH_SUFFIX_OVERRIDES"

# NB there is deliberately NO rename here.  This used to be an UNGATED
# `JobName="${TARGET}-catalog"`, which clobbered the submit-time name every
# time -- and the gated rename further down could never undo it, because that
# guard reads SLURM_JOB_NAME, which is fixed at launch and untouched by
# scontrol.  So a chain-submitted array showed `brick-catalog`: no program, no
# obsid, and `parse_job_name` reads it only as `loose`.  The gated rename below
# already covers the bare-submission case, and does it better (it knows the
# filter).

# Pin a worktree/branch by setting PIPE_ROOT (prepends to PYTHONPATH).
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

# --max-group-size caps overlap-group size so the joint LevMar PSF fit cost
# (~cubic in group size) cannot blow up in dense/wide-PSF fields.  LW filters
# (wider PSF -> larger groups) otherwise hit the walltime; set e.g. 12 for
# dense fields.  Default 10: the manual daophot path fits grouped by default
# (--no-group-fit in EXTRA_ARGS opts out), so an uncapped default would let
# dense fields form 50-100+ source groups.
MAX_GROUP_SIZE=${MAX_GROUP_SIZE:-10}
# Extra passthrough args (e.g. method selection / resume):
#   "--daophot --skip-crowdsource --skip-if-done"
EXTRA_ARGS=${EXTRA_ARGS:-}

# Frame-level parallelism: the manual pipeline fits per-frame independently via
# an in-process fork pool sized by --parallel-workers.  Default 1 (serial) would
# leave every requested core but one IDLE, so default it to the allocation.
# Override to dial the resource ask up/down (fewer workers -> fits smaller queue
# holes; see submit_cataloging_chain.sh for the low-resource stream).
PARALLEL_WORKERS=${PARALLEL_WORKERS:-${SLURM_CPUS_PER_TASK:-1}}

# Opt-in ZEROFRAME deblend of merged saturated cores (crowded GC fields, e.g.
# gc2211): set DEBLEND_SATSTARS=1.  Auto-degrades to legacy where a frame has no
# sibling _ramp.fits ZEROFRAME, so it is safe to leave on for fields that lack it.
DEBLEND_SATSTARS=${DEBLEND_SATSTARS:-}
DEBLEND_ARG=""
[ -n "$DEBLEND_SATSTARS" ] && DEBLEND_ARG="--deblend-satstars"

# Opt-in saturated-core flux recovery from the sibling _ramp.fits group-0
# (ZEROFRAME): set ZEROFRAME_RECOVER=1.  Recovers the partially-saturated RIM
# (group-0 still below the pile-up ceiling) so saturated-star photometry lands on
# the same flux scale as normal photometry -- the photometric-continuity gate
# (stage_release.check_photometric_continuity, F182M-F187N / F405N-F410M degenerate
# colours) fails when it is OFF.  Fail-soft where a frame has no sibling ramp.
# ZEROFRAME_DILATE (default 3) sets the group-0 saturation-mask dilation.  Note the
# ramp-SLOPE recover (--satstar-ramp-recover) needs >=2 unsaturated leading groups,
# so it is a no-op on 2-group (BRIGHT2) data (e.g. brick 2221 LW) -- use zeroframe.
ZEROFRAME_RECOVER=${ZEROFRAME_RECOVER:-}
ZEROFRAME_DILATE=${ZEROFRAME_DILATE:-3}
ZEROFRAME_ARG=""
[ -n "$ZEROFRAME_RECOVER" ] && ZEROFRAME_ARG="--satstar-zeroframe-recover --satstar-zeroframe-dilate=$ZEROFRAME_DILATE"

read -r -a FILT_ARR <<< "$FILTERS"
IDX=${SLURM_ARRAY_TASK_ID:-0}
FILT=${FILT_ARR[$IDX]}
if [ -z "$FILT" ]; then
    echo "No filter for array index $IDX (FILTERS='$FILTERS')."
    exit 1
fi

# Descriptive per-task job name (filter only known after indexing the array).
# Fallback rename (fires at START; a submit-time --job-name is preserved).
if [ "${SLURM_JOB_NAME:-catalog}" = "catalog" ]; then
    scontrol update JobId="${SLURM_JOB_ID:-0}" Name="${TARGET}${PROPOSAL:+$PROPOSAL}-o${FIELD:-}-cat-${FILT}" 2>/dev/null || true
fi

# The active manual pipeline refuses to run with SLURM_ARRAY_TASK_ID set (its
# phases must not be split across array tasks).  We use the array index ONLY to
# pick this task's filter -- each task then runs ALL phases for that one filter
# in-process, which is exactly the single-job mode the guard wants.  Unset the
# array env so the guard passes; this is array-over-FILTERS, not phase-splitting.
unset SLURM_ARRAY_TASK_ID SLURM_ARRAY_JOB_ID

echo "CATALOG start: $TARGET $PROPOSAL/$FIELD filter=$FILT modules=$MODULES suffix=$EACH_SUFFIX overrides=${EACH_SUFFIX_OVERRIDES:-none}"
PYTHON=${PYTHON:-/blue/adamginsburg/adamginsburg/miniconda3/envs/python313/bin/python}
"$PYTHON" -m jwst_gc_pipeline.photometry.crowdsource_catalogs_long \
    --filternames="$FILT" \
    --modules="$MODULES" \
    --each-exposure \
    --proposal_id="$PROPOSAL" \
    --field="$FIELD" \
    --target="$TARGET" \
    --each-suffix="$EACH_SUFFIX" \
    $EACH_SUFFIX_OVERRIDES_ARG \
    --max-group-size="$MAX_GROUP_SIZE" \
    --parallel-workers="$PARALLEL_WORKERS" \
    $DEBLEND_ARG \
    $ZEROFRAME_ARG \
    $EXTRA_ARGS
rc=$?
echo "CATALOG done: filter=$FILT rc=$rc"
exit $rc

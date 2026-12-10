#!/bin/bash
# ---------------------------------------------------------------------------
# OPTIONAL low-resource cataloging stream (dependency-chained).
#
#   stage 1:  per-filter array  (one filter per task; runs m12..m6 only,
#             because a single-filter run has no cross-band m7 phase)
#   stage 2:  m7 cross-band finalize  (ALL filters; --dependency=afterok on
#             the stage-1 array; reuses on-disk m6 products)
#
# This trades the one fat monolithic multifilter job (32 cores / 48 h, hard to
# schedule) for N small per-filter jobs + one finalize -- each a small ask that
# fits small queue holes.  Tune the per-filter slice with PERFILTER_CPUS.
#
# The fast/high-resource path is still available: just run the monolithic
# multifilter job (submit_cataloging.sbatch with FILTERS="all" on a single
# task), or this chain with large PERFILTER_CPUS.  See README.md.
#
# Granularity note: this splits at the *filter* boundary (the finest split that
# needs no core-code change).  Finer per-phase / per-frame splitting requires
# persisting cross-phase state (residual i2d, off-FOV satstar pins, iter_found)
# and is not yet implemented -- see README.md "Finer splitting".
#
# Usage:
#   scripts/reduction/submit_cataloging_chain.sh                 # Sgr C defaults
#   PROPOSAL=2221 FIELD=001 TARGET=brick FILTERS="F405N F410M F466N" \
#       PERFILTER_CPUS=4 scripts/reduction/submit_cataloging_chain.sh
# ---------------------------------------------------------------------------
set -euo pipefail
# A parent job's SLURM_EXPORT_ENV is inherited by any child this script submits
# without its own --export list, and _refuse_truncated_export.sh would then judge
# the child against the PARENT's --export.  Clear it; every sbatch below gets its
# own.
unset SLURM_EXPORT_ENV
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

PROPOSAL=${PROPOSAL:-4147}
FIELD=${FIELD:-012}
TARGET=${TARGET:-sgrc}
MODULES=${MODULES:-nrcb}
# MODULES is comma-valued for any multi-module field ("nrca,nrcb,merged"), and
# sbatch --export is ITSELF comma-separated: inlining it as MODULES=$MODULES in
# the --export list makes sbatch read only "nrca" as the value and treat "nrcb"
# and "merged" as names of variables to inherit.  The job then runs on ONE
# module and reports success, so half the field is never merged -- w51 and
# brick2221 both lost their m12 that way on 2026-08-24 (#532), and m3 only
# caught it because it happens to hard-crash on the missing products.  Export it
# and let --export=ALL carry it, exactly as EXTRA_ARGS below.
export MODULES
EACH_SUFFIX=${EACH_SUFFIX:-destreak_o012_crf}
FILTERS=${FILTERS:-"F115W F162M F182M F212N F360M F405N F470N F480M"}
MAX_GROUP_SIZE=${MAX_GROUP_SIZE:-10}   # cap for the default-on grouped fit (--no-group-fit in EXTRA_ARGS opts out)
CROSSBAND_REF=${CROSSBAND_REF:-}
PIPE_ROOT=${PIPE_ROOT:-}
# Passthrough to both stages (e.g. "--cutout-region=RA,DEC,SIZE --cutout-label=foo").
# Exported (not listed in --export) because its value may contain commas, which
# would corrupt SLURM's comma-separated --export list; --export=ALL inherits it.
export EXTRA_ARGS=${EXTRA_ARGS:-}
# Per-filter suffix override, e.g.
# EACH_SUFFIX_OVERRIDES="F187N:destreak_o007_crf,F210M:destreak_o007_crf" --
# for a field whose destreak policy splits by wavelength (sickle), where one
# EACH_SUFFIX cannot serve every filter.  Exported for the SAME comma reason as
# EXTRA_ARGS above: the value is comma-separated, so listing it in
# COMMON_EXPORT would truncate it at the first pair.
export EACH_SUFFIX_OVERRIDES=${EACH_SUFFIX_OVERRIDES:-}

# Per-filter (stage 1) resource slice -- keep small so it fits queue holes.
# A smaller cpu ask only trades runtime for a faster start; mem/time stay
# generous so a job is never killed (and its work lost) mid-run.
PERFILTER_CPUS=${PERFILTER_CPUS:-4}
PERFILTER_MEM=${PERFILTER_MEM:-64gb}
PERFILTER_TIME=${PERFILTER_TIME:-24:00:00}
# m7 finalize (stage 2) slice.  m7 is I/O + table-stack bound (not cpu-parallel),
# so few cpus cost ~nothing in runtime but schedule far faster.
M7_CPUS=${M7_CPUS:-4}
M7_MEM=${M7_MEM:-64gb}
M7_TIME=${M7_TIME:-24:00:00}

read -r -a FILT_ARR <<< "$FILTERS"
NF=${#FILT_ARR[@]}
if [ "$NF" -lt 1 ]; then echo "No filters given (FILTERS='$FILTERS')."; exit 1; fi

COMMON_EXPORT="ALL,PROPOSAL=$PROPOSAL,FIELD=$FIELD,TARGET=$TARGET"
COMMON_EXPORT="$COMMON_EXPORT,EACH_SUFFIX=$EACH_SUFFIX,MAX_GROUP_SIZE=$MAX_GROUP_SIZE"
COMMON_EXPORT="$COMMON_EXPORT,FILTERS=$FILTERS"
[ -n "$PIPE_ROOT" ] && COMMON_EXPORT="$COMMON_EXPORT,PIPE_ROOT=$PIPE_ROOT"

# Optional upstream dependency (e.g. a reduction array job id): stage 1 waits
# for it to finish OK before any cataloging starts.  Enables a full
# reduction -> cataloging chain.  DEP="afterok:<jobid>" or just "<jobid>".
DEP=${DEP:-}
DEP_ARG=""
if [ -n "$DEP" ]; then
    case "$DEP" in after*:*) DEP_ARG="--dependency=$DEP";; *) DEP_ARG="--dependency=afterok:$DEP";; esac
fi

echo "Stage 1: per-filter array (0-$((NF-1))) over: $FILTERS${DEP_ARG:+  [$DEP_ARG]}"
ARR=$(sbatch --parsable \
    --array=0-$((NF-1)) \
    $DEP_ARG \
    --job-name="${TARGET}${PROPOSAL}-o${FIELD}-cat" \
    --cpus-per-task="$PERFILTER_CPUS" --mem="$PERFILTER_MEM" --time="$PERFILTER_TIME" \
    --export="$COMMON_EXPORT,PARALLEL_WORKERS=$PERFILTER_CPUS" \
    "$HERE/submit_cataloging.sbatch")
echo "  submitted per-filter array job: $ARR"

echo "Stage 2: m7 cross-band finalize (afterok:$ARR)"
M7_EXPORT="$COMMON_EXPORT,PARALLEL_WORKERS=$M7_CPUS"
[ -n "$CROSSBAND_REF" ] && M7_EXPORT="$M7_EXPORT,CROSSBAND_REF=$CROSSBAND_REF"
M7=$(sbatch --parsable \
    --dependency=afterok:"$ARR" \
    --job-name="${TARGET}${PROPOSAL}-o${FIELD}-m7" \
    --cpus-per-task="$M7_CPUS" --mem="$M7_MEM" --time="$M7_TIME" \
    --export="$M7_EXPORT" \
    "$HERE/submit_cataloging_m7.sbatch")
echo "  submitted m7 finalize job: $M7  (runs after array $ARR completes OK)"

echo "DONE: array=$ARR  m7=$M7"
echo "Watch:  squeue -j $ARR,$M7"

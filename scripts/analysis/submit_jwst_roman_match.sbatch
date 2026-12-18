#!/bin/bash
#SBATCH --account=astronomy-dept
#SBATCH --qos=astronomy-dept-b
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64gb
#SBATCH --time=02:00:00
# usage: sbatch --job-name=gc10678-roman1054-match scripts/analysis/submit_jwst_roman_match.sbatch OUT_DIR [extra build args]
# QOS is set explicitly: the account default (adamginsburg) caps cpu=10 (CLAUDE.md).  Job name is passed at SUBMIT time.
# No core dumps: a crash in a 64 GB job would write a core file that size, and
# PropagateResourceLimits=NONE means a submitting-shell ulimit does not reach the node (#428).
ulimit -c 0
set -euo pipefail
OUT=${1:?usage: OUT_DIR [extra args]}
shift
PYTHON=${PYTHON:-/blue/adamginsburg/adamginsburg/miniconda3/envs/python313/bin/python}
# Slurm runs a COPY of this script from /var/spool, so BASH_SOURCE cannot locate the repo:
# submit from the repo root (SLURM_SUBMIT_DIR) or pass REPO=... in the environment.
REPO=${REPO:-${SLURM_SUBMIT_DIR:?submit from the repo root or set REPO}}
[ -f "$REPO/scripts/analysis/build_jwst_roman_matched_catalog.py" ] || { echo "REPO=$REPO is not the repo root" >&2; exit 2; }
export PYTHONPATH=$REPO
exec "$PYTHON" -P "$REPO/scripts/analysis/build_jwst_roman_matched_catalog.py" --out "$OUT" "$@"

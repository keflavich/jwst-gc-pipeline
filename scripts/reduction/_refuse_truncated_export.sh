#!/bin/bash
# Refuse a SLURM job whose comma-valued variable was truncated by `sbatch --export`.
# Source this, do not execute it, right after the script has resolved its
# parameters and before it does any work:
#
#     . "$(dirname "${BASH_SOURCE[0]}")/_refuse_truncated_export.sh"
#
# Reads SLURM_EXPORT_ENV (and the variables it names) from the environment.
# Exits 2 when a named variable's value in this job differs from the value the
# submitter wrote in `--export`.  Does nothing when SLURM_EXPORT_ENV is unset,
# is `ALL`/`NONE`, or does not mention the variable -- i.e. whenever the value
# reached the job through the ordinary environment, which is the safe route.
#
# Why
# ---
# `sbatch --export` is itself comma-separated.  Writing
#
#     sbatch --export=ALL,PROPOSAL=1182,FIELD=004,MODULES=nrca,nrcb,merged ...
#
# makes sbatch read MODULES=nrca and treat `nrcb` and `merged` as the NAMES of
# variables to inherit.  The job starts, sees MODULES=nrca, runs on ONE module and
# exits rc=0.  Nothing downstream can tell: a half-regenerated field looks like a
# finished one.  Brick 1182 o004 (2026-09-01) was exactly this -- the NRCB members
# were never regenerated, and the merged mosaics later redrizzled from the mixed
# set carried two destreak generations (see destreak_generation.py).  It has bitten
# at least five times, and the repeats were each a different submit line, so
# "remember not to" was not a fix.
#
# The tell is in the job's own environment: SLURM sets SLURM_EXPORT_ENV to the
# string the submitter passed, *untruncated*, e.g.
#
#     ALL,PROPOSAL=1182,FIELD=004,SKIP=1,MODULES=nrca,nrcb,merged,FILTERS=F115W F200W
#
# So the intended value is recoverable and can be compared with what the job
# actually received.
#
# Extraction rule: the text after `NAME=` up to the next `,<NAME>=` (any shell
# variable name, upper- or lower-case: `,foo=1` and `,Debug=1` end the term too)
# or the end of the string.  `NAME=` must start the string or follow a comma, so
# `EACH_SUFFIX=` does not match inside `EACH_SUFFIX_OVERRIDES=`.  A value that
# itself contains `,<name>=` is ambiguous in this encoding and would be
# mis-split; none of the guarded variables carries one.
#
# Which variables
# ---------------
# REFUSE_TRUNCATED_EXPORT_VARS (space-separated, default below) lists the
# comma-valued ones.  MODULES and EACH_SUFFIX are the two the maintainer named;
# EACH_SUFFIX_OVERRIDES ("F187N:destreak_o007_crf,F210M:destreak_o007_crf") is the
# same trap -- its second filter would silently take the default suffix.  Space-
# valued variables (FILTERS) are unaffected by the comma split and not listed.
#
# An EMPTY intended value (`--export=ALL,MODULES=,...`) is not compared: the
# scripts' `${MODULES:-default}` fills it by design, so intended '' vs actual
# 'default' is not a truncation.
#
# Inherited SLURM_EXPORT_ENV (the false positive)
# -----------------------------------------------
# sbatch sets SLURM_EXPORT_ENV only when the submit passes its OWN --export list.
# A child submitted from inside a job with no --export, or with a bare
# --export=ALL, inherits the PARENT's value.  If the parent's list named
# MODULES=nrca,nrcb,merged and the child was deliberately given MODULES=merged,
# this helper would refuse a correct child.  Two defenses:
#   * the repo's submit scripts that can themselves run inside a job
#     (submit_cataloging_chain.sh, submit_cataloging_perframe.sh,
#     submit_cataloging_m8.sh, run_field_retie_loop.sh) `unset SLURM_EXPORT_ENV`
#     before they call sbatch, so their children see only their own list;
#   * ALLOW_TRUNCATED_EXPORT=1 (exactly `1`) demotes the refusal to a warning for
#     a case neither covers.  Put the justification in
#     ALLOW_TRUNCATED_EXPORT_REASON; it is printed beside the warning, and its
#     absence is printed as "NO REASON GIVEN".

_refuse_truncated_export() {
    local _env="${SLURM_EXPORT_ENV:-}"
    local _names="${REFUSE_TRUNCATED_EXPORT_VARS:-MODULES EACH_SUFFIX EACH_SUFFIX_OVERRIDES}"
    local _name _rest _intended _actual _fix="" _terms=""
    [ -n "$_env" ] || return 0
    for _name in $_names; do
        # `NAME=` at the start of the string or right after a comma.
        [[ "$_env" =~ (^|,)"$_name"= ]] || continue
        _rest="${_env#*"${BASH_REMATCH[0]}"}"
        # Cut at the next `,<NAME>=` -- the start of the following --export
        # term, whatever the case of its name.  The leftmost match is the first
        # such boundary.
        if [[ "$_rest" =~ ,[[:alpha:]_][[:alnum:]_]*= ]]; then
            _rest="${_rest%%"${BASH_REMATCH[0]}"*}"
        fi
        _intended="$_rest"
        _actual="${!_name:-}"
        [ -n "$_intended" ] || continue
        [ "$_intended" != "$_actual" ] || continue
        {
            echo "REFUSING: sbatch --export truncated ${_name}."
            echo "    ${_name} as submitted (SLURM_EXPORT_ENV): '${_intended}'"
            echo "    ${_name} in this job                    : '${_actual}'"
        } >&2
        _fix="${_fix}    export ${_name}=${_intended}
"
        _terms="${_terms:+$_terms }${_name}="
    done
    if [ -n "$_fix" ]; then
        {
            echo "sbatch splits --export on commas, so a comma-valued variable inside it is"
            echo "cut at its first comma and the rest are read as names of variables to"
            echo "inherit.  This job would run on part of what was asked for and exit 0."
            echo "Correct form (set the variable in the shell, NOT in the --export list):"
            printf '%s' "$_fix"
            echo "    sbatch --export=ALL ...    # with no ${_terms} term;"
            echo "                               # or omit the variable to take the script default"
        } >&2
        if [ "${ALLOW_TRUNCATED_EXPORT:-}" = "1" ]; then
            {
                echo "WARNING: ALLOW_TRUNCATED_EXPORT=1 -- continuing anyway on the values above."
                echo "    reason: ${ALLOW_TRUNCATED_EXPORT_REASON:-NO REASON GIVEN}"
                echo "    (legitimate only when SLURM_EXPORT_ENV was inherited from a parent"
                echo "    job rather than written for this one; see _refuse_truncated_export.sh)"
            } >&2
            return 0
        fi
        echo "Resubmit; this job did no work.  (If SLURM_EXPORT_ENV was inherited from a" >&2
        echo "parent job, see ALLOW_TRUNCATED_EXPORT in _refuse_truncated_export.sh.)" >&2
        exit 2
    fi
}

_refuse_truncated_export
unset -f _refuse_truncated_export

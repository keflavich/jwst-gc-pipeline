#!/bin/bash
# For each recipe env var / CLI flag: is it on origin/main? which open PR's own commits (base..head) add it?
REPO=${REPO:-/blue/adamginsburg/adamginsburg/repos/jwst-gc-pipeline}; cd $REPO
SCR=${SCR:?set SCR to the scratch directory}
PRS=$(gh pr list --state open --limit 200 --json number,baseRefName,headRefName -q '.[] | [.number,.baseRefName,.headRefName]|@tsv')
VARS="SATSTAR_OPTIN_FILTERS SATSTAR_ZF_KEEP_FINITE SATSTAR_OBS_PK_FROM_CRF SATSTAR_QFIT_LOCAL_GATE DAOPHOT_HANDOFF_FILTERS DAOPHOT_HANDOFF_PEAK_MIN_AREA DAOPHOT_HANDOFF_RESTORE_ACCEPTED_EXCL_FWHM PSF_EPSF_CORE_DIR CRDS_READONLY_CACHE
SINGLE_EXPOSURE_EVENT_MASK NEGATIVE_PIXEL_MASK_NSIGMA MERGE_ROW_RESID_SUPPORT_MIN SINGLE_EXPOSURE_EVENT_RAMP POSITIVE_SPIKE_MASK_MIN_EXCESS DAOPHOT_DEDUP_NONPOSITIVE MERGE_PAIR_RESCUE_RATIO MERGE_PAIR_RESCUE_FLUX_MIN SATSTAR_FITTER_MAXITERS SATSTAR_EDGE_POS_BOUND SATSTAR_SIDELOBE_MASK_FRAC_MIN SATSTAR_DAO_RESTORE_FRAC_MIN
MERGEDCAT_FOOTPRINT_MASK_KFAC MERGEDCAT_FOOTPRINT_MASK_MARGIN_PX MERGEDCAT_FOOTPRINT_MASK_RING_FLUX_MIN MERGEDCAT_FOOTPRINT_MASK_RING_RADIUS_PX MERGEDCAT_FOOTPRINT_MASK_RING2_FLUX_MIN MERGEDCAT_FOOTPRINT_MASK_RING2_RADIUS_PX MERGEDCAT_FOOTPRINT_MASK_REJECTED MERGEDCAT_FOOTPRINT_MASK_DQSAT_PX MERGEDCAT_FOOTPRINT_MASK_EDGE_PX
SATSTAR_SECOND_PASS_NEIGHBOUR_FRAC_MIN NEARSAT_CONTINUOUS_DIST POSITIVE_SPIKE_MASK_MAX_UNUSABLE MERGE_PARTIAL_BOX_FRAC_MIN MERGE_PARTIAL_BOX_ZMAX NEGATIVE_PIXEL_MASK_SATURATED_NSIGMA NEGATIVE_PIXEL_MASK_SATURATED_FILTERS SATSTAR_SNOWBALL_VETO_FRAC SATSTAR_REPLACE_SINGLE_EXPOSURE_GUARD
manual-ext-star-prom-robust-min residual-bg-median-size residual-bg-satstar-mask-fwhm manual-seed-round-loose-max manual-m7-seed-own-band-companion-keep-snr manual-m7-seed-own-band-companion-keep-fwhm manual-seed-round-bright-max manual-seed-round-bright-snr-min manual-seed-round-bright-frac-min manual-seed-round-bright-satstar-excl-px"
for v in $VARS; do
  onmain=$(git grep -l -F -- "$v" origin/main -- '*.py' '*.sh' '*.sbatch' 2>/dev/null | wc -l)
  intro=""
  while IFS=$'\t' read -r n b h; do
    git rev-parse -q --verify "origin/$h" >/dev/null || continue
    git rev-parse -q --verify "origin/$b" >/dev/null || continue
    c=$(git log --format=%h -S"$v" "origin/$b..origin/$h" -- '*.py' '*.sh' '*.sbatch' 2>/dev/null | wc -l)
    [ "$c" -gt 0 ] && intro="$intro #$n"
  done <<< "$PRS"
  printf '%s\tmain_files=%s\tadded_by:%s\n' "$v" "$onmain" "$intro"
done

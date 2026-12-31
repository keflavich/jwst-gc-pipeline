#!/usr/bin/env python
"""
Curate and stage final JWST-GC pipeline products into a fixed-in-time release tree
for distribution via the ``JWST root`` Globus guest collection.

The pipeline working directories contain many intermediate products (per-exposure,
per-module, and per-merge-iteration files).  This script discovers the *canonical*
deliverables for a field -- the plain science mosaics, the highest-available merge
iteration of the residual/model images, and the final merged photometry catalogs --
and stages them into

    <release_root>/<version>/<field>/
        images/<FILT>/   science i2d + residual/model i2d (highest iteration)
        catalogs/        field-wide merged catalog (full + quality-cut) + seed
                         + per-filter vetted catalogs
        catalogs/<product>/  an external-tool catalog product, staged from a
                         release candidate by --external-catalog (see
                         external_catalog.py)
        README.md
        ASTROMETRY.md    per-release astrometric stability statement
        MANIFEST.json    machine-readable list of every staged file w/ provenance
        CHECKSUMS.sha256

Default mode is a dry run that only prints the manifest.  Use ``--stage`` to build
the tree (symlinks by default; ``--copy`` for a frozen, source-independent release),
``--set-acl`` to grant public read on the Globus collection, and ``--print-urls`` to
emit the HTTPS download URLs.

Globus collection (the jwst endpoint):
    name            JWST root
    collection id   d9873d5e-0fbd-4980-aedf-4ca56f65a045  (guest, POSIX, Public)
    root maps to    /orange/adamginsburg/jwst/
    HTTPS base      https://g-92a536.55ba.08cc.data.globus.org
"""
import argparse
import datetime
import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile

import sys
from collections import Counter
from pathlib import Path

# `release_freshness` is a sibling MODULE, not a package member, so a bare
# import only resolves when this file is run as a script from a cwd that
# happens to contain it.  Loading `stage_release` any other way -- which is
# what the release-gate tests do, via importlib against an absolute path --
# raised ModuleNotFoundError at import time and took the whole COLLECTION
# down: pytest then ran nothing at all without --continue-on-collection-errors,
# so two gate test files silently stopped protecting anything.
sys.path.insert(0, str(Path(__file__).resolve().parent))
import release_freshness            # noqa: E402  (needs the path above)
import exposure_bundle              # noqa: E402  (same reason)
import astrometry_provenance        # noqa: E402  (same reason)
import external_catalog             # noqa: E402  (same reason)

# --- Globus collection constants ---------------------------------------------
GLOBUS_COLLECTION_ID = "d9873d5e-0fbd-4980-aedf-4ca56f65a045"
GLOBUS_COLLECTION_ROOT = Path("/orange/adamginsburg/jwst")
GLOBUS_HTTPS_BASE = "https://g-92a536.55ba.08cc.data.globus.org"
# modern (v3) globus CLI, already logged in as adamginsburg@ufl.edu
GLOBUS_CLI = "/blue/adamginsburg/adamginsburg/miniconda3/envs/python313/bin/globus"

# --- per-field configuration -------------------------------------------------
# Add fields here as their pipelines complete.  proposal_prefix is the leading
# token of the merged-mosaic filenames (e.g. jw05365-o001_t001_nircam_...).
FIELDS = {
    # proposal_prefix may be a single string or a list (fields whose filters
    # span multiple observations, e.g. brick = JWST 1182 wide + 2221 med/narrow).
    "sgrb2": {
        "data_dir": Path("/orange/adamginsburg/jwst/sgrb2"),
        "proposal_prefix": "jw05365-o001_t001_nircam_clear",
        # MIRI science mosaics (explicit; not auto-discovered). Use the full
        # combined (o002-998) mosaics, not the per-observation i2d.
        "miri": [
            {"filter": "F770W",
             "src": "/orange/adamginsburg/jwst/sgrb2/F770W/pipeline/jw05365-o002-998_t001_miri_clear-f770w-mirimage_data_i2d.fits"},
            {"filter": "F1280W",
             "src": "/orange/adamginsburg/jwst/sgrb2/F1280W/pipeline/jw05365-o002-998_t001_miri_clear-f1280w-mirimage_data_i2d.fits"},
            {"filter": "F2550W",
             "src": "/orange/adamginsburg/jwst/sgrb2/F2550W/pipeline/jw05365-o002-998_t001_miri_clear-f2550w-mirimage_data_i2d.fits"},
        ],
    },
    # cloudc: NIRCam from JWST 2221 o002, and MIRI from TWO SEPARATE PROGRAMS
    # imaging NON-OVERLAPPING pointings of the same cloud -- 2221 o001 (F2550W)
    # and 2526 o021 (F770W).  Both are cloudc and both belong in its release;
    # neither is discoverable from `proposal_prefix`, which names one NIRCam
    # program.
    #
    # The MIRI observation numbering is INVERTED with respect to NIRCam within
    # 2221, and that trap is why these are spelled out rather than derived:
    #
    #     cloudc  NIRCam 2221-o002    cloudc  MIRI 2221-o001  (F2550W)
    #     brick   NIRCam 2221-o001    brick   MIRI 2221-o002  (F2550W)
    #
    # Verified by field centre rather than by name, since the names invite
    # exactly the wrong pairing:
    #
    #     cloudc NIRCam F405N   266.5872 -28.5902
    #     cloudc MIRI  F2550W   266.5695 -28.5918   <- 2221-o001, ~1' away: cloudc
    #     cloudc MIRI  F770W    266.5823 -28.6271   <- 2526-o021, ~2' S: cloudc,
    #                                                  and disjoint from F2550W
    #     brick  NIRCam F405N   266.5356 -28.7128
    #     brick  MIRI  F2550W   266.5372 -28.7066   <- 2221-o002, brick's own
    #
    # F770W is the weakest of the three on distance alone (3.7' to cloudc vs
    # 5.7' to brick, against 3.9x and 23x for the other two).  What settles it
    # is PROGRAM MEMBERSHIP: 2526 appears nowhere in brick's release, and the
    # frames are filed under cloudc/F770W/.  TARGPROP cannot separate the 2221
    # pair at all -- both read BRICK-IKP2016-G0.253+0.015 -- which is why the
    # centres are quoted rather than the header target name.
    "cloudc": {
        "data_dir": Path("/orange/adamginsburg/jwst/cloudc"),
        "proposal_prefix": "jw02221-o002_t001_nircam_clear",
        "miri": [
            {"filter": "F770W",
             "src": "/orange/adamginsburg/jwst/cloudc/F770W/pipeline/"
                    "jw02526-o021_t001_miri_clear-f770w-mirimage_data_i2d.fits"},
            {"filter": "F2550W",
             "src": "/orange/adamginsburg/jwst/cloudc/F2550W/pipeline/"
                    "jw02221-o001_t001_miri_clear-f2550w-mirimage_data_i2d.fits"},
        ],
    },
    "sgrc": {
        "data_dir": Path("/orange/adamginsburg/jwst/sgrc"),
        "proposal_prefix": "jw04147-o012_t001_nircam_clear",
    },
    # cloudef / cloudef_controlfield: JWST 2092 imaged the Cloud E/F ridge (o002)
    # and an offset control field (o005) with the same four NIRCam bands. They are
    # SEPARATE SKY, so each gets its own entry keyed on its own observation -- the
    # `cloudef` tree also holds a few stray o005 mosaics, and the exact
    # `proposal_prefix` is what keeps them out of the o002 release.
    #
    # MIRI is still WITHHELD from both, and there is no `miri:` key.  The 2092
    # o004/o006/o008 F770W/F2100W products are reduced (PR #839; per-observation
    # `*_clear-f*-mirimage_data_i2d.fits` under cloudef/F770W|F2100W/pipeline/),
    # but three things stay open before they ship (issue #596):
    #   * the o004 F770W mosaic was quarantined by the m2 checkpoint
    #     (`..._im0_badastrom.fits`) and its crf frames predate the correction;
    #   * the offsets table carries tie rows for F770W o004 only, so the F2100W
    #     and o006/o008 F770W frames have no measured tie;
    #   * whether consensus-tied (not VIRAC2-locked) MIRI ships is a release
    #     decision, as is the split of o006, which images the control field.
    # When those close, add explicit `miri:` entries with `src` paths to the
    # reduced mosaics rather than pointing these at the archive files.
    "cloudef": {
        "data_dir": Path("/orange/adamginsburg/jwst/cloudef"),
        "proposal_prefix": "jw02092-o002_t001_nircam_clear",
    },
    "cloudef_controlfield": {
        "data_dir": Path("/orange/adamginsburg/jwst/cloudef_controlfield"),
        "proposal_prefix": "jw02092-o005_t001_nircam_clear",
    },
    # arches / quintuplet: the two GC starburst clusters (JWST 2045, o001 & o003).
    # The reduction drizzles these per module, so there is no `-merged_i2d`; the
    # canonical science products are the NRCA and NRCB mosaics (both current: the
    # last m2 offsets correction was 2026-07-31, these were drizzled 2026-08-01).
    # Cataloging is still running, so image-only. `make_preview_rgb.py` coadds the
    # two modules onto a common grid for the preview.
    "arches": {
        "data_dir": Path("/orange/adamginsburg/jwst/arches"),
        "proposal_prefix": "jw02045-o001_t001_nircam_clear",
        # NRCA and NRCB do not overlap on the sky here (`geometry: disjoint`),
        # so a merged table is two disjoint halves concatenated and hides which
        # module a source came from.  Per-module is both what this field wants
        # and the generation closest to what it ships:
        #
        #     mosaics shipped (nrca/nrcb)   2026-08-21 15:49 .. 2026-08-22 00:42
        #     per-module m7 vetted / m8     2026-08-23 04:30 / 06:15  (+1-2 d)
        #     merged     m7 vetted / m8     2026-08-29 04:08 / 05:42  (+8 d)
        #
        # An earlier revision of this comment argued for `merged` on the
        # grounds that the per-module tables were "six days behind the
        # 2026-08-28 mosaics".  That measured the *merged* mosaic, which this
        # field does not ship -- its `nircam` entries below name the nrca/nrcb
        # ones, dated 08-21/22.  Against those, the per-module tables are one
        # to two days AFTER the images and the merged table is eight days
        # after, so the date argument ran backwards.
        "catalog_modules": ["nrca", "nrcb"],
        "no_auto_images": True,
        "nircam": [
            {"filter": "F212N", "src": "/orange/adamginsburg/jwst/arches/F212N/pipeline/jw02045-o001_t001_nircam_clear-f212n-nrca_i2d.fits"},
            {"filter": "F212N", "src": "/orange/adamginsburg/jwst/arches/F212N/pipeline/jw02045-o001_t001_nircam_clear-f212n-nrcb_i2d.fits"},
            {"filter": "F323N", "src": "/orange/adamginsburg/jwst/arches/F323N/pipeline/jw02045-o001_t001_nircam_clear-f323n-nrca_i2d.fits"},
            {"filter": "F323N", "src": "/orange/adamginsburg/jwst/arches/F323N/pipeline/jw02045-o001_t001_nircam_clear-f323n-nrcb_i2d.fits"},
        ],
    },
    "quintuplet": {
        "data_dir": Path("/orange/adamginsburg/jwst/quintuplet"),
        "proposal_prefix": "jw02045-o003_t001_nircam_clear",
        # Disjoint modules, as arches.  A merged sibling does exist (2026-08-16,
        # same generation as the per-module tables), but per-module is what a
        # user of a disjoint field wants: the merged table is the two halves
        # concatenated and loses the module each source came from.
        "catalog_modules": ["nrca", "nrcb"],
        "no_auto_images": True,
        "nircam": [
            {"filter": "F212N", "src": "/orange/adamginsburg/jwst/quintuplet/F212N/pipeline/jw02045-o003_t001_nircam_clear-f212n-nrca_i2d.fits"},
            {"filter": "F212N", "src": "/orange/adamginsburg/jwst/quintuplet/F212N/pipeline/jw02045-o003_t001_nircam_clear-f212n-nrcb_i2d.fits"},
            {"filter": "F323N", "src": "/orange/adamginsburg/jwst/quintuplet/F323N/pipeline/jw02045-o003_t001_nircam_clear-f323n-nrca_i2d.fits"},
            {"filter": "F323N", "src": "/orange/adamginsburg/jwst/quintuplet/F323N/pipeline/jw02045-o003_t001_nircam_clear-f323n-nrcb_i2d.fits"},
        ],
    },
    # sgra: Sgr A* (JWST 1939). Ships catalogs.  It carried `skip_catalogs` while
    # F115W's mosaics were stale-tagged (*_im0_badastrom) by the m2 astrometry
    # checkpoint on 2026-07-28 -- the field was then ~14.8" off for want of an
    # ALIGNMENT_CONFIG entry -- so the flag held back a catalog built on a
    # solution that same checkpoint superseded.  Both premises have since
    # expired: all three bands were re-drizzled 2026-08-27 (the *_im0_badastrom
    # copies beside them are the older quarantine), the chain finished
    # 2026-08-31 00:32, and the field now ties at 7.5-9.9 mas same-star in every
    # filter with check_astrometry_checkpoints, registration_failsafes and
    # check_interframe_overlap all exiting 0 (#602).
    #
    # No `catalog_modules` key: sgra's modules are disjoint, but it drizzles and
    # catalogs `merged` as well, so the default ["merged"] is what matches the
    # merged mosaics this field ships.  Per-module tables would ship two
    # non-overlapping halves with no image beside either.
    "sgra": {
        "data_dir": Path("/orange/adamginsburg/jwst/sgra"),
        "proposal_prefix": "jw01939-o001_t001_nircam_clear",
    },
    "brick": {
        "data_dir": Path("/orange/adamginsburg/jwst/brick"),
        "proposal_prefix": ["jw01182-o004_t001_nircam_clear",
                            "jw02221-o001_t001_nircam_clear"],
        # brick is imaged by TWO proposals with DISJOINT filter sets, run as two
        # per-proposal chains: o004 = 1182 (F115W/F200W/F356W/F444W), o001 =
        # 2221 (F182M/F187N/F212N/F405N/F410M/F466N).  Both are now in
        # naming.PER_OBS_MERGED_PROPOSALS, so each chain writes its OWN
        # `..._m8_o00N.fits` and the ambiguous untokened name is no longer
        # produced (#590).  Without this key `discover_catalogs` would gate the
        # per-pointing branch off and match nothing, because COMBINED_RE only
        # matches the untokened name -- i.e. tokening alone would take brick
        # from "ships one proposal's bands silently" to "ships no catalog".
        "observations": ["o001", "o004"],
        "miri": [
            {"filter": "F2550W",
             "src": "/orange/adamginsburg/jwst/brick/images/jw02221-o002_t001_miri_f2550w_i2d.fits"},
        ],
    },
    # gc2211: multi-pointing / multi-epoch (JWST 2211). Each observation is a
    # distinct pointing (o023 & o049 are repeat epochs of one position; o028/
    # o046/o050 are separate positions). Images are laid out per observation
    # under images/<obs>/.
    #
    # o028/o046/o049 were held as "still mid-pipeline"; they were re-drizzled
    # 2026-08-08 and measured against VIRAC2 with the swept offset-histogram
    # estimator (3" window, unswept, window_edge_fraction 0.01-0.03, so genuine
    # ties rather than window-edge aliases):
    #
    #     o023  F200W  55 mas  contrast  66     o046  F200W  34 mas  contrast 148
    #     o023  F277W  75 mas  contrast  65     o046  F277W  35 mas  contrast  91
    #     o028  F150W  59 mas  contrast  67     o049  F200W  41 mas  contrast 106
    #     o028  F277W  52 mas  contrast 158     o049  F277W  49 mas  contrast  77
    #
    # That is the re-reduction landing: o023 measured ~3.25" off before it.
    # o028 lies outside the field's main reference catalogue and needs the
    # per-pointing `gaia_virac2_refcat_epoch2023.71_o028.fits`.
    #
    # o050 is DELIBERATELY absent: it has no current mosaic at all, every
    # product of it is quarantined, and it was the worst-aligned pointing
    # (~5.6"). Re-add it here once it has been re-reduced and tied.
    # gc-treasury: JWST 10678, the Treasury programme.  Registered here so its
    # DETECTOR FRAMES can be released while the reduction is still running.
    # There is no `proposal_prefix` observation token and no `miri:` list
    # because this entry ships no mosaic: 10678's tiles land level-2 only (no
    # image3 association at delivery, see `treasury-tiles-land-level2-only`),
    # and the pipeline's own drizzles are mid-flight.  The frames are a
    # DEPENDENCY of those mosaics, so they are complete and releasable now.
    # Stage with `--exposures-only --exposures-from-disk`; a plain `--stage`
    # would look for mosaics and find none.
    #
    # Catalogs ship separately via `--joint-catalog`.  Each tile has its own
    # per-observation cross-band merge, but there is no field-wide merge, so
    # `jwst_gc_pipeline.cmz.treasury_joint_catalog` builds a single all-tile
    # NIRCam catalog with cross-tile duplicates collapsed.
    # `stage_joint_catalog` copies the newest gated build from
    # `joint_catalog_root` into this release's `catalogs/`, and beside it the
    # per-tile m8 table of every tile that build read, taken from the same
    # directory.
    #
    # Every observation the registry knows is listed rather than globbed, and
    # the list must never be emptied.  `enumerate_field_exposures` skips its
    # scoping filter when the list is empty (`if keys and ... not in keys`) and
    # `multi` is `bool(observations)`, so an empty list does not produce an
    # empty release -- it produces one unlabelled bundle per filter with every
    # tile's frames pooled into it, staged into a single directory, with no
    # error.  The tiles all share one `<FILTER>/pipeline/` directory per
    # filter, which is what makes the scoping load-bearing.  An observation
    # with nothing on disk yet simply contributes no frames.
    "gc-treasury": {
        "data_dir": Path("/orange/adamginsburg/jwst/gc-treasury"),
        "proposal_prefix": "jw10678",
        "observations": [
            "o040", "o041", "o042", "o043", "o044", "o045", "o046", "o060",
            "o061", "o063", "o064", "o065", "o066", "o067", "o068", "o069",
            "o070", "o071", "o072", "o073", "o074", "o075", "o076", "o077",
            "o078", "o079", "o080", "o081", "o082", "o083", "o084", "o085",
            "o086", "o087",
            "o098", "o100", "o102", "o105", "o106", "o107", "o108", "o109",
            "o111", "o112", "o113", "o114", "o116", "o117", "o118", "o120",
            "o121", "o122", "o123", "o124", "o125", "o126", "o127", "o128",
            "o129", "o130", "o131", "o132", "o133", "o134", "o135", "o137",
            "o138", "o139",
        ],
        # Parent of the versioned joint-catalog build directories written by
        # `treasury_joint_catalog.write_joint_catalog` (one subdirectory per
        # `--version-tag`, e.g. `2026-10-04_rollcorr_v1_dataqa346/`, each
        # holding the `.fits`/`.parquet`/`.prov.json` triple).  `--joint-catalog`
        # picks the newest one with a provenance sidecar unless
        # `--joint-catalog-dir` names one explicitly.
        "joint_catalog_root": Path("/orange/adamginsburg/jwst/gc-treasury/catalogs_joint"),
        # Instruments whose detector frames `--exposures-from-disk` stages.
        # NIRCam only: the MIRI F770W frames stay in v1.8 until they have
        # been regenerated from `_cal` with the field roll and the inherited
        # bulk shift (#956, #1402) and checked.  The joint catalog's roll gate
        # refuses a release that holds an unrotated frame.
        "exposure_instruments": ["NIRCam"],
    },
    "gc2211": {
        "data_dir": Path("/orange/adamginsburg/jwst/gc2211"),
        "proposal_prefix": "jw02211",
        "observations": ["o023", "o028", "o046", "o049"],
    },
    # sickle: NIRCam science mosaics + MIRI. NIRCam is single-module (nrcb only),
    # so its cataloging writes `basic_nrcb_...`/`f<band>_nrcb_...` tables and no
    # `_merged_` sibling -- see `catalog_modules`. Those are shipped now; the
    # `skip_catalogs` flag that held them back predates the selector being able
    # to see them (it matched only the `_merged_` stem, and picked up a June
    # `seed_union_iter3` instead of the m8 table beside it). The
    # mosaics are listed explicitly (no_auto_images) and ALL FIVE are `-nrcb_`.
    # F210M used to point at a `-merged_i2d.fits`, which on a single-module field
    # cannot be a merge -- it was a leftover from an April 2026 generation. The m2
    # checkpoint quarantined it (`..._im0_badastrom.fits`, 2026-08-05T03:29:26Z), and
    # v1.1 had already shipped it: v1.1's F210M is DATE 2026-04-19 / jwst_1535.pmap
    # while its other four bands are 2026-06-27 / jwst_1537.pmap -- a different
    # reduction generation AND a different CRDS context inside one release.
    # No NIRCam residual/model (cataloging ongoing).
    "sickle": {
        "data_dir": Path("/orange/adamginsburg/jwst/sickle"),
        "proposal_prefix": "jw03958-o007_t001_nircam_clear",
        "no_auto_images": True,
        
        # NRCB only -- sickle has no NRCA coverage, so its cataloging writes
        # `basic_nrcb_...` and never a `basic_merged_...` table.
        "catalog_modules": ["nrcb"],
        "nircam": [
            {"filter": "F187N",
             "src": "/orange/adamginsburg/jwst/sickle/F187N/pipeline/jw03958-o007_t001_nircam_clear-f187n-nrcb_i2d.fits"},
            {"filter": "F210M",
             "src": "/orange/adamginsburg/jwst/sickle/F210M/pipeline/jw03958-o007_t001_nircam_clear-f210m-nrcb_i2d.fits"},
            {"filter": "F335M",
             "src": "/orange/adamginsburg/jwst/sickle/F335M/pipeline/jw03958-o007_t001_nircam_clear-f335m-nrcb_i2d.fits"},
            {"filter": "F470N",
             "src": "/orange/adamginsburg/jwst/sickle/F470N/pipeline/jw03958-o007_t001_nircam_clear-f470n-nrcb_i2d.fits"},
            {"filter": "F480M",
             "src": "/orange/adamginsburg/jwst/sickle/F480M/pipeline/jw03958-o007_t001_nircam_clear-f480m-nrcb_i2d.fits"},
        ],
        "miri": [
            {"filter": "F770W",
             "src": "/orange/adamginsburg/jwst/sickle/F770W/pipeline/jw03958-o001-002_t001_miri_clear-f770w-mirimage_data_i2d.fits"},
            {"filter": "F1130W",
             "src": "/orange/adamginsburg/jwst/sickle/F1130W/pipeline/jw03958-o001-002_t001_miri_clear-f1130w-mirimage_data_i2d.fits"},
            {"filter": "F1500W",
             "src": "/orange/adamginsburg/jwst/sickle/F1500W/pipeline/jw03958-o001-002_t001_miri_clear-f1500w-mirimage_data_i2d.fits"},
        ],
    },
    # --- Galactic Plane fields (grouped under <version>/galactic_plane/) -------
    # These are NOT Galactic Center fields; they live in a separate group folder
    # both on disk and on the webpage. Standard single-pointing pipeline layout.
    # w51: SF complex (JWST 6151). Field-wide m7 merged catalog ready.
    "w51": {
        "data_dir": Path("/orange/adamginsburg/jwst/w51"),
        "proposal_prefix": "jw06151-o001_t001_nircam_clear",
        "group": "galactic_plane",
    },
    # wd1: Westerlund 1 (JWST 1905). Per-filter m7 ready, but the field-wide
    # merged catalog has not been built yet -> ships images + per-filter vetted
    # only until the merge step runs.
    "wd1": {
        "data_dir": Path("/orange/adamginsburg/jwst/wd1"),
        "proposal_prefix": "jw01905-o001_t001_nircam_clear",
        "group": "galactic_plane",
    },
    # wd2: Westerlund 2 (JWST 3523). Per-filter m7 ready (17 filters), field-wide
    # merged catalog not yet built -> images + per-filter vetted only for now.
    "wd2": {
        "data_dir": Path("/orange/adamginsburg/jwst/wd2"),
        "proposal_prefix": "jw03523-o005_t001_nircam_clear",
        "group": "galactic_plane",
    },
    # ngc6334: PRIVATE (shared only with H. Bouy, not public). Two programs
    # (jw06778 + jw07213); F200W exists in both, we ship the 06778 version. Merged
    # NIRCam mosaics listed explicitly (two prefixes -> no_auto_images); image-only.
    "ngc6334": {
        "data_dir": Path("/orange/adamginsburg/jwst/ngc6334"),
        "no_auto_images": True,
        "skip_catalogs": True,
        "nircam": [
            {"filter": "F090W", "src": "/orange/adamginsburg/jwst/ngc6334/F090W/pipeline/jw06778-o001_t001_nircam_clear-f090w-merged_i2d.fits"},
            {"filter": "F115W", "src": "/orange/adamginsburg/jwst/ngc6334/F115W/pipeline/jw07213-o001_t001_nircam_clear-f115w-merged_i2d.fits"},
            {"filter": "F162M", "src": "/orange/adamginsburg/jwst/ngc6334/F162M/pipeline/jw07213-o001_t001_nircam_clear-f162m-merged_i2d.fits"},
            {"filter": "F182M", "src": "/orange/adamginsburg/jwst/ngc6334/F182M/pipeline/jw07213-o001_t001_nircam_clear-f182m-merged_i2d.fits"},
            {"filter": "F187N", "src": "/orange/adamginsburg/jwst/ngc6334/F187N/pipeline/jw06778-o001_t001_nircam_clear-f187n-merged_i2d.fits"},
            {"filter": "F200W", "src": "/orange/adamginsburg/jwst/ngc6334/F200W/pipeline/jw06778-o001_t001_nircam_clear-f200w-merged_i2d.fits"},
            {"filter": "F277W", "src": "/orange/adamginsburg/jwst/ngc6334/F277W/pipeline/jw06778-o001_t001_nircam_clear-f277w-merged_i2d.fits"},
            {"filter": "F335M", "src": "/orange/adamginsburg/jwst/ngc6334/F335M/pipeline/jw06778-o001_t001_nircam_clear-f335m-merged_i2d.fits"},
            {"filter": "F356W", "src": "/orange/adamginsburg/jwst/ngc6334/F356W/pipeline/jw07213-o001_t001_nircam_clear-f356w-merged_i2d.fits"},
            {"filter": "F405N", "src": "/orange/adamginsburg/jwst/ngc6334/F405N/pipeline/jw07213-o001_t001_nircam_clear-f405n-merged_i2d.fits"},
            {"filter": "F444W", "src": "/orange/adamginsburg/jwst/ngc6334/F444W/pipeline/jw07213-o001_t001_nircam_clear-f444w-merged_i2d.fits"},
            # F470N held out only to avoid the gate override: it is VERIFIED internally
            # consistent (0.9 mas vs the pooled LW bands, all tiles OK, contrast 357); the
            # per-cell gate false-fails it at its fine 20x20 grid because F470N is sparse
            # (886 det). Re-add once the gate no longer false-fails sparse narrow bands.
            # {"filter": "F470N", "src": "/orange/adamginsburg/jwst/ngc6334/F470N/pipeline/jw06778-o001_t001_nircam_clear-f470n-merged_i2d.fits"},
        ],
    },
    # --- Globular clusters (Anderson programs), grouped under <version>/globular_clusters/ ---
    # Public image-only; W2 filters (F150W2/F322W2) and few bands. m4 has two pointings.
    "m4": {
        "data_dir": Path("/orange/adamginsburg/jwst/m4"),
        "no_auto_images": True, "skip_catalogs": True, "group": "globular_clusters",
        "nircam": [
            {"filter": "F150W2", "observation": "o002", "src": "/orange/adamginsburg/jwst/m4/F150W2/pipeline/jw01979-o002_t001_nircam_clear-f150w2-merged_i2d.fits"},
            {"filter": "F322W2", "observation": "o002", "src": "/orange/adamginsburg/jwst/m4/F322W2/pipeline/jw01979-o002_t001_nircam_clear-f322w2-merged_i2d.fits"},
            {"filter": "F150W2", "observation": "o003", "src": "/orange/adamginsburg/jwst/m4/F150W2/pipeline/jw01979-o003_t001_nircam_clear-f150w2-merged_i2d.fits"},
            {"filter": "F322W2", "observation": "o003", "src": "/orange/adamginsburg/jwst/m4/F322W2/pipeline/jw01979-o003_t001_nircam_clear-f322w2-merged_i2d.fits"},
        ],
    },
    "m92": {
        "data_dir": Path("/orange/adamginsburg/jwst/m92"),
        "no_auto_images": True, "skip_catalogs": True, "group": "globular_clusters",
        "nircam": [
            {"filter": "F090W", "src": "/orange/adamginsburg/jwst/m92/F090W/pipeline/jw01334-o001_t001_nircam_clear-f090w-merged_i2d.fits"},
            {"filter": "F150W", "src": "/orange/adamginsburg/jwst/m92/F150W/pipeline/jw01334-o001_t001_nircam_clear-f150w-merged_i2d.fits"},
            {"filter": "F277W", "src": "/orange/adamginsburg/jwst/m92/F277W/pipeline/jw01334-o001_t001_nircam_clear-f277w-merged_i2d.fits"},
            {"filter": "F444W", "src": "/orange/adamginsburg/jwst/m92/F444W/pipeline/jw01334-o001_t001_nircam_clear-f444w-merged_i2d.fits"},
        ],
    },
    "ngc6397": {
        "data_dir": Path("/orange/adamginsburg/jwst/ngc6397"),
        "no_auto_images": True, "skip_catalogs": True, "group": "globular_clusters",
        "nircam": [
            {"filter": "F150W2", "src": "/orange/adamginsburg/jwst/ngc6397/F150W2/pipeline/jw01979-o001_t001_nircam_clear-f150w2-merged_i2d.fits"},
            {"filter": "F322W2", "src": "/orange/adamginsburg/jwst/ngc6397/F322W2/pipeline/jw01979-o001_t001_nircam_clear-f322w2-merged_i2d.fits"},
        ],
    },
    # --- JWST 9438 (Schlafly): seven Galactic-plane pointings -----------------
    #
    # These are registered in `fields.yaml` and in `alignment_config` already;
    # this dict was the one registry they were missing from, and its absence is
    # not a soft one.  `stage_release` looks a field up here for its `data_dir`
    # and `proposal_prefix`, so a field with no entry cannot be staged at all --
    # the same absent-means-silent shape as #798, except that here the default
    # is not a wrong answer but no answer.  Registering them now means the
    # plumbing is in place when cataloging lands, rather than being discovered
    # on the day someone tries to ship one.
    #
    # Uniform layout, verified on disk 2026-09-11: one observation each, 14
    # NIRCam filters, 280 crf, and 42 stage-3 mosaics per field (14 filters x
    # merged/nrca/nrcb).  Auto image discovery finds the `-merged_i2d` products
    # from `proposal_prefix`, so no explicit `nircam` list is needed.
    #
    #     field         obs    TARGPROP            l        b       DATE-OBS
    #     g028          o001   G028.320+01.243    28.341   +1.252   2025-09-17
    #     g033          o002   G033.007+01.150    33.027   +1.160   2025-09-26
    #     g041          o003   G040.954+02.473    40.976   +2.481   2025-09-18
    #     g054          o004   G054.093+01.748    54.115   +1.756   2025-09-29
    #     g007          o005   G007.470+00.050     7.482   +0.073   2025-09-22
    #     crowded_l3    o006   crowded_l3          3.021   +0.010   2025-09-25
    #     crowded_l20   o007   crowded_l20        20.020   +0.009   2025-09-17
    #
    # `skip_catalogs` on ALL SEVEN, and it is not a formality: as of 2026-09-11
    # not one of them has a single vetted catalog or an m8 table.  Six have a
    # full m12->m7 chain queued (submitted 2026-09-10 22:28, all still PENDING);
    # crowded_l3 has m1/m2 done across all 14 filters and no chain queued.
    # Drop the flag per field as that field's cataloging completes -- not as a
    # group, because they will not finish together.
    #
    # NOT added to `FRAME_REFCAT`, deliberately, though `gaia_refcat.fits` /
    # `gaia_virac2_refcat.fits` sits in each field's `catalogs/`.  Mapping a
    # refcat here asserts the field is TIED to it, and the only 9438 field with
    # any astrometric measurement says otherwise: crowded_l3's 14 latest m2
    # records are 7 passed / 7 not, with 11 `tie is not trustworthy` notes and
    # consensus->reference offsets of 7.95 mas (F140M, cross-ref sep 8724.8,
    # gross_ok=False), 103.58 (F150W), 142.13 (F182M, cross-ref sep nan) and
    # 2648.02 mas (F277W).  These are sparse-Gaia ties in crowded plane fields,
    # which is where a histogram peak goes noisy; the checkpoint refused to
    # apply them, which is the ladder working.  Map each field once its own tie
    # is measured and holds -- the way arches and quintuplet were.
    "g007": {
        "data_dir": Path("/orange/adamginsburg/jwst/g007"),
        "proposal_prefix": "jw09438-o005_t001_nircam_clear",
        "skip_catalogs": True, "group": "galactic_plane",
    },
    "g028": {
        "data_dir": Path("/orange/adamginsburg/jwst/g028"),
        "proposal_prefix": "jw09438-o001_t001_nircam_clear",
        "skip_catalogs": True, "group": "galactic_plane",
    },
    "g033": {
        "data_dir": Path("/orange/adamginsburg/jwst/g033"),
        "proposal_prefix": "jw09438-o002_t001_nircam_clear",
        "skip_catalogs": True, "group": "galactic_plane",
    },
    "g041": {
        "data_dir": Path("/orange/adamginsburg/jwst/g041"),
        "proposal_prefix": "jw09438-o003_t001_nircam_clear",
        "skip_catalogs": True, "group": "galactic_plane",
    },
    "g054": {
        "data_dir": Path("/orange/adamginsburg/jwst/g054"),
        "proposal_prefix": "jw09438-o004_t001_nircam_clear",
        "skip_catalogs": True, "group": "galactic_plane",
    },
    # crowded_l3 / crowded_l20: the two deliberately-crowded pointings, on the
    # plane (b ~ +0.01) rather than a degree above it like the five G-fields.
    # crowded_l3 is the only 9438 field with a measured m2 correction floor
    # (`m2_correction_floors.PER_FIELD_FLOOR_MAS['crowded_l3'] = 4.0`,
    # measured 2026-09-07); the other six take the strict 0.0 default until
    # their own scatter is measured, which is #729's shape and is tracked there.
    "crowded_l3": {
        "data_dir": Path("/orange/adamginsburg/jwst/crowded_l3"),
        "proposal_prefix": "jw09438-o006_t001_nircam_clear",
        "skip_catalogs": True, "group": "galactic_plane",
    },
    "crowded_l20": {
        "data_dir": Path("/orange/adamginsburg/jwst/crowded_l20"),
        "proposal_prefix": "jw09438-o007_t001_nircam_clear",
        "skip_catalogs": True, "group": "galactic_plane",
    },
}


def field_release_dir(field, version, release_root):
    """Release directory for a field: ``<release_root>/<version>/[<group>/]<field>``.
    Fields with a ``group`` in their config are nested under that group folder
    (e.g. galactic_plane) to keep them separate from the Galactic Center fields."""
    base = Path(release_root) / version
    group = FIELDS.get(field, {}).get("group")
    if group:
        base = base / group
    return base / field

# Filter subdirectories live directly under the field directory.
FILTER_DIR_RE = re.compile(r"^F\d{3,4}[WMN]$")


def iteration_rank(token):
    """Rank a merge-iteration token so the highest/best sorts largest.

    Tokens seen, in increasing order of quality:
        m2 < m3 < m4 < resbgsub_m5 < resbgsub_m6 < resbgsub_m7

    Ranking = 10*N + (1 if resbgsub else 0), so resbgsub_m5 (51) > m4 (40).
    Returns None if the token is not a recognized iteration.
    """
    match = re.fullmatch(r"(resbgsub_)?m(\d+)", token)
    if match is None:
        return None
    resbgsub, number = match.group(1), int(match.group(2))
    return number * 10 + (1 if resbgsub else 0)


# image filename: <prefix>-<filt>-merged_<iter>_daophot_basic_mergedcat_<kind>_i2d.fits
IMAGE_RE = re.compile(
    r"-(?P<filt>f\d{3,4}[wmn])-merged_(?P<iter>(?:resbgsub_)?m\d+)"
    r"_daophot_basic_mergedcat_(?P<kind>residual|model)_i2d\.fits$"
)


def _collect_images(pipeline, prefixes, filt, observation=None):
    """Science + highest-iteration residual/model for one filter under the
    given prefix(es).  ``observation`` tags multi-pointing items."""
    items = []
    science = None
    for prefix in prefixes:
        cand = pipeline / f"{prefix}-{filt}-merged_i2d.fits"
        if cand.is_file():
            science = cand
            break
    if science is not None:
        items.append({
            "category": "image", "kind": "science", "filter": filt.upper(),
            "iteration": None, "observation": observation,
            "instrument": "NIRCam", "src": str(science),
        })

    best = {"residual": None, "model": None}  # kind -> (rank, path, iter)
    for prefix in prefixes:
        for path in pipeline.glob(f"{prefix}-{filt}-merged_*_i2d.fits"):
            name = path.name
            if "smoothed_bg" in name:
                continue
            match = IMAGE_RE.search(name)
            if match is None:
                continue
            rank = iteration_rank(match.group("iter"))
            if rank is None:
                continue
            kind = match.group("kind")
            current = best[kind]
            if current is None or rank > current[0]:
                best[kind] = (rank, path, match.group("iter"))
    for kind in ("residual", "model"):
        if best[kind] is not None:
            _, path, iteration = best[kind]
            items.append({
                "category": "image", "kind": kind, "filter": filt.upper(),
                "iteration": iteration, "observation": observation,
                "instrument": "NIRCam", "src": str(path),
            })
    return items


def _badastrom_sibling(src):
    """The quarantined twin of a vanished product, when one exists.

    The m2 astrometry checkpoint does not delete a mosaic built on superseded
    offsets -- it renames it to ``<name>_im0_badastrom.fits`` and writes a
    ``.why.json`` beside it.  So when an explicitly-listed src has gone missing,
    that sibling is the record of what happened to it, and naming it in the
    refusal is what turns "file not found" into "the checkpoint took it".
    """
    name = src.name
    suffix = "_i2d.fits"
    if name.endswith(suffix):
        sibling = src.with_name(name[:-len(suffix)] + "_i2d_im0_badastrom.fits")
    else:
        sibling = src.with_name(src.stem + "_im0_badastrom" + src.suffix)
    return sibling if sibling.is_file() else None


def _quarantine_note(sibling):
    """``(date; reason)`` from the checkpoint's ``.why.json``, or ``''``."""
    why = Path(str(sibling) + ".why.json")
    if not why.is_file():
        return ""
    try:
        record = json.loads(why.read_text())
    except (OSError, ValueError):
        return ""
    bits = [record.get("date"), record.get("reason")]
    bits = [b for b in bits if b]
    return " (" + "; ".join(bits) + ")" if bits else ""


def _missing_listed_src(instrument, entry, src):
    """One line describing an explicitly-listed source file that is not there."""
    label = f"{instrument} {entry['filter'].upper()}"
    obs = entry.get("observation")
    if obs:
        label += f"/{obs}"
    detail = f"{label}: listed src does not exist -- {src}"
    sibling = _badastrom_sibling(src)
    if sibling is not None:
        detail += (f"\n      the astrometry checkpoint quarantined it to "
                   f"{sibling.name}{_quarantine_note(sibling)}")
    return detail


def discover_miri(field_cfg, missing=None):
    """MIRI science mosaics are listed explicitly per field (they vary in
    location/naming and quality, so they are curated by hand, not auto-found).

    An entry whose src is absent is recorded in ``missing`` (when a list is
    passed) rather than being silently dropped -- see ``discover_nircam``.
    """
    items = []
    for entry in field_cfg.get("miri", []):
        src = Path(entry["src"])
        if not src.is_file():
            if missing is not None:
                missing.append(_missing_listed_src("MIRI", entry, src))
            continue
        items.append({
            "category": "image", "kind": "science",
            "filter": entry["filter"].upper(), "iteration": None,
            "observation": entry.get("observation"), "instrument": "MIRI",
            "src": str(src),
        })
    return items


def discover_nircam(field_cfg, missing=None):
    """Explicitly-listed NIRCam science mosaics (``nircam`` config key, same shape
    as ``miri``).  Use when the auto-discovered ``<prefix>-<filt>-merged_i2d.fits``
    naming does not apply -- e.g. single-module (nrcb-only) fields whose mosaic is
    ``...-<filt>-nrcb_i2d.fits``.  Routed to images/<FILTER>/ like any NIRCam image.

    An entry whose src is absent is recorded in ``missing`` (when a list is passed)
    rather than being silently dropped.  Skipping it quietly is what let sickle's
    F210M vanish from the release set: the m2 checkpoint had quarantined the listed
    ``-merged_i2d.fits`` to ``..._im0_badastrom.fits``, so a re-stage would have
    shipped four bands where the config asks for five, with nothing printed.  These
    entries are curated by hand -- an absent one means the config is stale, which is
    a fact about the release, not a file to skip.
    """
    items = []
    for entry in field_cfg.get("nircam", []):
        src = Path(entry["src"])
        if not src.is_file():
            if missing is not None:
                missing.append(_missing_listed_src("NIRCam", entry, src))
            continue
        items.append({
            "category": "image", "kind": "science",
            "filter": entry["filter"].upper(), "iteration": None,
            "observation": entry.get("observation"), "instrument": "NIRCam",
            "src": str(src),
        })
    return items


def discover_images(field_cfg):
    """Return image deliverable dicts for a field.

    Single-pointing fields: per filter, the plain science mosaic plus the
    highest-iteration residual/model (full-field ``-merged_`` only; per-module
    and ``smoothed_bg`` variants excluded; ``proposal_prefix`` may be a list to
    span observations, e.g. brick).

    Multi-pointing fields (``observations`` in config): the same, but per
    (observation, filter), with each observation's prefix ``<prefix>-<obs>...``;
    items are tagged with their observation and laid out under images/<obs>/.
    """
    data_dir = field_cfg["data_dir"]
    base_prefix = field_cfg["proposal_prefix"]
    observations = field_cfg.get("observations")

    filter_dirs = sorted(
        d for d in data_dir.iterdir()
        if d.is_dir() and FILTER_DIR_RE.match(d.name)
    )

    items = []
    for fdir in filter_dirs:
        filt = fdir.name.lower()
        pipeline = fdir / "pipeline"
        if not pipeline.is_dir():
            continue
        # A LIST of prefixes means ONE field imaged by SEVERAL PROPOSALS -- brick
        # is 1182 (F115W/F200W/F356W/F444W) and 2221 (F182M/F187N/F212N/F405N/
        # F410M/F466N) over the SAME sky.  Its mosaics are per-FILTER full-field
        # products, so they are neither tagged with an observation nor laid out
        # under images/<obs>/.  gc2211's `observations` mean the opposite thing:
        # separate POINTINGS of different sky, which do get both.
        #
        # brick still needs the key for CATALOG discovery, where the per-pointing
        # branch finds its tokened `_o001`/`_o004` combined tables.  Letting it
        # re-route images too tagged them with an observation the per-filter
        # vetted catalogs do not carry, so `check_image_catalog_match` -- which
        # keys on (filter, observation) -- found zero pairs and the provenance
        # gate passed having compared nothing.
        if observations and not isinstance(base_prefix, list):
            for obs in observations:
                prefixes = [f"{base_prefix}-{obs}_t001_nircam_clear"]
                items += _collect_images(pipeline, prefixes, filt, observation=obs)
        else:
            prefixes = base_prefix if isinstance(base_prefix, list) else [base_prefix]
            items += _collect_images(pipeline, prefixes, filt)
    return items


CAT_BASE = "basic_merged_indivexp_photometry_tables_merged"


def cat_base(field):
    """The merged-table basename stem this FIELD's cataloging writes.

    ``basic_merged_...`` for a field whose mosaics are the merged (all-module)
    product, but a MODULE-SCOPED field never writes one: sickle images only
    NRCB, so its cataloging writes ``basic_nrcb_indivexp_photometry_tables_
    merged_resbgsub_m8*`` and there is no `_merged_` sibling to find.  Matching
    only `basic_merged_` therefore skipped sickle's tables entirely -- the
    release picked up a June `seed_union_iter3` instead of the m8 table beside
    it, and nothing said why.

    Declared per field (`catalog_module`) rather than guessed from the mosaic
    names: which module a field catalogs is a fact about how it was run, and a
    field that images two modules but catalogs them merged must keep the
    merged stem.
    """
    return [CAT_BASE if m == "merged"
            else f"basic_{m}_indivexp_photometry_tables_merged"
            for m in catalog_modules(field)]


def catalog_modules(field):
    """Which module(s) this field's cataloging writes tables for.

    ``["merged"]`` for a field whose modules overlap and are catalogued as one
    product.  A field whose modules DO NOT overlap on the sky has no merged
    product to write and none to ship: arches and quintuplet drizzle and
    catalogue NRCA and NRCB separately (``geometry: disjoint``), and a merged
    table for them would be two disjoint halves concatenated -- a "trivial"
    merge that adds nothing a user cannot do and hides which module a source
    came from.  sickle is the one-module case of the same thing.

    So a disjoint field ships its PER-MODULE tables, and the release says which
    module each one covers.  Declared, never guessed: whether two modules
    overlap is a fact about the observation, not about the file names.
    """
    cfg = FIELDS.get(field) or {}
    mods = cfg.get("catalog_modules") or cfg.get("catalog_module")
    if not mods:
        return ["merged"]
    return [mods] if isinstance(mods, str) else list(mods)


def _combined_re(base):
    return re.compile(
        rf"^{re.escape(base)}_(?P<iter>(?:resbgsub_)?m\d+)"
        rf"(?P<qc>{QUALCUTS_RE})?\.(?P<ext>fits|ecsv)$")


def _perpoint_re(base):
    return re.compile(
        rf"^{re.escape(base)}_(?P<iter>(?:resbgsub_)?m\d+)_(?P<obs>o\d+)"
        rf"(?P<qc>{QUALCUTS_RE})?\.(?P<ext>fits|ecsv)$")
# The oksep quality-cut suffix carries the target's OWN proposal token(s):
# merge_catalogs._qualcuts_oksep_suffix() builds it from the field's registered
# proposals, so wd1 and w51 write their own program numbers and only the fields
# that really are program 2221 (brick, cloudc) write that one.  Matching a
# single program's token here silently skipped every other field's
# quality-filtered table: the loops below `continue` on a non-match, so wd1's
# and w51's tables sat on disk and never reached a release.
QUALCUTS_RE = r"_qualcuts_oksep[0-9A-Za-z-]+"


def field_qualcuts_suffix(field):
    """The quality-cut suffix this field's own catalogs should carry, or None.

    Imported lazily: stage_release runs as a script from scripts/release, and
    a missing/!importable pipeline package must not stop a release from being
    staged -- the caller falls back to alphabetical order.
    """
    try:
        from jwst_gc_pipeline.photometry.merge_catalogs import (
            _qualcuts_oksep_suffix)
    except ImportError:
        return None
    return _qualcuts_oksep_suffix(field)


def _qualcuts_sort_key(field):
    """Order a catalog directory so the LAST quality-cut table wins on merit.

    The loops below assign ``entry["qualcuts"] = path``, so with an unsorted
    glob the winner was whatever the directory listing happened to yield last.
    Eleven fields carry a mislabelled ``_qualcuts_oksep2221`` table written  # noqa: qualcuts-token
    before the suffix was per-field, and w51 holds that one NEXT TO its correct
    ``_qualcuts_oksep6151`` at the same iteration -- so which table reached  # noqa: qualcuts-token
    the release was decided by inode order.  Sorting puts the field's own token
    last, and is otherwise alphabetical so a rerun stages the same file twice.
    """
    own = field_qualcuts_suffix(field)

    def key(path):
        return (own is not None and own in path.name, path.name)

    return key
# combined (all-pointings) merged table; the (?!_o\d) guard keeps per-pointing
# "..._m7_o023.fits" variants OUT of the combined match.
COMBINED_RE = re.compile(
    rf"^{re.escape(CAT_BASE)}_(?P<iter>(?:resbgsub_)?m\d+)"
    rf"(?P<qc>{QUALCUTS_RE})?\.(?P<ext>fits|ecsv)$"
)
# per-pointing merged table: "..._m7_o023.fits", "..._m7_o023_qualcuts...fits"
PERPOINT_RE = re.compile(
    rf"^{re.escape(CAT_BASE)}_(?P<iter>(?:resbgsub_)?m\d+)_(?P<obs>o\d+)"
    rf"(?P<qc>{QUALCUTS_RE})?\.(?P<ext>fits|ecsv)$"
)
# per-filter vetted, optionally per-pointing (excludes *_vetted_carta.fits)
#: Per-filter vetted catalog names.  Four things vary and each one, missing,
#: silently ships NOTHING for the fields that use it (`discover_catalogs`
#: `continue`s on a non-match, so an unmatched name is indistinguishable from
#: an absent file):
#:
#: * the observation token appears in EITHER position.  Cataloging writes it
#:   after the module (brick `f115w_merged_o004_indivexp_...`) while the MIRI
#:   path writes it after `dao_basic` (`..._dao_basic_o002_vetted.fits`).
#:   Accepting only the second matched 10 of brick's 190 vetted tables -- the
#:   MIRI ones -- and none of its NIRCam.
#: * the token can be COMPOUND: sgrb2 MIRI `o002-998`, sickle `o001-002` are
#:   jointly-registered observations, and `o\d+` stops at the hyphen.
#: * the module can be a single DETECTOR, not just a module: gc2211 writes
#:   `nrca2`, and 80 of its 103 vetted tables were invisible.
#: * a filter can carry a trailing width digit: F150W2 / F322W2, so ngc6397
#:   and m4 matched ZERO of theirs.
#:
#: Verified against every field's catalogs directory: 1761 of 1761 vetted
#: tables now match, against 1583 before the last two fixes and far fewer
#: before the first two.
VETTED_RE = re.compile(
    r"^(?P<filt>f\d{3,4}[wmn]\d?)"
    r"_(?P<module>merged|nrc[ab](?:long|[1-4])?|mirimage)"
    r"(?:_(?P<obs_pre>o[0-9]+(?:-[0-9]+)*))?"
    r"_indivexp_merged_"
    r"(?P<iter>(?:resbgsub_)?m\d+)_dao_basic"
    r"(?:_(?P<obs_post>o[0-9]+(?:-[0-9]+)*))?"
    r"_vetted\.fits$"
)


def vetted_obs(match):
    """Observation token from a VETTED_RE match, whichever position it used."""
    return match.group("obs_pre") or match.group("obs_post")
# quality floor: do not ship per-filter vetted catalogs below this iteration
# (anything earlier is still mid-pipeline / draft). resbgsub_m5 == rank 51.
MIN_VETTED_RANK = 51


def _emit_table_group(items, entry, observation, qualcuts_at=None, module=None):
    """Emit one merged-table group, and RECORD it when the filtered subset is missing.

    The quality cut is written in exactly one place -- inside ``merge_catalogs``,
    which runs at the m7 cross-band merge.  m8 is a forced cross-band FILL rather
    than a merge (``forced_fill.run_forced_crossband_fill`` adds
    ``forced_filled_*``/``forced_snr_*`` columns to m7's rows and writes a sibling
    table), so it goes nowhere near the cut and writes no ``_qualcuts_oksep*``
    output for ANY field.  No field on either data root has an m8 quality-cut
    table; every field that has one has it at m7.

    This function takes the qualcuts OF THE SELECTED ITERATION, which is right --
    pairing an m7-filtered subset with an m8 combined table ships two products of
    different provenance under one release, and the m7 file on disk is not even a
    subset of anything shipped (it predates the 11 columns m7 itself gained after
    the cut ran).  What was wrong is that advancing a field from m7 to m8 then
    dropped its filtered catalog from the release with NOTHING logged: six fields
    have already advanced that way.

    So the absence is now a recorded fact -- ``filtered_subset`` on the full
    table, surfaced in ``MANIFEST.json`` and in the README -- rather than a file
    that quietly stops appearing.  ``qualcuts_at`` names the highest iteration
    that DOES have one, so the record says what exists as well as what does not.
    Issue #450.
    """
    absent = "qualcuts" not in entry
    for key, kind in (("full_fits", "catalog_full"),
                      ("full_ecsv", "catalog_full"),
                      ("qualcuts", "catalog_qualcut")):
        if key in entry:
            it = {
                "category": "catalog", "kind": kind, "filter": None,
                "iteration": entry["iter"], "observation": observation,
                "src": str(entry[key]),
            }
            if module:
                # a disjoint field ships one table per module; say which
                it["module"] = module
            if kind == "catalog_full" and absent:
                it["filtered_subset"] = "absent"
                it["filtered_subset_at_iteration"] = qualcuts_at
            items.append(it)
    if absent:
        where = f"; one exists at {qualcuts_at}" if qualcuts_at else ""
        print(f"  NOTE: no quality-cut table at {entry['iter']}"
              f"{(' for ' + observation) if observation else ''}{where} -- this "
              f"release ships an UNFILTERED combined catalog (recorded in "
              f"MANIFEST.json and the README)")


def _highest_qualcuts_iteration(ranked):
    """The ``iter`` token of the highest-ranked entry that has a qualcuts table."""
    have = [r for r, e in ranked.items() if "qualcuts" in e]
    return ranked[max(have)]["iter"] if have else None


def filtered_subset_state(items):
    """One string for MANIFEST.json: does this release ship a filtered catalog?

    ``"shipped"`` / ``"absent(...)"`` / ``"not_applicable(...)"``, mirroring
    ``continuity_gate`` -- a manifest that says nothing about the filtered subset
    is the state this exists to end.
    """
    catalogs = [it for it in items if it.get("category") == "catalog"]
    if not catalogs:
        return "not_applicable(no-catalogs)"
    if any(it.get("kind") == "catalog_qualcut" for it in catalogs):
        return "shipped"
    full = [it for it in catalogs if it.get("kind") == "catalog_full"]
    if not full:
        return "not_applicable(no-combined-table)"
    at = sorted({it.get("filtered_subset_at_iteration") for it in full} - {None})
    iters = sorted({it.get("iteration") for it in full if it.get("iteration")})
    return (f"absent(shipped {'/'.join(iters)}"
            + (f", quality cut only at {'/'.join(at)}" if at else
               ", no quality cut written for this field")
            + ")")


def discover_catalogs(field_cfg, field):
    """Return catalog deliverable dicts: the combined merged table (full +
    quality-cut), the seed catalog, per-filter vetted catalogs, and -- for
    multi-pointing fields -- the per-pointing merged tables and vetted catalogs.
    Highest merge iteration is selected in each group."""
    cat_dir = field_cfg["data_dir"] / "catalogs"
    observations = field_cfg.get("observations")
    items = []
    if not cat_dir.is_dir():
        return items

    # combined (all-pointings) merged table -- highest iteration
    # rank -> {iter, full_fits, full_ecsv, qualcuts}, per module
    modules = catalog_modules(field)
    combined_by_module = {}
    for module, base in zip(modules, cat_base(field)):
        combined = {}
        for path in sorted(cat_dir.glob(f"{base}_*"),
                           key=_qualcuts_sort_key(field)):
            m = _combined_re(base).match(path.name)
            if m is None:
                continue
            rank = iteration_rank(m.group("iter"))
            if rank is None:
                continue
            entry = combined.setdefault(rank, {"iter": m.group("iter")})
            slot = "qualcuts" if m.group("qc") else f"full_{m.group('ext')}"
            entry[slot] = path
        if combined:
            combined_by_module[module] = combined

    # per-pointing merged tables (multi-pointing fields) -- highest iter per obs
    per_obs_emitted = 0
    if observations:
        per_obs = {}  # obs -> {rank -> entry}
        base0 = cat_base(field)[0]
        for path in sorted(cat_dir.glob(f"{base0}_*"),
                           key=_qualcuts_sort_key(field)):
            m = _perpoint_re(base0).match(path.name)
            if m is None or m.group("obs") not in observations:
                continue
            rank = iteration_rank(m.group("iter"))
            if rank is None:
                continue
            entry = per_obs.setdefault(m.group("obs"), {}).setdefault(
                rank, {"iter": m.group("iter")})
            slot = "qualcuts" if m.group("qc") else f"full_{m.group('ext')}"
            entry[slot] = path
        for obs in sorted(per_obs):
            ranks = per_obs[obs]
            _emit_table_group(items, ranks[max(ranks)], obs,
                              qualcuts_at=_highest_qualcuts_iteration(ranks))
            per_obs_emitted += 1

    # The UNTOKENED combined table, emitted only if no per-observation table
    # replaced it.  On a field whose chains write per-obs products, the
    # untokened name is a pre-tokening leftover with ambiguous provenance: it
    # says nothing about which observation produced it, and its contents need
    # not match its neighbours'.  brick carried an Aug-29 pair -- a 866 MB
    # `_m7.ecsv` and its quality-cut sibling, whose oksep suffix names the 2221
    # proposal while its 651903 rows hold 1182's four bands -- selected beside
    # the correct `_m8_o001`/`_m8_o004`, i.e. the same mislabel as #661 one
    # layer up.
    # Shipping a lower-iteration untokened table next to tokened ones invites
    # exactly the confusion the tokens were added to end (#597).
    for module, combined in combined_by_module.items():
        if per_obs_emitted:
            newest = combined[max(combined)]
            print(f"  NOTE: untokened combined table at {newest['iter']} for "
                  f"module {module} NOT shipped -- this field writes "
                  f"per-observation tables and {per_obs_emitted} of them were "
                  f"selected; the untokened name predates tokening and its "
                  f"provenance is ambiguous")
            continue
        _emit_table_group(items, combined[max(combined)], None,
                          qualcuts_at=_highest_qualcuts_iteration(combined),
                          module=None if module == "merged" else module)

    # seed catalog
    seed = cat_dir / f"seed_union_iter3_{field}.fits"
    if seed.is_file():
        items.append({
            "category": "catalog", "kind": "seed", "filter": None,
            "iteration": "iter3", "observation": None, "src": str(seed),
        })

    # per-filter vetted catalogs -- highest iteration per (filter, observation)
    # Keyed on MODULE too.  A disjoint field writes one vetted table per module
    # per filter and no `_merged_` sibling; keying on (filter, observation)
    # alone made those collide, and matching only `_merged_` skipped them
    # entirely -- arches shipped a stale 2026-06-29 merged table beside its
    # 2026-08-21 mosaics (34 mas apart, caught by the same-run gate) while its
    # current 2026-08-23 nrca/nrcb tables sat unread.
    wanted_modules = set(catalog_modules(field))
    best_pf = {}  # (filt, obs, module) -> (rank, path, iter)
    for path in cat_dir.glob("*_dao_basic*_vetted.fits"):
        m = VETTED_RE.match(path.name)
        if m is None:
            continue
        module = m.group("module")
        if module not in wanted_modules:
            continue
        obs = vetted_obs(m)
        if obs is not None and (not observations or obs not in observations):
            continue
        rank = iteration_rank(m.group("iter"))
        if rank is None or rank < MIN_VETTED_RANK:
            continue
        key = (m.group("filt"), obs, module)
        current = best_pf.get(key)
        if current is None or rank > current[0]:
            best_pf[key] = (rank, path, m.group("iter"))
    for (filt, obs, module) in sorted(best_pf,
                                      key=lambda k: (k[0], k[1] or "", k[2])):
        rank, path, iteration = best_pf[(filt, obs, module)]
        items.append({
            "category": "catalog", "kind": "catalog_per_filter_vetted",
            "filter": filt.upper(), "iteration": iteration, "observation": obs,
            "module": None if module == "merged" else module,
            "src": str(path),
        })

    return items


SAME_RUN_TOL_MAS = 30.0   # a shipped image and its catalog from the SAME run agree within this


def _detect_i2d(path, thr=50.0):
    """Bright-source SkyCoords from a science mosaic (for the same-run tie check)."""
    import numpy as np
    from astropy.io import fits
    from astropy.wcs import WCS
    from astropy.stats import sigma_clipped_stats
    from astropy.coordinates import SkyCoord
    from photutils.detection import DAOStarFinder
    with fits.open(path) as h:
        sci = h["SCI"] if "SCI" in h else h[1]
        w = WCS(sci.header)
        d = sci.data.astype("float32")
    _, med, std = sigma_clipped_stats(d, sigma=3.0)
    t = DAOStarFinder(fwhm=2.5, threshold=thr * std)(d - med)
    if t is None or len(t) == 0:
        return None
    return SkyCoord(w.pixel_to_world(t["xcentroid"], t["ycentroid"]))


def _img_module_of(src):
    """Module a science mosaic covers, from its filename, or None."""
    m = re.search(r"-(merged|nrca|nrcb|nrcalong|nrcblong|mirimage)"
                  r"(?:_data)?_i2d\.fits$", os.path.basename(src))
    return m.group(1) if m else None


def same_run_pairs(items):
    """Pair every shipped science image with the catalog it must agree with.

    Returns ``(pairs, unpaired)``: ``pairs`` is a list of ``(key, image, catalog)``
    ordered for reporting, ``unpaired`` the keys of images this release ships
    catalogs for but not one that covers them.

    Keyed on MODULE as well as (filter, observation), or a disjoint field
    compares NRCA's image with NRCB's catalog -- two non-overlapping halves of
    the sky, which cannot tie and would read as a same-run failure that is
    really a pairing error.

    An image's partner is the catalog of its OWN module when one ships, and
    otherwise the merged catalog of the same (filter, observation) -- a merged
    table spans every module, so it ties an NRCA image as well as an NRCA table
    does.

    Without that fallback the pairing is a plain key intersection, and a field
    shipping per-module IMAGES with a merged CATALOG (arches, 2026-08-30:
    nrca/nrcb mosaics, one `basic_merged_...m8` table) intersects to the EMPTY
    set: the caller's loop runs zero times and reports a pass having compared
    nothing, which is the failure mode this gate was written to prevent.  So the
    pairing widens, and ``unpaired`` lets the caller turn a still-empty
    comparison into a refusal rather than a silent pass.

    The OBSERVATION is spelled differently on the two sides for some fields
    (brick: images untagged, catalogs ``o001``/``o004``).  An untagged image
    that finds no catalog by its own key is looked up once more by the
    observation token in its filename -- a lookup only: the returned key keeps
    the item's own tag, and an image that already paired never changes partner.
    """
    imgs = {(it["filter"], it.get("observation"), _img_module_of(it["src"])): it
            for it in items
            if it["category"] == "image" and it.get("kind") == "science"
            and it.get("filter")}
    cats = {(it["filter"], it.get("observation"),
             it.get("module") or "merged"): it for it in items
            if it.get("kind") == "catalog_per_filter_vetted" and it.get("filter")}
    # Owed a partner PER INSTRUMENT.  NIRCam and MIRI are independent
    # observations -- different detectors, different exposures, usually a
    # different program -- and a missing MIRI catalog must not block the NIRCam
    # release (the same rule `gate_by_instrument` applies to the overlap gate).
    # brick ships a MIRI F2550W mosaic and no MIRI catalog; sickle ships F770W,
    # F1130W and F1500W the same way.  Charging those to the NIRCam catalogs
    # would refuse both fields for something the NIRCam release does not depend
    # on.
    cat_instruments = {_instrument_of(it) for it in items
                       if it.get("kind") == "catalog_per_filter_vetted"
                       and it.get("filter")}
    pairs, unpaired = [], []
    for key in sorted(imgs, key=lambda k: (k[0], k[1] or "", k[2] or "")):
        cat = cats.get(key) or cats.get((key[0], key[1], "merged"))
        if cat is None and key[1] is None:
            # LOOKUP ONLY -- `key` is not touched, so an untagged image still
            # reports as (filter, None, module).  The two sides name the
            # observation independently: `discover_images` tags an image only
            # for a field that lays its images out per observation, so brick's
            # mosaics arrive with `observation: None` while its catalogs carry
            # o001/o004 and the lookup above finds nothing.  The observation is
            # still in the image's own filename, so ask for the catalog of THAT
            # observation.  This runs only after the exact lookup has failed,
            # so a pairing that already worked (arches, sgra: untokened
            # catalogs, `jw02045-o001_...` mosaics) is never changed, and an
            # image is never paired across observations -- a name that carries
            # no token, or a token with no catalog, stays unpaired.  An
            # explicit tag is never second-guessed from the filename.
            tok = _obs_token_from_name(os.path.basename(str(imgs[key]["src"])))
            if tok is not None:
                cat = (cats.get((key[0], tok, key[2]))
                       or cats.get((key[0], tok, "merged")))
        if cat is None:
            # Only a release shipping catalogs FOR THIS INSTRUMENT owes this
            # image a partner; an images-only release ships none by design.
            if _instrument_of(imgs[key]) in cat_instruments:
                unpaired.append(key)
            continue
        pairs.append((key, imgs[key], cat))
    return pairs, unpaired


def _same_run_detail(key, off):
    """One `filter[/obs][/module]: N mas` clause of the SAME-RUN refusal.

    Kept beside the gate because it consumes exactly what the gate returns, and
    the two drifted apart once already: the gate grew module-keyed 3-tuples and
    a ``None`` offset for an image with no catalog partner, while the caller
    still unpacked ``(f, o), v`` and formatted ``v`` with ``:.0f``.  Every
    same-run failure then died in the f-string -- ``too many values to unpack``,
    or ``unsupported format string passed to NoneType.__format__`` -- instead of
    reaching the REFUSING TO STAGE line.  The release still stopped, because a
    traceback is a non-zero exit, but the operator lost the part naming which
    filter and module failed and by how much, on the one gate whose entire job
    is to name a provenance mismatch.

    Accepts the 2-tuple shape too: a caller that has not been updated formats
    rather than raising.
    """
    parts = list(key) if isinstance(key, (tuple, list)) else [key]
    filt = parts[0] if parts else '?'
    rest = [str(x) for x in parts[1:] if x and str(x) != 'merged']
    where = ('/' + '/'.join(rest)) if rest else ''
    # `None` is the no-catalog-partner case, which is a failure without a
    # measurement -- saying "0 mas" there would report a perfect tie.
    measured = 'no catalog partner' if off is None else f'{off:.0f} mas'
    return f'{filt}{where}: {measured}'


def check_image_catalog_match(items, tol_mas=SAME_RUN_TOL_MAS):
    """SAME-RUN gate. Every shipped science image must agree astrometrically with the
    shipped per-filter catalog of the same (filter, observation) to < ``tol_mas``.

    A mismatch means the image and catalog were produced by DIFFERENT pipeline /
    cataloging runs (different astrometric solutions) and must NOT be released together
    -- they will disagree by construction and look like an astrometry bug (e.g. brick
    2221 F182M: 07-08 catalog vs 07-11 image, ~10-15 mas apart). Uses the sanctioned
    offset-histogram (NO NN-median). Returns a list of ((filter, obs), off_mas) failures.
    """
    import numpy as np
    import astropy.units as u
    from astropy.table import Table
    from astropy.coordinates import SkyCoord
    from jwst_gc_pipeline.photometry.astrometry_offsets import measure_offset
    fails = []
    pairs, unpaired = same_run_pairs(items)
    for key, img, cat in pairs:
        det = _detect_i2d(img["src"])
        if det is None:
            continue
        t = Table.read(cat["src"])
        if "skycoord" not in t.colnames:
            continue
        csc = SkyCoord(t["skycoord"])
        csc = csc[np.isfinite(csc.ra.deg)]
        r = measure_offset(det, csc, maxsep=3.0 * u.arcsec, sweep=False)
        off = None if r is None else r["off"]
        ok = off is not None and off <= tol_mas
        tag = "ok" if ok else "MISMATCH -> different runs"
        print(f"  same-run {key[0]} {key[1] or ''}{'/' + key[2] if key[2] and key[2] != 'merged' else ''}: image<->catalog "
              + ("no tie" if off is None else f"{off:.1f} mas") + f"  {tag}", flush=True)
        if not ok:
            fails.append((key, off))
    for key in unpaired:
        print(f"  same-run {key[0]} {key[1] or ''}{'/' + key[2] if key[2] and key[2] != 'merged' else ''}: "
              f"NO CATALOG PARTNER -- this release ships catalogs but none for "
              f"this image; the image<->catalog tie was never measured",
              flush=True)
        fails.append((key, None))
    return fails


# Absolute-frame gate: a shipped catalog MUST be on the Gaia(DR3)=VIRAC2 frame, not a
# deprecated crowdsource/VVV/2MASS frame (which is ~20-90 mas off Gaia and silently
# propagated into the NIRSpec 6927 MSA plan). We enforce it astrometrically: the catalog
# bulk offset vs the field's Gaia-tied refcat must be < FRAME_TOL_MAS. Per-field refcat =
# the Gaia-tied seed used by the reduction (fields.yaml `reference_catalog:`).
FRAME_TOL_MAS = 15.0
FRAME_REFCAT = {
    # field: the Gaia-tied refcat the reduction was (re)anchored to. Extend as confirmed.
    "brick": "/orange/adamginsburg/jwst/brick/catalogs/gaia_virac2_refcat_epoch2022.70.fits",
    # arches: same construction as brick's (GaiaDR3 3656 + VIRAC2 174193, identical
    # columns).  Confirmed by measuring the staged mosaics against it with the swept
    # offset-histogram estimator: F212N nrca/nrcb 9.5/8.4 mas, F323N nrca/nrcb
    # 10.6/9.3 mas, every one un-swept at 3" with window_edge_fraction 0.00.
    #
    # This one matters for the OVERLAP gate rather than the frame gate: arches ships
    # no catalogs, so `check_catalog_on_frame` has nothing to test, but arches is
    # module-split with `geometry: disjoint` -- precisely the thin/sparse inter-module
    # overlap where the reference-free frame-vs-frame histogram is unreliable and the
    # same-star residual map vs VIRAC2 is the authoritative arbiter.  Staging it
    # printed "no Gaia refcat mapped for 'arches' in FRAME_REFCAT" while the refcat
    # sat on disk beside the ones already in use.
    "arches": "/orange/adamginsburg/jwst/arches/catalogs/gaia_virac2_refcat_epoch2023.64.fits",
    # quintuplet: arches's twin -- same program (2045), same module-split
    # `geometry: disjoint`, same two filters, same refcat construction (177791
    # rows).  Measured the same way, on the mosaics `build_manifest` selects:
    # F212N nrca/nrcb 6.4/6.3 mas, F323N nrca/nrcb 6.6/7.3 mas; contrast
    # 157-266, none swept at 3", window_edge_fraction 0.002.  A tighter tie than
    # arches's own (8.5-10.4 mas), so mapping arches while leaving its twin
    # unmapped would have been an accident of which field was looked at first.
    "quintuplet": "/orange/adamginsburg/jwst/quintuplet/catalogs/"
                  "gaia_virac2_refcat_epoch2024.62.fits",
}

# NOT mapped, deliberately, though a `gaia_virac2_refcat_*.fits` exists for each:
#
# * gc2211 -- its pointings are DISJOINT and o028 lies outside the field-wide
#   refcat's footprint (measuring against it reads `ref_in_fov=0` and no tie at any
#   window; it has its own `..._o028.fits`).  A single field-level entry would hand
#   the arbiter a reference that cannot see one of the pointings, which is worse
#   than no arbiter: the gate would fail-closed on good data.  Mapping gc2211 needs
#   per-observation refcats, which this dict cannot express.
# * cloudef -- its o002 mosaics are ~185 mas off this refcat in all four bands
#   (o005 F480M is 5.4 mas), so the field is not tied to it yet.  Mapping it now
#   would assert a frame the data does not sit on.
# * sgra -- absent for the OPPOSITE reason to gc2211's, and the distinction is
#   the point: its reference is fine, and the arbiter is simply never reached.
#   The overlap gate finds NO OVERLAPPING PAIRS in any band, so there is no tie
#   to break:
#
#       sgra F115W: 96 crf -> 2 groups, 0 overlapping pairs, 0 FAIL
#       sgra F212N: 96 crf -> 2 groups, 0 overlapping pairs, 0 FAIL
#       sgra F405N: 24 crf -> 2 groups, 0 overlapping pairs, 0 FAIL
#
#   `overlap_arbiter_refcat('sgra')` returning None is therefore correct rather
#   than a gap.  Recorded because sgra has the DENSEST refcat of the four
#   (191,462 rows, against brick's 115,032 and arches/quintuplet's ~177,800)
#   sitting unused, so "why is sgra not mapped?" is the obvious question and its
#   answer is not gc2211's.
#
# All three still resolve `internal_arbiter_refcat` -- their own merged
# photometry -- and that undoes none of the three reasons above.  It goes into a
# DIFFERENT slot (`--fallback-refcat`, reached only by a pair the registered list
# left unsettled, never used for the absolute frame, not even opened while no
# pair is open), so: gc2211 cannot be failed on a reference that does not see
# o028, cloudef cannot be asserted onto a frame it does not sit on, and sgra --
# which produces no overlapping pairs at all -- never reaches an arbiter of
# either kind and pays nothing for having one available.

# ---------------------------------------------------------------------------
# The star list the OVERLAP gate uses to arbitrate a pair it cannot measure
# frame-against-frame.  A separate registry from FRAME_REFCAT above, because the
# two jobs have opposite requirements.
#
# FRAME_REFCAT feeds a BLOCKING absolute-frame check: "is this catalogue on the
# right sky?"  That needs a dense catalogue -- a sparse one gives a noisy bulk
# tie and would refuse good data.
#
# This registry feeds a TIE-BREAK: two exposures overlap on a sliver too thin
# to compare directly, so both are compared against a common list of stars
# instead.  Sparse is fine for that, and far better than nothing -- with no
# list the pair is simply unmeasurable and the field cannot stage.  w51's Gaia
# list is ~9,500 rows against the Galactic Centre fields' ~100,000, which is
# why it belongs here and NOT in FRAME_REFCAT.
OVERLAP_ARBITER_REFCAT = {
    "w51": "/orange/adamginsburg/jwst/w51/catalogs/gaia_refcat.fits",
    # sgrb2: its two MIRI pointings (o002 and o998) overlap on a strip that
    # produces ZERO mutual-coverage tiles, so the gate measured the pair only
    # with the pooled frame-vs-frame histogram, declined to fail on that alone,
    # and filed it `could_not_verify` -- exit 2, "we do not know", on a pair
    # four independent measurements agree is misregistered (issue #384).  This
    # is the arbiter it was waiting for, and it settles it: F770W 33 mas (+-7)
    # over 87 common stars, F1280W 37 mas (+-11) over 30, both above the 30 mas
    # tolerance, both now exit 1 -- a MEASURED refusal rather than an unknown.
    #
    # The list is the file fields.yaml already registers for 5365/001, at epoch
    # 2024.68: 173,909 rows, with 4,517 inside o002's footprint and 4,650
    # inside o998's.  It is DENSE, so it would serve FRAME_REFCAT too -- it is
    # here and not there deliberately.  FRAME_REFCAT feeds the blocking
    # absolute-frame check on the SHIPPED CATALOGUES, and switching that on for
    # a field is a measurement someone has to make first; this registry feeds a
    # tie-break between two exposures and needs no such warrant.
    #
    # Epoch: o002 is 2024-09-15 (nine days from the catalogue) and o998 is
    # 2025-09-02 (about a year).  GC bulk proper motion is of order 6 mas/yr, so
    # the epoch gap can bias o998's side of the tie-break by a few mas -- well
    # inside the 30 mas tolerance and far below the 33-37 mas it measures.  A
    # per-observation propagated catalogue would remove even that.
    "sgrb2": "/orange/adamginsburg/jwst/sgrb2/catalogs/"
             "gaia_virac2_refcat_epoch2024.68.fits",
}


#: The field's OWN cross-band merged photometry, used to arbitrate a pair no
#: registered star list can reach.  Newest merge stage first; the first one on
#: disk wins.
INTERNAL_ARBITER_CATALOGS = (
    "basic_merged_indivexp_photometry_tables_merged_resbgsub_m8.fits",
    "basic_merged_indivexp_photometry_tables_merged_resbgsub_m7.fits",
)


def internal_arbiter_refcat(field):
    """The field's own merged catalogue, or ``None`` -- the arbiter of last resort.

    Passed to the gate as ``--fallback-refcat``, a slot that is reached ONLY by
    a pair the registered list left unsettled and is never used for the
    absolute-frame arm.  Registered lists run out before the pairs do: w51's
    F187N inter-module pair reaches 15 common same-star matches against its
    9,454-row Gaia list and needs 20, so the gate reports "could not verify"
    and the field cannot stage; the same pair reaches 624 matches at worst
    4 mas / inter-frame 1 mas against a reference built from w51's own m8 merge
    (issue #263).  wd1 has five deferred F200W pairs and no registered list at
    all.

    Using the field's own photometry is not circular for THIS job.  The arbiter
    ties each group to the reference over the pair's own footprint and then
    differences the two star by star -- ``(a - ref) - (b - ref) = a - b`` -- so
    whatever error the reference carries is common to both groups and drops
    out.  It is an anchor for matching, and the only things asked of it are
    density inside the footprint and one position per star.

    That reasoning holds for a PAIR and fails for the ABSOLUTE frame, where the
    reference does not cancel and a field measured against its own catalogue
    agrees by construction.  Keeping the two slots separate is the first line
    of that separation; ``check_interframe_overlap._refcat`` marking the list
    internal and ``_may_gate_absolute_frame`` barring it by provenance is the
    second, for a list handed to ``--refcat`` by hand -- the density floor
    would not stop it, an internal list carrying ~57,000 stars against a floor
    of 1000.
    """
    cfg = FIELDS.get(field)
    if not cfg:
        return None
    catdir = Path(cfg["data_dir"]) / "catalogs"
    for name in INTERNAL_ARBITER_CATALOGS:
        path = catdir / name
        if path.exists():
            return str(path)
    return None


def overlap_arbiter_refcat(field):
    """The REGISTERED star list to arbitrate an unmeasurable overlap pair.

    Prefers the field's own arbiter entry; falls back to its absolute-frame
    catalogue, which is denser and works for this too.  ``None`` when neither
    registry names the field -- the field's own merged photometry is NOT
    returned here: it is a separate, weaker slot
    (``internal_arbiter_refcat``), because this value is also what the gate
    measures the ABSOLUTE frame against.
    """
    for source in (OVERLAP_ARBITER_REFCAT, FRAME_REFCAT):
        path = source.get(field)
        if path and os.path.exists(path):
            return path
    return None



def _frame_bulk_offset(sc, ref, detect_sc=None):
    """The catalog's bulk offset vs the reference, by the SANCTIONED method
    (CLAUDE.md): histogram-stack + SWEEP to DETECT the tie (density-immune,
    catches a gross >window shift like brick-1182 v001 ~700 mas), then refine
    the PRECISE bulk same-star via ``local_residual_map`` (a single giant cell)
    -- which itself REFUSES unless the verified global tie is already small, so
    pairs are unambiguous.  This is NOT an ad-hoc dense NN-median.

    ``detect_sc`` supplies a DIFFERENT source list for the detection step only;
    the refinement, and therefore the gated number, still comes from ``sc``.
    The two steps want opposite populations and the caller cannot serve both
    with one list:

    * detection needs the sources the reference actually contains.  The GC
      refcat is Gaia+VIRAC2, i.e. BRIGHT stars, and in a NIRCam short-wavelength
      band most of those are saturated -- 3775 of brick F182M's 6322 matched
      pairs.  Drop them and the histogram loses the majority of its TRUE pairs
      while keeping every wrong one, so the peak walks off onto a spurious lag:
      F182M read (+288, -466) mas at contrast 16 without them and (-4.9, +3.9)
      mas at contrast 25 with them.  Same catalog, same reference, 1.4% of the
      rows removed.
    * refinement wants clean centroids.  A saturated star's centroid carries a
      flux-dependent bias with nothing to do with the frame (worst in the narrow
      Pa-alpha F187N, where it read a false 68 mas OFF-FRAME).

    Detecting with the bright stars and refining without them gives both: brick
    F182M then reads 1.10 mas over 4474 unsaturated same-star pairs.

    Returns ``(off_mas_or_None, source)``.  ``source`` is ``"same-star"`` for a
    refined fine tie, ``"histogram"`` when the tie is large/unverifiable (the
    genuinely-off-frame case -- the raw sweep value, which is meant to be large),
    or ``"no-tie"``.  The histogram peak is knowingly biased several mas against
    a DENSE reference (histogram-vs-samestar-offset-bias), so we never gate on it
    for a fine tie -- only same-star.  A large sweep value is used as-is because
    for a gross shift the overstatement is immaterial (it fails the gate anyway)
    and the refinement legitimately refuses."""
    import numpy as np
    import astropy.units as u
    from jwst_gc_pipeline.photometry.astrometry_offsets import (
        measure_offset, local_residual_map, GlobalTieNotVerifiedError)
    r = measure_offset(sc if detect_sc is None else detect_sc, ref,
                       maxsep=3.0 * u.arcsec, sweep=True)
    if r is None:
        return None, "no-tie"
    off, source = r["off"], "histogram"
    if r.get("ok") and not r.get("swept"):
        try:
            # cell_arcsec=1e9 = ONE cell spanning the whole footprint: we want the
            # single field-wide same-star bulk here, not a per-cell distortion map,
            # so the giant cell pools every matched pair into one robust residual.
            lrm = local_residual_map(sc, ref, r, cell_arcsec=1e9,
                                     match_radius=0.3 * u.arcsec, min_stars=200)
            cells = lrm.get("cells") or []
            if cells:
                c = max(cells, key=lambda cc: cc["n"])
                sdra = r["dra"] + c["dra_mas"]
                sddec = r["ddec"] + c["ddec_mas"]
                off, source = float(np.hypot(sdra, sddec)), "same-star"
        except GlobalTieNotVerifiedError:
            pass   # tie too large to refine -> keep the (large) histogram value
    return off, source


def _obs_keys_from_name(name):
    """``"<proposal>-<observation>"`` key(s) from a product/prefix basename
    ``jwPPPPP-oOOO[-MMM]...`` (a combined ``-oOOO-MMM`` encodes both)."""
    m = re.match(r"^jw(?P<prop>\d{5})-o(?P<obs>\d{3})(?:-(?P<obs2>\d{3}))?", name)
    if m is None:
        return set()
    keys = {f"{m.group('prop')}-{m.group('obs')}"}
    if m.group("obs2"):
        keys.add(f"{m.group('prop')}-{m.group('obs2')}")
    return keys


def _obs_token_from_name(name):
    """The observation token of a product basename ``jwPPPPP-oNNN...``, spelled
    the way a vetted catalog spells it (``"o004"``, or ``"o001-002"`` for a
    jointly registered pair), else None.

    A science mosaic carries its observation in its own filename
    (``jw01182-o004_t001_nircam_clear-f115w-merged_i2d.fits``) but
    `discover_images` only TAGS an item with one for a field that declares
    `observations` and lays its images out per observation.  brick declares
    them and does not lay them out that way, so its images reach the same-run
    pairing with ``observation: None`` while its catalogs carry ``o001``/
    ``o004``.  `same_run_pairs` uses this token to FIND the partner catalog; it
    never writes it back onto the image or into the pairing key.
    """
    m = re.match(r"^jw\d{5}-(o\d+(?:-\d+)*)", str(name))
    return m.group(1) if m else None


def _instrument_of(item):
    """``"miri"`` / ``"nircam"`` for a manifest item, from the single source of
    truth (`photometry.naming.MIRI_FILTERS`).  Items with no filter (a merged
    catalog, the offsets table) belong to the NIRCam side of a release: every
    field's NIRCam bands are what those products are built from."""
    from jwst_gc_pipeline.photometry.naming import MIRI_FILTERS
    return "miri" if str(item.get("filter") or "").lower() in MIRI_FILTERS \
        else "nircam"


def gate_by_instrument(field, items, run_gate):
    """Run the inter-frame overlap gate PER INSTRUMENT.

    ``(kept_items, withheld, refusal)``.  ``run_gate(instrument)`` returns the
    gate's exit code for that instrument's bands.

    NIRCam and MIRI are independent observations of the same sky -- different
    detectors, different exposures, usually a different program entirely
    (cloudc's MIRI is 2221-o001 and 2526-o021 against its NIRCam 2221-o002).  A
    MIRI verdict therefore says NOTHING about the NIRCam mosaics, and refusing
    the whole field on one withholds good data for a reason that does not apply
    to it.  cloudc was refused exactly that way on 2026-08-19, over a MIRI band
    its release did not even ship.

    So a failing MIRI gate WITHHOLDS the MIRI products and the rest of the
    release goes out, with the reason recorded for the manifest.  Nothing is
    loosened: a NIRCam failure still refuses the field, because the NIRCam
    mosaics are every field's main deliverable and there is nothing left to ship
    without them.
    """
    withheld = {}
    for instrument in sorted({_instrument_of(it) for it in items}):
        rc = run_gate(instrument)
        if rc == 0:
            continue
        why = ("FAILED -- two overlapping visits/detectors are misregistered vs "
               "EACH OTHER (>30 mas), so the drizzle overlap has doubled/smeared "
               "stars even though each frame is fine vs a reference"
               if rc == 1 else
               f"could not run (rc={rc}); frame-vs-frame registration is "
               f"unconfirmed")
        if instrument == "nircam":
            return items, {}, (
                f"REFUSING TO STAGE '{field}': NIRCam inter-frame OVERLAP gate "
                f"{why}. Re-examine per-visit alignment. Override with "
                f"--allow-registration-fail AND ALLOW_REGISTRATION_FAIL=1 "
                f"(dangerous).")
        withheld[instrument] = why
        print(f"\nWITHHOLDING {instrument.upper()} from '{field}': its "
              f"inter-frame overlap gate {why}.\n  Those products are NOT "
              f"staged; everything else ships. Recorded in MANIFEST.json as "
              f"`withheld_instruments`, so the release cannot read as complete.",
              flush=True)
    if not withheld:
        return items, {}, None
    kept = [it for it in items if _instrument_of(it) not in withheld]
    print(f"  dropped {len(items) - len(kept)} {'/'.join(sorted(withheld))} "
          f"item(s) from the manifest", flush=True)
    if not kept:
        return kept, withheld, (
            f"REFUSING TO STAGE '{field}': withholding "
            f"{'/'.join(sorted(withheld))} leaves nothing to ship.")
    return kept, withheld, None


# ---- MOSAIC SKY-REGISTRATION GATE (BLOCKING) ------------------------------------
# Every product is measured, region by region, against the field's REFERENCE
# catalog (VIRAC2+Gaia, or the Gaia seed catalog outside VIRAC2) -- the one
# comparison that does not depend on the reduction being right.  Released
# mosaics shipped 2-8" off the sky (cloudc v1.1 F182M, m4 v1.1 o003, wd1
# v1.0/v1.1 visit 003) with every gate that compares a product to its own
# derivatives green.  Method, tolerance and what is NOT covered:
# `photometry/mosaic_sky_registration.py`.  The measurement is
# `check_mosaic_sky_registration.py`, run ahead of staging as a SLURM job; the
# records it stores are keyed on the products' sha256, and this gate reuses a
# fresh one instead of recomputing.
#
# Alongside the sky check the script REPORTS, per science mosaic, whether the
# input frames fit inside the mosaic's pixel grid (a mosaic laid out from a
# stale S_REGION is missing an edge strip while its stars are all in the right
# place; #1512).  It reports only, by default.  `MOSAIC_COVERAGE_LIMIT_PX=<px>`
# in the environment (inherited by the script) makes an overhang above that many
# mosaic pixels FAIL the product; whether that should be on by default is the
# maintainer's decision.
#
# Override: `ALLOW_MOSAIC_SKY_FAIL=1` demotes THIS gate only, and
# `ALLOW_MOSAIC_SKY_FAIL_REASON` carries the written justification.  The gate
# still runs, so the measurement is on the record either way; the override and
# its reason (or the lack of one, which is named) go to the manifest and are
# printed beside the failure.
MOSAIC_SKY_OVERRIDE_ENV = "ALLOW_MOSAIC_SKY_FAIL"


def mosaic_sky_override_state(env=MOSAIC_SKY_OVERRIDE_ENV):
    """What the operator did to this gate.  The reason is stored only with a
    USED override (a ``_REASON`` left in the environment without the flag is a
    justification for something that did not happen); the flag without a
    reason is stored with an empty reason and named at the gate."""
    used = os.environ.get(env, "").strip() == "1"
    reason = os.environ.get(f"{env}_REASON", "").strip()
    return {"env": env, "used": used, "reason": reason if used else "",
            "reason_env": f"{env}_REASON"}


def skipped_by_master_override_record():
    """The ``mosaic_sky_gate`` record when the master registration override
    (``--allow-registration-fail`` + ``ALLOW_REGISTRATION_FAIL=1``) skipped the
    gate.  That override is what actually bypassed the gate, so it is recorded
    as USED, with the reason it was given (``ALLOW_REGISTRATION_FAIL_REASON``,
    else a named absence -- never silently blank).  The gate's own override
    (``ALLOW_MOSAIC_SKY_FAIL``) was not consulted, and its state is kept beside
    it as ``own_override`` so a reader can tell the two apart."""
    own = mosaic_sky_override_state()
    reason = os.environ.get("ALLOW_REGISTRATION_FAIL_REASON", "").strip()
    return {"state": "skipped(override)",
            "override": {"env": "ALLOW_REGISTRATION_FAIL", "used": True,
                         "reason": reason or ("NO REASON GIVEN -- set "
                                              "ALLOW_REGISTRATION_FAIL_REASON to say why "
                                              "the registration gates were skipped"),
                         "reason_env": "ALLOW_REGISTRATION_FAIL_REASON",
                         "flag": "--allow-registration-fail"},
            "own_override": own}


def sky_gate_products(items):
    """The sky-checkable products among manifest ``items``, as the dicts
    ``check_mosaic_sky_registration.py --products-json`` reads.

    Science / model / residual mosaics (residuals are listed so the gate
    reports them NOT_CHECKABLE rather than their absence going unremarked), and
    the per-filter vetted catalogs.  A science image carries the catalog it is
    paired with (`same_run_pairs`); a catalog finds its observation from that
    partner image, or failing that from any image of its own filter.
    """
    pairs, _ = same_run_pairs(items)
    partner = {id(img): cat["src"] for _, img, cat in pairs}
    # The exposures this release ships beside each mosaic are the frames its
    # coverage is checked against; a mosaic with none shipped has them found
    # the way the release finds them (`exposures_for_mosaic`).
    frames_of = {}
    for it in items:
        if it.get("category") == exposure_bundle.EXPOSURE_CATEGORY and it.get("parent_src"):
            frames_of.setdefault(it["parent_src"], []).append(it["src"])
    out, hint = [], {}
    images = [it for it in items if it.get("category") == "image"
              and it.get("kind") in ("science", "model", "residual")]
    for it in images:
        mate = partner.get(id(it)) if it["kind"] == "science" else None
        out.append({"path": it["src"], "kind": "image", "image_kind": it["kind"],
                    "filter": it.get("filter"), "observation": it.get("observation"),
                    "instrument": _instrument_of(it), "partner_catalog": mate,
                    "frames": sorted(frames_of.get(it["src"], [])) or None,
                    "asn_source": it.get("asn_source")})
        if mate:
            hint[mate] = it["src"]
    for it in items:
        if it.get("kind") != "catalog_per_filter_vetted":
            continue
        name = hint.get(it["src"])
        if name is None:
            same = [im for im in images if im.get("filter") == it.get("filter")
                    and im.get("kind") == "science"
                    and (not it.get("observation") or not im.get("observation")
                         or im.get("observation") == it.get("observation"))]
            name = same[0]["src"] if same else None
        out.append({"path": it["src"], "kind": "catalog", "image_kind": None,
                    "filter": it.get("filter"), "observation": it.get("observation"),
                    "instrument": _instrument_of(it), "partner_catalog": None,
                    "name_hint": name})
    return out


def run_mosaic_sky_gate(field, products):
    """``(rc, summary)`` from ``check_mosaic_sky_registration.py`` on ``products``.

    RAW: ``rc`` is the subprocess's exit code and ``summary`` the ``summary`` of
    its ``--json-out`` (None when the file is missing or unreadable).  Neither
    is a verdict by itself -- a Python traceback also exits 1, which is the code
    of a measured FAIL.  :func:`sky_gate_outcome` (used by
    :func:`gate_mosaic_sky`) decides what the pair means.
    """
    gate = Path(__file__).with_name("check_mosaic_sky_registration.py")
    with tempfile.TemporaryDirectory() as td:
        pj, jo = Path(td) / "products.json", Path(td) / "out.json"
        pj.write_text(json.dumps(products))
        rc = subprocess.run([sys.executable, str(gate), "--field", field,
                             "--products-json", str(pj),
                             "--json-out", str(jo)]).returncode
        try:
            summary = json.loads(jo.read_text())["summary"]
        except (OSError, ValueError, KeyError):
            summary = None
    return rc, summary


def sky_gate_outcome(rc, summary):
    """``(verdict, crashed)`` for one instrument's gate run.

    ``PASS`` only on exit 0.  ``FAIL`` only when the gate exited 1 AND its
    summary is readable AND says ``FAIL`` -- exit 1 alone is not a measurement:
    an uncaught Python exception also exits 1, and calling that a FAIL would
    tell the operator a region was tied off the sky when nothing was measured.
    Anything else is ``UNVERIFIED``; ``crashed`` is True when there is no
    readable summary to say what happened (or exit 1 with a summary that does
    not say FAIL), so the message can say the gate crashed rather than that it
    could not verify a product.
    """
    if rc == 0:
        return "PASS", False
    said = (summary or {}).get("verdict")
    if rc == 1 and said == "FAIL":
        return "FAIL", False
    crashed = summary is None or rc == 1
    return "UNVERIFIED", crashed


def gate_mosaic_sky(field, items, run_gate, override=None):
    """Run the mosaic sky-registration gate PER INSTRUMENT.

    ``(kept_items, withheld, refusal, record)``.  ``run_gate(instrument,
    products)`` returns ``(rc, summary)`` with the gate's exit codes: 0 pass, 1
    measured fail, 2 could-not-verify.  The exit code alone is not trusted for
    a FAIL (see :func:`sky_gate_outcome`): rc 1 without a readable summary that
    says FAIL is a crashed gate, recorded and reported as UNVERIFIED.

    The instruments are independent observations (see ``gate_by_instrument``),
    so a MIRI product that cannot be tied to the sky withholds the MIRI
    products and the release goes out with the reason recorded; a NIRCam
    failure refuses the field.  Both a measured FAIL and a COULD-NOT-VERIFY
    count: a band nothing could be measured in is not a verified band.

    ``record`` is what the manifest stores under ``mosaic_sky_gate``; its
    ``state`` is never ``"passed"`` unless every instrument's run exited 0.
    """
    override = override or mosaic_sky_override_state()
    products = sky_gate_products(items)
    record = {"state": None, "override": override, "per_instrument": {}}
    if not products:
        record["state"] = "not_applicable(no mosaics or per-filter catalogs shipped)"
        print("\nMOSAIC SKY-REGISTRATION CHECK: NOT COVERED -- this release ships no "
              "mosaic or per-filter catalog the check can measure; that is not a "
              "verified sky registration.", flush=True)
        return items, {}, None, record
    withheld = {}
    overridden = False
    for instrument in sorted({p["instrument"] for p in products}):
        mine = [p for p in products if p["instrument"] == instrument]
        rc, summary = run_gate(instrument, mine)
        verdict, crashed = sky_gate_outcome(rc, summary)
        record["per_instrument"][instrument] = {
            "rc": rc, "summary": summary, "verdict": verdict}
        if crashed:
            record["per_instrument"][instrument]["crashed"] = True
        if verdict == "PASS":
            continue
        if verdict == "FAIL":
            what = ("FAILED -- a region coherently tied more than the tolerance off "
                    "the reference catalog, or (only when MOSAIC_COVERAGE_LIMIT_PX is "
                    "set) a mosaic that does not cover its input frames; the "
                    "per-product lines above name them")
        elif crashed:
            what = (f"could NOT VERIFY the sky registration: the gate crashed or wrote "
                    f"no summary (rc={rc}), so nothing is known about the sky "
                    f"registration -- this is NOT a measured failure; read the gate's "
                    f"own output above for the traceback")
            aborted = (summary or {}).get("aborted")
            if aborted:
                what += f" (it stopped on: {aborted.get('error')})"
        else:
            what = (f"could NOT VERIFY the sky registration (rc={rc}): nothing "
                    f"measurable, too little of a product measured, or no reference "
                    f"catalog")
        if summary:
            named = (summary.get("failed") or []) + (summary.get("unverified") or [])
            if named:
                what += " [" + ", ".join(named[:6]) + (", ..." if len(named) > 6 else "") + "]"
            # which regions (and why each was not measured) made a product
            # UNVERIFIED: the override must not be set without seeing them
            unverified_text = summary.get("unverified_text")
            if verdict != "FAIL" and unverified_text:
                what += (".\n  Not verified -- product, then its unmeasured regions "
                         "[reason]:\n" + "\n".join(
                             f"    {line}" for line in unverified_text.splitlines()))
        if override["used"]:
            overridden = True
            record["per_instrument"][instrument]["overridden"] = True
            why = override["reason"] or (
                f"NO REASON GIVEN -- set {override['reason_env']} to say why this "
                f"is being waived")
            print(f"\nMOSAIC SKY-REGISTRATION CHECK: {instrument.upper()} {what}.\n"
                  f"  OVERRIDDEN by {override['env']}=1; reason: {why}.\n  "
                  f"Recorded in MANIFEST.json (`mosaic_sky_gate`).", flush=True)
            continue
        if instrument == "nircam":
            record["state"] = "refused"
            return items, {}, (
                f"REFUSING TO STAGE '{field}': mosaic sky-registration gate {what}. "
                f"The products are not on the sky the reference catalog defines; "
                f"find the missing pointing correction, regenerate and re-run "
                f"(see the per-region lines above, which name the regions). "
                f"Override only with {override['env']}=1 AND "
                f"{override['reason_env']}=<written justification>."), record
        withheld[instrument] = what
        print(f"\nWITHHOLDING {instrument.upper()} from '{field}': its sky-registration "
              f"check {what}.\n  Those products are NOT staged; everything else ships. "
              f"Recorded in MANIFEST.json as `withheld_instruments`.", flush=True)
    kept = [it for it in items if _instrument_of(it) not in withheld]
    if withheld:
        print(f"  dropped {len(items) - len(kept)} {'/'.join(sorted(withheld))} "
              f"item(s) from the manifest", flush=True)
    if not kept:
        record["state"] = "refused"
        return kept, withheld, (
            f"REFUSING TO STAGE '{field}': withholding {'/'.join(sorted(withheld))} "
            f"leaves nothing to ship."), record
    record["state"] = ("overridden" if overridden
                       else f"withheld({'/'.join(sorted(withheld))})" if withheld
                       else "passed")
    return kept, withheld, None, record


def _release_observations(field_cfg):
    """Every ``"<proposal>-<observation>"`` key this field's release covers,
    across ALL instruments -- so the reference-free overlap gate's scope is not
    silently NIRCam-only.  Sources:

    - ``proposal_prefix`` entries carrying ``-oNNN`` (brick = 1182 o004 +
      2221 o001);
    - a bare ``jwPPPPP`` proposal_prefix combined with the ``observations`` list
      (gc2211 = ``jw02211`` + ``["o023","o028","o046","o049"]`` -> 02211-023,
      02211-028, 02211-046, 02211-049);
    - explicit per-instrument mosaic lists (``miri`` / ``nircam`` config keys),
      whose ``src`` basenames carry the MIRI observations that ``proposal_prefix``
      (a NIRCam prefix) omits -- e.g. sgrb2 MIRI o002/o998, sickle MIRI o001/o002.

    The gate INTERSECTS this per filter directory, so listing a MIRI observation
    here can never re-admit a stray NIRCam crf that shares its proposal-obs key
    (brick MIRI F2550W and the cloudc NIRCam strays are both 2221 o002)."""
    prefixes = field_cfg.get("proposal_prefix", [])
    if isinstance(prefixes, str):
        prefixes = [prefixes]
    obs = set()
    bare_props = []
    for pref in prefixes:
        keys = _obs_keys_from_name(pref)
        if keys:
            obs |= keys
        else:
            mb = re.match(r"^jw(\d{5})$", pref)
            if mb:
                bare_props.append(mb.group(1))
    for o in field_cfg.get("observations", []):
        mo = re.match(r"^o?(\d{3})$", str(o))
        if mo:
            obs |= {f"{bp}-{mo.group(1)}" for bp in bare_props}
    for key in ("miri", "nircam"):
        for entry in field_cfg.get(key, []):
            obs |= _obs_keys_from_name(os.path.basename(str(entry.get("src", ""))))
    return obs


def check_catalog_on_frame(items, field, tol_mas=FRAME_TOL_MAS):
    """Every shipped per-filter catalog must lie on the field's Gaia-tied reference frame.
    Measures the catalog's bulk offset vs the Gaia refcat by the sanctioned same-star
    method (``_frame_bulk_offset``); a bulk > ``tol_mas`` means the catalog is on a WRONG
    frame (crowdsource/VVV/2MASS) and must not ship. Returns list of ((filter,obs), off_mas)
    failures, or [] if no refcat is mapped for the field (can't enforce -> caller warns).

    Saturated / replaced-saturated sources are EXCLUDED from the REFINEMENT, which is
    the number this gates on: their centroids carry a strong flux-dependent bias (worst
    in the narrow Pa-alpha F187N, where the brightest quartile pulls the raw bulk by
    tens of mas) that has nothing to do with the frame.  Including them made F187N read
    68 mas (a false OFF-FRAME) while the clean same-star tie is ~1 mas.

    They are KEPT for the DETECTION step, because the reference is a bright-star catalog
    and in a short-wavelength NIRCam band most of the stars it shares with the release
    are saturated.  Excluding them from detection too made brick F182M read 547 mas --
    a false OFF-FRAME that refused the whole field's catalogs -- while the same rows
    tie at 1.10 mas once the peak is found with the bright stars present.  See
    ``_frame_bulk_offset``."""
    refpath = FRAME_REFCAT.get(field)
    if not refpath or not os.path.exists(refpath):
        return None
    import numpy as np
    import astropy.units as u
    from astropy.table import Table
    from astropy.coordinates import SkyCoord
    rt = Table.read(refpath)
    rcol = "skycoord" if "skycoord" in rt.colnames else None
    ref = SkyCoord(rt[rcol]) if rcol else SkyCoord(rt["ra"] * u.deg, rt["dec"] * u.deg)
    ref = ref[np.isfinite(ref.ra.deg)]
    fails = []
    cats = [it for it in items if it.get("kind") == "catalog_per_filter_vetted" and it.get("filter")]
    for it in cats:
        t = Table.read(it["src"])
        col = next((c for c in ("skycoord", "skycoord_ref") if c in t.colnames), None)
        if col is None:
            continue
        finite = np.isfinite(SkyCoord(t[col]).ra.deg)
        sat = np.zeros(len(t), dtype=bool)
        for satcol in ("is_saturated", "replaced_saturated"):
            if satcol in t.colnames:
                sat |= np.asarray(t[satcol], dtype=bool)
        sc_all = SkyCoord(t[col])[finite]
        sc = SkyCoord(t[col])[finite & ~sat]
        # Detect with every source (the bright ones carry the true pairs), refine
        # on the unsaturated ones (clean centroids).  `detect_sc=sc_all` is a
        # no-op when nothing is flagged.
        off, source = _frame_bulk_offset(sc, ref, detect_sc=sc_all)
        ok = off is not None and off <= tol_mas
        # Report the saturated-INCLUDED offset alongside the (gating) clean one --
        # print only, never gates.  Saturated-star centroids carry a strong
        # flux-dependent bias (worst in F187N) and are excluded from the gate, but
        # that bias is itself a finding; keeping the with-saturated number in the
        # staging log means a future regression in saturated-star astrometry shows
        # up in the same place, instead of the gate silently absorbing it.
        off_sat, _ = _frame_bulk_offset(sc_all, ref) if sat.any() else (None, "")
        satnote = "" if not sat.any() else (
            f"  [with-saturated: {'no tie' if off_sat is None else f'{off_sat:.1f} mas'}"
            f", {int(sat.sum())} sat]")
        print(f"  frame {it['filter']} {it.get('observation') or ''}: bulk vs Gaia-refcat "
              + ("no tie" if off is None else f"{off:.1f} mas ({source})")
              + f"  {'ok' if ok else 'OFF-FRAME'}" + satnote, flush=True)
        if not ok:
            fails.append(((it["filter"], it.get("observation")), off))
    return fails


# Photometric-continuity gate: the released merged catalog must be photometrically
# CONTINUOUS across the saturation boundary, and its near-degenerate colors
# (F405N-F410M, F182M-F187N) must be magnitude-flat. A jump/drift >= this floor
# means saturated-star or sub-floor-strip photometry is on a different flux scale
# than normal photometry (the CMD breaks at the boundary) -- the exact defect class
# of the 2026-07 satstar campaign. Certifiers: photometry/saturation_continuity.py.
CONTINUITY_TOL_MAG = 0.10
# DIRECTIONAL (band_sat, band_ref): band_sat = the earlier-saturating band whose
# replaced_saturated photometry is under test; band_ref = the reference band the
# color is binned in. saturation_continuity is NOT order-symmetric -- a reversed
# pair returns a plausible-but-different number (a reversed 0.042 once reached the
# checklist against a true 0.170), so it is called with band_sat=/band_ref= below.
CONTINUITY_PAIRS = [("f182m", "f187n"), ("f410m", "f405n")]

# A NIRCam-LONG observation read out with NGROUPS<=2 (BRIGHT2) cannot recover the
# deepest saturated cores -- they are railed at group 0, so there is no unsaturated
# sample to reconstruct their flux from. The recovered-satstar F410M-F405N color
# then carries a residual bias in the saturation-onset bins that no reduction
# change closes: an observation-design floor, not a pipeline defect, and the
# boundary metric cannot exclude the satstar rows (measuring the satstar<->normal
# transition IS its purpose), so science_only does not help here the way it does
# for the flatness gate.
#
# This exemption is scoped FOUR ways and FAILS CLOSED on the unknown -- it is not
# a whole-pair whitelist:
#   1. only the (band_sat, band_ref) pairs listed below (F410M-F405N);
#   2. only the C1-boundary-jump metric kind (the railed-core mechanism); a
#      C2-locus-offset -- a whole-locus color shift, a different defect -- blocks;
#   3. only when the field's band_sat readout is NGROUPS <= max_ngroups, taken as
#      the DEEPEST readout across the shipped science mosaics AT GATE TIME (w51
#      NGROUPS=5 and sgrb2 NGROUPS=3-4 are NOT exempt);
#   4. only when the jump is below max_jump_mag -- a GROSS break is not the deep-core
#      floor and blocks (exercised by the synthetic gross-break/regression tests; no
#      CURRENT field reaches the gate with both a measurable gross F410M-F405N jump
#      and a shippable 2-group mosaic, so this condition has no real-data example yet).
# If the mosaic/NGROUPS cannot be read, the pair is NOT exempt (blocks).
#
# max_jump_mag is a HARD-CODED constant, deliberately NOT env-overridable: it moves
# a blocking threshold, and a single env knob would be a one-factor waiver of a
# release gate (the repo's other overrides are two-factor: --allow-registration-fail
# AND ALLOW_REGISTRATION_FAIL=1). 0.25 sits just above the measured 0.170 floor, so
# a regression that materially WORSENS the boundary jump (e.g. ~0.30) still blocks
# rather than hiding under a wide ceiling.
#
# Measured (2026-08), and WHY each field lands where it does -- note on today's
# measurable data the ceiling+NGROUPS do the separating; the C1 guard and the
# ceiling cover cases the current fields do not contain:
#   brick  0.170  NGROUPS=2  C1   -> WARN (worst bin n_sat=38 at F405N 12-13 onset)
#   w51    0.577  NGROUPS=5  C1   -> FAIL (not the railed regime; condition 3)
#   cloudc 2.841  NGROUPS=None    -> FAIL (its F410M science mosaic is quarantined
#          _i2d_im0_badastrom, so no readout is shippable -> fail-closed, condition 3;
#          the 2.841 jump is ALSO above the ceiling, but the gate stops at NGROUPS).
# So the ceiling (condition 4) is not yet demonstrated on real data -- do not cite
# cloudc as the ceiling case; it is the fail-closed-on-missing-mosaic case.
#
# PROVISIONAL: saturated-star recovery photometry improvement is under active
# investigation; remove this entry once the recovered deep-core flux scale is fixed.
CONTINUITY_BOUNDARY_KNOWN_LIMITS = {
    ("f410m", "f405n"): dict(
        max_ngroups=2,
        max_jump_mag=0.25,
        kind="C1-boundary-jump",
        reason="NGROUPS<=2 (BRIGHT2) railed deep-core satstar color floor "
               "(provisional; recovery photometry under investigation)"),
}


def _band_ngroups(items, band):
    """The DEEPEST (max) NGROUPS across ``band``'s shipped science i2d mosaics.

    Returns ``max(NGROUPS)`` over every readable F<band> science mosaic, or None
    when none is shipped / readable -- the caller treats None as "cannot verify
    the readout" and does NOT grant a known-limit exemption (fail closed).  Taking
    the MAX, not the first, is deliberate: a field that ships several mosaics for
    a filter (per-module nrca/nrcb, per-pointing) must be judged by its DEEPEST
    readout, so a shallow-listed 2-group mosaic cannot grant an exemption while a
    deeper NGROUPS>=3 readout for the same filter is also present."""
    from astropy.io import fits
    found = []
    for it in items:
        if not (it.get("category") == "image" and it.get("kind") == "science"
                and str(it.get("filter", "")).upper() == band.upper()
                and str(it.get("src", "")).endswith(".fits")):
            continue
        try:
            ng = fits.getheader(it["src"]).get("NGROUPS")
        except OSError:
            # a shipped band mosaic we cannot even open -> cannot certify the
            # readout -> POISON: fail closed rather than judge off its siblings.
            print(f"  _band_ngroups: {band} science mosaic unreadable "
                  f"({it['src']}) -- cannot verify readout", flush=True)
            return None
        if ng is None:
            continue          # no NGROUPS key: not a readout claim, skip
        try:
            found.append(int(ng))
        except (TypeError, ValueError):
            # a shipped mosaic whose NGROUPS is not int-parseable -> POISON.
            # The contract is "judged by the deepest readout"; a candidate whose
            # readout cannot be parsed must DEFEAT the judgement, not be dropped
            # from it (else a shallow sibling could grant the exemption).
            print(f"  _band_ngroups: {band} science mosaic has unparseable "
                  f"NGROUPS={ng!r} ({it['src']}) -- cannot verify readout",
                  flush=True)
            return None
    return max(found) if found else None


# Degenerate-pair flatness is certified on the SCIENCE subset (science_only=True):
# the rows a user analyses after cutting every saturation flag.  The recovered /
# deep-core satstar rows stay in the released table under is_saturated /
# replaced_saturated for anyone who wants them, but they are NOT required to be
# color-flat -- some carry a recovered-satstar color bias the flags exist to
# signal.  (The saturation-BOUNDARY continuity check above -- CONTINUITY_PAIRS --
# is a different, complementary gate: it measures the satstar<->normal transition
# and therefore includes the satstar rows by construction; science_only does not
# apply to it.)
#
# DEGENERATE_FLATNESS_MIN_N: the flatness metric is the worst per-bin median
# color deviation; the brightest science bins at the saturation onset are sparse
# (Brick 2026-08 F405N-F410M: n=33 at F410M=12.75 drives the raw metric to 0.386)
# and a handful of stars there should not decide a release.  Certify at min_n=200
# so a bin must hold >=200 stars to count: on Brick m8 the worst qualifying bin is
# then F410M=14.25 (n=1418, dev 0.083) and both pairs hard-block <0.10 (F405N-F410M
# 0.083, F182M-F187N 0.049), while the 2026-07-11 suppression-strip guard fixture
# -- whose strip bins hold ~800 stars each -- still fails at 0.352.  This replaces
# an earlier per-pair exemption list: no pair is whitelisted, both stay blocking,
# and a genuine well-populated suppression strip in EITHER pair is still refused.
DEGENERATE_FLATNESS_MIN_N = 200


def check_photometric_continuity(items, tol=CONTINUITY_TOL_MAG,
                                 flatness_min_n=DEGENERATE_FLATNESS_MIN_N):
    """Certify the shipped combined merged table: saturation-boundary continuity
    over CONTINUITY_PAIRS + degenerate-pair color flatness (DEGENERATE_PAIRS),
    both against ``tol``.  Only pairs whose mag_vega_ columns exist in the table
    are tested.  Returns a list of failure strings ([] = pass), or None when no
    combined merged table is shipped (caller warns; cannot enforce).

    Flatness is certified on the SCIENCE subset (all saturation flags cut) at
    ``flatness_min_n``.  If that subset is too small to measure (nan) but the
    flag-inclusive metric IS measurable and over tol, the pair still fails -- a
    gate must never print "ok" for a population it declined to measure."""
    import numpy as np
    from astropy.table import Table
    from jwst_gc_pipeline.photometry.saturation_continuity import (
        DEGENERATE_PAIRS, degenerate_pair_flatness, saturation_continuity)
    cat_items = [it for it in items
                 if it.get("kind") == "catalog_full" and it["src"].endswith(".fits")]
    if not cat_items:
        return None
    fails = []
    for it in cat_items:
        src = it["src"]
        cat = Table.read(src)
        have = {c[len("mag_vega_"):] for c in cat.colnames
                if c.startswith("mag_vega_")}
        name = Path(src).name
        for a, b in CONTINUITY_PAIRS:
            if a not in have or b not in have:
                continue
            r = saturation_continuity(cat, band_sat=a, band_ref=b)
            over = np.isfinite(r["metric"]) and r["metric"] >= tol
            exempt, note = False, ""
            if over:
                lim = CONTINUITY_BOUNDARY_KNOWN_LIMITS.get((a, b))
                if lim is not None:
                    ng = _band_ngroups(items, a)
                    if (r["kind"] == lim["kind"] and ng is not None
                            and 1 <= ng <= lim["max_ngroups"]
                            and r["metric"] < lim["max_jump_mag"]):
                        exempt = True
                        # Record the waiver on the catalog ITEM so it persists into
                        # MANIFEST.json (items -> manifest["files"]): a shipped
                        # catalog must carry a machine-readable record that a
                        # boundary gate was waived, not just a stdout line.
                        it.setdefault("continuity_waivers", []).append(dict(
                            pair=f"{a}-{b}", metric=round(float(r["metric"]), 4),
                            kind=r["kind"], ngroups=ng,
                            ceiling_mag=lim["max_jump_mag"], reason=lim["reason"]))
                        note = (f"  known limit (kind={r['kind']}, NGROUPS={ng}<="
                                f"{lim['max_ngroups']}, jump {r['metric']:.3f}<"
                                f"{lim['max_jump_mag']} mag): {lim['reason']} "
                                f"[recorded in MANIFEST]")
                    else:
                        note = (f"  NOT exempt (needs kind={lim['kind']}, NGROUPS<="
                                f"{lim['max_ngroups']}, jump<{lim['max_jump_mag']} mag; "
                                f"got kind={r['kind']}, NGROUPS={ng}, "
                                f"jump {r['metric']:.3f})")
            status = "ok" if not over else ("WARN(known-limit)" if exempt else "FAIL")
            print(f"  continuity {a}-{b} [{name}]: "
                  + (f"{r['metric']:.3f} mag ({r['kind']})" if np.isfinite(r["metric"])
                     else "n/a") + f"  {status}" + (note if over else ""), flush=True)
            if over and not exempt:
                fails.append(f"{a}-{b} continuity {r['metric']:.3f} mag [{name}]")
        for a, b in DEGENERATE_PAIRS:
            if a not in have or b not in have:
                continue
            # Blocking metric: the shipped science subset (all saturation flags
            # cut), at flatness_min_n so a sparse saturation-onset bin cannot
            # decide the release.
            r = degenerate_pair_flatness(cat, a, b, science_only=True,
                                         min_n=flatness_min_n)
            # Informational: full-inclusive drift (recovered/deep-core rows kept),
            # so a regressing satstar flux scale is still visible in the log. This
            # is a DIAGNOSTIC, not a blocker, and a satstar flux-scale offset lives
            # in exactly the sparse bins flatness_min_n suppresses -- so it is
            # measured at the default min_n, NOT flatness_min_n, or it would hide
            # the very thing it exists to show.
            r_full = degenerate_pair_flatness(cat, a, b, include_flags=True)
            sci_finite = np.isfinite(r["metric"])
            full_finite = np.isfinite(r_full["metric"])
            over = sci_finite and r["metric"] >= tol
            # Fail-open guard: never pass a population we declined to measure. If
            # the science subset is unmeasurable (too few rows at flatness_min_n),
            # the pair is NOT-CERTIFIED unless the flag-inclusive metric is itself
            # measurable AND clean (a larger, flatter population vouches for it).
            # Both-unmeasurable therefore blocks -- a small catalog with a real
            # strip no longer slips through the raised min_n.
            not_certified = (not sci_finite) and (
                (not full_finite) or (r_full["metric"] >= tol))
            ok = not (over or not_certified)
            wb = r["worst_bin"]
            sci = (f"{r['metric']:.3f} @{b}={wb['magB_lo']:.2f}(n={wb['n']})"
                   if sci_finite and wb else ("n/a" if not sci_finite else f"{r['metric']:.3f}"))
            full = (f"{r_full['metric']:.3f}" if full_finite else "n/a")
            status = "ok" if ok else ("NOT-CERTIFIED" if not_certified else "FAIL")
            print(f"  degenerate-pair {a}-{b} [{name}]: science drift {sci} mag "
                  f"vs plateau {r['plateau']:+.3f}  (full-inclusive {full} mag @min_n=default)  "
                  f"{status}", flush=True)
            if over:
                fails.append(f"{a}-{b} degenerate-pair science drift "
                             f"{r['metric']:.3f} mag [{name}]")
            elif not_certified:
                _why = (f"flag-inclusive drift {r_full['metric']:.3f} mag"
                        if full_finite else "flag-inclusive also unmeasurable")
                fails.append(f"{a}-{b} degenerate-pair science subset unmeasurable "
                             f"(<10*{flatness_min_n} rows); {_why} [{name}]")
    return fails


def assign_dest(item, field):
    """Compute the destination path of an item relative to the field release dir."""
    src_name = Path(item["src"]).name
    if item["category"] == "image":
        if item.get("instrument") == "MIRI":
            return Path("images") / "MIRI" / item["filter"] / src_name
        obs = item.get("observation")
        if obs:
            return Path("images") / obs / item["filter"] / src_name
        return Path("images") / item["filter"] / src_name
    if item["category"] == exposure_bundle.EXPOSURE_CATEGORY:
        # Mirrors the images/ layout exactly, so "the frames behind
        # images/<obs>/<FILT>" is `exposures/<obs>/<FILT>` with no lookup --
        # which is also what makes one Globus folder link per group a usable
        # bulk download.
        parts = [Path("exposures")]
        if item.get("instrument") == "MIRI":
            parts.append(Path("MIRI"))
        if item.get("observation"):
            parts.append(Path(item["observation"]))
        parts.append(Path(item["filter"] or "unknown"))
        return Path(*parts) / src_name
    # catalogs stay flat; per-pointing filenames already carry the _oNNN tag
    return Path("catalogs") / src_name


def build_manifest(field, version, images_only=False, missing=None,
                   exposures=True, exposure_problems=None):
    """Deliverable dicts for a field.

    ``missing`` -- pass a list to collect one description per explicitly-listed
    (``nircam`` / ``miri``) src that is not on disk.  The caller is expected to
    refuse to stage when it comes back non-empty; the auto-discovered products
    are not affected (nothing lists them, so nothing can go absent from a list).

    ``exposures`` -- also offer the detector-frame frames each science mosaic was
    drizzled from (``exposure_bundle``).  These are provenance-derived from the
    mosaics' own associations, so they are added AFTER the mosaic set is final
    and they can never change which mosaics ship.  ``exposure_problems``
    collects one line per mosaic whose input list could not be established;
    unlike ``missing`` this is a report, not a refusal -- a mosaic is a
    deliverable, its input list is a convenience, and withholding a certified
    mosaic because its association went missing would be the wrong trade.
    """
    field_cfg = FIELDS[field]
    items = []
    # auto-discovered per-filter NIRCam mosaics (skip with no_auto_images, e.g.
    # fields whose NIRCam mosaics are listed explicitly via the `nircam` key)
    if not field_cfg.get("miri_only") and not field_cfg.get("no_auto_images"):
        items += discover_images(field_cfg)
    items += discover_nircam(field_cfg, missing=missing)   # explicit NIRCam list (if any)
    items += discover_miri(field_cfg, missing=missing)
    # catalogs: skip while cataloging is still in progress (skip_catalogs), or for an
    # explicit image-only release (--images-only): ship mosaics without catalogs.
    if not field_cfg.get("miri_only") and not field_cfg.get("skip_catalogs") and not images_only:
        items += discover_catalogs(field_cfg, field)
    if images_only:
        # science mosaics only: drop the catalog-derived residual/model i2d, which encode
        # the (uncertified) catalog fit, and any catalog products.
        items = [it for it in items if it.get("kind") == "science"]
    if exposures:
        # After `images_only` has already settled which mosaics ship, so the
        # frames offered are the frames behind the mosaics on the page and
        # nothing else. Detector frames are not catalog-derived, so an
        # image-only release keeps them.
        items += exposure_bundle.discover_exposures(
            [it for it in items
             if it.get("category") == "image" and it.get("kind") == "science"],
            search_root=field_cfg["data_dir"], problems=exposure_problems)
    # The pointing-correction table: kilobytes, COPIED and checksummed like a
    # mosaic. The frames are symlinks whose headers a re-reduction rewrites, so
    # this table -- not the FITS -- is what makes this version's astrometry
    # reconstructible afterwards.
    table = astrometry_provenance.stage_item(field, field_cfg, version)
    if table is not None:
        items.append(table)
    for item in items:
        src = Path(item["src"])
        # `stage_item` already knows where the table goes; everything else is
        # placed by category.
        item.setdefault("dest", str(assign_dest(item, field)))
        item["size_bytes"] = src.stat().st_size if src.is_file() else None
        # per-file version: defaults to the field release version so every file carries
        # an explicit version on the download page. A file bumped independently (e.g. a
        # re-tied mosaic staged into an otherwise-older release) can override this.
        item.setdefault("version", version)
    # needs every `dest` assigned, so it runs after the loop above
    exposure_bundle.link_parents(items)
    return items


# ---- generation-span check ---------------------------------------------------------
# A field's bands are drizzled as one batch, so the science mosaics of one reduction
# generation carry DATE headers hours apart and a single CRDS_CTX.  Measured over the
# 19 field/instrument sets in FIELDS on 2026-08-05, every single-generation set spans
# <= 0.6 d (wd2 0.53 d over 17 filters is the widest), while a genuinely mixed set is
# an order of magnitude wider: v1.1's shipped sickle set spans 69 d (F210M 2026-04-19
# / jwst_1535.pmap vs the other four 2026-06-27 / jwst_1537.pmap), ngc6334 24.6 d,
# wd1 17.8 d.  7 d sits ~10x above the widest single batch and ~2.5x below the
# narrowest set this leg is meant to separate (wd1), so it does not flag a re-drizzle
# that ran over a weekend.  The CRDS leg is what catches a mixed set the date leg
# cannot: w51's 11 bands span only 3.4 d but three CRDS contexts.  Reported per
# instrument -- NIRCam and MIRI are reduced in separate batches, so a NIRCam-vs-MIRI
# date gap is expected and is not a complaint.
GENERATION_SPAN_DAYS = 7.0


def _image_provenance(path):
    """``(DATE, CRDS_CTX)`` from a mosaic's primary header; ``(None, None)`` if the
    file cannot be opened or carries neither keyword."""
    from astropy.io import fits
    try:
        with fits.open(path) as hdul:
            header = hdul[0].header
            return header.get("DATE"), header.get("CRDS_CTX")
    except (OSError, ValueError):
        return None, None


def _parse_header_date(value):
    if not value:
        return None
    try:
        return datetime.datetime.fromisoformat(str(value))
    except ValueError:
        return None


def check_generation_span(items, max_span_days=GENERATION_SPAN_DAYS, verbose=True):
    """Report staged science images that did not come from one reduction generation.

    Returns a list of complaint strings (empty == the set is one generation).  Two
    independent legs, because they catch different mistakes: a DATE span wider than
    ``max_span_days`` (one band left behind by a re-drizzle) and more than one
    CRDS_CTX (bands calibrated against different reference files, which a date span
    alone can miss when the re-reduction happened to be quick).
    """
    by_instrument = {}
    for it in items:
        if it.get("category") != "image" or it.get("kind") != "science":
            continue
        date, ctx = _image_provenance(it["src"])
        key = it.get("instrument") or "unknown"
        by_instrument.setdefault(key, []).append(
            (it.get("filter") or "?", it.get("observation"), date, ctx, it["src"]))

    complaints = []
    for instrument in sorted(by_instrument):
        members = by_instrument[instrument]
        stamped = [(_parse_header_date(d), f, o, c)
                   for f, o, d, c, _s in members]
        stamped = [row for row in stamped if row[0] is not None]
        contexts = sorted({c for _f, _o, _d, c, _s in members if c})
        span_days = None
        if stamped:
            span_days = (max(r[0] for r in stamped)
                         - min(r[0] for r in stamped)).total_seconds() / 86400.0
        if verbose:
            span_txt = "n/a" if span_days is None else f"{span_days:.2f} d"
            print(f"  {instrument}: {len(members)} science image(s), DATE span "
                  f"{span_txt}, CRDS_CTX {', '.join(contexts) or 'n/a'}")
        if span_days is not None and span_days > max_span_days:
            oldest = min(stamped, key=lambda r: r[0])
            newest = max(stamped, key=lambda r: r[0])
            complaints.append(
                f"{instrument} DATE span {span_days:.1f} d > {max_span_days:.0f} d "
                f"({oldest[1]}{('/' + oldest[2]) if oldest[2] else ''} "
                f"{oldest[0].isoformat()} .. "
                f"{newest[1]}{('/' + newest[2]) if newest[2] else ''} "
                f"{newest[0].isoformat()})")
        if len(contexts) > 1:
            per_ctx = {}
            for f, o, _d, c, _s in members:
                if c:
                    per_ctx.setdefault(c, []).append(f"{f}{('/' + o) if o else ''}")
            detail = "; ".join(f"{c}: {', '.join(sorted(v))}"
                               for c, v in sorted(per_ctx.items()))
            complaints.append(f"{instrument} spans {len(contexts)} CRDS contexts "
                              f"({detail})")
    return complaints


# ---- merged-vs-per-module generation check -----------------------------------------
# `check_generation_span` compares the STAGED science images against each other.  A
# NIRCam band's staged science image is its `-merged_i2d.fits`, and the per-module
# `-nrca_i2d.fits` / `-nrcb_i2d.fits` beside it are usually not staged at all, so a
# merged mosaic left behind by a re-drizzle of its own modules is invisible to every
# leg of that check: one band, one instrument, one CRDS context, zero span.
#
# That is the state #256 is about.  The merged mosaic is the ONLY product in which
# module A and module B are combined, so the inter-module seam -- the thing
# `registration_failsafes.py` exists to catch, and where brick-1182 F356W hid several
# arcseconds behind a whole-field average of ~0 -- exists nowhere else.  A merged
# mosaic older than the per-module mosaics it is supposed to combine is not a missing
# product (the gate that refuses those already fires); it looks built, it stages, and
# the seam that gets checked is the previous generation's.
#
# Measured on disk 2026-08-25, DATE headers rather than mtimes:
#
#   wd1   F200W  nrca 2026-07-01T04:08  nrcb 2026-07-01T04:26  merged 2026-06-13T13:27
#   brick F356W  nrca 2026-08-22T21:44                         merged 2026-08-19T13:46
#
# SLACK: one generation's modules and merged come out of a single Image3 batch, so the
# merged product is written minutes to hours AFTER its modules and the lag is
# negative-to-small by construction.  0.5 d keeps a slow batch (and a merged mosaic
# written first) quiet while still catching wd1's 17.6 d and brick's 3.3 d.
MERGED_GENERATION_LAG_DAYS = 0.5

#: Per-module spellings a merged NIRCam mosaic combines.  `nrcalong`/`nrcblong` are
#: the LW module names; a band uses one pair or the other, never both.
_MODULE_TOKENS = ("nrca", "nrcb", "nrcalong", "nrcblong")

_MERGED_SUFFIX = "-merged_i2d.fits"


def _module_siblings(src):
    """Per-module mosaics on disk beside a ``-merged_i2d.fits`` science mosaic.

    Returns ``[(module, path)]``, sorted, for the same proposal-observation, target,
    instrument, optical element and filter -- i.e. the same name with the module token
    swapped.  Empty when ``src`` is not a merged mosaic or the field imaged one module
    (sickle has no module A, so it has no merged product and no siblings to compare).
    """
    src = str(src)
    if not src.endswith(_MERGED_SUFFIX):
        return []
    stem = src[:-len(_MERGED_SUFFIX)]
    out = []
    for module in _MODULE_TOKENS:
        candidate = f"{stem}-{module}_i2d.fits"
        if os.path.isfile(candidate):
            out.append((module, candidate))
    return sorted(out)


def check_merged_mosaic_generation(items, max_lag_days=MERGED_GENERATION_LAG_DAYS,
                                   verbose=True):
    """Report staged merged mosaics that predate the per-module mosaics they combine.

    Returns a list of complaint strings; empty means every staged merged mosaic is at
    least as new as its own modules (or carries no comparable DATE, or has no
    per-module sibling on disk, both of which are reported as skips rather than
    complaints -- a missing sibling is a single-module band, which the release gate
    handles elsewhere and which has no seam to be stale about).
    """
    complaints, checked, skipped = [], 0, 0
    for it in items:
        if it.get("category") != "image" or it.get("kind") != "science":
            continue
        siblings = _module_siblings(it["src"])
        if not siblings:
            continue
        merged_date = _parse_header_date(_image_provenance(it["src"])[0])
        dated = []
        for module, path in siblings:
            when = _parse_header_date(_image_provenance(path)[0])
            if when is not None:
                dated.append((module, when))
        if merged_date is None or not dated:
            skipped += 1
            if verbose:
                print(f"  {it.get('filter') or '?'}: merged-vs-module generation "
                      f"NOT COMPARED (no DATE on "
                      f"{'the merged mosaic' if merged_date is None else 'any module'})")
            continue
        checked += 1
        newest_module, newest_when = max(dated, key=lambda row: row[1])
        lag_days = (newest_when - merged_date).total_seconds() / 86400.0
        if verbose:
            print(f"  {it.get('filter') or '?'}"
                  f"{('/' + it['observation']) if it.get('observation') else ''}: "
                  f"merged {merged_date.isoformat()} vs newest module "
                  f"{newest_module} {newest_when.isoformat()} "
                  f"(lag {lag_days:+.2f} d)")
        if lag_days > max_lag_days:
            complaints.append(
                f"{it.get('filter') or '?'}"
                f"{('/' + it['observation']) if it.get('observation') else ''}: "
                f"merged mosaic is {lag_days:.1f} d OLDER than its {newest_module} "
                f"mosaic (merged {merged_date.isoformat()}, {newest_module} "
                f"{newest_when.isoformat()}) -- the module seam this release ships "
                f"was built from the previous generation of the modules "
                f"({os.path.basename(it['src'])})")
    if verbose and not checked and not skipped:
        print("  (no staged merged mosaic has a per-module sibling on disk)")
    return complaints


# ---- destreak-generation check (mixed sky conventions inside one mosaic) ----------
# `destreak.destreak` has two sky conventions: frames written before PR #465 have the
# sky subtracted to ~0 and carry no `DESTRKMD`; frames written after keep it
# (`DESTRKMD` = 'insitu' / 'submap').  Both are named `*_destreak.fits`, and a mosaic
# drizzled from a mix of them has a step at the boundary between the two sets.
#
# Brick 1182 o004 (merged mosaics written 2026-09-01): NRCA members `DESTRKMD='insitu'`,
# NRCB members none, so the two halves of every mosaic differed by several MJy/sr --
# median left vs right half F200W 5.97 vs 2.13, F444W 15.25 vs 4.15.  No astrometric
# gate looks at that, and `check_generation_span` reads one number per MOSAIC (DATE,
# CRDS_CTX), so a mosaic whose own inputs disagree passes it.  It was built outside the
# pipeline (an ad-hoc redrizzle), so the in-pipeline guard
# (`reduction.destreak_generation.assert_single_destreak_generation`) never saw it;
# this reads the same keyword off the members the staged mosaic says it was built from.
#
# The mosaic's own `HDRTAB` is the record of what `resample` consumed (one row per
# input, `FILENAME`); the members are resolved in the mosaic's own directory.
def check_destreak_generation(items, verbose=True):
    """Refuse staged NIRCam science mosaics built from mixed destreak generations.

    Returns a list of complaint strings; empty means every checked mosaic's members
    come from one generation.  A complaint is BLOCKING -- ``main`` refuses on any --
    and there is deliberately no override here: the in-pipeline guard has one
    (``ALLOW_MIXED_DESTREAK_GENERATIONS``) for a justified diagnostic run, and a
    mosaic made that way is not a release product.

    Not complaints, but printed when ``verbose``: a mosaic that is not NIRCam
    (MIRI/NIRISS do not go through destreak) or carries no readable ``HDRTAB`` is
    skipped with a note, and HDRTAB members that are not on disk beside the mosaic
    (or not readable) are reported as UNVERIFIED with a count -- the check says
    nothing about them, so it does not pass or fail them.
    """
    from jwst_gc_pipeline.reduction.destreak_generation import (
        census_destreak_generations)

    complaints = []
    for it in items:
        if it.get("category") != "image" or it.get("kind") != "science":
            continue
        tag = (f"{it.get('filter') or '?'}"
               f"{('/' + it['observation']) if it.get('observation') else ''}")
        instrument = str(it.get("instrument") or _instrument_of(it)).lower()
        if instrument != "nircam":
            if verbose:
                print(f"  {tag}: destreak generation NOT CHECKED "
                      f"({instrument or 'unknown'}, not NIRCam)")
            continue
        mosaic = Path(it["src"])
        names = exposure_bundle.hdrtab_inputs(mosaic)
        if not names:
            if verbose:
                print(f"  {tag}: destreak generation NOT CHECKED (no readable HDRTAB "
                      f"in {mosaic.name})")
            continue
        members = [mosaic.parent / Path(name).name for name in names]
        on_disk = [m for m in members if m.is_file()]
        census = census_destreak_generations(on_disk)
        # on disk but unreadable counts as unverified too
        n_unverified = (len(members) - len(on_disk)) + len(census.unreadable)
        if verbose:
            gens = census.summary() or "no readable member"
            print(f"  {tag}: {census.n_read} of {len(members)} HDRTAB member(s) read; "
                  f"{gens}")
            if n_unverified:
                missing = [m for m in members if not m.is_file()]
                first = (missing[0] if missing else Path(census.unreadable[0][0])).name
                print(f"  WARNING {tag}: could NOT verify {n_unverified} of "
                      f"{len(members)} HDRTAB member(s) (missing or unreadable "
                      f"beside {mosaic.name}, e.g. {first}); the check says nothing "
                      f"about them")
        if census.is_mixed:
            examples = "; ".join(
                f"{gen} e.g. {', '.join(names_)}"
                for gen, names_ in census.examples().items())
            complaints.append(
                f"{tag} ({mosaic.name}) mixes destreak generations -- "
                f"{census.summary()} [{examples}]")
    return complaints


def sha256sum(path, chunk=1 << 20):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(chunk), b""):
            digest.update(block)
    return digest.hexdigest()


def human_size(num_bytes):
    if num_bytes is None:
        return "?"
    size = float(num_bytes)
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if size < 1024 or unit == "TB":
            return f"{size:.1f}{unit}"
        size /= 1024


def print_manifest(items):
    """One line per deliverable; exposures GROUPED.

    A field ships tens of mosaics and catalogs and can ship several thousand
    detector-frame exposures (wd1: 696).  Printing those one per line buries the
    deliverable list the operator is actually reading before a stage, so they
    are summarized per (observation, filter) instead, with the product suffix
    shown -- which is the part worth eyeballing, since it says whether a band
    fell back off `_crf` onto `_cal`.
    """
    deliverables = [it for it in items
                    if it["category"] != exposure_bundle.EXPOSURE_CATEGORY]
    exposures = [it for it in items
                 if it["category"] == exposure_bundle.EXPOSURE_CATEGORY]
    print(f"\n{'CATEGORY':<9} {'KIND':<26} {'FILT':<6} {'ITER':<14} {'SIZE':>8}  SRC")
    print("-" * 110)
    for it in deliverables:
        print(f"{it['category']:<9} {it['kind']:<26} "
              f"{(it['filter'] or ''):<6} {(it['iteration'] or ''):<14} "
              f"{human_size(it['size_bytes']):>8}  {it['src']}")
    total = sum(it["size_bytes"] or 0 for it in deliverables)
    print("-" * 110)
    print(f"{len(deliverables)} files, total {human_size(total)}")
    if exposures:
        summary = exposure_bundle.summarize(exposures)
        exp_total = sum(it["size_bytes"] or 0 for it in exposures)
        print(f"\nDETECTOR-FRAME EXPOSURES: "
              f"{len(exposures)} frames, total {human_size(exp_total)}")
        for (obs, filt) in sorted(summary):
            count, size = summary[(obs, filt)]
            print(f"  {(obs or '-'):<8} {filt:<7} {count:>5} frames  "
                  f"{human_size(size):>9}")
        print("  products: " + ", ".join(
            f"{suffix} x{n}" for suffix, n
            in sorted(exposure_bundle.suffix_histogram(exposures).items())))
    print()


def _is_frozen_copy_of(dest, src_stat):
    """``True`` when ``dest`` is a real file (not a link of any kind to the
    source) whose size and mtime match the source -- i.e. a copy made from
    this exact source state, which a re-stage can keep.

    Size alone is NOT a content proxy on this archive: a re-drizzle of the
    same field/filter writes the same-shaped mosaic, so the byte count is
    unchanged while the pixels are not (sgrc F182M and wd1 F150W are exactly
    that between v1.0 and v1.1 -- identical size, different content).  Taking
    size as "unchanged" keeps the OLD bytes and republishes the OLD sha256
    under a fresh build timestamp.  `copy2` preserves mtime, so requiring the
    mtime to match too is what makes the skip mean "this is that file".  And a
    HARDLINK to the source matches on both trivially -- it is the same inode --
    so converting a linked release to copies would otherwise keep every link.
    """
    if not dest.is_file() or dest.is_symlink():
        return False
    dest_stat = dest.stat()
    return ((dest_stat.st_dev, dest_stat.st_ino)
            != (src_stat.st_dev, src_stat.st_ino)
            and dest_stat.st_size == src_stat.st_size
            and abs(dest_stat.st_mtime - src_stat.st_mtime) < 1e-3)


def stage(items, field, version, release_root, mode, do_checksum,
          continuity_gate=None, allow_older=False, withheld_instruments=None,
          copy_exposures=False, mosaic_sky_gate=None):
    """Stage ``items`` into the release tree.

    ``mode`` (``"copy"``/``"symlink"``) places the mosaics and catalogs.
    Detector-frame exposures are FROZEN COPIES under ``copy_exposures``
    (``--copy-exposures``, implied by ``--copy``): copied, verified against
    their source's sha256 as they are copied, and listed in
    ``CHECKSUMS.sha256``.  Otherwise they are hardlinked (symlinked across
    filesystems), which is NOT frozen -- the pipeline rewrites some frames in
    place (issue #1399) -- and are left out of ``CHECKSUMS.sha256``.

    Free space is checked for everything that will be copied BEFORE anything
    is written (``exposure_bundle.check_copy_space``).
    """
    assert_writable(version, release_root, allow_older, field)
    field_dir = field_release_dir(field, version, release_root)

    # reuse checksums from a prior manifest for files that are unchanged, so
    # re-staging (e.g. to add one MIRI mosaic) doesn't re-hash tens of GB.
    prior = {}  # dest -> (size, sha256)
    prior_copies = set()   # exposure dests a prior staging placed as copies
    manifest_path = field_dir / "MANIFEST.json"
    if manifest_path.is_file():
        for f in json.loads(manifest_path.read_text()).get("files", []):
            if "sha256" in f and f.get("size_bytes") is not None:
                prior[f["dest"]] = (f["size_bytes"], f["sha256"])
            if (f.get("category") == exposure_bundle.EXPOSURE_CATEGORY
                    and f.get("link_mode") == "copy"):
                prior_copies.add(f["dest"])

    # Plan first, so the space check covers every byte about to be copied
    # and runs before the first one is.
    plan = []
    for it in items:
        is_exposure = it.get("category") == exposure_bundle.EXPOSURE_CATEGORY
        if is_exposure:
            item_mode = "copy" if copy_exposures else "hardlink"
        else:
            item_mode = mode
        src = Path(it["src"]).resolve()
        dest = field_dir / it["dest"]
        src_stat = src.stat()
        unchanged = item_mode == "copy" and _is_frozen_copy_of(dest, src_stat)
        plan.append((it, is_exposure, item_mode, src, dest, src_stat, unchanged))
    to_copy = sum(src_stat.st_size for _, _, item_mode, _, _, src_stat, unchanged
                  in plan if item_mode == "copy" and not unchanged)
    if to_copy:
        exposure_bundle.check_copy_space(field_dir, to_copy)
    field_dir.mkdir(parents=True, exist_ok=True)

    checksum_lines = []
    for it, is_exposure, item_mode, src, dest, src_stat, unchanged in plan:
        dest.parent.mkdir(parents=True, exist_ok=True)
        src_size = src_stat.st_size
        cached = prior.get(it["dest"])
        if is_exposure and item_mode == "copy":
            # A frozen copy is hashed while it is made, so its sha256 is
            # recorded even under --no-checksum (which exists to skip
            # re-reading files, not to drop a digest already in hand).
            if unchanged and cached and cached[0] == src_size:
                digest = cached[1]
            elif unchanged:
                digest = sha256sum(dest)
            else:
                digest = exposure_bundle.copy_frame(src, dest)
            it["link_mode"] = "copy"
            it["source_identity"] = exposure_bundle.source_identity(src)
            it["sha256"] = digest
            checksum_lines.append(f"{digest}  {it['dest']}")
            continue
        if not unchanged:
            if item_mode == "copy":
                if dest.exists() or dest.is_symlink():
                    dest.unlink()
                shutil.copy2(src, dest)
            else:
                it["link_mode"] = exposure_bundle.link_frame(src, dest)
                it["source_identity"] = exposure_bundle.source_identity(src)

        # A LINKED exposure is never checksummed: a sha256 of bytes the
        # pipeline may rewrite in place is not the frozen-copy integrity claim
        # CHECKSUMS.sha256 makes (issue #1399).
        if do_checksum and not is_exposure:
            if unchanged and cached and cached[0] == src_size:
                digest = cached[1]  # reuse; content unchanged
            else:
                digest = sha256sum(src)
            it["sha256"] = digest
            checksum_lines.append(f"{digest}  {it['dest']}")

    exposure_bundle.report_symlink_fallbacks(
        [it for it in items
         if it.get("category") == exposure_bundle.EXPOSURE_CATEGORY])

    # release-relative globus path and URL for each item
    for it in items:
        rel_to_collection = (field_dir / it["dest"]).relative_to(GLOBUS_COLLECTION_ROOT)
        it["globus_path"] = "/" + str(rel_to_collection)
        it["url"] = GLOBUS_HTTPS_BASE + it["globus_path"]

    # write MANIFEST.json
    manifest = {
        "field": field,
        "version": version,
        "group": FIELDS.get(field, {}).get("group"),
        # globus-collection-relative path of this field's release dir
        # (includes the group folder when set), e.g.
        # /releases/v1.0-2026.06/galactic_plane/w51
        "release_path": "/" + str(field_dir.relative_to(GLOBUS_COLLECTION_ROOT)),
        "built": datetime.datetime.now().astimezone().isoformat(),
        "mode": mode,
        # `mode` describes the deliverables. Detector-frame exposures are
        # placed separately (frozen copies under --copy-exposures, links
        # otherwise), so state that separately rather than let "mode": "copy"
        # imply anything about them.
        # DERIVED from the entries, never asserted: see link_mode_summary.
        "exposure_mode": exposure_bundle.link_mode_summary(
            [it for it in items
             if it.get("category") == exposure_bundle.EXPOSURE_CATEGORY]),
        # Positive outcome of the photometric-continuity gate for this staging:
        # "passed" (all clean), "waived" (a documented known limit was recorded --
        # see per-file continuity_waivers), "skipped(override)", or a
        # "not_enforced/not_applicable" reason. A manifest with no waiver is thus
        # not ambiguous. None only for a stage() call outside the gated main path.
        "continuity_gate": continuity_gate,
        # Outcome of the mosaic sky-registration gate (mosaics and per-filter
        # catalogs measured region by region against the reference catalog):
        # {"state": "passed" | "overridden" | "withheld(<inst>)" |
        # "skipped(override)" | "not_applicable(...)", "override": {...},
        # "per_instrument": {...}}.  A recorded override carries its reason,
        # or an empty one that the gate named.  None only for a stage() call
        # outside the gated main path.
        "mosaic_sky_gate": mosaic_sky_gate,
        # Does this release ship the quality-filtered subset of the combined
        # table?  "shipped", "absent(...)" or "not_applicable(...)".  The cut is
        # written only by `merge_catalogs` at m7, so a field advanced to m8 ships
        # an unfiltered combined table -- which used to happen with nothing
        # logged anywhere.  DERIVED from the entries, never asserted.  Issue #450.
        "filtered_subset": filtered_subset_state(items),
        # Instruments whose products this release does NOT carry because their
        # own gate refused them, `{instrument: why}`.  Present so a consumer can
        # tell "this field has no MIRI" from "this field's MIRI was withheld",
        # which the file list alone cannot say.
        "withheld_instruments": withheld_instruments or {},
        "globus_collection_id": GLOBUS_COLLECTION_ID,
        "globus_https_base": GLOBUS_HTTPS_BASE,
        "files": items,
    }
    (field_dir / "MANIFEST.json").write_text(json.dumps(manifest, indent=2))

    if do_checksum:
        (field_dir / "CHECKSUMS.sha256").write_text("\n".join(checksum_lines) + "\n")

    exposure_dests = [it["dest"] for it in items
                      if it["category"] == exposure_bundle.EXPOSURE_CATEGORY]
    if exposure_dests:
        orphans, unexpected = prune_exposure_orphans(field_dir, exposure_dests,
                                                     staged_copies=prior_copies)
        if orphans:
            print(f"  removed {orphans} stale exposure link(s) this release no "
                  f"longer claims")
        for rel in unexpected:
            print(f"  WARNING: {rel} under exposures/ is a real file, not a "
                  f"link -- left in place")

    write_readme(field_dir, field, version, items, mode,
                 built_at=manifest["built"],
                 withheld_instruments=withheld_instruments)
    # Which merge iterations this release actually distributes, derived the
    # same way the checkpoint gate derives them.  Without it the report would
    # quote an intermediate stage's worst case as though it described a shipped
    # file -- brick's m4 peaks at 3.33 mas while its shipped m7 peaks at 1.47.
    _shipped = sorted({m.group(0) for m in
                       (re.search(r"m\d+$", str(it.get("iteration") or ""))
                        for it in items) if m})
    # `.get`, not `FIELDS[field]`: `stage()` takes a field NAME and is called
    # in tests with names that are not registry entries, so indexing here
    # raised KeyError OUTSIDE write_astrometry_report's own guard and took the
    # staging run down with it -- the one thing this report must never do.
    write_astrometry_report(field_dir, field, version,
                            (FIELDS.get(field) or {}).get("data_dir"),
                            shipped_stages=_shipped or None)

    # world-readable
    subprocess.run(["chmod", "-R", "a+rX", str(field_dir)], check=True)
    return field_dir


#: Provenance a released detector frame carries in its own primary header.
#: `GCTAG`/`GCPIPEV` are stamped by `jwst_gc_pipeline.provenance` on every FITS
#: write; the other two are the JWST calibration pipeline's own.  Recorded at
#: STAGING time rather than read at page-build time: the frames are links to
#: live pipeline products, so a header read months later describes whatever the
#: pipeline holds then, not what this release shipped.
FRAME_PROVENANCE_KEYS = ("GCTAG", "GCPIPEV", "CAL_VER", "CRDS_CTX")


def frame_provenance(path):
    """``{keyword: value}`` for the provenance keywords a frame carries.

    Missing keywords are omitted rather than recorded as None: absent is a
    fact about the file and an empty string would read as a measured blank.
    """
    # Imported here rather than at module scope, like the other astropy uses in
    # this file: a top-level astropy import costs every caller of this script,
    # including the ones that never open a FITS file.
    from astropy.io import fits
    try:
        header = fits.getheader(path, 0)
    except (OSError, ValueError) as err:
        print(f"  WARNING: cannot read provenance from {path} ({err})")
        return {}
    return {key: str(header[key]).strip()
            for key in FRAME_PROVENANCE_KEYS if key in header}


def _exposures_from_disk(field, version, field_dir):
    """Exposure items enumerated from the pipeline directories, no mosaic needed.

    Detector frames are a DEPENDENCY of the mosaic -- Stage 2/3 write them first
    -- so a field can release them before anything is drizzled, and should: a
    two-filter program mid-reduction has its ``_cal``/``_destreak`` frames on
    disk and nothing about them is waiting on a drizzle.

    Behind an explicit flag rather than used as a silent fallback.  The
    association path answers "which frames went INTO this mosaic"; this one
    answers "which frames belong to this field/observation/filter", which is a
    weaker claim, and the difference is real -- on wd1 F150W the two disagree,
    because that mosaic was drizzled from ``_cal`` members while a separate
    ``_o001_crf`` family also sits in the same directory.  Choosing between them
    by accident is the guesswork ``exposures_for_mosaic`` exists to refuse.
    """
    found = exposure_bundle.enumerate_field_exposures(FIELDS[field], field)
    items = []
    for (obs, filt), paths in sorted(found.items(),
                                     key=lambda kv: (kv[0][0] or "", kv[0][1])):
        for path in paths:
            items.append({
                "category": exposure_bundle.EXPOSURE_CATEGORY,
                "kind": exposure_bundle.EXPOSURE_KIND,
                "filter": filt, "iteration": None, "observation": obs,
                "instrument": "MIRI" if "mirimage" in path.name else "NIRCam",
                "src": str(path), "version": version,
                "provenance": frame_provenance(path),
            })
    wanted = FIELDS[field].get("exposure_instruments")
    if wanted:
        dropped = Counter(it["instrument"] for it in items
                          if it["instrument"] not in wanted)
        items = [it for it in items if it["instrument"] in wanted]
        for instrument, n in sorted(dropped.items()):
            print(f"  {n} {instrument} frame(s) not staged: '{field}' stages "
                  f"exposures from {', '.join(wanted)} only "
                  f"(`exposure_instruments`)")
    for it in items:
        it["dest"] = str(assign_dest(it, field))
        src = Path(it["src"])
        it["size_bytes"] = src.stat().st_size if src.is_file() else None
        rel = (field_dir / it["dest"]).relative_to(GLOBUS_COLLECTION_ROOT)
        it["globus_path"] = "/" + str(rel)
        it["url"] = GLOBUS_HTTPS_BASE + it["globus_path"]
    return items


def stage_or_refuse(items, field, *args, **kwargs):
    """`stage()` as ``main`` runs it: ``(field_dir, 0)``, or ``(None, 2)``
    with the reason on stderr when a frozen copy is refused (not enough
    space, a copy that does not verify, a source rewritten mid-copy).  Exit
    code 2 is every other staging refusal's, so a wrapper script does not
    read a refused copy as a staged release."""
    try:
        return stage(items, field, *args, **kwargs), 0
    except exposure_bundle.ExposureCopyError as err:
        print(f"\nREFUSING TO STAGE '{field}': {err}", file=sys.stderr)
        return None, 2


def prune_exposure_orphans(field_dir, keep_dests, staged_copies=()):
    """Remove staged exposure links (and staged copies) this release no longer
    claims.

    Re-staging with a CHANGED frame list -- which is exactly what correcting the
    input-list rule does -- leaves the previous links in place, so the directory
    accumulates: 240 links on disk against 120 manifest entries. That matters
    beyond tidiness, because the bulk-download button transfers the FOLDER, not
    the manifest, so an orphan is a file the release still hands out while
    claiming not to.

    Removes only links -- a symlink, or a hardlink sharing its inode with a file
    outside the release tree.  A frame with a link count of 1 is the release's
    ONLY copy of those bytes and is left alone and reported: deleting it would
    destroy data rather than unpublish it, and nothing in this design writes
    one.  (Before hardlinks this checked ``is_symlink()``, which after the
    switch would have matched nothing and silently pruned no orphan at all.)

    The exception is ``staged_copies``: dests the PREVIOUS manifest records as
    frozen copies this stager made (``link_mode == "copy"``).  Those are the
    release's own copies of pipeline frames, not its only record of the data,
    and an orphaned one is a file the folder transfer still hands out.
    """
    exposures_dir = Path(field_dir) / "exposures"
    if not exposures_dir.is_dir():
        return 0, []
    keep = {str(d) for d in keep_dests}
    staged_copies = {str(d) for d in staged_copies}
    removed, unexpected = 0, []
    for path in sorted(exposures_dir.rglob("*")):
        if path.is_dir():
            continue
        rel = path.relative_to(field_dir).as_posix()
        if rel in keep:
            continue
        if path.is_symlink() or path.stat().st_nlink > 1 or rel in staged_copies:
            path.unlink()
            removed += 1
        else:
            unexpected.append(rel)
    for directory in sorted(exposures_dir.rglob("*"), reverse=True):
        if directory.is_dir() and not any(directory.iterdir()):
            directory.rmdir()
    return removed, unexpected


class FrozenReleaseError(RuntimeError):
    """Writing into a release directory that already exists, without saying so."""


def release_version_key(name):
    """Sort key for a release directory name such as ``v1.10-2026.12``.

    Orders by the numeric version parts, then by the full name, so ``v1.10``
    sorts above ``v1.9``.  A plain string sort inverts at the first two-digit
    minor.  Non-numeric parts count as 0, so a malformed name sorts below the
    real releases instead of blocking them.  ``isdecimal`` rather than
    ``isdigit``: the latter accepts characters such as '²' that ``int``
    rejects.
    """
    version = name.split("-", 1)[0].lstrip("v")
    parts = tuple(int(p) if p.isdecimal() else 0 for p in version.split("."))
    return (parts, name)


def refuse_older_version(version, release_root, allow_older, field=None):
    """``(refuse, why)`` for writing into ``version``.

    Keyed on whether THIS FIELD'S directory already exists, not on version
    ordering.  Ordering had two holes, both real:

    * ``version < max(existing)`` leaves the NEWEST published version writable
      with no flag.  Of the four field directories written on 2026-08-17 it
      would have stopped three; ``v1.3-2026.08/arches`` was already
      ``max(existing)`` and stayed open, and still is.
    * the comparison was lexicographic, so it inverted at the first two-digit
      minor: with ``v1.9`` and ``v1.10`` on disk, ``v1.9`` (frozen) was writable
      and ``v1.10`` (newest) was refused -- as was a NEW ``v1.10`` with only
      ``v1.9`` on disk.  The ordering fallback below now uses
      ``release_version_key``.

    A directory holding a ``MANIFEST.json`` has been staged before, whatever its
    version string sorts as, so re-cutting it is the deliberate act the flag is
    for.  ``field=None`` falls back to the ordering check for callers that have
    no field yet.
    """
    if allow_older:
        return False, ""
    if field is not None:
        manifest = Path(release_root) / version
        cfg = FIELDS.get(field, {})
        if cfg.get("group"):
            manifest = manifest / cfg["group"]
        manifest = manifest / field / "MANIFEST.json"
        if manifest.is_file():
            return True, (f"'{version}', which already holds a staged {field} release "
                          f"({manifest}); re-cutting it rewrites a MANIFEST, "
                          f"README and CHECKSUMS whose checksums are cited")
    root = Path(release_root)
    existing = [p.name for p in root.iterdir()
                if p.is_dir() and p.name.startswith("v")] if root.is_dir() else []
    if existing:
        newest = max(existing, key=release_version_key)
        if release_version_key(version) < release_version_key(newest):
            return True, (f"'{version}', which is older than the newest release "
                          f"on disk ('{newest}')")
    return False, ""


def assert_writable(version, release_root, allow_older, field=None):
    """Raise ``FrozenReleaseError`` unless this release directory may be written.

    Called by the functions that DO the writing rather than only from ``main``.
    The guard used to live in two ``main()`` branches, so any other caller --
    including this repo's own tests, which call ``stage_exposures_only``
    directly -- bypassed it entirely while the docstring claimed every path went
    through one check.
    """
    refuse, why = refuse_older_version(version, release_root, allow_older, field)
    if refuse:
        raise FrozenReleaseError(
            f"REFUSING to write into {why}. Pass --allow-older-version if "
            f"re-cutting it is intended.")


def stage_exposures_only(field, version, release_root, from_disk=False,
                         allow_older=False, copy=False):
    """Add the detector-frame exposures to an ALREADY-STAGED release.

    Stages nothing but the frames, and rewrites ``MANIFEST.json`` and
    ``README.md`` around them.  ``images/`` and ``catalogs/`` are not touched,
    nor are the ``CHECKSUMS.sha256`` lines of anything but exposures and the
    offsets table, and the mosaic gates are deliberately not re-run -- see
    ``exposure_bundle.add_to_release`` for why that is sound and for the
    ``built`` trap it avoids.

    ``copy`` (``--copy-exposures``) places FROZEN COPIES, verified against
    their source and listed in ``CHECKSUMS.sha256``, after checking the space
    they need; otherwise hardlinks, which the pipeline can rewrite in place
    (issue #1399).

    ``from_disk`` enumerates the frames from the pipeline directories instead of
    from the staged mosaics, which is what lets a field release them BEFORE it
    has any mosaic at all -- and it will create the release directory if there
    is none yet.

    Returns ``(field_dir, n_exposures)``, or ``(None, 0)`` when there is nothing
    to add to and no way to enumerate.
    """
    assert_writable(version, release_root, allow_older, field)
    field_dir = field_release_dir(field, version, release_root)
    have_manifest = (field_dir / "MANIFEST.json").is_file()
    if not have_manifest and not from_disk:
        print(f"\nNo staged release at {field_dir} -- --exposures-only adds "
              f"frames to an EXISTING release; stage the field first, or pass "
              f"--exposures-from-disk to release the detector frames on their "
              f"own (they do not need a mosaic).", file=sys.stderr)
        return None, 0

    problems = []
    if from_disk:
        field_dir.mkdir(parents=True, exist_ok=True)
        exposures = _exposures_from_disk(field, version, field_dir)
        manifest = (json.loads((field_dir / "MANIFEST.json").read_text())
                    if have_manifest else {
            "field": field, "version": version,
            "group": FIELDS.get(field, {}).get("group"),
            "release_path": "/" + str(field_dir.relative_to(GLOBUS_COLLECTION_ROOT)),
            # A release that has never held a mosaic has no prior staging time to
            # preserve, so stamping `built` here is correct -- unlike the
            # add-to-existing path, where moving it would re-publish quarantined
            # mosaics (see exposure_bundle.add_to_release).
            "built": datetime.datetime.now().astimezone().isoformat(),
            "mode": "symlink", "continuity_gate": "not_applicable(exposures-only)",
            "globus_collection_id": GLOBUS_COLLECTION_ID,
            "globus_https_base": GLOBUS_HTTPS_BASE, "files": []})
        # No parent mosaic to inherit withholding from. Say so rather than let
        # the absence of `parent_dest` read as "checked and fine".
        print("  enumerated from the pipeline directories: these frames are not "
              "tied to a staged mosaic, so none of them is withheld by a "
              "mosaic's astrometry verdict.")
    else:
        exposures, manifest = exposure_bundle.add_to_release(
            field_dir, lambda it: assign_dest(it, field),
            GLOBUS_COLLECTION_ROOT, GLOBUS_HTTPS_BASE,
            search_root=FIELDS[field]["data_dir"], problems=problems)
    if problems:
        print(f"\nEXPOSURE PROVENANCE: could not establish the detector-frame "
              f"input list for {len(problems)} staged mosaic(s); their frames "
              f"are NOT offered:")
        for problem in problems:
            print(f"    - {problem}")
    if not exposures:
        print(f"\nNo detector-frame exposures could be resolved for '{field}'.",
              file=sys.stderr)
        return field_dir, 0

    # PR #1091 review, Blocking 1 (the exposures-then-catalog ordering): when
    # this release ALREADY carries a joint catalog, the exposures about to be
    # added must carry a matching roll-corrected image WCS -- the same gate
    # `stage_joint_catalog` runs for the catalog-then-exposures ordering.
    # Raises BEFORE anything below is linked or pruned.
    catalog_joint_present = any(f.get("kind") in JOINT_CATALOG_KINDS
                                for f in manifest.get("files", []))
    if catalog_joint_present:
        current_rows = roll_table_versions().get(current_roll_table_sha(), {})
        check_frames_roll_corrected(field, [it["src"] for it in exposures],
                                   current_rows)

    prior_frames = {f["dest"]: f for f in manifest.get("files", [])
                    if f.get("category") == exposure_bundle.EXPOSURE_CATEGORY}
    plan = []
    for it in exposures:
        src = Path(it["src"]).resolve()
        dest = field_dir / it["dest"]
        src_stat = src.stat()
        plan.append((it, src, dest, src_stat,
                     copy and _is_frozen_copy_of(dest, src_stat)))
    if copy:
        # Before anything is pruned or copied: running out part-way would
        # leave a release with some frames frozen and some missing.
        exposure_bundle.check_copy_space(
            field_dir, sum(st.st_size for _, _, _, st, kept in plan if not kept))

    print_manifest(exposures)
    orphans, unexpected = prune_exposure_orphans(
        field_dir, [it["dest"] for it in exposures],
        staged_copies=[d for d, f in prior_frames.items()
                       if f.get("link_mode") == "copy"])
    if orphans:
        print(f"  removed {orphans} stale exposure file(s) this release no "
              f"longer claims")
    for rel in unexpected:
        print(f"  WARNING: {rel} under exposures/ is a real file, not a link -- "
              f"left in place")
    for it, src, dest, src_stat, kept in plan:
        dest.parent.mkdir(parents=True, exist_ok=True)
        if copy:
            # A kept copy reuses the digest the previous staging recorded
            # only when that entry also records this size, as `stage()` does.
            prior_entry = prior_frames.get(it["dest"]) or {}
            prior_sha = (prior_entry.get("sha256")
                         if prior_entry.get("size_bytes") == src_stat.st_size
                         else None)
            it["sha256"] = (prior_sha or sha256sum(dest)) if kept \
                else exposure_bundle.copy_frame(src, dest)
            it["link_mode"] = "copy"
        else:
            it["link_mode"] = exposure_bundle.link_frame(src, dest)
        it["source_identity"] = exposure_bundle.source_identity(it["src"])
    exposure_bundle.report_symlink_fallbacks(exposures)

    # Frozen copies are frozen deliverables, so they go into CHECKSUMS.sha256
    # -- replacing any lines an earlier staging wrote for exposures, and
    # leaving every other line exactly as it was.
    checksums = field_dir / "CHECKSUMS.sha256"
    old_lines = [ln for ln in (checksums.read_text().splitlines()
                               if checksums.is_file() else []) if ln.strip()]
    stale = set(prior_frames) | {it["dest"] for it in exposures}
    new_lines = ([ln for ln in old_lines if ln.split("  ", 1)[-1] not in stale]
                 + [f"{it['sha256']}  {it['dest']}" for it in exposures
                    if it.get("link_mode") == "copy"])
    if new_lines != old_lines:
        checksums.write_text("\n".join(new_lines) + "\n")

    # A frames-only release must still carry the table those frames are on --
    # that is the whole point of preserving it, and linked frames are products
    # whose own bytes are not frozen.
    table = astrometry_provenance.stage_item(field, FIELDS[field],
                                             manifest.get("version", version))
    if table is not None:
        dest = field_dir / table["dest"]
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(table["src"], dest)
        table["size_bytes"] = os.path.getsize(table["src"])
        table["sha256"] = sha256sum(table["src"])
        rel = dest.relative_to(GLOBUS_COLLECTION_ROOT)
        table["globus_path"] = "/" + str(rel)
        table["url"] = GLOBUS_HTTPS_BASE + table["globus_path"]
        # ...and it goes into CHECKSUMS.sha256, which this path otherwise does
        # not touch. The no-touch promise exists so the FROZEN MOSAIC hashes are
        # never disturbed; appending a line for a newly added frozen deliverable
        # completes that record rather than disturbing it. Omitting it would
        # leave the README and the page claiming a checksum that is only in
        # MANIFEST.json -- a checksum file that does not list something the
        # release ships frozen is simply wrong.
        checksums = field_dir / "CHECKSUMS.sha256"
        existing = [ln for ln in (checksums.read_text().splitlines()
                                  if checksums.is_file() else [])
                    if ln.strip() and not ln.endswith(f"  {table['dest']}")]
        checksums.write_text("\n".join(existing
                                       + [f"{table['sha256']}  {table['dest']}"]) + "\n")
        print(f"  + offsets table {Path(table['src']).name} "
              f"({table['size_bytes']} bytes, frozen copy, checksummed)")
    kept = [f for f in manifest.get("files", [])
            if f.get("category") not in (exposure_bundle.EXPOSURE_CATEGORY,
                                         astrometry_provenance.ASTROMETRY_CATEGORY)]
    manifest["files"] = kept + exposures + ([table] if table else [])
    manifest["exposure_mode"] = exposure_bundle.link_mode_summary(exposures)
    # `built` is NOT touched -- release_freshness reads it as the staging time
    # and would re-publish this field's quarantined mosaics if it moved.  The
    # separate key records when the frames were added without claiming the
    # release itself was rebuilt.
    manifest["exposures_added"] = datetime.datetime.now().astimezone().isoformat()
    (field_dir / "MANIFEST.json").write_text(json.dumps(manifest, indent=2))
    write_readme(field_dir, field, manifest.get("version", version),
                 manifest["files"], manifest.get("mode", "copy"),
                 built_at=manifest.get("built"))
    subprocess.run(["chmod", "-R", "a+rX", str(field_dir)], check=True)
    return field_dir, len(exposures)


# ---------------------------------------------------------------------------
# gc-treasury joint NIRCam catalog (jwst_gc_pipeline.cmz.treasury_joint_catalog)
# ---------------------------------------------------------------------------
# Manifest `kind`s this block writes under category "catalog".  Named here so
# `stage_joint_catalog` can find and replace its OWN previous items by kind
# rather than by filename -- the output stem is fixed
# (`gctreasury10678_joint_nircam`), but matching on kind keeps a re-stage
# correct even if that ever changes.
JOINT_CATALOG_KINDS = ("catalog_joint", "catalog_joint_provenance",
                       "catalog_tile")

# The per-tile table each joint-catalog tile ships as, beside the joint table.
# m8 is the tile's full cross-band merge (m7) with every band force-filled at
# every source.  It is unfiltered: a build with tile_kind "m7_oksep" (the
# default) reads the quality-cut m7 table instead (o040: 62,933 of m8's 196,672
# rows).  It sits in the same roll-corrected snapshot directory as the tile the
# joint build read, so the two products carry the same correction.
TILE_CATALOG_ITERATION = "resbgsub_m8"

# A build with tile_kind "m8_dedup" (#1283) reads every row of the
# de-duplicated m8 table, with the default CMD selection as its `cmd_default`
# column.  The table shipped beside the joint catalogue is then that same file,
# so the per-tile product is the joint build's own input.
TILE_CATALOG_ITERATION_M8_DEDUP = "resbgsub_m8_dedup"


def tile_catalog_iteration(prov):
    """The per-tile table iteration a build's ``prov.json`` shipped from.

    ``tile_kind`` is recorded by ``treasury_joint_catalog``; a build without
    it predates the option and read the m7 quality-cut tiles.
    """
    if (prov or {}).get("tile_kind") == "m8_dedup":
        return TILE_CATALOG_ITERATION_M8_DEDUP
    return TILE_CATALOG_ITERATION


class JointCatalogGateError(RuntimeError):
    """A joint-catalog build directory failed its release gate, or there is
    no build to stage.  Raised BEFORE anything is written."""


# ---------------------------------------------------------------------------
# Roll-table provenance (PR #1091 review, Blocking 1 + 2)
# ---------------------------------------------------------------------------
# The 68 real gc-treasury input tiles were each corrected against WHICHEVER
# version of `roll_corrections.csv` was current when `catalog_roll_correction`
# ran on them -- six different versions across the 68 tiles, recorded per tile
# as `ROLLCTAB` (`'sha1:<12hex>'` of that version's file CONTENT) and
# `ROLLCVER`.  The coordinator verified that every tile's own (program,
# observation) row reads the SAME VALUE in its table version as in the
# CURRENT table, so the gate below checks that per-observation VALUE
# equality -- not a single shared sha, which the six versions do not share.
ROLL_TABLE_REL = os.path.join("jwst_gc_pipeline", "reduction", "roll_corrections.csv")


def _roll_table_repo_root():
    """The repo root containing THIS file (`scripts/release/stage_release.py`),
    which is also where `jwst_gc_pipeline/reduction/roll_corrections.csv`
    lives -- two directories up."""
    here = os.path.dirname(os.path.abspath(__file__))     # scripts/release
    return os.path.dirname(os.path.dirname(here))          # repo root


def roll_table_versions():
    """``{sha1(content)[:12]: {(program, observation): delta_roll_arcsec}}``
    for every version of ``roll_corrections.csv`` that ever existed in this
    repo's git history at that path, PLUS the current working-tree file (which
    may hold an uncommitted edit the log would not show).

    Parsed with the existing reader
    (``jwst_gc_pipeline.astrometry.catalog_roll_correction.read_roll_table``),
    applied to each historical git blob via a temp file since that reader
    takes a path, not text.  Only rows with ``visit == '*'`` are kept: every
    10678 row in the table is observation-wide (``*``); a multi-visit
    observation (1182 o004, 2221 o002) has no single per-observation value and
    is intentionally left out of the returned mapping -- this module only
    ever asks it about 10678 observations, which are all ``visit == '*'``.
    """
    from jwst_gc_pipeline.astrometry.catalog_roll_correction import (
        read_roll_table, table_sha)
    from jwst_gc_pipeline.reduction.roll_correction import TABLE as CURRENT_TABLE

    def _rows_to_map(rows):
        return {(r["program"], r["observation"]): r["roll_arcsec"]
                for r in rows if r["visit"] == "*"}

    root = _roll_table_repo_root()
    out = {}
    try:
        log = subprocess.run(
            ["git", "-C", root, "log", "--format=%H", "--", ROLL_TABLE_REL],
            capture_output=True, text=True, check=True).stdout
    except (subprocess.CalledProcessError, FileNotFoundError) as exc:
        # No git checkout (or no git binary): the tile ROLLCTAB shas cannot
        # be resolved, so refuse like every other gate failure (exit 2).
        raise JointCatalogGateError(
            f"cannot read the git history of {ROLL_TABLE_REL} under {root} "
            f"to resolve tile roll-table versions: {exc}") from exc
    for commit in log.split():
        # RAW BYTES, not `text=True`: `table_sha`/`ROLLCTAB` hash the file's
        # exact on-disk bytes, and decoding+re-encoding through `text=True`
        # can normalize line endings and change the sha1 -- it did, for the
        # real PR #1004 commit (90709b3...'s sha1 came out 931962344935
        # instead of the real 1721e98c8599 this way).
        try:
            content = subprocess.run(
                ["git", "-C", root, "show", f"{commit}:{ROLL_TABLE_REL}"],
                capture_output=True, check=True).stdout
        except subprocess.CalledProcessError as exc:
            raise JointCatalogGateError(
                f"cannot read {ROLL_TABLE_REL} at {commit}: {exc}") from exc
        sha = hashlib.sha1(content).hexdigest()[:12]
        if sha in out:
            continue
        fd, tmp_path = tempfile.mkstemp(suffix=".csv")
        try:
            with os.fdopen(fd, "wb") as fh:
                fh.write(content)
            out[sha] = _rows_to_map(read_roll_table(tmp_path))
        finally:
            os.unlink(tmp_path)

    current_sha = table_sha(CURRENT_TABLE)
    if current_sha not in out:
        out[current_sha] = _rows_to_map(read_roll_table(CURRENT_TABLE))
    return out


def current_roll_table_sha():
    """``sha1(content)[:12]`` of the roll table currently on disk (the
    working-tree file, which may be ahead of the git log) -- the version
    every tile's ``ROLLCTAB`` and every frame's ``ROLLARC`` are compared
    against."""
    from jwst_gc_pipeline.astrometry.catalog_roll_correction import table_sha
    from jwst_gc_pipeline.reduction.roll_correction import TABLE as CURRENT_TABLE
    return table_sha(CURRENT_TABLE)


def _field_program(field):
    """Program number for ``field`` (e.g. ``'10678'``), derived from its
    ``proposal_prefix`` in ``FIELDS`` (``'jw10678'`` -> ``'10678'``) -- never
    hardcoded a second time alongside it."""
    prefix = FIELDS.get(field, {}).get("proposal_prefix")
    if not prefix or not str(prefix).startswith("jw"):
        raise JointCatalogGateError(
            f"'{field}' has no 'proposal_prefix' in FIELDS -- cannot derive "
            f"its program number for the roll-table gate.")
    return str(int(str(prefix)[2:]))


def _read_header_rollctab(path):
    """``ROLLCTAB`` from a tile's PRIMARY or table HDU header, or ``None``.

    Fallback for a joint-catalog build whose ``prov.json`` predates recording
    ``rollctab`` per tile (PR #1091): the 2026-10-04 build that is on hold
    today was already written before this landed, and should not need a
    rebuild to pass this gate.
    """
    from astropy.io import fits
    try:
        with fits.open(path, memmap=True) as hdul:
            for hdu in hdul:
                if "ROLLCTAB" in hdu.header:
                    return str(hdu.header["ROLLCTAB"])
    except (OSError, IndexError):
        return None
    return None


def check_frames_roll_corrected(field, frame_paths, current_rows):
    """Refuse (``JointCatalogGateError``) unless every one of ``frame_paths``
    carries an image-WCS roll (``image_roll_wcs.py``'s ``ROLLARC`` SCI-header
    card) matching ``current_rows``' value for its own (program, observation).

    ``current_rows``: ``{(program, observation): delta_roll_arcsec}`` for the
    roll table a staged joint catalog was corrected against -- see
    ``roll_table_versions`` / ``current_roll_table_sha``.

    PR #1091 review, Blocking 1: nothing previously checked that a roll-
    corrected JOINT CATALOG is staged beside exposures whose own image WCS
    carries the matching roll -- as of 2026-10-04 NONE of the 10678 ``_crf``
    frames carry ``ROLLARC`` at all.  Collects every failure rather than
    stopping at the first (thousands of frames may need checking; the
    operator needs the whole list), and prints progress every 500 frames.
    """
    from astropy.io import fits
    from jwst_gc_pipeline.reduction.image_roll_wcs import _prog_obs_from_name

    failures = []
    n = len(frame_paths)
    for i, path in enumerate(frame_paths, 1):
        if i % 500 == 0:
            print(f"  roll-WCS exposure check ({field}): {i}/{n} frames...")
        try:
            header = fits.getheader(path, "SCI")
        except KeyError:
            try:
                header = fits.getheader(path, 1)
            except (OSError, IndexError) as err:
                failures.append(f"{path}: cannot read any header ({err})")
                continue
        except (OSError, IndexError) as err:
            failures.append(f"{path}: cannot read SCI header ({err})")
            continue

        rollarc = header.get("ROLLARC")
        if rollarc is None:
            failures.append(f"{path}: no ROLLARC -- image WCS not roll-corrected")
            continue

        po = _prog_obs_from_name(os.path.basename(path))
        if po is None:
            rollvis = header.get("ROLLVIS")
            parts = str(rollvis).split("-") if rollvis else []
            po = ((parts[0], parts[1], parts[2] if len(parts) > 2 else None)
                 if len(parts) >= 2 else None)
        if po is None:
            failures.append(
                f"{path}: cannot resolve (program, observation) from the "
                f"filename or ROLLVIS={header.get('ROLLVIS')!r}")
            continue

        program, observation = str(int(po[0])), po[1]
        expected = current_rows.get((program, observation))
        if expected is None:
            failures.append(
                f"{path}: no current-table row for (program={program}, "
                f"observation={observation})")
            continue
        if abs(float(rollarc) - float(expected)) > 1e-6:
            failures.append(
                f"{path}: ROLLARC={rollarc!r}\" disagrees with the current "
                f"table's {expected!r}\" for (program={program}, "
                f"observation={observation})")

    if failures:
        raise JointCatalogGateError(
            f"{field}: {len(failures)} of {n} exposure(s) do not carry an "
            f"image WCS roll matching the current roll_corrections.csv "
            f"(PR #1091 review, Blocking 1) -- staging a roll-corrected joint "
            f"catalog beside them would ship it next to uncorrected frames. "
            f"First 10:\n  " + "\n  ".join(failures[:10]))


def discover_joint_catalog(field, build_dir=None):
    """The joint-catalog BUILD DIRECTORY to stage.

    ``build_dir``, if given, is used as-is (an explicit override).  Otherwise
    this picks the newest subdirectory of the field's ``joint_catalog_root``
    that contains a ``*_joint_nircam.prov.json`` -- newest by THAT FILE's
    mtime, since a build directory's own mtime does not change once its three
    outputs are written, while a later build writes a new ``--version-tag``
    directory alongside it.

    Raises ``JointCatalogGateError`` when the field has no
    ``joint_catalog_root`` configured, or none of its subdirectories carries a
    provenance sidecar.
    """
    if build_dir is not None:
        chosen = Path(build_dir)
        print(f"joint catalog: staging the given build dir {chosen}")
        return chosen
    cfg = FIELDS.get(field) or {}
    root = cfg.get("joint_catalog_root")
    if root is None:
        raise JointCatalogGateError(
            f"'{field}' has no 'joint_catalog_root' configured in FIELDS -- "
            f"the joint catalog is only wired up for gc-treasury.")
    root = Path(root)
    candidates = []
    if root.is_dir():
        for sub in sorted(root.iterdir()):
            if not sub.is_dir():
                continue
            provs = sorted(sub.glob("*_joint_nircam.prov.json"))
            if provs:
                candidates.append((provs[0].stat().st_mtime, sub))
    if not candidates:
        raise JointCatalogGateError(
            f"no joint-catalog build found under {root} (looked for a "
            f"subdirectory holding a '*_joint_nircam.prov.json'). Build one "
            f"with `python -m jwst_gc_pipeline.cmz.treasury_joint_catalog` "
            f"first.")
    candidates.sort(key=lambda kv: kv[0])
    chosen = candidates[-1][1]
    print(f"joint catalog: chose newest build {chosen} "
          f"(of {len(candidates)} candidate build(s) under {root})")
    return chosen


def _gate_override_reason(gate_override):
    """The written override reason out of a ``gate_override`` value, or
    ``None``.

    ``treasury_joint_catalog.build_joint_catalog`` writes
    ``{'allow_overlap_fail_reason': <reason>}`` (or ``None`` when there is no
    override); this also accepts a bare string, in case that provenance shape
    is ever simplified -- either way, an EMPTY reason is the same as no
    override.
    """
    if isinstance(gate_override, dict):
        return (gate_override.get("allow_overlap_fail_reason")
                or gate_override.get("reason")) or None
    if isinstance(gate_override, str):
        return gate_override or None
    return None


#: ``tiles[obsid]['roll_source']`` values written by
#: ``treasury_joint_catalog``: how the tile carries the field roll.
ROLL_SOURCE_CATALOG = "catalog"
ROLL_SOURCE_FRAME = "frame"
#: Largest difference between a frame-header roll angle and the table value
#: (the tolerance ``check_frames_roll_corrected`` applies to ``ROLLARC``).
FRAME_ROLL_TOL_ARCSEC = 1e-6


def _tile_roll_source(prov_path, obsid, tile):
    """How the build says tile ``obsid`` carries the roll.

    A provenance written before ``roll_source`` was recorded only ever
    verified the catalog-level stamp (``ROLLCCAT``), so a missing key means
    ``catalog``."""
    source = tile.get("roll_source", ROLL_SOURCE_CATALOG)
    if source not in (ROLL_SOURCE_CATALOG, ROLL_SOURCE_FRAME):
        raise JointCatalogGateError(
            f"{prov_path}: tile {obsid} has roll_source={source!r} -- "
            f"expected {ROLL_SOURCE_CATALOG!r} or {ROLL_SOURCE_FRAME!r}. "
            f"REFUSING to stage.")
    return source


def _check_frame_rolled_tile(prov_path, obsid, tile, program, current_rows):
    """The gate for a tile that was fit on roll-corrected exposure frames
    (``roll_source == 'frame'``; see
    ``jwst_gc_pipeline.cmz.frame_roll_lineage``).

    The build's ``frame_roll`` record must belong to this tile, count the
    catalogs and frames it was verified from, and carry the CURRENT table's
    roll angle.  The tile must not also carry ``ROLLCTAB``, which marks a
    catalog-level rotation on top.  Returns the record.
    """
    record = tile.get("frame_roll")
    if not isinstance(record, dict):
        raise JointCatalogGateError(
            f"{prov_path}: tile {obsid} has roll_source='frame' but no "
            f"'frame_roll' record.")
    rollctab = tile.get("rollctab")
    tile_path = tile.get("path")
    if not rollctab and tile_path and os.path.isfile(tile_path):
        rollctab = _read_header_rollctab(tile_path)
    if rollctab:
        raise JointCatalogGateError(
            f"{prov_path}: tile {obsid} was fit on rolled frames and also "
            f"carries ROLLCTAB={rollctab!r} (catalog-level correction) -- "
            f"the roll is applied twice.")
    if (str(record.get("program")) != program
            or str(record.get("observation")) != str(obsid).lstrip("o")):
        raise JointCatalogGateError(
            f"{prov_path}: tile {obsid} 'frame_roll' record is for (program="
            f"{record.get('program')}, observation={record.get('observation')}).")
    for key in ("n_catalogs", "n_frames"):
        if not isinstance(record.get(key), int) or record[key] <= 0:
            raise JointCatalogGateError(
                f"{prov_path}: tile {obsid} 'frame_roll' record has "
                f"{key}={record.get(key)!r} -- nothing was verified.")
    current_value = current_rows.get((program, obsid))
    if current_value is None:
        raise JointCatalogGateError(
            f"{prov_path}: tile {obsid} -- no delta_roll_arcsec row for "
            f"(program={program}, observation={obsid}) in the CURRENT roll "
            f"table version.")
    arcsec = record.get("roll_arcsec")
    if (not isinstance(arcsec, (int, float))
            or not abs(arcsec - current_value) <= FRAME_ROLL_TOL_ARCSEC):
        raise JointCatalogGateError(
            f"{prov_path}: tile {obsid} was fit on frames rolled by "
            f"{arcsec!r} arcsec, which disagrees with the CURRENT table's "
            f"value for (program={program}, observation={obsid}) "
            f"(delta_roll_arcsec={current_value}) -- REFUSING to stage.")
    return record


def check_joint_catalog(build_dir):
    """The release GATE for a joint-catalog build directory.

    Reads ``<build_dir>/*_joint_nircam.prov.json`` and raises
    ``JointCatalogGateError`` -- before anything is staged -- unless ALL of:

    * the ``.fits``, ``.parquet`` and ``.prov.json`` are all present;
    * the pre-merge overlap gate recorded no failing tile pair
      (``overlap_gate.n_failed == 0``), UNLESS the build's own
      ``gate_override`` carries a written reason -- then the build is
      ALLOWED, but the override is printed LOUDLY and carried into the
      returned summary, never silently passed through;
    * ``roll_corrected`` is ``True`` at the top level AND for every tile in
      ``tiles`` (a raw or MIXED build never ships);
    * ``n_rows_total`` is a positive count;
    * every tile with ``roll_source == 'frame'`` (fit on exposure frames whose
      image WCS already carried the roll) passes
      ``_check_frame_rolled_tile``: its recorded angle equals the CURRENT
      table's value for its own (10678, observation) to within 1e-6 arcsec,
      and it carries no catalog-level ``ROLLCTAB``;
    * every other tile (``roll_source == 'catalog'``, or a provenance with no
      ``roll_source``) has a ``ROLLCTAB`` (the ``roll_corrections.csv``
      version sha it was corrected with -- read from
      ``tiles[obsid]['rollctab']``, falling back to the tile's own FITS header
      for a build written before PR #1091) that resolves to a KNOWN table
      version (``roll_table_versions()``), and that version's
      ``delta_roll_arcsec`` for the tile's own (10678, observation) agrees
      with the CURRENT table's value for the same row to <1e-9" -- PR #1091
      review, Blocking 2.  The 68 tiles of the 2026-10-04 build were corrected
      with six different table versions; this checks the VALUE each tile was
      actually corrected with, never a single shared sha.

    Returns a summary dict for MANIFEST.json / the README on success.
    """
    build_dir = Path(build_dir)
    provs = sorted(build_dir.glob("*_joint_nircam.prov.json"))
    if len(provs) != 1:
        raise JointCatalogGateError(
            f"expected exactly one '*_joint_nircam.prov.json' under "
            f"{build_dir}, found {len(provs)}.")
    prov_path = provs[0]
    stem = prov_path.name[:-len(".prov.json")]
    fits_path = build_dir / f"{stem}.fits"
    parquet_path = build_dir / f"{stem}.parquet"
    missing = [p for p in (fits_path, parquet_path, prov_path) if not p.is_file()]
    if missing:
        raise JointCatalogGateError(
            f"joint-catalog build at {build_dir} is incomplete -- missing "
            + ", ".join(str(p) for p in missing))

    try:
        prov = json.loads(prov_path.read_text())
    except (OSError, ValueError) as err:
        raise JointCatalogGateError(f"cannot read {prov_path}: {err}") from err

    gate_override = prov.get("gate_override")
    override_reason = _gate_override_reason(gate_override)

    overlap = prov.get("overlap_gate") or {}
    n_failed = overlap.get("n_failed")
    if n_failed is None:
        raise JointCatalogGateError(
            f"{prov_path} carries no 'overlap_gate.n_failed' -- cannot "
            f"confirm the pre-merge astrometric gate ran.")
    if n_failed != 0:
        if not override_reason:
            raise JointCatalogGateError(
                f"{prov_path}: the overlap gate recorded {n_failed} failing "
                f"tile pair(s) with no 'gate_override' reason -- REFUSING to "
                f"stage. Fix the tiles, or re-run "
                f"treasury_joint_catalog --allow-overlap-fail-reason (a "
                f"written justification, stored in the provenance); never "
                f"override at staging time.")
        print(f"  *** JOINT CATALOG OVERLAP GATE OVERRIDDEN ***  "
              f"{n_failed} failing pair(s) out of {overlap.get('n_overlapping')} "
              f"overlapping; override reason: {override_reason!r} "
              f"(build {build_dir})")

    if prov.get("roll_corrected") is not True:
        raise JointCatalogGateError(
            f"{prov_path}: roll_corrected={prov.get('roll_corrected')!r} -- "
            f"REFUSING a build that is not roll-corrected (PR #1006).")
    tiles = prov.get("tiles") or {}
    uncorrected = sorted(o for o, t in tiles.items()
                        if t.get("roll_corrected") is not True)
    if uncorrected:
        raise JointCatalogGateError(
            f"{prov_path}: {len(uncorrected)} tile(s) are NOT roll-corrected "
            f"({uncorrected[:10]}{'...' if len(uncorrected) > 10 else ''}) "
            f"while the build's top-level roll_corrected=True -- a MIXED "
            f"build. REFUSING to stage.")

    n_rows_total = prov.get("n_rows_total")
    if not isinstance(n_rows_total, (int, float)) or n_rows_total <= 0:
        raise JointCatalogGateError(
            f"{prov_path}: n_rows_total={n_rows_total!r} -- REFUSING an "
            f"empty or malformed build.")

    # PR #1091 review, Blocking 2: per-tile roll-table provenance.  Six
    # different `roll_corrections.csv` versions corrected the 68 real input
    # tiles; checked here is that each tile's OWN table version agrees with
    # the CURRENT table's value for that tile's (program, observation) --
    # never a single shared sha, which the six versions do not share.
    program = _field_program("gc-treasury")
    table_versions = roll_table_versions()
    current_sha = current_roll_table_sha()
    current_rows = table_versions.get(current_sha)
    if current_rows is None:
        raise JointCatalogGateError(
            f"the CURRENT roll_corrections.csv (sha1:{current_sha}) could not "
            f"be resolved among this repo's known roll-table versions -- "
            f"cannot verify any tile's roll correction.")
    roll_tables, roll_sources = {}, {}
    for obsid, t in sorted(tiles.items()):
        source = _tile_roll_source(prov_path, obsid, t)
        roll_sources[source] = roll_sources.get(source, 0) + 1
        if source == ROLL_SOURCE_FRAME:
            record = _check_frame_rolled_tile(prov_path, obsid, t, program,
                                              current_rows)
            for entry in record.get("rolltab") or []:
                sha = _rollctab_sha(entry)
                if sha:
                    key = f"sha1:{sha}"
                    roll_tables[key] = roll_tables.get(key, 0) + 1
            continue
        rollctab = t.get("rollctab")
        if not rollctab:
            tile_path = t.get("path")
            if tile_path and os.path.isfile(tile_path):
                rollctab = _read_header_rollctab(tile_path)
        if not rollctab:
            raise JointCatalogGateError(
                f"{prov_path}: tile {obsid} carries no ROLLCTAB (neither in "
                f"the provenance nor its on-disk FITS header) -- cannot "
                f"verify which roll_corrections.csv version corrected it "
                f"(PR #1091 review, Blocking 2).")
        # The real 68 tiles were stamped by an older `catalog_roll_correction`
        # whose ROLLCTAB value reads 'roll_corrections.csv sha1:<12hex>' (free
        # text, then the sha) rather than the current writer's bare
        # 'sha1:<12hex>' -- `search`, not `match`, so either form resolves.
        m = re.search(r"sha1:([0-9a-f]{12})\b", str(rollctab))
        if not m:
            raise JointCatalogGateError(
                f"{prov_path}: tile {obsid} ROLLCTAB={rollctab!r} carries no "
                f"'sha1:<12hex>' token.")
        sha = m.group(1)
        tile_rows = table_versions.get(sha)
        if tile_rows is None:
            raise JointCatalogGateError(
                f"{prov_path}: tile {obsid}'s roll table sha1:{sha} "
                f"(ROLLCTAB) does not match any version of "
                f"roll_corrections.csv known to this repo's git history -- "
                f"cannot verify its correction.")
        key = (program, obsid)
        tile_value = tile_rows.get(key)
        current_value = current_rows.get(key)
        if tile_value is None or current_value is None:
            raise JointCatalogGateError(
                f"{prov_path}: tile {obsid} -- no delta_roll_arcsec row for "
                f"(program={program}, observation={obsid}) in "
                f"{'its own (sha1:' + sha + ')' if tile_value is None else 'the CURRENT'} "
                f"roll table version.")
        if abs(tile_value - current_value) > 1e-9:
            raise JointCatalogGateError(
                f"{prov_path}: tile {obsid} was corrected with roll table "
                f"sha1:{sha} (delta_roll_arcsec={tile_value}\"), which "
                f"disagrees with the CURRENT table's value for "
                f"(program={program}, observation={obsid}) "
                f"(delta_roll_arcsec={current_value}\") -- REFUSING to "
                f"stage (PR #1091 review, Blocking 2).")
        roll_tables[f"sha1:{sha}"] = roll_tables.get(f"sha1:{sha}", 0) + 1

    return {
        "n_rows_total": n_rows_total,
        "n_tiles": prov.get("n_tiles"),
        "n_clusters": prov.get("n_clusters"),
        "overlap_n_overlapping": overlap.get("n_overlapping"),
        "overlap_n_failed": n_failed,
        "overlap_tol_mas": overlap.get("tol_mas"),
        "gate_override": gate_override,
        "pipeline_tag": prov.get("pipeline_tag"),
        "build_dir": str(build_dir),
        "roll_corrected": prov.get("roll_corrected"),
        # Not asked for by the manifest spec on its own, but cheap to carry
        # and what the README's joint-catalog section needs to describe the
        # dedup that produced this table.
        "dedup_radius_arcsec": prov.get("dedup_radius_arcsec"),
        "tile_kind": prov.get("tile_kind"),
        # the joint catalog's halo_ring_<band> flag: rule, FWHM, counts and
        # validation numbers, for the README (None for a build without it)
        "halo_ring": prov.get("halo_ring"),
        # likewise the one_frame_ghost_<band> flag (None when the build was made
        # without --one-frame-ghosts)
        "one_frame_ghost": prov.get("one_frame_ghost"),
        "roll_tables": roll_tables,
        "roll_sources": roll_sources,
        "roll_value_check": "per-observation values match current table",
    }


def _rollctab_sha(rollctab):
    m = re.search(r"sha1:([0-9a-f]{12})\b", str(rollctab or ""))
    return m.group(1) if m else None


def _sha1sum(path, chunk=1 << 20):
    digest = hashlib.sha1()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(chunk), b""):
            digest.update(block)
    return digest.hexdigest()


def _frame_tile_table_problem(obsid, tile, tile_path, src):
    """Why the m8 table ``src`` cannot ship beside a tile that was fit on
    rolled frames, or ``None``.

    When the joint build read ``src`` itself, its sha1 must be the one the
    build recorded.  A different file is checked on its own: it must be fit on
    frames rolled by the same angle."""
    if _read_header_rollctab(src):
        return ("m8 table carries ROLLCTAB (catalog-level correction) on top "
                "of rolled frames -- the roll is applied twice")
    if src.name == Path(tile_path).name:
        if _sha1sum(src) != tile.get("sha1"):
            return "m8 table changed since the joint build read it (sha1 differs)"
        return None
    from jwst_gc_pipeline.cmz.frame_roll_lineage import (
        InconsistentFrameRollError, tile_frame_roll_state)
    try:
        state = tile_frame_roll_state(str(src), obsid)
    except InconsistentFrameRollError as err:
        return f"m8 table: {err}"
    if not state.rolled:
        return (f"m8 table is not verified as fit on rolled frames: "
                f"{state.reason}")
    want = (tile.get("frame_roll") or {}).get("roll_arcsec")
    have = state.record["roll_arcsec"]
    if want is None or abs(have - want) > FRAME_ROLL_TOL_ARCSEC:
        return (f"m8 table was fit on frames rolled by {have} arcsec, the "
                f"joint build's tile by {want}")
    return None


def _read_header_keyword(path, key):
    """``key`` from the first HDU header of ``path`` that carries it, or ``None``."""
    from astropy.io import fits
    with fits.open(path, memmap=True) as hdul:
        for hdu in hdul:
            if key in hdu.header:
                return hdu.header[key]
    return None


def discover_tile_catalogs(build_dir):
    """The per-tile m8 tables behind a joint-catalog build, gated.

    For every tile in the build's ``prov.json`` ``tiles``, returns
    ``(observation, path)`` for
    ``<tile dir>/basic_merged_indivexp_photometry_tables_merged_resbgsub_m8_o<obs>.fits``
    (``..._resbgsub_m8_dedup_o<obs>.fits`` for a build with ``tile_kind``
    ``m8_dedup``),
    where ``<tile dir>`` is the directory the joint build read that tile from
    (a roll-corrected snapshot, or the live catalog directory for a build
    from rolled frames).  Raises ``JointCatalogGateError`` -- before anything
    is written -- if a tile has no m8 table there, or if the m8 table does not
    carry the same roll as the tile the joint build read (which
    ``check_joint_catalog`` has just verified against the current table): the
    same ``roll_corrections.csv`` version for a catalog-level correction, or,
    for a tile fit on rolled frames, ``_frame_tile_table_problem``.  A
    ``GCTAG`` differing from the build's recorded ``tile_pipeline_tag`` (a
    table from another run) is refused too.  A tile is never silently dropped.
    """
    build_dir = Path(build_dir)
    prov_path = sorted(build_dir.glob("*_joint_nircam.prov.json"))[0]
    prov = json.loads(prov_path.read_text())
    iteration = tile_catalog_iteration(prov)
    found, problems = [], []
    for obsid, t in sorted((prov.get("tiles") or {}).items()):
        tile_path = t.get("path")
        if not tile_path:
            problems.append(f"tile {obsid}: no 'path' in the provenance")
            continue
        obs = obsid if str(obsid).startswith("o") else f"o{obsid}"
        src = (Path(tile_path).parent
               / f"{CAT_BASE}_{iteration}_{obs}.fits")
        if not src.is_file():
            problems.append(f"tile {obsid}: no m8 table at {src}")
            continue
        if _tile_roll_source(prov_path, obsid, t) == ROLL_SOURCE_FRAME:
            problem = _frame_tile_table_problem(obsid, t, tile_path, src)
            if problem:
                problems.append(f"tile {obsid}: {problem}")
                continue
        else:
            want = _rollctab_sha(t.get("rollctab")
                                 or (_read_header_rollctab(tile_path)
                                     if os.path.isfile(tile_path) else None))
            have = _rollctab_sha(_read_header_rollctab(src))
            if have is None or have != want:
                problems.append(
                    f"tile {obsid}: m8 table ROLLCTAB sha1:{have} does not "
                    f"match the joint build's tile (sha1:{want})")
                continue
        want_tag = t.get("tile_pipeline_tag")
        have_tag = _read_header_keyword(src, "GCTAG")
        if want_tag and have_tag != want_tag:
            problems.append(
                f"tile {obsid}: m8 table GCTAG {have_tag!r} does not match the "
                f"joint build's tile_pipeline_tag {want_tag!r}")
            continue
        found.append((obs, src))
    if problems:
        raise JointCatalogGateError(
            f"{prov_path}: {len(problems)} per-tile m8 table(s) cannot ship "
            f"beside the joint catalog -- REFUSING to stage:\n  "
            + "\n  ".join(problems))
    return found


#: Merge stages whose products the joint-catalog path ships: the joint build
#: reads each tile's m7 cross-band merge (or the m8 de-duplicated table built
#: from it) and the per-tile m8 tables ship beside it.  Passed to the
#: checkpoint gate as `--shipped-stages`, so a FAILED record at an earlier
#: stage that a later shipped stage measured as passing does not refuse.
JOINT_CATALOG_SHIPPED_STAGES = ("m7", "m8")


def checkpoint_gate_command(field, observations=None, shipped_stages=None):
    """argv for ``check_astrometry_checkpoints.py --field F --scan ...``."""
    ckpt_gate = Path(__file__).with_name("check_astrometry_checkpoints.py")
    cmd = [sys.executable, str(ckpt_gate), "--field", field, "--scan"]
    if observations:
        cmd += ["--observations", ",".join(sorted(observations))]
    if shipped_stages:
        cmd += ["--shipped-stages", ",".join(shipped_stages)]
    return cmd


def run_checkpoint_gate(cmd):
    """Run the checkpoint gate and return its exit code (0 pass, 1 FAILED,
    2 unreadable record, 3 no current verdict).  Its report goes to the
    terminal, as on the full staging path."""
    return subprocess.run(cmd).returncode


def joint_catalog_checkpoint_gate(field, override=False):
    """The frozen-stage astrometry checkpoint gate, for the joint catalog.

    The full staging path has run ``check_astrometry_checkpoints.py`` since
    the frozen stages stopped raising inside the chain
    (``ASTROM_CHECKPOINT_ENFORCE=release``); ``--joint-catalog`` returned
    before reaching it, so a joint catalog could ship over tiles whose m7/m8
    checkpoint records say FAILED (issue #1236).  This runs the same gate,
    scoped to the field's release observations and the stages this path
    ships, and refuses on the same exit codes.

    ``override`` is the same two-factor override as the full path
    (``--allow-registration-fail`` AND ``ALLOW_REGISTRATION_FAIL=1``), checked
    by ``main``.  Returns the record that goes into the manifest's
    ``joint_catalog.checkpoint_gate``; raises ``JointCatalogGateError`` on a
    refusal, before anything is written.
    """
    observations = sorted(_release_observations(FIELDS.get(field) or {}))
    cmd = checkpoint_gate_command(field, observations,
                                  JOINT_CATALOG_SHIPPED_STAGES)
    rc = run_checkpoint_gate(cmd)
    record = {
        "gate": "check_astrometry_checkpoints.py",
        "rc": rc,
        "shipped_stages": list(JOINT_CATALOG_SHIPPED_STAGES),
        "observations": observations,
        "result": "passed" if rc == 0 else None,
    }
    if rc == 0:
        return record
    why = {
        1: "a frozen-stage astrometry checkpoint FAILED (see the report above)",
        2: "a checkpoint record could not be read",
        3: "no current astrometry checkpoint verdict for this field/observation "
           "set -- a field that never ran the checkpoint is unverified, not "
           "verified",
    }.get(rc, f"the astrometry checkpoint gate could not run (rc={rc})")
    if override:
        record["result"] = "overridden"
        print(f"\nWARNING: staging the joint catalog for '{field}' although "
              f"{why}: overridden with --allow-registration-fail AND "
              f"ALLOW_REGISTRATION_FAIL=1.  Recorded in MANIFEST.json "
              f"(joint_catalog.checkpoint_gate).", file=sys.stderr)
        return record
    raise JointCatalogGateError(
        f"{why}.  Stages checked: {','.join(JOINT_CATALOG_SHIPPED_STAGES)}; "
        f"{len(observations)} observation(s).  Fix the astrometry and re-run "
        f"the affected stages, or override with --allow-registration-fail AND "
        f"ALLOW_REGISTRATION_FAIL=1 (dangerous).")


def _place_frozen_copy(src, dest):
    """Hardlink ``src`` to ``dest`` (same filesystem), else copy it.

    A hardlink is a frozen copy for these tables: their writers replace a
    file by rename, which gives the source a new inode and leaves the
    released one untouched.  It costs no space on a nearly full volume
    (68 tiles x ~100 MB).
    """
    if dest.exists() or dest.is_symlink():
        dest.unlink()
    try:
        os.link(src, dest)
    except OSError:
        shutil.copy2(src, dest)


def stage_joint_catalog(field, version, release_root, build_dir=None,
                        allow_older=False, allow_checkpoint_fail=False):
    """Stage the gc-treasury JOINT NIRCam catalog into an existing (or new)
    release.

    COPIES (never symlinks -- these are frozen deliverables, unlike the
    detector-frame exposures) the ``.fits``/``.parquet``/``.prov.json`` triple
    into ``catalogs/``, checksums them, and records the result in
    ``MANIFEST.json``/``README.md``.  Modeled closely on
    ``stage_exposures_only``: ``built`` is never touched -- a separate
    ``joint_catalog_added`` timestamp records when this ran -- and every other
    manifest file and ``CHECKSUMS.sha256`` line is left alone.

    Runs the frozen-stage astrometry checkpoint gate
    (``joint_catalog_checkpoint_gate``, issue #1236) after the build's own
    gates; ``allow_checkpoint_fail`` is the two-factor override ``main``
    resolves from ``--allow-registration-fail`` + ``ALLOW_REGISTRATION_FAIL=1``.

    Raises ``JointCatalogGateError`` or ``FrozenReleaseError`` BEFORE writing
    anything on a gate failure.  Returns ``(field_dir, n_files)``.
    """
    assert_writable(version, release_root, allow_older, field)
    cfg = FIELDS.get(field) or {}
    if "joint_catalog_root" not in cfg:
        raise JointCatalogGateError(
            f"'{field}' has no 'joint_catalog_root' configured -- the joint "
            f"catalog is only wired up for gc-treasury.")

    chosen = discover_joint_catalog(field, build_dir=build_dir)
    summary = check_joint_catalog(chosen)   # raises before anything is written
    tile_catalogs = discover_tile_catalogs(chosen)   # likewise
    summary["checkpoint_gate"] = joint_catalog_checkpoint_gate(   # likewise
        field, override=allow_checkpoint_fail)

    field_dir = field_release_dir(field, version, release_root)
    manifest_path = field_dir / "MANIFEST.json"
    if manifest_path.is_file():
        manifest = json.loads(manifest_path.read_text())
    else:
        # Same shape `stage_exposures_only` uses for its from-disk new-
        # manifest case: a release that has never been staged has no prior
        # `built` to preserve, so stamping it now is correct.
        manifest = {
            "field": field, "version": version,
            "group": cfg.get("group"),
            "release_path": "/" + str(field_dir.relative_to(GLOBUS_COLLECTION_ROOT)),
            "built": datetime.datetime.now().astimezone().isoformat(),
            "mode": "symlink", "continuity_gate": "not_applicable(joint-catalog)",
            "globus_collection_id": GLOBUS_COLLECTION_ID,
            "globus_https_base": GLOBUS_HTTPS_BASE, "files": [],
        }

    # PR #1091 review, Blocking 1: a roll-corrected joint catalog must never be
    # staged beside exposures whose own image WCS carries a different (or no)
    # roll.  gc-treasury ships no mosaic, so there is no mosaic-side same-run
    # gate to have caught this instead.  Checked against whatever exposures
    # this release ALREADY carries -- raises BEFORE field_dir is created or
    # anything is written.
    existing_exposure_srcs = [f["src"] for f in manifest.get("files", [])
                              if f.get("category") == exposure_bundle.EXPOSURE_CATEGORY]
    if existing_exposure_srcs:
        current_rows = roll_table_versions().get(current_roll_table_sha(), {})
        check_frames_roll_corrected(field, existing_exposure_srcs, current_rows)

    field_dir.mkdir(parents=True, exist_ok=True)
    prov_path = sorted(chosen.glob("*_joint_nircam.prov.json"))[0]
    stem = prov_path.name[:-len(".prov.json")]
    fits_src = chosen / f"{stem}.fits"
    parquet_src = chosen / f"{stem}.parquet"

    new_items = []
    for src, kind in ((fits_src, "catalog_joint"),
                      (parquet_src, "catalog_joint"),
                      (prov_path, "catalog_joint_provenance")):
        dest_rel = assign_dest({"category": "catalog", "src": str(src)}, field)
        dest = field_dir / dest_rel
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dest)
        digest = sha256sum(dest)
        rel = dest.relative_to(GLOBUS_COLLECTION_ROOT)
        item = {
            "category": "catalog", "kind": kind, "filter": None,
            "iteration": None, "observation": None,
            "src": str(src), "dest": str(dest_rel),
            "size_bytes": dest.stat().st_size, "sha256": digest,
            "version": version,
            "globus_path": "/" + str(rel),
            "url": GLOBUS_HTTPS_BASE + "/" + str(rel),
        }
        if src is fits_src:
            item["joint_catalog"] = summary
        new_items.append(item)
    iteration = tile_catalog_iteration(summary)
    for obs, src in tile_catalogs:
        dest_rel = assign_dest({"category": "catalog", "src": str(src)}, field)
        dest = field_dir / dest_rel
        dest.parent.mkdir(parents=True, exist_ok=True)
        _place_frozen_copy(src, dest)
        rel = dest.relative_to(GLOBUS_COLLECTION_ROOT)
        new_items.append({
            "category": "catalog", "kind": "catalog_tile", "filter": None,
            "iteration": iteration, "observation": obs,
            "src": str(src), "dest": str(dest_rel),
            "size_bytes": dest.stat().st_size, "sha256": sha256sum(dest),
            "version": version,
            "globus_path": "/" + str(rel),
            "url": GLOBUS_HTTPS_BASE + "/" + str(rel),
        })
    new_dests = {it["dest"] for it in new_items}

    # Replace any PREVIOUS joint-catalog items.  The output stem is fixed, so
    # a re-stage ordinarily overwrites the same dest in place (handled by the
    # `copy2` above); this additionally removes a stale file whose dest is NOT
    # in the new set, which only differs if the naming ever changes.
    prior_joint = [f for f in manifest.get("files", [])
                  if f.get("kind") in JOINT_CATALOG_KINDS]
    for old in prior_joint:
        if old.get("dest") not in new_dests:
            old_path = field_dir / old["dest"]
            if old_path.is_file():
                old_path.unlink()
    kept = [f for f in manifest.get("files", [])
           if f.get("kind") not in JOINT_CATALOG_KINDS]
    manifest["files"] = kept + new_items
    # `built` is NOT touched, for the same reason `stage_exposures_only`
    # leaves it alone: `release_freshness` reads it as the staging time, and
    # moving it would re-publish anything this release has quarantined.
    manifest["joint_catalog_added"] = datetime.datetime.now().astimezone().isoformat()
    manifest["joint_catalog"] = summary
    manifest_path.write_text(json.dumps(manifest, indent=2))

    stale_dests = {f["dest"] for f in prior_joint} | new_dests
    checksums = field_dir / "CHECKSUMS.sha256"
    existing = [ln for ln in (checksums.read_text().splitlines()
                              if checksums.is_file() else [])
               if ln.strip() and not any(ln.endswith(f"  {d}") for d in stale_dests)]
    new_lines = [f"{it['sha256']}  {it['dest']}" for it in new_items]
    checksums.write_text("\n".join(existing + new_lines) + "\n")

    write_readme(field_dir, field, manifest.get("version", version),
                manifest["files"], manifest.get("mode", "symlink"),
                built_at=manifest.get("built"))
    subprocess.run(["chmod", "-R", "a+rX", str(field_dir)], check=True)
    return field_dir, len(new_items)



# ---- EXTERNAL-TOOL CATALOG PRODUCTS (--external-catalog PRODUCT=DIR) ----------
#
# Catalogs built by another tool on this program's data (peppar, jwst1pass,
# CrowdPhot, ...) ship as their own versioned products beside the pipeline's
# catalogs.  The candidate directory and every refusal are defined in
# `external_catalog`; this is the writer.  Same add-only shape as
# `stage_joint_catalog`: `built` is never touched, other files and CHECKSUMS
# lines are left alone, and nothing is written before every gate has passed.

ExternalCatalogGateError = external_catalog.ExternalCatalogGateError
EXTERNAL_CATALOG_KINDS = external_catalog.EXTERNAL_CATALOG_KINDS


def external_product_dir(field, version, release_root, product):
    """``<field release>/catalogs/<product>`` -- where a product is staged."""
    return field_release_dir(field, version, release_root) / "catalogs" / product


def _refuse_external_overwrite(field_dir, manifest, product):
    """Raise if ``product`` is already staged in this release in any form."""
    product_dir = field_dir / "catalogs" / product
    claimed = [f["dest"] for f in (manifest or {}).get("files", [])
               if f.get("product") == product
               or str(f.get("dest", "")).startswith(f"catalogs/{product}/")]
    recorded = product in ((manifest or {}).get("external_catalogs") or {})
    on_disk = product_dir.exists() or product_dir.is_symlink()
    if on_disk and not claimed and not recorded:
        # `stage_external_catalog` rolls back a failed manifest / checksum /
        # README write, so this is a run killed between the rename and those
        # writes.  Say so: "already staged" would point at the wrong cause.
        raise ExternalCatalogGateError(
            f"{product_dir} exists but {field_dir / 'MANIFEST.json'} does not "
            f"record '{product}' -- an earlier staging of it was interrupted "
            f"after the copy and before the manifest was written.  It is not "
            f"a staged product.  Check nothing else is staging this release, "
            f"remove that directory, and re-run.")
    if on_disk or claimed or recorded:
        raise ExternalCatalogGateError(
            f"'{product}' is already staged in {field_dir} "
            f"({product_dir if product_dir.exists() else 'MANIFEST.json'}) -- "
            f"REFUSING to overwrite a staged product.  A new build of it is a "
            f"new release version, not a rewrite of this one.")


def _write_bytes_atomic(path, data):
    """Write ``data`` to ``path`` through a temporary sibling and a rename, so
    a failed write leaves the previous file whole rather than truncated."""
    tmp = path.with_name(f".{path.name}.tmp-{os.getpid()}")
    try:
        tmp.write_bytes(data)
        os.replace(tmp, path)
    finally:
        if tmp.exists():
            tmp.unlink()


def _write_text_atomic(path, text):
    _write_bytes_atomic(path, text.encode())


def _copy_verified(src_dir, dest_dir, files, sums_sha256):
    """Copy ``files`` (``external_catalog`` summary entries) and the
    candidate's ``SHA256SUMS`` from ``src_dir`` into ``dest_dir``, and re-hash
    every copy against the digest the candidate gate took (``sums_sha256`` for
    ``SHA256SUMS`` itself).  A source rewritten between the gate and the copy
    is caught here, not shipped."""
    for entry in files:
        src = src_dir / entry["name"]
        dest = dest_dir / entry["name"]
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dest)
        digest = sha256sum(dest)
        if digest != entry["sha256"]:
            raise ExternalCatalogGateError(
                f"{src} changed while it was being staged: the copy hashes "
                f"{digest}, the candidate gate verified {entry['sha256']}")
    sums_copy = dest_dir / external_catalog.CANDIDATE_SUMS
    shutil.copy2(src_dir / external_catalog.CANDIDATE_SUMS, sums_copy)
    digest = sha256sum(sums_copy)
    if digest != sums_sha256:
        raise ExternalCatalogGateError(
            f"{src_dir / external_catalog.CANDIDATE_SUMS} changed while it was "
            f"being staged: the copy hashes {digest}, the candidate gate read "
            f"{sums_sha256}")


def stage_external_catalog(field, version, release_root, product, candidate_dir,
                           allow_older=False, dry_run=False):
    """Stage an external-tool catalog CANDIDATE as ``catalogs/<product>/``.

    Gates, in order, all BEFORE anything is written:

    1. ``external_catalog.check_candidate`` -- layout, SHA256SUMS, per-catalog
       ``.prov.json`` with tool + runner tag and sha, no ``-dirty``, frame and
       epoch declared;
    2. the product is not already staged in this release (no overwrite: not of
       the directory, not of a manifest row, not of a recorded summary);
    3. ``assert_writable`` -- the same frozen-version guard every writer runs.

    Then copies every candidate file (frozen copies, never links) into a
    hidden sibling directory, re-hashes each copy, and renames it into place,
    so an interrupted or failed copy never leaves a half-staged product that
    the overwrite refusal would then block.  ``MANIFEST.json`` gains one row
    per file (``product`` set; ``kind`` from ``EXTERNAL_CATALOG_KINDS``) and an
    ``external_catalogs[product]`` summary; ``CHECKSUMS.sha256`` gains one line
    per file; ``README.md`` is regenerated.  Those three are written through
    temporary files and renames, and if any step after the product directory
    is renamed into place fails, all three are restored to what they held
    before and the product directory is removed, so a retry starts clean.
    (A run KILLED in that window leaves the directory without a manifest row;
    ``_refuse_external_overwrite`` names that case rather than calling it
    staged.)

    ``dry_run=True`` runs every gate and returns without writing.
    Returns ``(field_dir, summary)``.
    """
    summary = external_catalog.check_candidate(candidate_dir, product,
                                               field=field)
    field_dir = field_release_dir(field, version, release_root)
    manifest_path = field_dir / "MANIFEST.json"
    manifest = (json.loads(manifest_path.read_text())
                if manifest_path.is_file() else None)
    _refuse_external_overwrite(field_dir, manifest, product)
    assert_writable(version, release_root, allow_older, field)
    if dry_run:
        return field_dir, summary

    if manifest is None:
        cfg = FIELDS.get(field) or {}
        manifest = {
            "field": field, "version": version,
            "group": cfg.get("group"),
            "release_path": "/" + str(field_dir.relative_to(GLOBUS_COLLECTION_ROOT)),
            "built": datetime.datetime.now().astimezone().isoformat(),
            "mode": "copy",
            "continuity_gate": "not_applicable(external-catalog)",
            "globus_collection_id": GLOBUS_COLLECTION_ID,
            "globus_https_base": GLOBUS_HTTPS_BASE, "files": [],
        }

    product_rel = Path("catalogs") / product
    product_dir = field_dir / product_rel
    product_dir.parent.mkdir(parents=True, exist_ok=True)
    staging = product_dir.parent / f".{product}.staging-{os.getpid()}"
    src_dir = Path(summary["candidate_dir"])
    try:
        _copy_verified(src_dir, staging, summary["files"],
                       summary["sums_sha256"])
        os.rename(staging, product_dir)
    except (ExternalCatalogGateError, OSError):
        shutil.rmtree(staging, ignore_errors=True)
        raise

    # From here on the product directory is in place but nothing records it.
    # Snapshot what the writes below replace, and put it all back -- and take
    # the directory away -- unless every write completes.
    rollback = {name: ((field_dir / name).read_bytes()
                       if (field_dir / name).is_file() else None)
                for name in ("MANIFEST.json", "CHECKSUMS.sha256", "README.md")}
    completed = False
    try:
        _record_external_catalog(field, version, field_dir, manifest, product,
                                 summary, product_rel, src_dir)
        completed = True
    finally:
        if not completed:
            # The directory first: on a full disk that frees the space the
            # restores below may need.  A file the failed run never replaced
            # is left alone rather than rewritten with the same bytes.
            shutil.rmtree(product_dir, ignore_errors=True)
            for name, before in rollback.items():
                path = field_dir / name
                if before is None:
                    path.unlink(missing_ok=True)
                elif not path.is_file() or path.read_bytes() != before:
                    _write_bytes_atomic(path, before)
    subprocess.run(["chmod", "-R", "a+rX", str(field_dir)], check=True)
    return field_dir, summary


def _record_external_catalog(field, version, field_dir, manifest, product,
                             summary, product_rel, src_dir):
    """The MANIFEST.json / CHECKSUMS.sha256 / README.md writes of
    `stage_external_catalog`, run once the product directory is in place
    (which rolls them back if this raises)."""
    product_dir = field_dir / product_rel
    manifest_path = field_dir / "MANIFEST.json"
    new_items = []
    sums_entry = {"name": external_catalog.CANDIDATE_SUMS,
                  "role": external_catalog.EXTERNAL_SUPPORT_KIND,
                  "sha256": sha256sum(product_dir / external_catalog.CANDIDATE_SUMS),
                  "size_bytes": (product_dir / external_catalog.CANDIDATE_SUMS).stat().st_size}
    for entry in summary["files"] + [sums_entry]:
        dest_rel = product_rel / entry["name"]
        rel = (field_dir / dest_rel).relative_to(GLOBUS_COLLECTION_ROOT)
        item = {
            "category": "catalog", "kind": entry["role"], "filter": None,
            "iteration": None, "observation": None, "product": product,
            "candidate": summary["candidate"],
            "src": str(src_dir / entry["name"]), "dest": dest_rel.as_posix(),
            "size_bytes": entry["size_bytes"], "sha256": entry["sha256"],
            "version": version,
            "globus_path": "/" + str(rel),
            "url": GLOBUS_HTTPS_BASE + "/" + str(rel),
        }
        if entry["name"] in summary["catalogs"]:
            item["external_catalog"] = summary["catalogs"][entry["name"]]
        if entry["name"] == summary["release_note"]:
            item["release_note"] = True
        new_items.append(item)

    manifest["files"] = manifest.get("files", []) + new_items
    record = {k: summary[k] for k in ("candidate", "candidate_dir", "date",
                                      "tag", "kind", "description",
                                      "release_note", "code")}
    record["catalogs"] = summary["catalogs"]
    record["staged_at"] = datetime.datetime.now().astimezone().isoformat()
    manifest.setdefault("external_catalogs", {})[product] = record
    # `built` is NOT touched -- see `stage_joint_catalog`.
    _write_text_atomic(manifest_path, json.dumps(manifest, indent=2))

    checksums = field_dir / "CHECKSUMS.sha256"
    existing = [ln for ln in (checksums.read_text().splitlines()
                              if checksums.is_file() else []) if ln.strip()]
    _write_text_atomic(checksums, "\n".join(
        existing + [f"{it['sha256']}  {it['dest']}" for it in new_items]) + "\n")

    write_readme(field_dir, field, manifest.get("version", version),
                 manifest["files"], manifest.get("mode", "copy"),
                 built_at=manifest.get("built"))


def latest_staged_version(field, release_root):
    """Newest version directory that actually holds a staged `field`, or ``None``.

    Ordered by the release date embedded in the version string rather than
    lexicographically, which inverts at the first two-digit minor: with
    ``v1.9-2026.09`` and ``v1.10-2026.10`` on disk, a string sort calls
    ``v1.9`` the newer one.  Read-only: nothing here decides what may be
    written, only which staged tree to audit.
    """
    root = Path(release_root)
    if not root.is_dir():
        return None
    staged = [p.name for p in root.iterdir()
              if p.is_dir() and p.name.startswith("v")
              and (field_release_dir(field, p.name, release_root)
                   / "MANIFEST.json").is_file()]
    if not staged:
        return None
    return max(staged, key=release_version_key)


def check_exposures(field, version, release_root):
    """Audit a staged release's detector frames.  Returns a process exit code.

    ``diverged_frames`` existed with no caller outside the tests while the
    README told readers the release "reports any that have diverged" -- a claim
    with nothing behind it.  This is what performs it.

    For LINKED frames, divergence means the frame is no longer what was
    staged: after a new-inode rewrite the release keeps an older generation,
    and after an in-place rewrite (``shutil.copy`` onto the name,
    ``fits.open(mode='update')``) a hardlinked frame serves the NEW bytes under
    the old manifest entry (issue #1399).  For FROZEN COPIES the source no
    longer matters; this checks each copy is present at its recorded size, and
    ``sha256sum -c CHECKSUMS.sha256`` checks its bytes.
    """
    field_dir = field_release_dir(field, version, release_root)
    manifest_path = field_dir / "MANIFEST.json"
    if not manifest_path.is_file():
        print(f"No staged release at {manifest_path}", file=sys.stderr)
        return 2
    manifest = json.loads(manifest_path.read_text())
    exposures = [f for f in manifest.get("files", [])
                 if f.get("category") == exposure_bundle.EXPOSURE_CATEGORY]
    if not exposures:
        print(f"{field} {version}: release ships no detector-frame exposures.")
        return 0
    recorded = manifest.get("exposure_mode")
    derived = exposure_bundle.link_mode_summary(exposures)
    print(f"{field} {version}: {len(exposures)} detector-frame exposures, "
          f"link mode {derived}"
          + (f" (MANIFEST says {recorded!r})" if recorded != derived else ""))
    fallbacks = exposure_bundle.report_symlink_fallbacks(exposures)
    damaged = []
    for entry in exposures:
        if entry.get("link_mode") != "copy":
            continue
        path = field_dir / entry["dest"]
        if not path.is_file():
            damaged.append((entry["dest"], "frozen copy is missing"))
        elif path.stat().st_size != entry.get("size_bytes"):
            damaged.append((entry["dest"],
                            f"frozen copy is {path.stat().st_size} bytes, "
                            f"MANIFEST says {entry.get('size_bytes')}"))
    if damaged:
        print(f"  {len(damaged)} frozen cop(ies) are missing or the wrong size:")
        for dest, why in damaged[:20]:
            print(f"    - {dest}: {why}")
    diverged = exposure_bundle.diverged_frames(manifest)
    if diverged:
        print(f"  {len(diverged)} frame(s) have diverged from their source:")
        for dest, why in diverged[:20]:
            print(f"    - {dest}: {why}")
        if len(diverged) > 20:
            print(f"    ... and {len(diverged) - 20} more")
    elif any(e.get("link_mode") != "copy" for e in exposures):
        print("  no linked frame has diverged from its source")
    return 1 if (diverged or damaged or recorded != derived) else 0


def _link_mode_phrase(exposures):
    """How the LINKED frames were placed, in README prose -- derived from the
    set of their `link_mode`s, never asserted.

    Frozen copies are not links and are left out here: a release can hold
    copies beside links (a re-stage under ``--copy-exposures`` that kept some
    frames, or an ``--exposures-only`` pass over an older tree), and
    `_exposure_placement_headline` states the copies separately.  Any mode
    this does not recognise reads as plain "LINKS" rather than as a claim.
    """
    modes = {it.get("link_mode") for it in exposures
             if it.get("link_mode") != "copy"}
    if modes == {"hardlink"}:
        return "HARDLINKS"
    if modes == {"symlink"}:
        return "SYMLINKS"
    if modes == {"hardlink", "symlink"}:
        return "LINKS (some hard, some symbolic)"
    return "LINKS"


def _exposure_placement_headline(exposures):
    """The README's bold first line on how the frames were placed, for a
    release that holds at least one linked (not copied) frame.  Counts come
    from the entries' `link_mode`s, so a copy is never called a link nor a
    link a copy (all-copy releases have their own paragraph in
    `write_readme`)."""
    n_copied = sum(1 for it in exposures if it.get("link_mode") == "copy")
    phrase = _link_mode_phrase(exposures)
    if not n_copied:
        return (f"**These are {phrase} to the pipeline's own frames, "
                f"not frozen copies.**")
    return (f"**{n_copied} of these {len(exposures)} frames are FROZEN "
            f"COPIES, covered by `CHECKSUMS.sha256`; the rest are {phrase} "
            f"to the pipeline's own frames.**")


def _code_phrase(entry):
    """``name tag (sha)`` for one ``code.<role>`` provenance record."""
    entry = entry or {}
    name = entry.get("name") or entry.get("repo") or "?"
    return f"{name} `{entry.get('tag', '?')}` (`{entry.get('sha', '?')}`)"


def _fmt_frac(value):
    return "n/a" if value is None else f"{value:.2f}"


def halo_ring_readme_lines(halo):
    """README lines for the joint catalog's ``halo_ring_<band>`` flag, from the
    build provenance's ``halo_ring`` block (``treasury_joint_catalog``).  Empty
    for a build that has no such block or flagged no band."""
    halo = halo or {}
    bands = list(halo.get("bands") or [])
    if not bands:
        return []
    fwhm = halo.get("fwhm_arcsec") or {}
    n_flagged = halo.get("n_flagged") or {}
    widths = ", ".join(f"{b.upper()} {fwhm.get(b, '?')}\"" for b in bands)
    counts = ", ".join(f"{b.upper()} {n_flagged.get(b, '?')}" for b in bands)
    lines = [
        f"- `halo_ring_<band>` ({', '.join(bands)}): True where this band's "
        f"measurement lies {halo.get('r_lo_fwhm', '?')} to "
        f"{halo.get('r_hi_fwhm', '?')} PSF FWHM ({widths}) from a saturated "
        f"star whose photometry was replaced (`replaced_saturated_<band>`) in "
        f"the same tile, and is at least {halo.get('dm_min', '?')} mag fainter "
        f"than that star in the same band.  Such detections sit on the star's "
        f"first diffraction ring, where some are residual light rather than "
        f"stars.  It is a flag, not a cut: no row was removed.  Forced-"
        f"photometry values are never flagged.  Rows flagged: {counts}.  The "
        f"joint catalog carries the flag; the per-tile m8 tables do not carry "
        f"halo_ring.",
    ]
    val = halo.get("validation") or {}
    tiles = val.get("tiles") or {}
    parts = []
    for name, rec in tiles.items():
        per_band = "; ".join(
            f"{b.upper()} {rec[b].get('unmatched')} of {rec[b].get('flagged')} "
            f"flagged unmatched (precision {_fmt_frac(rec[b].get('precision'))}, "
            f"recall {_fmt_frac(rec[b].get('recall'))})"
            for b in bands if b in rec)
        parts.append(f"{name.split('_')[0]} against {rec.get('references', '?')}: "
                     f"{per_band}")
    if parts:
        lines.append(
            "  Validation on test tiles (measured at FWHM "
            + ", ".join(f"{b.upper()} {(val.get('fwhm_arcsec') or {}).get(b, '?')}\""
                        for b in bands)
            + ") -- " + ". ".join(parts) + ".  "
            + str(val.get("method", "")) + "  Most flagged rows have a "
            "counterpart, so the flag marks rows to check rather than "
            "identifying a row as spurious.")
    return lines


def one_frame_ghost_readme_lines(ghost):
    """README lines for the joint catalog's ``one_frame_ghost_<band>`` flag,
    from the build provenance's ``one_frame_ghost`` block
    (``treasury_joint_catalog``).  Empty for a build without the flag."""
    ghost = ghost or {}
    bands = list(ghost.get("bands") or [])
    if not bands:
        return []
    n_flagged = ghost.get("n_flagged") or {}
    counts = ", ".join(f"{b.upper()} {n_flagged.get(b, '?')}" for b in bands)
    lines = [
        f"- `one_frame_ghost_<band>` ({', '.join(bands)}): True where at most "
        f"{ghost.get('max_found', '?')} exposure has a fit matching this "
        f"band's measurement (within {ghost.get('match_arcsec', '?')}\" and "
        f"{ghost.get('match_dmag', '?')} mag), and either that fit moved more "
        f"than {ghost.get('drift_min_px', '?')} px from its start position "
        f"while at least {ghost.get('drift_min_cover', '?')} exposures cover "
        f"the source, or it lies less than {ghost.get('edge_max_px', '?')} px "
        f"from the detector edge while at least "
        f"{ghost.get('edge_min_cover', '?')} exposure covers the source (an "
        f"exposure covers a source that falls at least "
        f"{ghost.get('cover_margin_px', '?')} px inside its detector).  It is "
        f"a flag, not a cut: no row was removed.  Saturated stars and "
        f"forced-photometry values are not tested.  Rows flagged: {counts}.  "
        f"The numbers behind the flag are in `frame_drift_px_<band>`, "
        f"`frame_edge_px_<band>`, `frame_nfound_<band>` and "
        f"`frame_ncover_<band>`.  The joint catalog carries these columns; "
        f"the per-tile m8 tables do not carry one_frame_ghost.",
    ]
    val = ghost.get("validation") or {}
    parts = []
    for b in bands:
        by_mag = (val.get("by_mag") or {}).get(b) or {}
        if not by_mag:
            continue
        n_all, n_listed = (sum(v[i] for v in by_mag.values()) for i in (0, 1))
        shares = ", ".join(f"{100 * k / n:.0f}% at {m} mag"
                           for m, (n, k) in by_mag.items())
        parts.append(f"{b.upper()} {n_listed} of {n_all} ({shares})")
    if parts:
        lines.append(
            f"  Flagged rows that other tools also list, measured on "
            f"{len(val.get('tiles') or [])} tiles of {val.get('tables', '?')} "
            f"(magnitudes: `mag_vega_<band>`): "
            + "; ".join(parts) + ".  " + str(val.get("method", ""))
            + "  The flag marks rows to check rather than identifying a row "
            "as spurious.")
    return lines


def external_catalog_readme_lines(items):
    """README section(s) for the external-tool products among ``items``.

    Built from the manifest rows alone (each catalog row carries its own
    ``external_catalog`` provenance), so every writer that regenerates the
    README -- the joint-catalog and exposures-only paths included -- keeps
    these sections without having to be told about them.
    """
    lines = []
    for product in sorted({it.get("product") for it in items} - {None}):
        rows = [it for it in items if it.get("product") == product]
        cats = [it for it in rows
                if it.get("kind") == external_catalog.EXTERNAL_CATALOG_KIND]
        note = next((it for it in rows if it.get("release_note")), None)
        candidate = next((it.get("candidate") for it in rows
                          if it.get("candidate")), "?")
        lines += [f"## External catalog: {product} (`catalogs/{product}/`)", "",
                  f"Built outside this pipeline and staged as its own product "
                  f"from the release candidate `{candidate}`.  The candidate's "
                  f"own `MANIFEST.json` and `SHA256SUMS` are in the directory "
                  f"(`cd catalogs/{product} && sha256sum -c SHA256SUMS`).", ""]
        def in_product(it):
            # the path inside `catalogs/<product>/`, subdirectories kept
            prefix = f"catalogs/{product}/"
            dest = str(it["dest"])
            return dest[len(prefix):] if dest.startswith(prefix) \
                else Path(dest).name

        # An addendum is a further top-level ``RELEASE_NOTE*.md`` shipped
        # beside the note the candidate MANIFEST names (its schema has room
        # for one).  It carries what was measured after the note was written
        # -- a frame offset, a recommended cut -- so a README that named only
        # the note pointed readers past it.
        addenda = sorted(
            in_product(it) for it in rows
            if it is not note and "/" not in in_product(it)
            and in_product(it).startswith("RELEASE_NOTE")
            and in_product(it).endswith(".md"))
        if note is not None:
            lines += [f"Release note: `{in_product(note)}`.", ""]
        if addenda:
            if note is not None:
                label = ("Release note addendum" if len(addenda) == 1
                         else "Release note addenda")
                tail = " -- read with the release note."
            else:
                # no note declared: these ARE the notes, not additions to one
                label = "Release note" if len(addenda) == 1 else "Release notes"
                tail = "."
            lines += [f"{label}: "
                      + ", ".join(f"`{name}`" for name in addenda)
                      + tail, ""]
        for it in sorted(cats, key=lambda it: it["dest"]):
            prov = it.get("external_catalog") or {}
            code = prov.get("code") or {}
            astro = prov.get("astrometry") or {}
            lines += [
                f"- `{in_product(it)}` (provenance: "
                f"`{in_product(it)}.prov.json`)",
                f"  - Tool: {_code_phrase(code.get('tool'))}; runner: "
                f"{_code_phrase(code.get('runner'))}.",
                f"  - Reference frame: {astro.get('reference_frame', '?')}; "
                f"position epoch: {astro.get('epoch', '?')}; proper-motion "
                f"propagated: {astro.get('pm_propagated', '?')}.",
            ]
        lines.append("")
    return lines


def write_readme(field_dir, field, version, items, mode, built_at=None,
                 withheld_instruments=None):
    images = [it for it in items if it["category"] == "image"]
    all_catalogs = [it for it in items if it["category"] == "catalog"]
    # The gc-treasury joint catalog (`stage_joint_catalog`) is a DIFFERENT
    # product from the per-field combined/qualcuts/vetted tables the rest of
    # this function describes -- there is no per-field cross-band merge for
    # it to be a subset or superset of.  Split it out so the qualcuts/
    # filtered-subset logic below (which assumes the normal per-field catalog
    # shape) never runs over it and never claims it is an "UNFILTERED
    # combined catalog" or an image-only release missing a merge.
    joint_catalog_items = [it for it in all_catalogs
                          if it.get("kind") in JOINT_CATALOG_KINDS]
    # External-tool products (`stage_external_catalog`) likewise: each is its
    # own product in its own `catalogs/<product>/` directory, described in its
    # own section below.
    external_items = [it for it in all_catalogs
                      if it.get("kind") in EXTERNAL_CATALOG_KINDS]
    catalogs = [it for it in all_catalogs
                if it not in joint_catalog_items and it not in external_items]
    # describe the mosaics ACTUALLY staged: a module-split field (arches,
    # quintuplet, sickle) ships `-nrca_i2d`/`-nrcb_i2d`, not `-merged_i2d`, and
    # a README promising the latter sends users looking for a file that is not
    # there.
    modules = sorted({m.group(1) for m in
                      (re.search(r"-(merged|nrca|nrcb|nrcalong|nrcblong|mirimage)"
                                 r"(?:_data)?_i2d\.fits$", os.path.basename(it["src"]))
                       for it in images) if m})
    # `mirimage` is MIRI's normal full-field product, NOT evidence of a
    # module split -- keying off "anything but merged" claimed sgrb2 (which has a
    # merged mosaic in all ten NIRCam filters, plus MIRI) had none.  Only a
    # per-module NIRCam suffix means the split.
    per_module = sorted(set(modules) & {"nrca", "nrcb", "nrcalong", "nrcblong"})
    if per_module:
        science_lines = [
            "- `*-{" + ",".join(modules) + "}_i2d.fits` : science mosaic (drizzled)",
            "",
            "  Some filters here have no single full-field NIRCam mosaic: "
            + "/".join(f"`{m}`" for m in per_module) + " are per-module",
            "  mosaics, so those filters ship one image per module."
            + ("  (`mirimage` is MIRI.)" if "mirimage" in modules else ""),
        ]
    elif "mirimage" in modules and "merged" in modules:
        science_lines = [
            "- `*-merged_i2d.fits`        : NIRCam science mosaic (drizzled)",
            "- `*-mirimage_*i2d.fits`     : MIRI science mosaic (drizzled)",
        ]
    else:
        science_lines = ["- `*-merged_i2d.fits`        : science mosaic (drizzled)"]
    kinds = {it.get("kind") for it in images}
    if "residual" in kinds:
        science_lines.append(
            "- `*_residual_i2d.fits`      : PSF-photometry residual "
            "(highest merge iteration)")
    if "model" in kinds:
        science_lines.append(
            "- `*_model_i2d.fits`         : PSF model image (highest merge iteration)")
    # Known photometric limitations the continuity gate WAIVED for this release.
    # A JSON key in MANIFEST.json is a machine surface; a downloader reads the
    # README, so a waiver must appear here in plain text too (mirrors the frame +
    # epoch declaration rule).
    _waivers = [w for it in items for w in (it.get("continuity_waivers") or [])]
    limitation_lines = []
    if _waivers:
        limitation_lines = [
            "## Known photometric limitations (READ BEFORE USING THE PHOTOMETRY)",
            "",
            "The photometric-continuity gate WAIVED the following documented limit(s)",
            "for this release (also in `MANIFEST.json`: top-level `continuity_gate: "
            "\"waived\"` and per-catalog `continuity_waivers`):",
            "",
        ]
        for w in _waivers:
            limitation_lines.append(
                f"- **{w['pair'].upper()} saturation-boundary continuity = "
                f"{w['metric']} mag** (gate floor {CONTINUITY_TOL_MAG} mag). "
                f"{w['reason']} It affects the deepest saturated stars only "
                f"(flagged `replaced_saturated`); cut those rows for unbiased "
                f"{w['pair'].upper()} colors. Provisional -- expected to improve in "
                f"a later release.")
        limitation_lines.append("")

    # A WITHHELD INSTRUMENT is the same class of fact as a waiver, and needs the
    # same treatment: `items` here is the already-filtered list, so without this
    # the README describes a field that simply HAS no MIRI.  The distinction --
    # "this field has no MIRI" vs "this field's MIRI was withheld" -- is
    # invisible in a file list, and the reader who most needs it is the one
    # reading the README rather than MANIFEST.json.
    if withheld_instruments:
        limitation_lines += [
            "## Instruments withheld from this release (READ FIRST)",
            "",
            "This release is PARTIAL.  The products below exist and were reduced, but",
            "their registration could not be confirmed, so they are NOT shipped here:",
            "",
        ]
        for instrument, why in sorted(withheld_instruments.items()):
            limitation_lines.append(
                f"- **{instrument.upper()}**: the inter-frame overlap gate "
                f"{why}. The other instrument(s) in this release are unaffected "
                f"-- they are separate observations, on separate detectors, "
                f"often from a separate program, and this verdict says nothing "
                f"about them.")
        limitation_lines += [
            "",
            "Also in `MANIFEST.json` as `withheld_instruments`.  Do not read the",
            "absence of these bands as the field not having them.",
            "",
        ]

    # Detector-frame exposures.  Stated in the README as well as MANIFEST.json
    # because how they are placed -- frozen, checksummed copies, or links into
    # the live pipeline tree that a re-reduction can rewrite -- is the kind of
    # thing that gets discovered months later otherwise.
    exposures = [it for it in items
                 if it["category"] == exposure_bundle.EXPOSURE_CATEGORY]
    exposure_lines = []
    if exposures:
        exp_total = sum(it["size_bytes"] or 0 for it in exposures)
        suffixes = exposure_bundle.suffix_histogram(exposures)
        exposure_lines = [
            "## Detector-frame exposures (`exposures/`)",
            "",
            f"{len(exposures)} individual exposures ({human_size(exp_total)}) -- the",
            "frames each mosaic above was drizzled from, in the ORIGINAL DETECTOR",
            "FRAME, with the full GWCS distortion chain and this pipeline's",
            "astrometric solution. Laid out to mirror `images/`, and taken from the",
            "record each mosaic carries of what went into it, so",
            "`exposures/<...>/<FILTER>/` holds exactly the frames behind",
            "`images/<...>/<FILTER>/`.",
            "",
            "Products present here: "
            + ", ".join(f"`*_{s}.fits` ({n})" for s, n in sorted(suffixes.items()))
            + ".",
            "The last detector-frame product varies by field and filter -- `_crf` is",
            "the Stage-3 (outlier/CR-flagged) frame where one was written, otherwise",
            "the `_destreak`/`_align`/`_cal` frame the mosaic was drizzled from",
            "directly.",
            "",
        ]
        wanted = FIELDS.get(field, {}).get("exposure_instruments")
        if wanted:
            exposure_lines += [
                f"Only {', '.join(wanted)} frames are staged here "
                "(`exposure_instruments`). Frames from other instruments are",
                "withheld until they carry the same astrometric corrections",
                "as the frames above; see the astrometric provenance section and",
                "the field notes for which corrections are outstanding.",
                "",
            ]
        n_copied = sum(1 for it in exposures if it.get("link_mode") == "copy")
        if n_copied == len(exposures):
            exposure_lines += [
                "**These are FROZEN COPIES**, made when this release was staged",
                "and verified against their source's SHA-256 as they were copied.",
                "Like the mosaics and catalogs they are covered by",
                "`CHECKSUMS.sha256`, and a later re-reduction does not change",
                "them. `MANIFEST.json` records the source each was copied from.",
                "",
            ]
        else:
            exposure_lines += [
                _exposure_placement_headline(exposures),
                "A link costs no additional storage, and unlike everything else in",
                "this release a linked frame is not checksummed and is not",
                "covered by `CHECKSUMS.sha256`. A re-reduction can replace a frame (the",
                "release then keeps an older generation) or REWRITE it in place,",
                "which a hardlink shares, so the release then serves the newer",
                "bytes. The release records each source's identity, which",
                "`stage_release.py --check-exposures --field <field>` compares",
                "against the sources now to report the frames that have diverged.",
                "Cite the mosaics and catalogs, which are frozen; linked exposures",
                "are a working convenience for re-drizzling and per-exposure work.",
                "",
            ]
        if exposure_bundle.symlink_fallbacks(exposures):
            n_sym = len(exposure_bundle.symlink_fallbacks(exposures))
            exposure_lines[-1:] = [
                f"**{n_sym} of these frames are SYMLINKS and can only be taken by",
                "Globus transfer.** This field's data are on a different filesystem",
                "from the release tree, where a hardlink is impossible. The Globus",
                "HTTPS data plane refuses a symlink pointing out of the release tree",
                "(404); the transfer API follows it. Use",
                "`globus transfer --recursive` (or the bundle buttons on the web",
                "page), not `wget` on a per-frame URL. Mosaics, catalogs and tables",
                "are real files and are unaffected.",
                "",
            ]

    # Astrometry provenance. Present for EVERY field, including -- especially --
    # the ones with nothing to report: a release that ships detector frames and
    # says nothing about what frame they are on is asserting by omission that
    # they are tied. Proposal 1939 was ~14.8" off while saying nothing.
    provenance_lines = ["## Astrometric provenance (READ BEFORE USING THE FRAMES)", ""]
    _cfg = FIELDS.get(field)
    if _cfg is None:
        # `write_readme` must stay total: an unregistered field name is a reason
        # to say the provenance is unknown, never to abort the staging that has
        # already copied the files.
        provenance_lines.append(
            f"`{field}` is not in the release registry, so no astrometric "
            f"provenance could be determined for it.")
    else:
        _record = astrometry_provenance.collect(field, _cfg)
        # The README is the FROZEN, in-tarball surface and never got the
        # webpage's treatment: it claimed a shipped frozen table for a field
        # that ships none, and an --allow-older-version re-cut wrote today's
        # ties and today's sha256 under a June `built` timestamp. Same
        # corrections, same two inputs.
        _ships_table = any(
            it.get("category") == astrometry_provenance.ASTROMETRY_CATEGORY
            for it in items)
        if _record.get("state") == "table" and not _ships_table:
            _record = dict(_record, state="table-not-shipped")
        _built = str(built_at or "")
        _on_record = _record.get("ties") or {}
        _record = dict(_record, ties={
            f: t for f, t in _on_record.items()
            if _record.get("state") != "table-not-shipped"
            and not (_built and str(t.get("date") or "") > _built)})
        provenance_lines += astrometry_provenance.summary_lines(
            _record, n_on_record=len(_on_record))
    provenance_lines.append("")

    lines = [
        f"# JWST Galactic Center survey -- {field} -- release {version}",
        "",
        "Final reduced products from the JWST-GC photometry pipeline.",
        f"Staged {datetime.datetime.now().astimezone().isoformat()} (mode: {mode}).",
        "",
        "Files are distributed via the `JWST root` Globus guest collection;",
        "direct-download URLs are listed in `MANIFEST.json` (requires a free Globus login).",
        "",
        "## Images (`images/<FILTER>/`)",
        "",
        *science_lines,
        "",
        f"{len(images)} image files across "
        f"{len({it['filter'] for it in images})} filters.",
        "",
    ]
    # an image-only release ships no catalogs/ directory at all
    # The filtered subset is NOT shipped by every field, and the README used to
    # describe it unconditionally: a downloader for one of the fields that ships
    # an m8 combined table went looking for a `_qualcuts_oksep*` file that is not
    # there.  Say which of the two this release is.  Issue #450.
    _qualcut_shipped = any(it.get("kind") == "catalog_qualcut" for it in catalogs)
    _qualcut_at = sorted({it.get("filtered_subset_at_iteration") for it in catalogs
                          if it.get("filtered_subset") == "absent"} - {None})
    _catalog_lines = [
        "- `basic_merged_indivexp_photometry_tables_merged_*` : final merged photometry",
        "  table (`.fits` + `.ecsv`)"
        + ("; the `_qualcuts_oksep<proposal>` variant is the"
           if _qualcut_shipped else "."),
    ]
    if _qualcut_shipped:
        _catalog_lines.append("  quality-filtered subset.")
    else:
        _catalog_lines += [
            "",
            "  **This release ships NO quality-filtered subset.** The combined table is",
            "  UNFILTERED: every merged source is in it, including low-quality fits.",
            "  The `_qualcuts_oksep<proposal>` cut is written by the cross-band merge",
            "  (m7); this field's combined table is a later iteration, which adds",
            "  columns to m7's rows without re-running the merge, so no filtered",
            "  table was produced for it."
            + (f"  (An m7 cut exists on disk at {'/'.join(_qualcut_at)} and is NOT"
               "  shipped: it is a different iteration from the table above.)"
               if _qualcut_at else ""),
            "  Apply your own cuts on `qfit_<band>`, `sep_<band>` and",
            "  `nmatch_good_<band>`; also in `MANIFEST.json` as `filtered_subset`.",
        ]
    # The gc-treasury joint catalog (see `joint_catalog_items` above) is its
    # own product with its own provenance; describe it in its own section
    # rather than folding it into the per-field combined/qualcuts text above,
    # which does not apply to it (there is no per-field cross-band merge
    # behind it to be "filtered" or "unfiltered").
    _joint_fits = next((it for it in joint_catalog_items
                       if it.get("kind") == "catalog_joint"
                       and str(it.get("dest", "")).endswith(".fits")), None)
    _joint_prov = next((it for it in joint_catalog_items
                       if it.get("kind") == "catalog_joint_provenance"), None)
    joint_catalog_lines = []
    if _joint_fits is not None:
        _jsum = _joint_fits.get("joint_catalog") or {}
        _override_reason = _gate_override_reason(_jsum.get("gate_override"))
        joint_catalog_lines = [
            "## Joint catalog (`catalogs/`)",
            "",
            f"`{Path(_joint_fits['dest']).name}` (+ `.parquet`): a single ALL-TILE",
            "NIRCam photometry catalog assembled across the full 10678 Treasury",
            "footprint (`jwst_gc_pipeline.cmz.treasury_joint_catalog`), built from",
            f"{_jsum.get('n_tiles', '?')} per-pointing tiles with cross-tile duplicates",
            f"collapsed within {_jsum.get('dedup_radius_arcsec', '?')}\" "
            f"({_jsum.get('n_clusters', '?')} duplicate cluster(s) resolved) down to",
            f"{_jsum.get('n_rows_total', '?')} rows.",
            "",
            f"- Pre-merge astrometric gate: {_jsum.get('overlap_n_overlapping', '?')} "
            f"overlapping tile pair(s) checked reference-free (offset-histogram, "
            f"window-swept) against a {_jsum.get('overlap_tol_mas', '?')} mas "
            f"tolerance: {_jsum.get('overlap_n_failed', '?')} failing.",
        ]
        if _override_reason:
            joint_catalog_lines.append(
                "  **Overridden** with a recorded reason (see `MANIFEST.json`, "
                f"`joint_catalog.gate_override`): {_override_reason!r}.")
        _sources = _jsum.get("roll_sources") or {}
        _how = []
        if _sources.get(ROLL_SOURCE_FRAME):
            _how.append(
                f"{_sources[ROLL_SOURCE_FRAME]} tile(s) fit on exposure frames "
                "whose image WCS already carried the roll, so no catalog-level "
                "correction was applied")
        if _sources.get(ROLL_SOURCE_CATALOG):
            _how.append(
                f"{_sources[ROLL_SOURCE_CATALOG]} tile(s) rotated at catalog "
                "level after fitting")
        joint_catalog_lines.append(
            f"- Roll-corrected: {bool(_jsum.get('roll_corrected'))} "
            f"(every input tile)" + (f": {'; '.join(_how)}." if _how else "."))
        joint_catalog_lines.append(
            f"- Pipeline tag: `{_jsum.get('pipeline_tag', '?')}`.")
        _ckpt = _jsum.get("checkpoint_gate") or {}
        if _ckpt:
            joint_catalog_lines.append(
                "- Frozen-stage astrometry checkpoints "
                f"({', '.join(_ckpt.get('shipped_stages') or [])}; "
                f"{len(_ckpt.get('observations') or [])} observation(s)): "
                + ("passed." if _ckpt.get("result") == "passed" else
                   f"**{str(_ckpt.get('result')).upper()}** (gate exit code "
                   f"{_ckpt.get('rc')}; see `MANIFEST.json`, "
                   f"`joint_catalog.checkpoint_gate`)."))
        if _joint_prov is not None:
            joint_catalog_lines.append(
                f"- `{Path(_joint_prov['dest']).name}` : the full build provenance "
                f"(input tile sha1s, overlap-gate results per pair, winner rule, "
                f"per-tile row counts).")
        _tiles = sorted(it.get("observation") or "" for it in joint_catalog_items
                        if it.get("kind") == "catalog_tile")
        if _tiles and _jsum.get("tile_kind") == "m8_dedup":
            joint_catalog_lines.append(
                f"- Per-tile tables: `{CAT_BASE}_{TILE_CATALOG_ITERATION_M8_DEDUP}_o<obs>.fits`, "
                f"one per tile ({len(_tiles)}: {_tiles[0]}-{_tiles[-1]}).  Each is "
                "the de-duplicated m8 table the joint catalog was built from: "
                "the tile's cross-band merge with every band force-filled, all "
                "rows, carrying the same roll correction as the table the "
                "joint build read.  The default colour-magnitude selection is "
                "the boolean "
                "column `cmd_default` (`sep_<band>` below 0.1\" in more than "
                "one non-wide band AND `n_filt_independent >= 2`; the test is "
                "named in the `CMDDEF` header card), and `oksep_pass` holds "
                "the separation test alone.  Forced-fill values are not "
                "independent detections: `forced_filled_<band>`, "
                "`forced_snr_<band>` and `is_upper_limit_<band>` say which "
                "measurements came from the forced fit (issue #1284).  Tiles "
                "overlap, so a star near a tile edge can appear in two "
                "per-tile tables; the joint catalog collapses those "
                "duplicates.")
        elif _tiles:
            joint_catalog_lines.append(
                f"- Per-tile tables: `{CAT_BASE}_{TILE_CATALOG_ITERATION}_o<obs>.fits`, "
                f"one per tile ({len(_tiles)}: {_tiles[0]}-{_tiles[-1]}).  Each is "
                "that tile's own cross-band merge with every band force-filled "
                "(m8), carrying the same roll correction as the tile the joint "
                "catalog read.  These tables are UNFILTERED: the joint catalog "
                "is built from each tile's quality-cut table, so a per-tile "
                "table also holds sources the joint catalog drops on quality "
                "cuts.  Tiles overlap, so a star near a tile edge can appear in "
                "two per-tile tables; the joint catalog collapses those "
                "duplicates.")
        joint_catalog_lines.extend(halo_ring_readme_lines(_jsum.get("halo_ring")))
        joint_catalog_lines.extend(
            one_frame_ghost_readme_lines(_jsum.get("one_frame_ghost")))
        joint_catalog_lines.append(
            "- MIRI F770W is OUT OF SCOPE for this table (issue #956) -- NIRCam only.")
        joint_catalog_lines.append("")
    external_lines = external_catalog_readme_lines(external_items)
    lines += ([
        "## Catalogs (`catalogs/`)",
        "",
        *_catalog_lines,
        "- `*_dao_basic_vetted.fits` : per-filter vetted catalogs.",
        "- `seed_union_iter3_*.fits` : seed source list.",
        "",
    ] if catalogs else ([] if (joint_catalog_items or external_items) else [
        "## Catalogs",
        "",
        "**This is an image-only release: no catalogs are shipped.** The mosaics",
        "are current, but the photometry catalogs for this field are not yet",
        "certified. They will follow in a later release.",
        "",
    ])) + joint_catalog_lines + external_lines + exposure_lines + provenance_lines \
        + limitation_lines + [
        "## Astrometric frame and epoch (READ BEFORE TARGETING)",
        "",
        "- **Reference frame:** Gaia DR3 (via the Gaia+VIRAC2 per-field reference",
        "  catalog; VIRAC2 fill is Gaia-DR3-aligned).",
        "- **Position epoch:** the OBSERVATION epoch of this field (see",
        "  `MANIFEST.json` provenance); positions are NOT propagated to any other",
        "  epoch. GC stars move ~3-8 mas/yr -- propagate per-star proper motions",
        "  before pointed follow-up (NIRSpec MSA, slit work).",
        "- Any target list or MSA plan built from these catalogs MUST record this",
        "  frame + epoch. Lesson: NIRSpec 6927 plan v11 inherited a deprecated",
        "  ~90 mas-off frame because the source list did not state its frame.",
        *(["- External-tool catalogs (`catalogs/<product>/`, above) state their",
           "  OWN frame and epoch in their sections; those declarations, not the",
           "  two lines above, apply to them."] if external_items else []),
        "",
        "## Integrity",
        "",
        "`CHECKSUMS.sha256` lists SHA-256 for every frozen deliverable"
        + (" (not the linked `exposures/` frames, see above)."
           if any(it.get("link_mode") != "copy" for it in exposures) else ".")
        + " `MANIFEST.json` records",
        "provenance (original pipeline path, merge iteration, size, checksum, URL).",
        "",
    ]
    (field_dir / "README.md").write_text("\n".join(lines))


def write_astrometry_report(field_dir, field, version, data_dir,
                            obs_token=None, shipped_stages=None):
    """Write ``ASTROMETRY.md`` -- this release's astrometric stability statement.

    Built fresh for every release from the field's own frozen-stage checkpoint
    records, because the numbers describe the products staged beside it.  A
    field the gate passed can still carry movement it correctly tolerated, and
    a tolerated movement is still a measurement an astrometric user needs.

    This is documentation OF a release, never a gate ON one -- the gate is
    ``check_astrometry_checkpoints.py``, which has already run by the time we
    get here.  So it must not be able to abort staging: it runs after
    MANIFEST.json and CHECKSUMS.sha256 are written and before the final
    ``chmod -R a+rX``, and a crash here would leave a fully-copied release
    directory that is not world-readable.  Hence the guard, and hence the
    failure being written INTO the tree rather than only to stdout -- a
    release whose stability statement could not be built should say so where
    the reader will find it.
    """
    try:
        from astrometry_stability_report import collect, render
    except ImportError:
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        from astrometry_stability_report import collect, render
    if not data_dir:
        (field_dir / "ASTROMETRY.md").write_text(
            f"# Astrometric stability \u2014 {field}\n\nRelease "
            f"`{version}`.\n\nNo pipeline directory is registered for this "
            f"field, so its frozen-stage checkpoint records could not be "
            f"located.  Treat its stability as unstated rather than clean.\n")
        print("  ASTROMETRY.md: no data_dir registered for this field -- "
              "wrote a placeholder saying its stability is unstated")
        return
    try:
        data = collect(str(data_dir), obs_token)
        text = render(field, data, version, shipped_stages=shipped_stages)
    except (OSError, ValueError, TypeError, AttributeError, KeyError,
            IndexError) as ex:
        text = (f"# Astrometric stability — {field}\n\n"
                f"Release `{version}`.\n\n"
                f"This report could not be built: "
                f"`{type(ex).__name__}: {ex}`.\n\n"
                f"The release gate (`check_astrometry_checkpoints.py`) ran and "
                f"passed independently of this file; what is missing here is "
                f"the DESCRIPTION of any movement the gate tolerated, not the "
                f"gate itself.  Treat the frozen-stage stability of this field "
                f"as unstated rather than as clean.\n")
        print(f"  WARNING: ASTROMETRY.md could not be built "
              f"({type(ex).__name__}: {ex}) -- wrote a placeholder saying so")
        (field_dir / "ASTROMETRY.md").write_text(text)
        return
    (field_dir / "ASTROMETRY.md").write_text(text + "\n")
    n_moved = sum(len(v) for v in (data.get("per_stage") or {}).values())
    worst = 0.0
    for rows in (data.get("per_stage") or {}).values():
        for r in rows:
            worst = max(worst, r["moved_mas"])
    if n_moved:
        print(f"  ASTROMETRY.md: {n_moved} exposure measurement(s) across the "
              f"frozen stages, worst {worst:.2f} mas -- see the report for what "
              f"that means for astrometric use")
    else:
        print("  ASTROMETRY.md: no frozen-stage movement could be measured")



def set_acl(field, version, release_root, public=False):
    """Grant read on the field's release path.

    Always grants `all_authenticated_users` -- anyone with a free Globus login.
    With ``public``, ALSO grants `anonymous`, which is what "anyone can
    download" means: no login, plain HTTPS, a `curl` with no credentials.

    The two are not the same permission and the difference is invisible from
    the inside, because whoever runs this is already logged in. An
    all-authenticated rule tests green for the maintainer and stops a reader
    who has no Globus account, which is most readers of a paper.
    """
    field_path = field_release_dir(field, version, release_root)
    rel = "/" + str(field_path.relative_to(GLOBUS_COLLECTION_ROOT)) + "/"
    principals = ["--all-authenticated"] + (["--anonymous"] if public else [])
    for principal in principals:
        cmd = [
            GLOBUS_CLI, "endpoint", "permission", "create",
            f"{GLOBUS_COLLECTION_ID}:{rel}",
            "--permissions", "r",
            principal,
        ]
        print("Running:", " ".join(cmd))
        subprocess.run(cmd, check=True)
    if not public:
        print("  note: a free Globus login is still required to read this path. "
              "Pass --public to also grant anonymous read.")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--field", default="sgrb2", choices=sorted(FIELDS))
    # No safe default exists for anything that WRITES: v1.0-2026.06 is a FROZEN
    # release, and `stage()` unlinks-and-copies, so a forgotten `--version` used
    # to write into the oldest published tree.  Required below for every writing
    # path.  `--check-exposures` writes nothing -- it reads a staged manifest and
    # reports -- and requiring it there made the invocation this script prints in
    # every shipped README (`--check-exposures --field <field>`) exit 2 without
    # doing anything: a documented command that does not run, which is the same
    # defect as a documented check with no implementation.
    parser.add_argument("--version", default=None,
                        help="release version directory, e.g. v1.2-2026.08. "
                             "Required except with --check-exposures, which "
                             "defaults to the newest version holding the field.")
    parser.add_argument("--allow-older-version", action="store_true",
                        help="permit staging into a version older than the newest "
                             "one present under --release-root (re-cutting a frozen "
                             "release); refused by default")
    parser.add_argument("--release-root",
                        default="/orange/adamginsburg/jwst/releases")
    parser.add_argument("--stage", action="store_true",
                        help="build the release tree (default: dry-run manifest only)")
    parser.add_argument("--copy", action="store_true",
                        help="copy files instead of symlinking (frozen release); "
                             "implies --copy-exposures")
    parser.add_argument("--copy-exposures", action="store_true",
                        help="place the detector-frame exposures as FROZEN COPIES "
                             "(verified against the source's sha256 as they are "
                             "copied, listed in CHECKSUMS.sha256) instead of "
                             "hardlinks, which the pipeline can rewrite in place "
                             "(issue #1399). Checks free space first and refuses "
                             "(exit 2) if the copies would not fit with 2%% of the "
                             "filesystem left free. gc-treasury's frame set is "
                             "~470 GB. Implied by --copy; applies to the full "
                             "staging path and to --exposures-only.")
    parser.add_argument("--no-checksum", action="store_true",
                        help="skip SHA-256 computation (faster dry staging)")
    parser.add_argument("--set-acl", action="store_true",
                        help="grant all-authenticated-users read on the release path")
    parser.add_argument("--public", action="store_true",
                        help="with --set-acl, ALSO grant anonymous read: no "
                             "Globus login, downloadable with a bare curl")
    parser.add_argument("--print-urls", action="store_true",
                        help="print HTTPS download URLs (requires --stage)")
    parser.add_argument("--no-exposures", action="store_true",
                        help="do not offer the detector-frame exposures behind each "
                             "shipped mosaic (default: offer them, hardlinked; "
                             "frozen copies with --copy-exposures)")
    parser.add_argument("--exposures-only", action="store_true",
                        help="add ONLY the detector-frame exposures to an already-"
                             "staged release: the frames (hardlinks, or frozen "
                             "copies with --copy-exposures) + MANIFEST/README, "
                             "leaving images/, catalogs/ and their "
                             "CHECKSUMS.sha256 lines untouched and "
                             "not re-running the mosaic gates (it cannot change which "
                             "mosaics ship). Use when a field's frames should go out "
                             "but a band has no live mosaic to re-stage. Writes "
                             "only with --stage; cannot be combined with "
                             "--joint-catalog.")
    parser.add_argument("--exposures-from-disk", action="store_true",
                        help="with --exposures-only: enumerate the frames from the "
                             "pipeline directories instead of from staged mosaics, "
                             "and create the release directory if there is none. "
                             "Detector frames are a DEPENDENCY of the mosaic, so a "
                             "field can release them before anything is drizzled. "
                             "Weaker provenance than the association path -- it "
                             "answers 'which frames belong to this field/obs/filter', "
                             "not 'which frames went into that mosaic' -- so it is "
                             "opt-in, never a silent fallback.")
    parser.add_argument("--check-exposures", action="store_true",
                        help="audit a STAGED release's detector frames instead of "
                             "staging: report the frames whose source has been "
                             "rewritten or removed since they were linked, and the "
                             "ones that fell back to a symlink (not HTTPS-servable). "
                             "Exits 1 when anything has diverged. This is the check "
                             "the README tells readers the release performs.")
    parser.add_argument("--joint-catalog", action="store_true",
                        help="stage the gc-treasury all-tile JOINT NIRCam catalog "
                             "(jwst_gc_pipeline.cmz.treasury_joint_catalog) into an "
                             "already-staged release, or create one: copies the "
                             "newest gated build's .fits/.parquet/.prov.json into "
                             "catalogs/, leaving images/, exposures/ and any other "
                             "catalogs untouched. Usable on its own on gc-treasury, "
                             "which ships no mosaic. Refuses (exit 2) when the "
                             "build fails its own gate (overlap failures, mixed or "
                             "missing roll correction, an empty table) -- see "
                             "check_joint_catalog -- or the field's frozen-stage "
                             "astrometry checkpoints (m7, m8) do not pass "
                             "(check_astrometry_checkpoints.py; override as for "
                             "the full path, --allow-registration-fail AND "
                             "ALLOW_REGISTRATION_FAIL=1).")
    parser.add_argument("--joint-catalog-dir", default=None,
                        help="with --joint-catalog: stage this specific build "
                             "directory instead of the newest one under the "
                             "field's 'joint_catalog_root'.")
    parser.add_argument("--external-catalog", action="append", default=[],
                        metavar="PRODUCT=DIR",
                        help="stage an external-tool catalog CANDIDATE directory "
                             "(<product_root>/<YYYY-MM-DD>_<tag>_<kind>/: catalog "
                             "file(s), <file>.prov.json, MANIFEST.json, "
                             "SHA256SUMS) as catalogs/PRODUCT/ of an existing or "
                             "new release, leaving everything else untouched. "
                             "Repeatable. Refuses (exit 2) on a missing "
                             "prov.json, a missing tool or runner tag+sha, any "
                             "'-dirty' version string, a SHA256SUMS mismatch, a "
                             "missing frame/epoch declaration, or a PRODUCT "
                             "already staged in this release -- see "
                             "external_catalog.py. Dry run (gates only) unless "
                             "--stage. Cannot be combined with --exposures-only "
                             "or --joint-catalog.")
    parser.add_argument("--images-only", action="store_true",
                        help="ship mosaics only, no catalogs (e.g. images are internally "
                             "consistent but the catalog/absolute frame is not yet certified)")
    parser.add_argument("--allow-registration-fail", action="store_true",
                        help="stage even if the local-registration failsafe FAILs "
                             "(a band is locally misregistered). DANGEROUS -- only for "
                             "deliberate overrides; ALSO requires ALLOW_REGISTRATION_FAIL=1 "
                             "in the environment. The default refuses to stage.")
    parser.add_argument("--refuse-mixed-generations", action="store_true",
                        help="turn the generation report into a refusal: exit nonzero "
                             f"when the staged science images span more than "
                             f"{GENERATION_SPAN_DAYS:.0f} days of DATE, or more than one "
                             "CRDS_CTX, within an instrument (default: report only)")
    args = parser.parse_args(argv)
    # A frozen release freezes its frames too (issue #1399): a hardlink shares
    # its inode with a pipeline file that some writers rewrite in place.
    copy_exposures = args.copy or args.copy_exposures

    if args.check_exposures:
        version = args.version or latest_staged_version(args.field,
                                                        args.release_root)
        if version is None:
            print(f"No staged release of '{args.field}' under "
                  f"{args.release_root}", file=sys.stderr)
            return 2
        return check_exposures(args.field, version, args.release_root)
    if args.version is None:
        parser.error("--version is required for every path that writes")

    # Granting an ACL on an ALREADY-STAGED release is independent of what is on
    # the pipeline disk, so it runs ahead of discovery and ahead of the dry-run
    # return -- both of which it used to fall into.  It fell into the dry-run
    # return silently ("Dry run", exit 0, release still private); it fell into
    # discovery loudly but for an irrelevant reason, since a release whose
    # inputs have since moved or been cleaned is exactly one that still needs
    # publishing.
    #
    # It sits BELOW the --version guard and below --check-exposures on purpose.
    # Above the guard, `--set-acl` with no `--version` reached
    # `field_release_dir` with None and raised TypeError instead of argparse's
    # error; above --check-exposures, asking for both published the release
    # without ever running the check.  What it does need is the staged tree, so
    # that is what is checked here.
    if args.set_acl and not args.stage:
        staged = field_release_dir(args.field, args.version, args.release_root)
        if not (staged / "MANIFEST.json").is_file():
            print(f"No staged release at {staged} -- nothing to grant access to. "
                  f"Stage it first, or pass --stage to do both.", file=sys.stderr)
            return 1
        set_acl(args.field, args.version, args.release_root, public=args.public)
        return 0

    # ---- EXTERNAL-TOOL CATALOGS -------------------------------------------------------
    # Another add-only path: it adds catalogs/<product>/ and nothing else, so
    # like --exposures-only and --joint-catalog it runs ahead of the mosaic
    # discovery and gates below.  Unlike them it is a dry run without --stage.
    if args.external_catalog:
        if args.exposures_only or args.joint_catalog:
            print("--external-catalog is its own staging step; run it separately "
                  "from --exposures-only / --joint-catalog.", file=sys.stderr)
            return 2
        try:
            requests = [external_catalog.parse_product_arg(text)
                        for text in args.external_catalog]
        except ValueError as err:
            parser.error(f"--external-catalog: {err}")
        products = [product for product, _ in requests]
        if len(set(products)) != len(products):
            parser.error("--external-catalog: a PRODUCT is named twice")
        # Gate every candidate before staging any, so one bad candidate does
        # not leave the release with only some of the products asked for.
        try:
            for product, directory in requests:
                stage_external_catalog(args.field, args.version,
                                       args.release_root, product, directory,
                                       allow_older=args.allow_older_version,
                                       dry_run=True)
        except (ExternalCatalogGateError, FrozenReleaseError) as err:
            print(f"\nREFUSING TO STAGE external catalog(s) for '{args.field}': "
                  f"{err}", file=sys.stderr)
            return 2
        if not args.stage:
            for product, directory in requests:
                print(f"Dry run: {directory} passes the external-catalog gates; "
                      f"--stage would copy it to "
                      f"{external_product_dir(args.field, args.version, args.release_root, product)}.")
            print("Nothing was written.  Re-run with --stage to write it.")
            return 0
        for index, (product, directory) in enumerate(requests):
            # The first product writes MANIFEST.json; the field's own frozen-
            # version guard would then refuse the second, which this same
            # invocation was already cleared to write.
            try:
                field_dir, summary = stage_external_catalog(
                    args.field, args.version, args.release_root, product,
                    directory,
                    allow_older=args.allow_older_version or index > 0)
            except (ExternalCatalogGateError, FrozenReleaseError, OSError) as err:
                print(f"\nREFUSING TO STAGE external catalog '{product}' for "
                      f"'{args.field}': {err}", file=sys.stderr)
                return 2
            print(f"Staged external catalog '{product}' "
                  f"({len(summary['files']) + 1} file(s), candidate "
                  f"{summary['candidate']}) into {field_dir / 'catalogs' / product}.")
        print("Images, exposures and other catalogs unchanged.")
        return 0

    # ---- LISTED-SOURCE GATE ---------------------------------------------------------
    # `nircam`/`miri` entries are curated by hand, so an absent one means the config is
    # stale -- most often because the m2 astrometry checkpoint quarantined the product
    # to `..._im0_badastrom.fits` after correcting an offsets table. Dropping it quietly
    # (the old behaviour) ships a release that is simply short that band, with nothing
    # printed: sickle's F210M was in exactly that state on 2026-08-05. Refuse, and name
    # the quarantined sibling so the operator can see what took the file. There is
    # deliberately no override -- the fix is a one-line config edit, not a flag.
    # Handled before everything below: this path adds no mosaic and makes no
    # mosaic decision, so the gates that decide which mosaics ship have nothing
    # to rule on. Running them anyway would refuse a field whose ALREADY-STAGED
    # release is exactly what is being added to (arches: F212N has no live
    # mosaic, so the listed-source gate refuses the field while its published
    # v1.2 tree sits there gated and frozen).
    if args.exposures_only and args.joint_catalog:
        # The two add-only paths each return as soon as they finish, so this
        # combination used to stage the exposures and silently drop the
        # catalog (gc-treasury v1.9, #1104).  Refuse before anything is written.
        print("--exposures-only and --joint-catalog are two separate staging "
              "steps; run them as two invocations (either order), e.g.\n"
              f"  stage_release.py --field {args.field} --version {args.version} "
              f"--joint-catalog [--joint-catalog-dir DIR] --stage\n"
              f"  stage_release.py --field {args.field} --version {args.version} "
              f"--exposures-only [--exposures-from-disk] --stage",
              file=sys.stderr)
        return 2
    if args.exposures_only and not args.stage:
        # `--help` promises a dry run by default.  This path used to write the
        # release tree regardless (#1104).
        field_dir = field_release_dir(args.field, args.version, args.release_root)
        print(f"Dry run: --exposures-only would add detector-frame exposures to "
              f"{field_dir}"
              f"{' (enumerated from the pipeline directories)' if args.exposures_from_disk else ''}"
              f"{' as frozen copies' if copy_exposures else ' as hardlinks'}"
              f".  Nothing was written.  Re-run with --stage to write it.")
        return 0
    if args.exposures_only:
        # The frozen-version guard runs HERE too, not only on the full staging
        # path below. Adding an exposures/ tree and an astrometry/ table to a
        # published version is still writing into it: it rewrites MANIFEST.json,
        # README.md and CHECKSUMS.sha256 of a release whose checksums are cited.
        try:
            field_dir, n = stage_exposures_only(
                args.field, args.version, args.release_root,
                from_disk=args.exposures_from_disk,
                allow_older=args.allow_older_version,
                copy=copy_exposures)
        except (JointCatalogGateError, FrozenReleaseError,
                exposure_bundle.ExposureCopyError) as err:
            print(f"\n{err}", file=sys.stderr)
            return 2
        if field_dir is None:
            return 2
        if not n:
            return 1
        print(f"Added {n} detector-frame exposures "
              + ("(frozen copies, checksummed)" if copy_exposures
                 else "(linked, not checksummed)")
              + f" to {field_dir}. Mosaics and catalogs unchanged.")
        return 0

    # ---- JOINT CATALOG (gc-treasury) -------------------------------------------------
    # Same shape as --exposures-only above: this path adds ONE product (the
    # all-tile joint NIRCam catalog) to an existing or new release and touches
    # nothing else, so it runs ahead of the mosaic-oriented discovery and gates
    # below, which have nothing to say about a field that ships no mosaic.
    if args.joint_catalog:
        # The checkpoint gate inside `stage_joint_catalog` takes the same
        # two-factor override as the full path below: the flag alone is
        # refused, so a red gate cannot be turned green with one argument.
        ckpt_override = (args.allow_registration_fail
                         and os.environ.get("ALLOW_REGISTRATION_FAIL") == "1")
        if args.allow_registration_fail and not ckpt_override:
            print("\nREFUSING TO STAGE: --allow-registration-fail also requires "
                  "ALLOW_REGISTRATION_FAIL=1 in the environment. This override "
                  "bypasses the astrometry checkpoint gate -- only set it with a "
                  "written justification.", file=sys.stderr)
            return 2
        try:
            field_dir, n = stage_joint_catalog(
                args.field, args.version, args.release_root,
                build_dir=args.joint_catalog_dir,
                allow_older=args.allow_older_version,
                allow_checkpoint_fail=ckpt_override)
        except (JointCatalogGateError, FrozenReleaseError) as err:
            print(f"\nREFUSING TO STAGE the joint catalog for '{args.field}': "
                  f"{err}", file=sys.stderr)
            return 2
        print(f"Staged the joint catalog ({n} file(s)) into {field_dir}. "
              f"Images, exposures and any other catalogs unchanged.")
        return 0

    missing = []
    exposure_problems = []
    items = build_manifest(args.field, args.version, images_only=args.images_only,
                           missing=missing, exposures=not args.no_exposures,
                           exposure_problems=exposure_problems)
    if exposure_problems:
        # Reported, never a refusal -- see build_manifest.  Printed before the
        # manifest so it is not lost under a long file list.
        print(f"\nEXPOSURE PROVENANCE: could not establish the detector-frame input "
              f"list for {len(exposure_problems)} shipped mosaic(s); their frames are "
              f"NOT offered (the mosaics themselves are unaffected):")
        for problem in exposure_problems:
            print(f"    - {problem}")
    if missing:
        print(f"\nREFUSING TO STAGE '{args.field}': {len(missing)} explicitly-listed "
              f"source file(s) are not on disk. Staging would ship a release that is "
              f"silently short those bands:", file=sys.stderr)
        for entry in missing:
            print(f"    - {entry}", file=sys.stderr)
        print("  Point the field's `nircam`/`miri` entry at the current product, or "
              "re-drizzle the missing one, then re-run.", file=sys.stderr)
        return 2
    if not items:
        print(f"No deliverables discovered for field '{args.field}'.", file=sys.stderr)
        return 1

    # ---- SUPERSEDED-SOURCE GATE ----------------------------------------------------
    # A mosaic the pipeline has already quarantined as bad-astrometry must never
    # enter a release. Cloud C shipped six of them for weeks: staged 2026-07-10,
    # superseded by the 2026-07-12 astrometry fix, still on the page in August --
    # presented as evidence that the astrometry is sound.
    #
    # Deliberately called with NO recorded size, so this sees only the RENAME
    # while the page also withholds sources REBUILT since staging.  The
    # asymmetry is the point and not an oversight: there is nothing to compare
    # against at staging time -- the size is recorded BY this run, from the file
    # it is about to copy, so a rebuilt source is simply the current one and is
    # exactly what should be staged.  The size check only becomes meaningful
    # once a manifest exists to disagree with.
    #
    # Exposures are exempt, for two reasons that point the same way.  The
    # checkpoint quarantines MOSAICS, not detector frames -- there is no
    # `*_im0_badastrom.fits` twin of a `_crf` to find -- so the check has no
    # signal to give here; and each glob over a pipeline directory holding tens
    # of thousands of entries, times several thousand frames, would cost minutes
    # to establish that.  The frames are covered by the mosaic they came from:
    # `parent_dest` withholds them wherever it is withheld.
    stale = [it for it in items
             if it["category"] != exposure_bundle.EXPOSURE_CATEGORY
             and release_freshness.source_state(it["src"]) != release_freshness.LIVE]
    if stale:
        print(f"\nREFUSING TO STAGE '{args.field}': {len(stale)} product(s) have no "
              f"live source -- the pipeline has superseded or removed them since "
              f"they were produced:", file=sys.stderr)
        for it in stale[:10]:
            print(f"  {release_freshness.source_state(it['src']):11s} {it['src']}",
                  file=sys.stderr)
        if len(stale) > 10:
            print(f"  ... and {len(stale) - 10} more", file=sys.stderr)
        print("Re-run the reduction so current mosaics exist, then stage.",
              file=sys.stderr)
        return 2

    print_manifest(items)

    # ---- GENERATION-SPAN REPORT -----------------------------------------------------
    # Everything shipped for a field should come from one reduction generation. A band
    # four months older than its neighbours is obvious afterwards and invisible at the
    # time -- v1.1 shipped sickle that way -- so make it visible before the copy.
    print("GENERATION CHECK (staged science images, per instrument):")
    span_complaints = check_generation_span(items)
    if span_complaints:
        for complaint in span_complaints:
            print(f"  MIXED GENERATIONS: {complaint}")
        if args.refuse_mixed_generations:
            print(f"\nREFUSING TO STAGE '{args.field}': the staged science images are "
                  f"not from a single reduction generation (see above). Re-drizzle the "
                  f"lagging band(s) so the whole field comes from one run, or drop "
                  f"--refuse-mixed-generations to stage anyway.", file=sys.stderr)
            return 2
        print("  (report only; pass --refuse-mixed-generations to make this a refusal)")

    # ---- MERGED-VS-MODULE GENERATION REPORT ------------------------------------------
    # The span check above compares the staged bands against EACH OTHER, so a merged
    # mosaic that is one generation behind its own nrca/nrcb siblings passes it with a
    # span of zero.  The merged mosaic is the only product carrying the inter-module
    # seam, so a stale one ships a seam built from modules this release does not
    # contain (#256).
    print("MERGED-VS-MODULE GENERATION CHECK:")
    merged_complaints = check_merged_mosaic_generation(items)
    if merged_complaints:
        for complaint in merged_complaints:
            print(f"  STALE MERGED MOSAIC: {complaint}")
        if args.refuse_mixed_generations:
            print(f"\nREFUSING TO STAGE '{args.field}': a staged merged mosaic predates "
                  f"the per-module mosaics it combines (see above), so its inter-module "
                  f"seam describes a previous generation. Re-drizzle with "
                  f"`module='merged'`, or drop --refuse-mixed-generations to stage "
                  f"anyway.", file=sys.stderr)
            return 2
        print("  (report only; pass --refuse-mixed-generations to make this a refusal)")

    # ---- DESTREAK-GENERATION GATE (BLOCKING) -------------------------------------------
    # A NIRCam mosaic whose members mix destreak generations has a sky-level step at
    # the boundary between them (brick 1182 o004: several MJy/sr between the module
    # halves).  Unlike the two reports above this is not gated behind
    # --refuse-mixed-generations: the mosaic is wrong, not merely stale.
    print("DESTREAK GENERATION CHECK (members each staged NIRCam mosaic was drizzled from):")
    destreak_complaints = check_destreak_generation(items)
    if destreak_complaints:
        for complaint in destreak_complaints:
            print(f"  MIXED DESTREAK GENERATIONS: {complaint}")
        print(f"\nREFUSING TO STAGE '{args.field}': {len(destreak_complaints)} staged "
              f"NIRCam mosaic(s) were drizzled from detector frames of more than one "
              f"destreak generation (see above), so the mosaic has a sky-level step "
              f"between them. Regenerate every module of the band from _cal "
              f"(destreak overwrites) and re-drizzle; check the regen job was not "
              f"submitted with a comma list inside --export (MODULES=nrca,nrcb "
              f"arrives as MODULES=nrca).", file=sys.stderr)
        return 2

    if not args.stage:
        if copy_exposures:
            # Report now what --stage would refuse on, rather than after the
            # gates have run for an hour.
            need = sum(it["size_bytes"] or 0 for it in items
                       if args.copy
                       or it["category"] == exposure_bundle.EXPOSURE_CATEGORY)
            target = field_release_dir(args.field, args.version, args.release_root)
            try:
                room = exposure_bundle.check_copy_space(target, need)
                print(f"Copy space: {human_size(need)} to copy, "
                      f"{human_size(room['free'])} free, "
                      f"{human_size(room['reserve'])} kept in reserve -- fits.")
            except exposure_bundle.ExposureCopyError as err:
                print(f"--stage would REFUSE: {err}")
        print("Dry run. Re-run with --stage to build the release tree.")
        return 0

    # ---- FROZEN-VERSION GUARD -------------------------------------------------------
    # A published version is frozen: people cite its checksums.  Staging into one
    # rewrites files under a fresh `built` timestamp with no record that it
    # happened.  Refuse to target anything older than the newest version on disk
    # unless that is explicitly what is wanted.
    # `why` is what the guard actually decided; printing hardcoded ordering text
    # instead told the operator the wrong reason -- refusing v1.3 on the
    # field-manifest branch read "it is older than the newest release on disk
    # ('v1.3-2026.08')", i.e. older than itself. And `max(existing)` was left in
    # a branch that no longer implies `existing` is non-empty: the
    # field-manifest leg can refuse with no `v*` directory present at all, which
    # raises `ValueError: max() iterable argument is empty`. Both go away by
    # using the reason the guard returned.
    refuse, why = refuse_older_version(args.version, args.release_root,
                                       args.allow_older_version, args.field)
    if refuse:
        print(f"\nREFUSING TO STAGE into {why}, and a published version is frozen "
              f"-- its checksums are cited. Stage into a new version, or pass "
              f"--allow-older-version if re-cutting it is intended.",
              file=sys.stderr)
        return 2

    # ---- LOCAL-REGISTRATION GATE ----------------------------------------------------
    # A field-average astrometry check passes over a LOCALIZED several-arcsec seam
    # misregistration in one band (brick 1182 F115W, 2026-07: 1.8" visit-seam junk,
    # bulk ~0). Before staging, run the spatially-resolved cross-band + own-catalog
    # failsafe over every band; REFUSE to stage if any band FAILs. This makes that
    # corruption unable to reach a release by construction.
    # The override is deliberately hard to reach: --allow-registration-fail ALONE is
    # not enough, it also requires ALLOW_REGISTRATION_FAIL=1 in the environment. This
    # stops an agent from flipping a red gate green with a single flag (the exact
    # failure mode that keeps letting 4" astrometry into releases).
    override = args.allow_registration_fail and os.environ.get("ALLOW_REGISTRATION_FAIL") == "1"
    if args.allow_registration_fail and not override:
        print("\nREFUSING TO STAGE: --allow-registration-fail also requires "
              "ALLOW_REGISTRATION_FAIL=1 in the environment. This override bypasses "
              "the astrometry failsafe -- only set it with a written justification.",
              file=sys.stderr)
        return 2
    # Positive record of the continuity gate's outcome, written to MANIFEST.json so
    # a manifest with no waiver is not ambiguous (clean vs gate-skipped vs
    # overridden). Set to a definite value on every path.
    continuity_gate = "skipped(override)" if override else None
    mosaic_sky_gate = (skipped_by_master_override_record() if override else None)
    # `withheld` is assigned by `gate_by_instrument` INSIDE the gate block, and
    # the block is what `override` skips -- so on the override path the name
    # was never bound and `main` raised UnboundLocalError at the `stage()`
    # call, before copying a single file.  The override has therefore never
    # actually worked: every use of --allow-registration-fail +
    # ALLOW_REGISTRATION_FAIL=1 died here.  Nothing is withheld when no gate
    # ran, so an empty mapping is the honest value.
    withheld = {}
    if override:
        print("\nMOSAIC SKY-REGISTRATION CHECK: SKIPPED by --allow-registration-fail + "
              "ALLOW_REGISTRATION_FAIL=1; reason: "
              + mosaic_sky_gate["override"]["reason"] + ". Recorded in MANIFEST.json "
              "(`mosaic_sky_gate`, override.used).", flush=True)
    if not override:
        gate = Path(__file__).with_name("registration_failsafes.py")
        gate_cmd = [sys.executable, str(gate), "--field", args.field, "--scan"]
        if args.images_only:   # image-only: gate on cross-band image consistency, not own-catalog
            gate_cmd.append("--images-only")
        rc = subprocess.run(gate_cmd).returncode
        if rc == 1:
            print(f"\nREFUSING TO STAGE '{args.field}': local-registration failsafe FAILED "
                  f"-- a band's mosaic is locally misregistered vs the other bands / its own "
                  f"catalog (see the scan output above). Fix the reduction, or override with "
                  f"--allow-registration-fail AND ALLOW_REGISTRATION_FAIL=1 (dangerous).",
                  file=sys.stderr)
            return 2
        if rc == 2:
            print(f"\nREFUSING TO STAGE '{args.field}': local-registration failsafe could "
                  f"NOT VERIFY the field (see the UNVERIFIED lines above) -- e.g. a band "
                  f"with no merged mosaic in a field whose modules overlap, so that band's "
                  f"inter-module seam was never checked. An unverified band is not a passing "
                  f"band: produce the missing mosaic, or override with "
                  f"--allow-registration-fail AND ALLOW_REGISTRATION_FAIL=1 (dangerous).",
                  file=sys.stderr)
            return 2
        if rc != 0:
            # Fail CLOSED: a failsafe that cannot run is NOT a passing failsafe.
            print(f"\nREFUSING TO STAGE '{args.field}': registration failsafe could not run "
                  f"(rc={rc}); cannot confirm astrometry. Fix the failsafe, or override with "
                  f"--allow-registration-fail AND ALLOW_REGISTRATION_FAIL=1 (dangerous).",
                  file=sys.stderr)
            return 2

        # Reference-free inter-frame overlap gate (added 2026-07-12). The
        # registration failsafe above matches the mosaic vs its OWN catalog -- both
        # derive from the same _crf frames, so a per-visit residual is
        # self-referential and cancels (brick-1182 F200W seam: ~90 mas visit-001
        # residual doubled every star in the overlap, yet mosaic-vs-catalog read
        # ~0). Only a reference-free frame-vs-frame check sees it.  (Applies to
        # --images-only too: it reads the crf frames, not catalogs.)
        overlap_gate = Path(__file__).with_name("check_interframe_overlap.py")
        overlap_cmd = [sys.executable, str(overlap_gate),
                       "--field", args.field, "--scan"]
        # Scope the reference-free gate to THIS release's observations so stray
        # crf from other programs in a shared target dir (the brick dir also
        # holds 2221 o002 = cloudc frames) cannot pollute the frame-vs-frame
        # verdict.  Derived from proposal_prefix (proposal-aware); the gate also
        # self-derives from the released mosaics when this is not passed.
        rel_obs = _release_observations(FIELDS[args.field])
        if rel_obs:
            overlap_cmd += ["--observations", ",".join(sorted(rel_obs))]
        # Pass the field's Gaia/VIRAC2 refcat so the gate can resolve pairs its
        # reference-free layer cannot measure -- a sparse / thin inter-module
        # overlap (2221 nrca-long|nrcb-long) has 0 mutual-coverage tiles, so the
        # frame-vs-frame pooled histogram is unreliable there; the same-star
        # residual map vs VIRAC2 is the authoritative arbiter (fail-closed still
        # applies if the refcat is missing).
        overlap_refcat = overlap_arbiter_refcat(args.field)
        overlap_fallback = internal_arbiter_refcat(args.field)
        if overlap_refcat:
            overlap_cmd += ["--refcat", overlap_refcat]
        if overlap_fallback:
            overlap_cmd += ["--fallback-refcat", overlap_fallback]
        if not overlap_refcat and not overlap_fallback:
            # Said BEFORE the gate runs, because the consequence is a refusal
            # further down that names the pair rather than the missing list.
            print(f"  no overlap arbiter star list for '{args.field}' "
                  f"(OVERLAP_ARBITER_REFCAT / FRAME_REFCAT, and no merged "
                  f"catalogue on disk) -- any pair whose "
                  f"footprints overlap too thinly to compare frame-against-frame "
                  f"will stay unmeasurable and block staging", flush=True)
        elif overlap_fallback:
            # The two slots do different jobs and only one of them can refuse
            # the field, so say which list is in which.
            print(f"  overlap arbiter for '{args.field}': "
                  + (f"{os.path.basename(overlap_refcat)} (registered), with "
                     if overlap_refcat else "no registered list, so ")
                  + f"{os.path.basename(overlap_fallback)} -- this field's own "
                    f"merged photometry -- as the last resort for a pair that "
                    f"list cannot settle.  The last-resort list tie-breaks "
                    f"pairs, where it cancels out of the two groups' "
                    f"difference; it is never used for the absolute frame and "
                    f"is not opened unless a pair is left open.", flush=True)
        # PER INSTRUMENT: see `gate_by_instrument`.
        items, withheld, refusal = gate_by_instrument(
            args.field, items,
            lambda instrument: subprocess.run(
                overlap_cmd + ["--instrument", instrument]).returncode)
        if refusal:
            print(f"\n{refusal}", file=sys.stderr)
            return 2

        # ---- FROZEN-STAGE ASTROMETRY CHECKPOINT GATE ----------------------------------
        # The frozen stages (m3+) and the m7 cross-filter check now RECORD a
        # failure instead of raising inside the chain
        # (ASTROM_CHECKPOINT_ENFORCE=release, the default).  That is only
        # defensible because the stop moved HERE rather than disappearing: this
        # refuses any field carrying a checkpoint record with passed=false, and
        # it fails closed on records it cannot read and on a field that has none.
        ckpt_gate = Path(__file__).with_name("check_astrometry_checkpoints.py")
        ckpt_cmd = [sys.executable, str(ckpt_gate), "--field", args.field, "--scan"]
        if rel_obs:
            ckpt_cmd += ["--observations", ",".join(sorted(rel_obs))]
        # Which stages' products this release actually SHIPS, from the items'
        # own iteration tokens (`resbgsub_m7` -> m7).  A frozen-stage failure at
        # a stage that is NOT shipped, which a LATER stage of the same chain
        # measured as passing, describes an intermediate nobody downloads --
        # brick's m5/F200W, answered by m6 and m7 (issue #258).  Declaring
        # nothing supersedes nothing, so a caller that cannot say stays strict.
        shipped_stages = sorted({m.group(0) for m in
                                 (re.search(r"m\d+$", str(it.get("iteration") or ""))
                                  for it in items) if m})
        if shipped_stages:
            ckpt_cmd += ["--shipped-stages", ",".join(shipped_stages)]
        rc = subprocess.run(ckpt_cmd).returncode
        if rc == 1:
            print(f"\nREFUSING TO STAGE '{args.field}': a frozen-stage astrometry "
                  f"checkpoint FAILED (see above). The chain was allowed to finish so "
                  f"the products exist to diagnose from; the field still does not ship. "
                  f"Fix the astrometry and re-run the affected stages, or override with "
                  f"--allow-registration-fail AND ALLOW_REGISTRATION_FAIL=1 (dangerous).",
                  file=sys.stderr)
            return 2
        if rc == 3:
            print(f"\nREFUSING TO STAGE '{args.field}': no astrometry checkpoint records "
                  f"for this field/observation set. A field that never ran the checkpoint "
                  f"is unverified, not verified. Run the cataloging chain, or override "
                  f"with --allow-registration-fail AND ALLOW_REGISTRATION_FAIL=1.",
                  file=sys.stderr)
            return 2
        if rc != 0:
            print(f"\nREFUSING TO STAGE '{args.field}': the astrometry checkpoint gate "
                  f"could not run (rc={rc}); cannot confirm the frozen-stage astrometry.",
                  file=sys.stderr)
            return 2

        # ---- SAME-RUN GATE: image <-> catalog provenance -------------------------------
        # When a release ships BOTH images and per-filter catalogs, they MUST come from
        # the same pipeline/cataloging run. We enforce it directly: each shipped science
        # image must agree with its shipped per-filter catalog to < SAME_RUN_TOL_MAS. A
        # mismatch = different runs (different astrometric solutions) -> refuse. (Skipped
        # for --images-only, which ships no catalogs.)
        if not args.images_only:
            print("\nSAME-RUN CHECK (shipped image <-> shipped catalog):")
            fails = check_image_catalog_match(items)
            if fails:
                detail = "; ".join(_same_run_detail(key, off) for key, off in fails)
                print(f"\nREFUSING TO STAGE '{args.field}': image<->catalog SAME-RUN check "
                      f"FAILED (> {SAME_RUN_TOL_MAS:.0f} mas): {detail}. The shipped image "
                      f"and catalog are from DIFFERENT runs (different astrometric "
                      f"solutions) and must not be released together. Rebuild both from one "
                      f"run, or override with --allow-registration-fail AND "
                      f"ALLOW_REGISTRATION_FAIL=1 (dangerous).", file=sys.stderr)
                return 2

        # ---- ABSOLUTE-FRAME GATE: catalogs on the Gaia(DR3)=VIRAC2 frame ----------------
        # A catalog reduced against a deprecated crowdsource/VVV/2MASS refcat is ~20-90 mas
        # off Gaia (the frame that hit the NIRSpec 6927 MSA plan). Enforce astrometrically:
        # each shipped catalog's bulk offset vs the field's Gaia-tied refcat must be < tol.
        if not args.images_only:
            print("\nABSOLUTE-FRAME CHECK (shipped catalog <-> Gaia-tied refcat):")
            frame_fails = check_catalog_on_frame(items, args.field)
            if frame_fails is None:
                print(f"  no Gaia refcat mapped for '{args.field}' in FRAME_REFCAT -- "
                      f"cannot enforce the frame gate; add its refcat to enforce.")
            elif frame_fails:
                detail = "; ".join(f"{f}{('/' + o) if o else ''}: {v:.0f} mas"
                                   for (f, o), v in frame_fails)
                print(f"\nREFUSING TO STAGE '{args.field}': catalog(s) OFF the Gaia/VIRAC2 "
                      f"frame (> {FRAME_TOL_MAS:.0f} mas): {detail}. A ~1-pixel bulk offset "
                      f"means the catalog is on a deprecated crowdsource/VVV/2MASS frame, not "
                      f"Gaia -- it must be re-anchored + re-reduced before release. Override "
                      f"only with --allow-registration-fail AND ALLOW_REGISTRATION_FAIL=1.",
                      file=sys.stderr)
                return 2

        # ---- PHOTOMETRIC-CONTINUITY GATE: saturated-star flux scale ---------------------
        # The astrometric gates above cannot see a catalog whose saturated-star or
        # sub-floor-strip photometry sits on a different FLUX scale (detached CMD
        # clouds, degenerate-color drift -- the 2026-07 satstar failure class). Enforce
        # the executable certifiers on the shipped combined merged table. Same
        # hard-to-reach override as the astrometry gates.
        if not args.images_only:
            print("\nPHOTOMETRIC-CONTINUITY CHECK (saturation boundary + degenerate pairs):")
            cont_fails = check_photometric_continuity(items)
            if cont_fails is None:
                print("  no combined merged table shipped -- cannot enforce the "
                      "continuity gate.")
                continuity_gate = "not_enforced(no-merged-table)"
            elif cont_fails:
                detail = "; ".join(cont_fails)
                print(f"\nREFUSING TO STAGE '{args.field}': photometric-continuity "
                      f"certification FAILED (>= {CONTINUITY_TOL_MAG:.2f} mag): {detail}. "
                      f"Saturated-star / sub-floor photometry is on a different flux scale "
                      f"than normal photometry -- the CMD breaks at the saturation "
                      f"boundary. Re-catalog with the satstar channel fixes, or override "
                      f"with --allow-registration-fail AND ALLOW_REGISTRATION_FAIL=1.",
                      file=sys.stderr)
                return 2
            else:
                continuity_gate = ("waived" if any(it.get("continuity_waivers")
                                                   for it in items) else "passed")
        else:
            continuity_gate = "not_applicable(images-only)"

        # ---- MOSAIC SKY-REGISTRATION GATE: every product vs the reference catalog ---------
        # Last of the gates because it is the slow one (minutes per large mosaic when
        # no stored record is fresh); the cheap refusals above come first.  Run
        # `check_mosaic_sky_registration.py --field <f> --scan` as a SLURM job ahead of
        # staging and this reuses its records (keyed on the products' sha256).
        print("\nMOSAIC SKY-REGISTRATION CHECK (every product vs the reference catalog, "
              "per region):", flush=True)
        items, sky_withheld, sky_refusal, mosaic_sky_gate = gate_mosaic_sky(
            args.field, items,
            lambda instrument, products: run_mosaic_sky_gate(args.field, products))
        if sky_refusal:
            print(f"\n{sky_refusal}", file=sys.stderr)
            return 2
        withheld = {**withheld, **sky_withheld}

    mode = "copy" if args.copy else "symlink"
    field_dir, rc = stage_or_refuse(
        items, args.field, args.version, args.release_root, mode,
        not args.no_checksum, continuity_gate=continuity_gate,
        allow_older=args.allow_older_version,
        withheld_instruments=withheld or None, copy_exposures=copy_exposures,
        mosaic_sky_gate=mosaic_sky_gate)
    if rc:
        return rc
    # Broken out rather than reported as one total: "222 files (mode: copy)"
    # reads as 222 frozen copies when 216 of them are symlinks that --copy did
    # not apply to, which is the one thing about this tree an operator must not
    # misread.
    staged_exposures = [it for it in items
                        if it["category"] == exposure_bundle.EXPOSURE_CATEGORY]
    n_exposures = len(staged_exposures)
    exp_mode = exposure_bundle.link_mode_summary(staged_exposures)
    print(f"Staged {len(items) - n_exposures} deliverables into {field_dir} "
          f"(mode: {mode})"
          + ((f", plus {n_exposures} detector-frame exposures (frozen copies, "
              f"checksummed)." if exp_mode == "copy" else
              f", plus {n_exposures} detector-frame exposures "
              f"({exp_mode} links, not checksummed).") if n_exposures else "."))

    if args.set_acl:
        set_acl(args.field, args.version, args.release_root, public=args.public)

    if args.print_urls:
        print("\nDownload URLs:")
        for it in items:
            print(it["url"])

    return 0


if __name__ == "__main__":
    sys.exit(main())

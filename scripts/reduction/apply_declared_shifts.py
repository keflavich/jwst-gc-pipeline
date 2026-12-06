"""Add the declared large per-exposure shifts of one observation to its table.

Reads ``reduction/declared_exposure_shifts.csv`` and inserts the rows that the
field's consensus offsets table does not hold yet.  Dry run unless ``--apply``.
Safe to re-run: a row that already agrees with its declaration is skipped, and a
row that disagrees stops the script without writing anything.

    python scripts/reduction/apply_declared_shifts.py \\
        --basepath /orange/adamginsburg/jwst/gc-treasury \\
        --proposal-id 10678 --field 113 [--apply]

Regenerate the affected frames from ``_cal`` afterwards.
"""
import argparse
import os
import sys

import numpy as np
from astropy.table import Table

from jwst_gc_pipeline.photometry.astrometry_checkpoint import (
    seed_offsets_table_from_consensus, vgroup_key)
from jwst_gc_pipeline.reduction.declared_shifts import (TOLERANCE_ARCSEC,
                                                        load_declared_shifts)

SOURCE = 'declared_exposure_shifts.csv'


def _vgroup(row):
    return vgroup_key(row['Vgroup']) if 'Vgroup' in row.colnames else ''


def plan_rows(table, shifts):
    """Split ``shifts`` into those to insert and those already in ``table``.

    Raises ``SystemExit`` if a row exists with a value other than the declared
    one, or a row for the exposure records no visit group (the writer would
    adopt it): adding to either would sum two shifts.
    """
    missing, present = [], []
    for shift in shifts:
        visit, filtername, exposure, module, vgroup = shift.identity
        rows = [row for row in table
                if str(row['Visit']) == visit
                and str(row['Filter']).upper() == filtername
                and int(row['Exposure']) == exposure
                and str(row['Module']) == module
                and _vgroup(row) in (vgroup, '')]
        if not rows:
            missing.append(shift)
            continue
        cosd = np.cos(np.radians(shift.dec_deg))
        dra = float(rows[0]['dra (arcsec)']) * cosd
        ddec = float(rows[0]['ddec (arcsec)'])
        if (len(rows) > 1 or _vgroup(rows[0]) != vgroup
                or not abs(dra - shift.dra_onsky_arcsec) <= TOLERANCE_ARCSEC
                or not abs(ddec - shift.ddec_onsky_arcsec) <= TOLERANCE_ARCSEC):
            raise SystemExit(
                f"{shift.identity}: the table already holds {len(rows)} row(s), "
                f"first ({dra:+.4f}, {ddec:+.4f})\" on-sky, declared "
                f"({shift.dra_onsky_arcsec:+.4f}, "
                f"{shift.ddec_onsky_arcsec:+.4f})\".  Nothing written; repair "
                f"the table by hand.")
        present.append(shift)
    return missing, present


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--basepath', required=True)
    parser.add_argument('--proposal-id', required=True)
    parser.add_argument('--field', required=True, help='3-digit observation')
    parser.add_argument('--apply', action='store_true')
    args = parser.parse_args(argv)

    path = os.path.join(args.basepath, 'offsets',
                        f'Offsets_JWST_Brick{args.proposal_id}_consensus.csv')
    if not os.path.exists(path):
        raise SystemExit(f"no table {path}")
    prefix = f"jw{int(args.proposal_id):05d}{args.field}"
    shifts = [shift for shift in load_declared_shifts().values()
              if shift.visit.startswith(prefix)]
    if not shifts:
        raise SystemExit(f"no declared shift for {prefix}")

    missing, present = plan_rows(Table.read(path), shifts)
    for shift in present:
        print(f"already in table: {shift.identity}")
    for shift in missing:
        print(f"to add: {shift.identity} ({shift.dra_onsky_arcsec:+.5f}, "
              f"{shift.ddec_onsky_arcsec:+.5f})\" on-sky")
    if not missing:
        return 0
    if not args.apply:
        print("dry run; pass --apply to write")
        return 0
    corrections = [dict(visit=shift.visit, exposure=shift.exposure,
                        module=shift.module, filtername=shift.filtername,
                        vgroup=shift.vgroup,
                        dra_onsky_mas=shift.dra_onsky_arcsec * 1000.0,
                        ddec_onsky_mas=shift.ddec_onsky_arcsec * 1000.0,
                        dec_deg=shift.dec_deg, source=SOURCE)
                   for shift in missing]
    seed_offsets_table_from_consensus(args.basepath, args.proposal_id,
                                      args.field, corrections, stage='declared',
                                      out_path=path)
    print(f"wrote {len(corrections)} row(s) to {path}")
    return 0


if __name__ == '__main__':
    sys.exit(main())

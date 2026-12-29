"""Evidence that a tile catalog was fit on roll-corrected frames (data-qa#346).

Two mechanisms put the field roll into a tile catalog:

* catalog-level: ``astrometry.catalog_roll_correction`` rotates the positions
  of an existing catalog and stamps ``ROLLCCAT``/``ROLLCTAB`` on the tile table;
* frame-level: ``reduction.image_roll_wcs`` (or ``fix_alignment``) rotates the
  image WCS of the exposure frames, and every catalog fit afterwards is born
  rotated.  Nothing is applied to the catalog, so the tile table carries no
  ``ROLLCCAT``.

This module establishes the second case from the files.  A cross-band tile table
records the chain it was built from::

    tile table header  (<band>FILE, <band>FN<i>, VERSION)
      -> per-exposure catalog  (ROLLCORR, ROLLARC, FILENAME)
        -> exposure frame      (SCI ROLLCORR, ROLLARC)

(``<band>`` is the three wavelength digits, e.g. ``212``.)  A tile counts as
rolled at the frame level only if every link holds for every band the table
carries.  Frame headers alone are not enough: a frame rotated after its catalog
was fit reads the same as one rotated before.  The stamp the fit copied into the
per-exposure catalog is the evidence for the positions, and the modification
times show that the files named are the ones that were merged.

A frame's program and observation come from its file name, with ``ROLLVIS`` as
a cross-check.  ``ROLLVIS`` and ``ROLLTAB`` are written by
``image_roll_wcs`` only; frames rolled by ``fix_alignment`` carry neither.
"""
import datetime
import os
import re
from dataclasses import dataclass

from astropy.io import fits

from jwst_gc_pipeline.reduction.image_roll_wcs import _prog_obs_from_name

__all__ = ['FrameRollState', 'InconsistentFrameRollError',
           'UnverifiedInputsError', 'per_exposure_inputs',
           'tile_frame_roll_state']

#: Largest difference between two recordings of one roll angle.
ARC_TOL_ARCSEC = 1e-6
#: Slack on "an input is not newer than the product built from it".
MTIME_SLACK_S = 2.0
#: ``merge_catalogs`` keys each input card on ``<band>`` plus the first four
#: characters of ``fn<i>``, so inputs past ``fn99`` overwrite earlier cards.
MAX_LISTED_INPUTS = 100

_INPUT_KEY_RE = re.compile(r'^(\d{3})FN(\d+)$')
_FLUX_COL_RE = re.compile(r'^flux_jy_f(\d{3})')
_ROLLVIS_RE = re.compile(r'^(\d+)-(\d{3})-')


class InconsistentFrameRollError(ValueError):
    """The per-exposure catalogs behind one tile disagree about the roll: some
    carry it and some do not, or they carry different angles.  Positions
    combined from such inputs do not share a frame."""


@dataclass(frozen=True)
class FrameRollState:
    """``rolled`` with its ``record``, or not rolled with the ``reason``.

    ``inputs_arcsec`` is the angle stamped on every per-exposure catalog that
    was merged into the table, set even when a later link (the frames) does not
    hold; ``None`` when those catalogs carry no roll or cannot be tied to the
    table."""
    rolled: bool
    reason: str = None
    record: dict = None
    inputs_arcsec: float = None


class _Unverified(Exception):
    """One link of the chain does not hold; the message says which."""


class UnverifiedInputsError(RuntimeError):
    """The per-exposure catalogs a tile table was merged from cannot be
    established: one is missing or was rewritten since, or the table does not
    list them."""


def _header(path, ext):
    try:
        return fits.getheader(path, ext)
    except (OSError, IndexError, KeyError) as err:
        raise _Unverified(f'cannot read header {ext!r} of {path}: {err}') from err


def _summary(problems, n=3):
    shown = '; '.join(problems[:n])
    more = len(problems) - n
    return shown + (f'; and {more} more' if more > 0 else '')


def _tile_inputs(tile_path):
    """``(header, {band digits: [per-exposure catalog paths]})`` from the
    table header of a cross-band tile table, after checking that each named
    file predates the product built from it."""
    header = _header(tile_path, 1)
    bands = set()
    for key, value in header.items():
        if key.startswith('TTYPE'):
            m = _FLUX_COL_RE.match(str(value))
            if m:
                bands.add(m.group(1))
    numbered = {}
    for key in header:
        m = _INPUT_KEY_RE.match(key)
        if m:
            numbered.setdefault(m.group(1), []).append((int(m.group(2)), header[key]))
    if not numbered:
        raise _Unverified('the table header names no per-exposure inputs '
                          '(<band>FN<i> cards)')
    unlisted = sorted(bands - set(numbered))
    if unlisted:
        raise _Unverified(f'no per-exposure inputs listed for band(s) {unlisted}')
    full = sorted(band for band, entries in numbered.items()
                  if len(entries) >= MAX_LISTED_INPUTS)
    if full:
        raise _Unverified(f'band(s) {full} list {MAX_LISTED_INPUTS} or more '
                          f'per-exposure inputs; the header may have dropped some')
    version = header.get('VERSION')
    if not version:
        raise _Unverified('the table header carries no VERSION (merge time)')
    try:
        merged_at = datetime.datetime.fromisoformat(str(version).strip()).timestamp()
    except ValueError as err:
        raise _Unverified(f'unreadable VERSION {version!r}') from err

    inputs, problems = {}, []
    for band, entries in sorted(numbered.items()):
        band_file = str(header.get(f'{band}FILE', '')).strip()
        filtername = str(header.get(f'{band}FILT', '')).strip()
        if not band_file or not filtername:
            raise _Unverified(f'band {band}: no {band}FILE/{band}FILT card')
        if not os.path.isfile(band_file):
            raise _Unverified(f'band {band}: per-band catalog {band_file} is missing')
        band_mtime = os.path.getmtime(band_file)
        if band_mtime > merged_at + MTIME_SLACK_S:
            raise _Unverified(f'band {band}: {band_file} was rewritten after the '
                              f'tile table was merged')
        root = os.path.dirname(os.path.dirname(os.path.normpath(band_file)))
        paths = []
        for _, name in sorted(entries):
            name = str(name).strip()
            path = (name if os.path.isabs(name)
                    else os.path.join(root, filtername.upper(), name))
            if not os.path.isfile(path):
                problems.append(f'{path} is missing')
            elif os.path.getmtime(path) > band_mtime + MTIME_SLACK_S:
                problems.append(f'{path} is newer than the per-band catalog '
                                f'that merged it')
            paths.append(path)
        inputs[band] = paths
    if problems:
        raise _Unverified(f'{len(problems)} per-exposure input(s) cannot be tied '
                          f'to this table: {_summary(problems)}')
    return header, inputs


def per_exposure_inputs(tile_path):
    """``{band digits: [per-exposure catalog paths]}`` that the cross-band
    table ``tile_path`` was merged from, as its header lists them.

    The list has one entry per exposure whatever other spellings of the
    exposure's catalog lie in the same directory (``_lblnrca``, ``_lblmerged``,
    none).  Raises :class:`UnverifiedInputsError` when a file is missing, or is
    newer than the product merged from it.
    """
    try:
        _, inputs = _tile_inputs(tile_path)
    except _Unverified as why:
        raise UnverifiedInputsError(f'{tile_path}: {why}') from why
    return inputs


def _catalog_stamps(tile_path, inputs):
    """``(arcsec, [frame paths], [problems])``: the angle every per-exposure
    catalog agrees on, the frames they name, and the catalogs naming none."""
    stamps, frames, problems = {}, [], []
    for paths in inputs.values():
        for path in paths:
            header = _header(path, 1)
            arc = header.get('ROLLARC') if header.get('ROLLCORR') else None
            stamps[path] = None if arc is None else float(arc)
            frame = header.get('FILENAME')
            if frame:
                frames.append(str(frame).strip())
            else:
                problems.append(f'{path} records no FILENAME')
    rolled = {p: a for p, a in stamps.items() if a is not None}
    if not rolled:
        raise _Unverified(f'none of the {len(stamps)} per-exposure inputs '
                          f'carries ROLLCORR/ROLLARC')
    if len(rolled) != len(stamps):
        raw = sorted(p for p, a in stamps.items() if a is None)
        raise InconsistentFrameRollError(
            f'{tile_path}: {len(rolled)} of {len(stamps)} per-exposure inputs '
            f'carry a roll and {len(raw)} do not, e.g. {_summary(raw)}')
    low, high = min(rolled.values()), max(rolled.values())
    if high - low > ARC_TOL_ARCSEC:
        raise InconsistentFrameRollError(
            f'{tile_path}: per-exposure inputs carry different ROLLARC values '
            f'({low} to {high} arcsec)')
    return low, sorted(set(frames)), problems


def _frame_identity(path, header):
    """``(program, observation)`` of a frame, or ``(None, why not)``."""
    from_name = _prog_obs_from_name(os.path.basename(path))
    if from_name is not None:
        from_name = (str(int(from_name[0])), from_name[1])
    rollvis = header.get('ROLLVIS')
    from_card = None
    if rollvis is not None:
        m = _ROLLVIS_RE.match(str(rollvis))
        if not m:
            return None, f'{path}: unreadable ROLLVIS={rollvis!r}'
        from_card = (str(int(m.group(1))), m.group(2))
    if from_name is None and from_card is None:
        return None, (f'{path}: neither the file name nor ROLLVIS gives the '
                      f'program and observation')
    if from_name and from_card and from_name != from_card:
        return None, (f'{path}: ROLLVIS={rollvis!r} disagrees with the file '
                      f'name {from_name}')
    return from_name or from_card, None


def _check_frames(frames, observation, arcsec):
    """Every frame still carries the roll its catalog was fit with."""
    observation = str(observation).lstrip('o')
    programs, tables, dates, modes, problems = set(), set(), [], set(), []
    for path in frames:
        if not os.path.isfile(path):
            problems.append(f'{path} is missing')
            continue
        header = _header(path, 'SCI')
        arc = header.get('ROLLARC')
        if not header.get('ROLLCORR') or arc is None:
            problems.append(f'{path} carries no roll')
            continue
        if header.get('ROLLPEND'):
            problems.append(f'{path}: roll apply left unfinished (ROLLPEND)')
        if abs(float(arc) - arcsec) > ARC_TOL_ARCSEC:
            problems.append(f'{path}: ROLLARC={arc} now, the catalog was fit '
                            f'with {arcsec}')
        identity, why = _frame_identity(path, header)
        if identity is None:
            problems.append(why)
            continue
        if identity[1] != observation:
            problems.append(f'{path} is observation {identity[1]}, not '
                            f'observation {observation}')
            continue
        programs.add(identity[0])
        if header.get('ROLLTAB'):
            tables.add(str(header['ROLLTAB']))
        if header.get('ROLLDATE'):
            dates.append(str(header['ROLLDATE']))
        if header.get('ROLLMODE'):
            modes.add(str(header['ROLLMODE']))
    if problems:
        raise _Unverified(f'{len(problems)} problem(s) in the exposure frames: '
                          f'{_summary(problems)}')
    if len(programs) != 1:
        raise _Unverified(f'the frames name {len(programs)} programs '
                          f'({sorted(programs)})')
    return dict(program=programs.pop(), observation=observation,
                n_frames=len(frames), rolltab=sorted(tables),
                rolldate_first=min(dates) if dates else None,
                rolldate_last=max(dates) if dates else None,
                roll_modes=sorted(modes))


def tile_frame_roll_state(tile_path, observation):
    """Whether the cross-band table ``tile_path`` of ``observation`` was fit on
    roll-corrected frames.

    Returns a :class:`FrameRollState`.  Raises
    :class:`InconsistentFrameRollError` when the inputs that built the table
    disagree about the roll.
    """
    arcsec = None
    try:
        header, inputs = _tile_inputs(tile_path)
        arcsec, frames, unnamed = _catalog_stamps(tile_path, inputs)
        if unnamed:
            raise _Unverified(_summary(unnamed))
        record = _check_frames(frames, observation, arcsec)
    except _Unverified as why:
        return FrameRollState(rolled=False, reason=str(why),
                              inputs_arcsec=arcsec)
    record.update(
        roll_arcsec=arcsec,
        n_catalogs=sum(len(p) for p in inputs.values()),
        inputs_per_band={f'f{band}': len(p) for band, p in inputs.items()},
        merge_version=str(header['VERSION']))
    return FrameRollState(rolled=True, record=record, inputs_arcsec=arcsec)

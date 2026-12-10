"""Refuse to combine detector frames from two destreak generations.

``destreak.destreak`` has had two sky conventions since PR #465:

* ``legacy`` -- no ``DESTRKMD`` keyword.  Written before #465; the per-row
  percentile (the sky) was subtracted, so the frame's pedestal is ~0 and ~10% of
  its pixels are negative.
* ``insitu`` / ``submap`` -- ``DESTRKMD`` in the primary header.  Written after
  #465; the large scales are kept (``insitu``) or a registered background map is
  added back (``submap``).

Both are named ``*_destreak.fits``, so nothing in a file name or an association
tells them apart.  ``destreak.destreak``'s docstring says the generations "must
not be mixed in one mosaic or one catalog"; until this module nothing enforced it.

The case
--------
Brick program 1182, observation 004, NIRCam merged mosaics written 2026-09-01.
The NRCA members carried ``DESTRKMD='insitu'``; the NRCB members carried no
``DESTRKMD`` at all.  The two halves of every mosaic therefore differed by several
MJy/sr (median of the left vs right half: F200W 5.97 vs 2.13, F444W 15.25 vs
4.15), a step at the module boundary that no astrometric gate looks at.

How it got there: a regeneration submitted as
``sbatch --export=ALL,...,MODULES=nrca,nrcb,merged,...`` reached the job as
``MODULES=nrca`` (sbatch splits ``--export`` on commas; see
``scripts/reduction/_refuse_truncated_export.sh``), ran rc=0 on one module, and
left the other module's frames a generation behind.  An ad-hoc script then
redrizzled the merged mosaic from the mixed ``_crf`` set -- outside the pipeline,
which is why the release gate (``stage_release.check_destreak_generation``) reads
the same keyword off the members a staged mosaic was built from.

What counts as mixed
--------------------
More than one of ``submap`` / ``insitu`` / ``legacy`` among the members of ONE
combination.  A set that is uniformly ``legacy`` passes: a pre-#465 field that has
not been re-reduced is internally consistent, and so is a ``do_destreak=False``
run (``_align`` copies of ``_cal``, which carry no ``DESTRKMD``).  The guard is
about mixing, not about age.

Override
--------
``ALLOW_MIXED_DESTREAK_GENERATIONS=1`` (exactly ``1``) lets the pass run, loudly,
printing the justification from ``ALLOW_MIXED_DESTREAK_GENERATIONS_REASON`` or
``NO REASON GIVEN``.  A mosaic made that way will still be refused by the release
gate, which has no override.
"""
import os
import re
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass, field

from astropy.io import fits

SUBMAP = 'submap'
INSITU = 'insitu'
LEGACY = 'legacy'

#: the generations ``destreak_generation`` returns for a header written by this
#: pipeline.  (An unrecognised ``DESTRKMD`` value is returned as itself.)
GENERATIONS = (SUBMAP, INSITU, LEGACY)

OVERRIDE_ENV = 'ALLOW_MIXED_DESTREAK_GENERATIONS'
OVERRIDE_REASON_ENV = OVERRIDE_ENV + '_REASON'

_MODULE_RE = re.compile(r'_(nrc[ab])(?:\d|long)', re.IGNORECASE)

#: file names quoted per generation in a report
N_EXAMPLES = 3


class MixedDestreakGenerationError(RuntimeError):
    """The members of one mosaic/catalog come from more than one destreak generation."""


def destreak_generation(primary_header):
    """The destreak generation recorded in a frame's PRIMARY header.

    ``'submap'`` or ``'insitu'`` from ``DESTRKMD``; ``'legacy'`` when the keyword
    is absent or blank (a frame written before #465).  A ``DESTRKMD`` value this
    code does not know is returned lower-cased as itself rather than folded into
    ``'legacy'``: it is still a distinct generation, so mixing it with another is
    still caught, and the report names it.
    """
    value = primary_header.get('DESTRKMD')
    if value is None:
        return LEGACY
    value = str(value).strip().lower()
    return value or LEGACY


def module_of(path):
    """``'nrca'`` / ``'nrcb'`` from a NIRCam frame's file name, else ``'unknown'``."""
    match = _MODULE_RE.search(os.path.basename(str(path)))
    return match.group(1).lower() if match else 'unknown'


@dataclass
class DestreakCensus:
    """The destreak generation of every readable member of one combination."""

    #: generation -> member paths
    by_generation: dict = field(default_factory=lambda: defaultdict(list))
    #: ``(path, reason)`` for members whose primary header could not be read
    unreadable: list = field(default_factory=list)

    @property
    def n_read(self):
        return sum(len(v) for v in self.by_generation.values())

    @property
    def generations(self):
        return sorted(self.by_generation)

    @property
    def is_mixed(self):
        return len(self.by_generation) > 1

    def by_module(self, generation):
        """``{module: count}`` for one generation, sorted by module."""
        counts = Counter(module_of(p) for p in self.by_generation.get(generation, ()))
        return dict(sorted(counts.items()))

    def summary(self):
        """One line: ``insitu: 48 (nrca=48); legacy: 48 (nrcb=48)``."""
        parts = []
        for gen in self.generations:
            mods = ', '.join(f'{m}={n}' for m, n in self.by_module(gen).items())
            parts.append(f'{gen}: {len(self.by_generation[gen])} ({mods})')
        return '; '.join(parts)

    def examples(self, n=N_EXAMPLES):
        """``{generation: [first n file names]}``."""
        return {gen: [os.path.basename(p) for p in sorted(self.by_generation[gen])[:n]]
                for gen in self.generations}

    def describe(self, label=''):
        """Multi-line report: counts per generation, per module, example files."""
        where = f' in {label}' if label else ''
        lines = [f'{len(self.generations)} destreak generations among the '
                 f'{self.n_read} readable member(s){where}:']
        examples = self.examples()
        for gen in self.generations:
            members = self.by_generation[gen]
            mods = ', '.join(f'{m}={n}' for m, n in self.by_module(gen).items())
            lines.append(f'    {gen:7s} {len(members):4d} file(s)   by module: {mods}')
            for name in examples[gen]:
                lines.append(f'        e.g. {name}')
        return '\n'.join(lines)


def census_destreak_generations(paths):
    """Read each member's PRIMARY header and group the members by generation.

    Only the primary header is read (``fits.getheader``), never the pixels.  A
    member that is missing or unreadable is recorded in ``unreadable`` and left
    out of the vote -- the caller decides whether that matters (Image3 will fail
    on a missing member by itself; the release gate reports it as unverified).
    """
    census = DestreakCensus()
    for path in paths:
        try:
            header = fits.getheader(str(path), 0)
        except (OSError, ValueError) as exc:
            census.unreadable.append((str(path), f'{type(exc).__name__}: {exc}'))
            continue
        census.by_generation[destreak_generation(header)].append(str(path))
    return census


def _override_active(environ):
    return environ.get(OVERRIDE_ENV) == '1'


def assert_single_destreak_generation(paths, label, environ=None):
    """Raise ``MixedDestreakGenerationError`` if ``paths`` span more than one generation.

    ``paths`` are the detector frames one Image3 pass (or one catalog) will
    combine -- the files it will actually READ, i.e. after destreak has replaced
    the association's ``_cal`` names.  ``label`` names the pass in messages.
    Returns the ``DestreakCensus`` so a caller can log it.

    ``ALLOW_MIXED_DESTREAK_GENERATIONS=1`` downgrades the error to a loud warning
    that prints ``ALLOW_MIXED_DESTREAK_GENERATIONS_REASON`` (or ``NO REASON
    GIVEN``).  Exactly ``1``: any other value keeps the guard on.
    """
    environ = os.environ if environ is None else environ
    census = census_destreak_generations(paths)
    if census.unreadable:
        first_path, first_why = census.unreadable[0]
        print(f'destreak generation check ({label}): {len(census.unreadable)} '
              f'member(s) could NOT be read and are not in the vote '
              f'(first: {first_path}: {first_why})', file=sys.stderr, flush=True)
    if not census.is_mixed:
        gen = census.generations[0] if census.generations else 'n/a'
        print(f'destreak generation check ({label}): {census.n_read} member(s), '
              f'all {gen}', flush=True)
        return census

    report = census.describe(label)
    advice = (
        'The generations differ in sky level (legacy frames had the sky '
        'subtracted to ~0; insitu/submap keep it), so a mosaic or catalog of '
        'both carries a step at the boundary.  Regenerate the lagging '
        "frames from _cal (destreak overwrites), for ALL modules of the "
        'band, then re-run.  If the job was submitted with '
        '`--export=...,MODULES=nrca,nrcb,...` the comma list was truncated '
        'by sbatch; see scripts/reduction/_refuse_truncated_export.sh.')
    if _override_active(environ):
        reason = environ.get(OVERRIDE_REASON_ENV) or 'NO REASON GIVEN'
        print('!' * 78, file=sys.stderr)
        print(f'WARNING: {OVERRIDE_ENV}=1 -- proceeding with MIXED destreak '
              f'generations ({label}).', file=sys.stderr)
        print(report, file=sys.stderr)
        print(f'  reason ({OVERRIDE_REASON_ENV}): {reason}', file=sys.stderr)
        print('  The release gate (stage_release.check_destreak_generation) has '
              'no override and will refuse a mosaic built this way.',
              file=sys.stderr)
        print('!' * 78, file=sys.stderr, flush=True)
        return census
    raise MixedDestreakGenerationError(
        f'{label}: refusing to combine mixed destreak generations.\n{report}\n'
        f'{advice}\n'
        f'To override (the release gate will still refuse the product): '
        f'{OVERRIDE_ENV}=1 with a justification in {OVERRIDE_REASON_ENV}.')

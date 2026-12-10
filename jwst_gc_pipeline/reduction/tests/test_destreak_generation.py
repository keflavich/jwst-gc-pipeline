"""Image3 must not combine frames from two destreak generations.

``destreak.destreak`` has two sky conventions since PR #465: frames written before
it carry no ``DESTRKMD`` (the sky was subtracted to ~0), frames written after carry
``'insitu'`` or ``'submap'`` (the sky is kept).  Both are named ``*_destreak.fits``.

Brick 1182 o004's merged mosaics (2026-09-01) were drizzled from NRCA frames with
``DESTRKMD='insitu'`` and NRCB frames with none, so the two halves differed by
several MJy/sr (median left vs right half: F200W 5.97 vs 2.13, F444W 15.25 vs
4.15).  ``destreak.py`` documented that the generations "must not be mixed", and
nothing enforced it.

Every test runs on tiny synthetic FITS files in ``tmp_path``; nothing reads the
archive and ``jwst`` is not imported.
"""
import ast
import pathlib

import numpy as np
import pytest
from astropy.io import fits

from jwst_gc_pipeline.reduction import destreak_generation as dg
from jwst_gc_pipeline.reduction.destreak_generation import (
    MixedDestreakGenerationError, assert_single_destreak_generation,
    census_destreak_generations, destreak_generation, module_of)


def _frame(directory, name, mode=None):
    """A one-pixel frame whose primary header carries ``DESTRKMD=mode`` (or not)."""
    primary = fits.PrimaryHDU()
    if mode is not None:
        primary.header['DESTRKMD'] = mode
    sci = fits.ImageHDU(np.zeros((2, 2), dtype='f4'), name='SCI')
    path = directory / name
    fits.HDUList([primary, sci]).writeto(path, overwrite=True)
    return str(path)


def _members(directory, modes, base='jw01182004001_02101_00001'):
    """``modes`` maps a detector token (nrca1, nrcb3, ...) to a DESTRKMD or None."""
    return [_frame(directory, f'{base}_{det}_destreak.fits', mode)
            for det, mode in modes.items()]


@pytest.fixture(autouse=True)
def _no_override(monkeypatch):
    monkeypatch.delenv(dg.OVERRIDE_ENV, raising=False)
    monkeypatch.delenv(dg.OVERRIDE_REASON_ENV, raising=False)


# --------------------------------------------------------------------------
# classification
# --------------------------------------------------------------------------

@pytest.mark.parametrize('cards, expected', [
    ({'DESTRKMD': 'insitu'}, 'insitu'),
    ({'DESTRKMD': 'submap'}, 'submap'),
    ({'DESTRKMD': ' Insitu '}, 'insitu'),
    ({}, 'legacy'),
    ({'DESTRKMD': ''}, 'legacy'),
])
def test_destreak_generation_from_the_primary_header(cards, expected):
    assert destreak_generation(fits.Header(cards)) == expected


def test_an_unknown_value_is_its_own_generation_not_legacy():
    """A future DESTRKMD must still be caught when mixed with another."""
    assert destreak_generation(fits.Header({'DESTRKMD': 'Warp'})) == 'warp'


@pytest.mark.parametrize('name, module', [
    ('jw01182004001_02101_00001_nrca1_destreak.fits', 'nrca'),
    ('jw01182004001_02101_00001_nrcalong_o004_crf.fits', 'nrca'),
    ('jw01182004001_02101_00001_nrcb3_destreak.fits', 'nrcb'),
    ('jw01182004001_02101_00001_nrcblong_destreak.fits', 'nrcb'),
    ('/some/dir/jw01182004001_02101_00001_nrcb4_cal.fits', 'nrcb'),
    ('jw02221001001_02101_00001_mirimage_cal.fits', 'unknown'),
])
def test_module_from_the_file_name(name, module):
    assert module_of(name) == module


# --------------------------------------------------------------------------
# assert_single_destreak_generation
# --------------------------------------------------------------------------

def test_all_insitu_passes(tmp_path, capsys):
    paths = _members(tmp_path, {'nrca1': 'insitu', 'nrca2': 'insitu',
                                'nrcb1': 'insitu', 'nrcb2': 'insitu'})
    census = assert_single_destreak_generation(paths, label='merged')
    assert census.generations == ['insitu']
    assert census.n_read == 4
    assert 'all insitu' in capsys.readouterr().out


def test_all_legacy_passes(tmp_path):
    """A pre-#465 field not yet re-reduced is internally consistent."""
    paths = _members(tmp_path, {'nrca1': None, 'nrca2': None,
                                'nrcb1': None, 'nrcb2': None})
    census = assert_single_destreak_generation(paths, label='merged')
    assert census.generations == ['legacy']


def test_the_1182_o004_case_insitu_nrca_legacy_nrcb_raises(tmp_path):
    paths = _members(tmp_path, {'nrca1': 'insitu', 'nrca2': 'insitu',
                                'nrca3': 'insitu', 'nrcb1': None, 'nrcb2': None})
    with pytest.raises(MixedDestreakGenerationError) as err:
        assert_single_destreak_generation(paths, label='merged')
    msg = str(err.value)
    # both generations, both modules, with per-generation counts
    assert 'insitu' in msg and 'legacy' in msg
    assert 'nrca=3' in msg and 'nrcb=2' in msg
    assert '2 destreak generations' in msg
    # example file names from each side
    assert 'jw01182004001_02101_00001_nrca1_destreak.fits' in msg
    assert 'jw01182004001_02101_00001_nrcb1_destreak.fits' in msg
    # the label and the way out
    assert 'merged' in msg
    assert dg.OVERRIDE_ENV in msg


def test_the_error_is_a_runtime_error():
    assert issubclass(MixedDestreakGenerationError, RuntimeError)


def test_a_mix_inside_one_module_is_also_refused(tmp_path):
    paths = _members(tmp_path, {'nrca1': 'insitu', 'nrca2': None})
    with pytest.raises(MixedDestreakGenerationError) as err:
        assert_single_destreak_generation(paths, label='nrca')
    assert 'nrca=1' in str(err.value)


def test_submap_and_insitu_are_different_generations(tmp_path):
    paths = _members(tmp_path, {'nrca1': 'submap', 'nrcb1': 'insitu'})
    with pytest.raises(MixedDestreakGenerationError):
        assert_single_destreak_generation(paths, label='merged')


def test_only_primary_headers_are_read(tmp_path):
    """The SCI extension is garbage; a header-only read does not care."""
    path = pathlib.Path(_frame(tmp_path, 'jw01182004001_02101_00001_nrca1_destreak.fits',
                               'insitu'))
    path.write_bytes(path.read_bytes() + b'\x00not a fits block' * 50)
    census = census_destreak_generations([str(path)])
    assert census.generations == ['insitu']


def test_a_missing_member_is_reported_and_left_out_of_the_vote(tmp_path, capsys):
    paths = _members(tmp_path, {'nrca1': 'insitu', 'nrca2': 'insitu'})
    paths.append(str(tmp_path / 'jw01182004001_02101_00001_nrcb1_destreak.fits'))
    census = assert_single_destreak_generation(paths, label='merged')
    assert census.n_read == 2
    assert len(census.unreadable) == 1
    err = capsys.readouterr().err
    assert '1 member(s) could NOT be read' in err
    assert 'nrcb1' in err


# --------------------------------------------------------------------------
# override
# --------------------------------------------------------------------------

def _mixed(tmp_path):
    return _members(tmp_path, {'nrca1': 'insitu', 'nrcb1': None})


def test_the_override_lets_the_pass_run_loudly_with_its_reason(tmp_path, monkeypatch,
                                                              capsys):
    monkeypatch.setenv(dg.OVERRIDE_ENV, '1')
    monkeypatch.setenv(dg.OVERRIDE_REASON_ENV, 'diagnostic mosaic, not for release')
    census = assert_single_destreak_generation(_mixed(tmp_path), label='merged')
    assert census.is_mixed
    err = capsys.readouterr().err
    assert 'WARNING' in err and dg.OVERRIDE_ENV in err
    assert 'diagnostic mosaic, not for release' in err
    assert 'nrca' in err and 'nrcb' in err           # the mix is still reported
    assert 'no override' in err                       # and the release gate's stance


def test_the_override_without_a_reason_says_so(tmp_path, monkeypatch, capsys):
    monkeypatch.setenv(dg.OVERRIDE_ENV, '1')
    assert_single_destreak_generation(_mixed(tmp_path), label='merged')
    assert 'NO REASON GIVEN' in capsys.readouterr().err


@pytest.mark.parametrize('value', ['0', '', 'true', 'yes', 'on'])
def test_only_exactly_one_opens_the_override(tmp_path, monkeypatch, value):
    monkeypatch.setenv(dg.OVERRIDE_ENV, value)
    with pytest.raises(MixedDestreakGenerationError):
        assert_single_destreak_generation(_mixed(tmp_path), label='merged')


def test_the_override_does_not_quiet_a_clean_pass(tmp_path, monkeypatch, capsys):
    monkeypatch.setenv(dg.OVERRIDE_ENV, '1')
    paths = _members(tmp_path, {'nrca1': 'insitu', 'nrcb1': 'insitu'})
    assert_single_destreak_generation(paths, label='merged')
    assert 'WARNING' not in capsys.readouterr().err


# --------------------------------------------------------------------------
# wiring: PipelineRerunNIRCAM-LONG.py checks the files each Image3 pass reads
# --------------------------------------------------------------------------

SRC = (pathlib.Path(__file__).resolve().parents[1] / 'PipelineRerunNIRCAM-LONG.py')


def _calls(tree):
    """``(lineno, dotted name, node)`` for every call, in source order."""
    out = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        parts, fn = [], node.func
        while isinstance(fn, ast.Attribute):
            parts.append(fn.attr)
            fn = fn.value
        if isinstance(fn, ast.Name):
            parts.append(fn.id)
        out.append((node.lineno, '.'.join(reversed(parts)), node))
    return sorted(out, key=lambda row: row[0])


def test_each_image3_call_is_preceded_by_exactly_one_generation_check():
    """The per-module pass and the merged pass each call Image3; each needs its own
    check, between the previous Image3 call and this one, on ``_member_paths(
    asn_data, output_dir)`` -- the list the same pass hands to
    ``resolve_skip_outlier_detection`` and ``write_perexposure_crf``, i.e. the
    files Image3 reads."""
    calls = _calls(ast.parse(SRC.read_text()))
    image3 = [row for row in calls if row[1] == 'calwebb_image3.Image3Pipeline.call']
    guards = [row for row in calls if row[1] == 'assert_single_destreak_generation']
    assert len(image3) == 2, 'expected the per-module and the merged Image3 call'
    assert len(guards) == 2, 'expected one generation check per Image3 pass'

    previous = 0
    for (i3_line, _n, _call), label in zip(image3, ('module', "'merged'")):
        between = [g for g in guards if previous < g[0] < i3_line]
        assert len(between) == 1, (
            f'Image3 call at line {i3_line}: expected exactly one '
            f'assert_single_destreak_generation call after line {previous}, '
            f'found {len(between)}')
        guard = between[0][2]
        member_arg = guard.args[0]
        assert isinstance(member_arg, ast.Call) and \
            ast.unparse(member_arg) == '_member_paths(asn_data, output_dir)', (
                f'the check at line {guard.lineno} must read the pass\'s own '
                f'member list, got {ast.unparse(member_arg)}')
        labels = [ast.unparse(kw.value) for kw in guard.keywords if kw.arg == 'label']
        assert labels == [label], (labels, label)
        previous = i3_line

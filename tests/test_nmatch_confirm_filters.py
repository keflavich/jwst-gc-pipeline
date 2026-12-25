"""``--manual-ext-nmatch-confirm-filters``: scope the NORMAL multi-frame
confirmation keep (``--manual-ext-nmatch-confirm``) to named bandpasses.

Empty (the default) keeps the behaviour from before the option existed: the
keep applies to every bandpass.  The o063 bench (catalog-benchmark-2026-12,
IMPROVE_depth.md 2026-12-24 04:45) found ``--manual-ext-nmatch-confirm=3``
useful in F480M and not in F212N; the scope lets a recipe turn it on in
F480M alone, in one finalize call that runs both bandpasses.
"""
import os
import re

import numpy as np
import pytest
from astropy.table import Table

from jwst_gc_pipeline.photometry import cataloging
from jwst_gc_pipeline.photometry.manual_defaults import MANUAL_DEFAULTS, mopt

HERE = os.path.dirname(os.path.abspath(__file__))
PHOT = os.path.join(HERE, '..', 'jwst_gc_pipeline', 'photometry')


def test_default_is_empty_and_mopt_falls_back():
    assert MANUAL_DEFAULTS['manual_ext_nmatch_confirm_filters'] == ''
    assert mopt(object(), 'manual_ext_nmatch_confirm_filters') == ''


@pytest.mark.parametrize('filters', ['', None, '   ', ', ,'])
@pytest.mark.parametrize('band', ['F212N', 'F480M', 'f405n'])
def test_empty_scope_applies_to_every_bandpass(filters, band):
    assert cataloging._nmatch_confirm_for_filter(3, filters, band) == 3
    assert cataloging._nmatch_confirm_for_filter(0, filters, band) == 0


@pytest.mark.parametrize('filters', ['F480M', 'f480m', ' F480M ', 'F410M,F480M', 'F410M F480M', 'f410m, f480m'])
def test_scope_keeps_listed_and_turns_off_others(filters):
    assert cataloging._nmatch_confirm_for_filter(3, filters, 'F480M') == 3
    assert cataloging._nmatch_confirm_for_filter(3, filters, 'f480m') == 3
    assert cataloging._nmatch_confirm_for_filter(3, filters, 'F212N') == 0
    # a scope never turns the keep ON where --manual-ext-nmatch-confirm is 0
    assert cataloging._nmatch_confirm_for_filter(0, filters, 'F480M') == 0


@pytest.mark.parametrize('filters', ['480M', 'F480', 'F480M;F212N', 'all', 'F212NX'])
def test_bad_bandpass_name_raises(filters):
    with pytest.raises(ValueError, match='nmatch-confirm-filters'):
        cataloging._nmatch_confirm_for_filter(3, filters, 'F480M')


def _table():
    # row 0 passes the single-catalog qfit cut; row 1 fails it (qfit 0.5) but
    # was matched in 4 exposures; row 2 fails it and was matched once
    return Table(dict(qfit=[0.05, 0.5, 0.5], flux=[1e4, 1e4, 1e4], flux_err=[100.0, 100.0, 100.0],
                      nmatch=[4, 4, 1]))


@pytest.mark.parametrize('band, expect_row1', [('F480M', True), ('F212N', False)])
def test_scoped_keep_in_the_vetting(band, expect_row1):
    n = cataloging._nmatch_confirm_for_filter(3, 'F480M', band)
    kept = cataloging._filter_extended_emission(_table(), nmatch_confirm=n)
    on = cataloging._filter_extended_emission(_table(), nmatch_confirm=3)
    off = cataloging._filter_extended_emission(_table(), nmatch_confirm=0)
    q = sorted(np.round(np.asarray(kept['qfit']), 3).tolist())
    # the scoped call reproduces the unscoped call of the same bandpass's setting
    assert len(kept) == (len(on) if expect_row1 else len(off))
    assert len(on) == len(off) + 1   # row 1 is the only row the keep decides
    assert (0.5 in q) == expect_row1


def test_cli_option_and_call_site_wiring():
    cli = open(os.path.join(PHOT, 'crowdsource_catalogs_long.py')).read()
    m = re.search(r'add_option\("--manual-ext-nmatch-confirm-filters",\s*dest="(\w+)",\s*type=\'string\','
                  r'\s*default=MANUAL_DEFAULTS\[\'(\w+)\'\]', cli)
    assert m and m.group(1) == m.group(2) == 'manual_ext_nmatch_confirm_filters'
    src = open(os.path.join(PHOT, 'cataloging.py')).read()
    # the merged-catalog vetting passes the scoped value, computed for this band
    assert re.search(r"_nmc = _nmatch_confirm_for_filter\(_nmc_all, _nmc_filters, filt\)", src)
    assert re.search(r"_nmc_filters = mopt\(opts_phase, 'manual_ext_nmatch_confirm_filters'\)", src)
    call = src[src.index('vetted = _filter_extended_emission('):]
    call = call[:call.index('\n                )') if '\n                )' in call else 4000]
    assert 'nmatch_confirm=_nmc,' in call
    assert "nmatch_confirm=int(mopt(opts_phase, 'manual_ext_nmatch_confirm'))" not in src
    # the strong tier is passed unscoped, straight from its own option
    assert "nmatch_confirm_strong=int(mopt(opts_phase, 'manual_ext_nmatch_confirm_strong'))," in call


def test_strong_tier_is_not_scoped():
    # a bandpass outside the scope gets nmatch_confirm=0, but the STRONG tier
    # (--manual-ext-nmatch-confirm-strong) still keeps the nmatch-4 row
    n = cataloging._nmatch_confirm_for_filter(3, 'F480M', 'F212N')
    assert n == 0
    kept = cataloging._filter_extended_emission(_table(), nmatch_confirm=n, nmatch_confirm_strong=3)
    q = sorted(np.round(np.asarray(kept['qfit']), 3).tolist())
    assert len(kept) == 2 and 0.5 in q
    off = cataloging._filter_extended_emission(_table(), nmatch_confirm=0, nmatch_confirm_strong=0)
    assert len(off) == 1

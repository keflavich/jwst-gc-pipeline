"""Field pages link the catalog column descriptions, and the file covers the
columns the released catalogs carry."""
import importlib.util
import os
import re

import pytest

_REL = os.path.normpath(os.path.join(
    os.path.dirname(os.path.abspath(__file__)),
    '..', '..', '..', 'scripts', 'release'))

#: Column names of the catalogs on the release pages as of v1.9-2026.10, with
#: the filter replaced by {filter}.  The per-filter vetted catalogs carry the
#: same names without the _{filter} suffix, which the file explains once.
RELEASED_COLUMNS = """
skycoord_ref.ra skycoord_ref.dec skycoord_ref_filtername
sep_{filter} id_{filter} skycoord_{filter}.ra skycoord_{filter}.dec mask_{filter}
flux_{filter} flux_err_{filter} flux_err_prop_{filter} flux_init_{filter}
flux_jy_{filter} eflux_jy_{filter} mag_ab_{filter} emag_ab_{filter}
mag_vega_{filter} qfit_{filter} cfit_{filter} flags_{filter}
group_size_{filter} local_bkg_{filter} iter_found_{filter}
dra_{filter} ddec_{filter} std_ra_{filter} std_dec_{filter}
nmatch_{filter} nmatch_good_{filter}
is_saturated_{filter} replaced_saturated_{filter} satstar_match_sep_{filter}
satstar_gate_rejected_{filter} satclip_corrected_{filter}
satclip_corr_mag_{filter} near_saturated_{filter}_{filter}
satstar_nframes_{filter} satstar_nmeas_{filter}
satstar_std_ra_{filter} satstar_std_dec_{filter}
prominence_{filter} peak_sb_{filter} local_emission_snr_{filter}
sky_clean_{filter} mean_modelsub_bkg_{filter} mean_modelsub_bkg_err_{filter}
mean_modelsub_bkg_std_{filter} modelsub_bkg_nframes_{filter}
modelsub_bkg_rms_{filter} modelsub_bkg_npix_{filter}
forced_refit_frac_{filter} forced_refit_nframes_{filter}
independently_detected_{filter} n_filt_independent forced_filled_{filter}
forced_snr_{filter}
flux_jy_410m405 mag_ab_410m405 mag_vega_410m405
flux_jy_405m410 mag_ab_405m410 mag_vega_405m410
flux_jy_182m187 mag_ab_182m187 mag_vega_182m187
flux_jy_187m182 mag_ab_187m182 mag_vega_187m182
joint_tile also_in_tiles
source_id_union seed_filter_origin n_filters detected_{filter}
fluxerr_{filter}
""".split()


@pytest.fixture(scope='module')
def mw():
    import sys
    sys.path.insert(0, _REL)
    spec = importlib.util.spec_from_file_location(
        'make_webpage', os.path.join(_REL, 'make_webpage.py'))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_every_released_column_is_described(mw):
    text = mw.CATALOG_COLUMNS_SRC.read_text()
    named = set(re.findall(r'[A-Za-z0-9_{}.]+', text))
    missing = [c for c in RELEASED_COLUMNS if c not in named]
    assert not missing, f'catalog_columns.txt does not describe {missing}'


def test_forced_bkg_sigma_column_is_described(mw):
    # written by the m8 fill under --forced-fill-bkg-scatter (#1120); not in
    # RELEASED_COLUMNS because no released catalog carries it yet
    text = mw.CATALOG_COLUMNS_SRC.read_text()
    assert 'forced_bkg_sigma_{filter}' in text
    assert 'forced_bkg_nframes_{filter}' in text


def test_forced_nbrsub_and_error_scale_columns_are_described(mw):
    # written by the m8 fill under --forced-fill-nbrsub / --forced-fill-nrand
    # (#1284); not in RELEASED_COLUMNS because no released catalog carries them
    text = mw.CATALOG_COLUMNS_SRC.read_text()
    for name in ('forced_nbrsub_{filter}', 'forced_near_m7_sep_{filter}',
                 'forced_err_scale_{filter}', 'forced_snr_raw_{filter}'):
        assert name in text


def test_satnbr_columns_are_described(mw):
    # written by the joint builder on m8_dedup builds
    # (treasury_joint_catalog.forced_satnbr_columns); not in RELEASED_COLUMNS
    # because no released catalog carries them yet.  Pre-existing gap, found
    # during #1502.  The names come from the code, and the radius and search
    # limit in the text must match its constants.
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from astropy.table import Table

    from jwst_gc_pipeline.cmz import treasury_joint_catalog as tjc

    full = Table()
    full['skycoord_ref'] = SkyCoord([266.4, 266.4001] * u.deg,
                                    [-28.9, -28.9] * u.deg)
    full['forced_filled_f480m'] = [True, False]
    full['is_saturated_f480m'] = [False, True]
    full['replaced_saturated_f480m'] = [False, False]
    names = sorted(c.replace('_f480m', '_{filter}')
                   for c in tjc.forced_satnbr_columns(full, ['f480m']))
    assert names == ['forced_satnbr_{filter}', 'satnbr_sep_{filter}']
    text = mw.CATALOG_COLUMNS_SRC.read_text()
    flat = ' '.join(text.split())
    for name in names:
        assert f'\n  {name}\n' in text
    assert f'less than {tjc.SATNBR_RADIUS_ARCSEC:g}"' in flat
    assert f'no such source lies within {tjc.SATNBR_MAX_SEP_ARCSEC:g}"' in flat
    assert 'per-tile m8 tables do not carry satnbr' in flat
    assert 'CMZSATNR' in text


def test_cmd_default_columns_are_described(mw):
    # written on m7, m8 and m8_dedup tables (#1283); the per-tile release
    # tables and the joint catalogue built from m8_dedup carry them
    text = mw.CATALOG_COLUMNS_SRC.read_text()
    for name in ('oksep_pass', 'cmd_default', 'CMDDEF'):
        assert name in text


def test_halo_ring_column_is_described(mw):
    # written by the joint builder (treasury_joint_catalog.halo_ring_columns);
    # not in RELEASED_COLUMNS because no released catalog carries it yet
    text = mw.CATALOG_COLUMNS_SRC.read_text()
    assert 'halo_ring_{filter}' in text
    assert 'per-tile m8 tables do not carry halo_ring' in ' '.join(text.split())


def test_halo_ring_fwhm_table_note_matches_the_code(mw, monkeypatch):
    # catalog_columns.txt and the deployment checklist say the flag's FWHM
    # table comes from the production field tree whatever --input-dir is, and
    # that the command line cannot change it (pr-reviewer's note on #1502).
    import inspect

    from jwst_gc_pipeline.cmz import treasury_joint_catalog as tjc
    from jwst_gc_pipeline.reduction import fwhm

    base = tjc.TREASURY_BASEPATH
    sig = inspect.signature(tjc.build_joint_catalog).parameters
    assert sig['fwhm_basepath'].default == base
    assert inspect.signature(tjc.halo_ring_fwhm).parameters['basepath'].default == base
    assert base != tjc.DEFAULT_INPUT_DIR
    options = {s for a in tjc.build_parser()._actions for s in a.option_strings}
    assert '--input-dir' in options
    assert '--fwhm-basepath' not in options
    # the file the lookup reads under that basepath when it exists
    local = os.path.join(base, 'reduction', 'fwhm_table.ecsv')
    monkeypatch.setattr(fwhm.os.path, 'exists', lambda p: p == local)
    assert fwhm.fwhm_table_path(base) == local
    monkeypatch.undo()
    columns = ' '.join(mw.CATALOG_COLUMNS_SRC.read_text().split())
    checklist = ' '.join(
        open(os.path.join(_REL, 'RELEASE_DEPLOYMENT_CHECKLIST.md')).read()
        .replace('`', '').split())
    for flat in (columns, checklist):
        assert local in flat
        assert 'no --fwhm-basepath' in flat
        assert 'fwhm_basepath' in flat.replace('--fwhm-basepath', '')
    assert f'TREASURY_BASEPATH is the production field tree {base}, not the tree of --input-dir' in checklist
    assert 'halo_ring.fwhm_table' in columns and 'halo_ring.fwhm_table.path' in checklist


def test_one_frame_ghost_columns_are_described(mw):
    # written by the joint builder with --one-frame-ghosts
    # (treasury_joint_catalog.one_frame_ghost_columns)
    from jwst_gc_pipeline.cmz import one_frame_ghosts as ofg
    from jwst_gc_pipeline.cmz import treasury_joint_catalog as tjc
    text = mw.CATALOG_COLUMNS_SRC.read_text()
    flat = ' '.join(text.split())
    for prefix in ('one_frame_ghost', *tjc.ONE_FRAME_GHOST_NUMBERS):
        assert f' {prefix}_{{filter}}' in text
    assert (f'moved more than {ofg.DRIFT_MIN_PX:g} px from its start position while '
            f'at least {ofg.DRIFT_MIN_COVER} exposures cover') in flat
    assert (f'less than {ofg.EDGE_MAX_PX:g} px from the detector edge while at '
            f'least {ofg.EDGE_MIN_COVER} exposure covers') in flat
    assert f'within {ofg.MATCH_ARCSEC:g}" and {ofg.MATCH_DMAG:g} mag' in flat
    assert f'at least {ofg.COVER_MARGIN_PIX:g} px from the edge' in flat
    assert 'CMZOFGDR' in text and 'CMZOFGED' in text
    options = {s for a in tjc.build_parser()._actions for s in a.option_strings}
    checklist = open(os.path.join(_REL, 'RELEASE_DEPLOYMENT_CHECKLIST.md')).read()
    assert '--one-frame-ghosts' in options and '`--one-frame-ghosts`' in checklist
    assert '`joint_catalog.one_frame_ghost`' in checklist
    # what a reader would otherwise take from the numbers
    assert 'can be 1 where nmatch_{filter} is 2 or more' in flat
    assert ('found in exactly two exposures, the two fits are usually equally far '
            'from the averaged position, and which exposure supplies these two '
            'numbers is arbitrary') in flat
    assert 'Many such rows are not stars' not in flat
    # the shares in the README are of named tables; the checklist says how to
    # measure them again
    from jwst_gc_pipeline.cmz import one_frame_ghost_shares as ogs
    assert '`ONE_FRAME_GHOST_VALIDATION`' in checklist
    assert f'python -m {ogs.__name__} ' in checklist
    command = checklist.split(f'python -m {ogs.__name__} ')[1].split('```')[0]
    given = {w for w in command.split() if w.startswith('--')}
    known = {s for a in ogs.build_parser()._actions for s in a.option_strings}
    assert {'--input-dir', '--obsids', '--peppar', '--crowdphot',
            '--jwst1pass'} == given <= known


def test_file_is_plain_ascii(mw):
    # served as text/plain with no charset; keep it readable everywhere
    mw.CATALOG_COLUMNS_SRC.read_bytes().decode('ascii')


def _manifest(field, files):
    return {'field': field, 'version': 'v1.7-2026.09', 'group': None,
            'release_path': f'/releases/v1.7/{field}',
            'built': '2026-09-17T12:00:00', 'mode': 'copy',
            'globus_collection_id': 'x',
            'globus_https_base': 'https://example.invalid', 'files': files}


def _catalog(field):
    return {'category': 'catalog', 'kind': 'catalog_full', 'filter': None,
            'iteration': 'm8', 'size_bytes': 1,
            'dest': f'{field}/catalogs/basic_merged_m8.fits',
            'url': 'https://example.invalid/basic_merged_m8.fits'}


def test_page_with_catalogs_links_the_descriptions(mw):
    page = mw.render_field_page('brick', _manifest('brick', [_catalog('brick')]), '')
    assert f"href='{mw.CATALOG_COLUMNS_NAME}'" in page


def test_page_without_catalogs_does_not(mw):
    page = mw.render_field_page('m92', _manifest('m92', []), '')
    assert mw.CATALOG_COLUMNS_NAME not in page


def test_flags_entry_lists_every_photutils_bit(mw):
    # released catalogs carry bits up to 2048 (brick v1.0 F200W has flags=2049)
    text = mw.CATALOG_COLUMNS_SRC.read_text()
    entry = text.split('  flags_{filter}\n', 1)[1].split('\n  group_size_', 1)[0]
    listed = {int(b) for b in re.findall(r'^\s+(\d+) = ', entry, re.M)}
    assert listed == {2 ** k for k in range(12)}

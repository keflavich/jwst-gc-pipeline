"""Per-field cataloging recipes (``photometry.catalog_recipes``)."""
import ast
import optparse
import pathlib
import re

import pytest

from jwst_gc_pipeline import fields as field_registry
from jwst_gc_pipeline.photometry import catalog_recipes
from jwst_gc_pipeline.photometry.band_option import band_option_callback
from jwst_gc_pipeline.versioning import env_switches

NAME = 'gc_treasury_nircam_residual'
PACKAGE = pathlib.Path(field_registry.__file__).resolve().parent
BANDS = ['F212N', 'F480M']


@pytest.fixture(autouse=True)
def _no_pending_recipe(monkeypatch):
    monkeypatch.setattr(catalog_recipes, '_pending', None)


def _sources():
    return {p: p.read_text() for p in PACKAGE.rglob('*.py')
            if 'tests' not in p.parts and p.name != 'catalog_recipes.py'}


def test_the_field_names_a_recipe_that_loads():
    assert field_registry.cataloging_recipe(
        'gc-treasury', '10678', 'nircam') == NAME
    assert field_registry.cataloging_recipe(
        'gc-treasury', '10678', 'miri') is None
    assert field_registry.cataloging_recipe('brick', '2221', 'nircam') is None
    recipe = catalog_recipes.load_recipe(NAME)
    assert recipe.phases == ('m7', 'm8')
    assert recipe.filters == tuple(BANDS)


def test_every_recipe_setting_is_one_the_package_reads_and_records():
    recipe = catalog_recipes.load_recipe(NAME)
    text = '\n'.join(_sources().values())
    unread = [n for n in recipe.env
              if f"'{n}'" not in text and f'"{n}"' not in text]
    assert not unread, f'no code names these settings: {unread}'
    unrecorded = [n for n in recipe.env if not env_switches.is_switch(n)]
    assert not unrecorded


def _cataloging_option_flags():
    source = (PACKAGE / 'photometry' / 'crowdsource_catalogs_long.py').read_text()
    flags = set()
    for node in ast.walk(ast.parse(source)):
        if (isinstance(node, ast.Call)
                and ast.unparse(node.func) == 'parser.add_option'):
            flags.update(a.value for a in node.args
                         if isinstance(a, ast.Constant)
                         and str(a.value).startswith('--'))
    return flags


def test_every_recipe_option_is_a_cataloging_option():
    recipe = catalog_recipes.load_recipe(NAME)
    flags = _cataloging_option_flags()
    assert flags
    missing = [o for o in recipe.options if o.split('=')[0] not in flags]
    assert not missing


def test_recipe_files_are_in_the_m7_and_m8_fingerprint():
    from jwst_gc_pipeline.versioning import fingerprint
    for path in catalog_recipes.RECIPE_DIR.glob('*.yaml'):
        relative = f'jwst_gc_pipeline/recipes/{path.name}'
        assert relative in fingerprint.STAGE_CODE_FILES['m7']
        assert relative in fingerprint.STAGE_CODE_FILES['m8']
        assert relative not in fingerprint.STAGE_CODE_FILES['m6']


def _parser():
    """The recipe's options with the types and actions cataloging gives them."""
    parser = optparse.OptionParser()
    recipe = catalog_recipes.load_recipe(NAME)
    for text in recipe.options:
        flag, value = text.split('=', 1)
        dest = flag[2:].replace('-', '_')
        if re.match(r'F\d{3}[MNW]=', value):
            parser.add_option(flag, dest=dest, type='string', default='',
                              action='callback', callback=band_option_callback)
        else:
            parser.add_option(flag, dest=dest, type='float', default=99.0)
    parser.add_option('--target', dest='target', default='')
    return parser


def _run(argv, environ, target='gc-treasury', proposal='10678',
         instrument='nircam', filters=BANDS):
    parser = _parser()
    options, _ = parser.parse_args(list(argv))
    pending = catalog_recipes.prepare(parser, argv, target, proposal,
                                      instrument, filters, environ=environ)
    return options, pending


def test_nothing_changes_before_a_covered_phase():
    environ = {}
    options, pending = _run([], environ)
    assert pending is not None
    for phase in ('', 'm12', 'm6'):
        assert not catalog_recipes.apply_for_phase(options, phase,
                                                   environ=environ)
    assert environ == {}
    assert options.residual_bg_median_size == 99.0


@pytest.mark.parametrize('phase', ['m7', 'm8'])
def test_a_covered_phase_gets_environment_and_options(phase):
    environ = {}
    options, _ = _run([], environ)
    assert catalog_recipes.apply_for_phase(options, phase, environ=environ)
    recipe = catalog_recipes.load_recipe(NAME)
    assert all(environ[k] == v for k, v in recipe.env.items())
    assert environ['GC_CATALOG_RECIPE_APPLIED'] == NAME
    assert environ['GC_CATALOG_RECIPE_OPTIONS'].split() == list(recipe.options)
    assert options.residual_bg_median_size == 0.0
    assert options.manual_m7_seed_crossband_forced_det_min


def test_what_the_user_set_wins(capsys):
    environ = {'SATSTAR_SNOWBALL_VETO_FRAC': '0.2'}
    argv = ['--residual-bg-median-size=7', '--manual-seed-round-bright-max', '2']
    options, _ = _run(argv, environ)
    catalog_recipes.apply_for_phase(options, 'm7', environ=environ)
    assert environ['SATSTAR_SNOWBALL_VETO_FRAC'] == '0.2'
    assert options.residual_bg_median_size == 7.0
    assert options.manual_seed_round_bright_max == 2.0
    assert '--residual-bg-median-size' not in environ['GC_CATALOG_RECIPE_OPTIONS']
    out = capsys.readouterr().out
    assert 'keeping SATSTAR_SNOWBALL_VETO_FRAC' in out
    assert 'PSF_EPSF_CORE_DIR' in out


@pytest.mark.parametrize('kwargs', [
    {'environ': {'GC_CATALOG_RECIPE': 'off'}},
    {'environ': {}, 'target': 'brick', 'proposal': '2221'},
    {'environ': {}, 'instrument': 'miri', 'filters': ['F770W']},
    {'environ': {}, 'filters': ['F212N', 'F182M']},
])
def test_runs_that_get_no_recipe(kwargs):
    environ = kwargs.pop('environ')
    before = dict(environ)
    options, pending = _run([], environ, **kwargs)
    assert pending is None
    assert not catalog_recipes.apply_for_phase(options, 'm7', environ=environ)
    assert environ == before


def test_one_band_of_the_recipe_is_enough():
    _, pending = _run([], {}, filters=['F480M'])
    assert pending is not None


def test_a_recipe_can_be_named_for_another_field():
    _, pending = _run([], {'GC_CATALOG_RECIPE': NAME}, target='brick',
                      proposal='2221')
    assert pending.recipe.name == NAME


def test_an_unknown_recipe_name_stops_the_run():
    with pytest.raises(ValueError, match='no cataloging recipe'):
        _run([], {'GC_CATALOG_RECIPE': 'no_such_recipe'})

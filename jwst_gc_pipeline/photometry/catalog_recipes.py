"""Per-field cataloging recipes.

A recipe is a YAML file in ``jwst_gc_pipeline/recipes/`` holding the environment
switches and command-line options a field's cataloging was validated with.  A
field names one in ``fields.yaml`` (``cataloging_recipe``, per instrument).
Cataloging applies it on reaching one of the recipe's phases, so a launch from a
clean shell runs the validated settings.

Precedence: a variable already set in the environment and an option typed on the
command line keep their values.  ``GC_CATALOG_RECIPE=off`` disables recipes;
``GC_CATALOG_RECIPE=<name>`` selects one by name for any field.

Applying a recipe sets ``GC_CATALOG_RECIPE_APPLIED`` and
``GC_CATALOG_RECIPE_OPTIONS``, so the catalog provenance sidecar shows which
recipe and which of its options a product was built with.
"""
import optparse
import os
from dataclasses import dataclass
from pathlib import Path

import yaml

from jwst_gc_pipeline import fields as field_registry

RECIPE_DIR = Path(__file__).resolve().parents[1] / 'recipes'
RECIPE_ENV = 'GC_CATALOG_RECIPE'
APPLIED_ENV = 'GC_CATALOG_RECIPE_APPLIED'
OPTIONS_ENV = 'GC_CATALOG_RECIPE_OPTIONS'
_OFF = ('off', 'none', '0')
_KEYS = {'instrument', 'filters', 'phases', 'env', 'options', 'expects_env'}

# The recipe of the running process, set by ``prepare``.  Kept out of
# ``options`` so that the options fingerprint holds only option values.
_pending = None


@dataclass(frozen=True)
class Recipe:
    name: str
    instrument: str
    filters: tuple
    phases: tuple
    env: dict
    options: tuple
    #: Settings the recipe was validated with and that hold site-specific
    #: values (a directory), so the launcher has to provide them.
    expects_env: tuple = ()


def load_recipe(name):
    """Read and check ``recipes/<name>.yaml``."""
    path = RECIPE_DIR / f'{name}.yaml'
    if not path.is_file():
        known = sorted(p.stem for p in RECIPE_DIR.glob('*.yaml'))
        raise ValueError(f'no cataloging recipe {name!r}; known: {known}')
    with open(path) as fh:
        raw = yaml.safe_load(fh)
    unknown = set(raw) - _KEYS
    if unknown:
        raise ValueError(f'{path.name}: unknown keys {sorted(unknown)}')
    env = raw.get('env') or {}
    not_text = sorted(k for k, v in env.items() if not isinstance(v, str))
    if not_text:
        raise ValueError(f'{path.name}: quote the values of {not_text}')
    options = tuple(raw.get('options') or ())
    for option in options:
        if not (option.startswith('--') and '=' in option):
            raise ValueError(f'{path.name}: write {option!r} as --name=value')
    return Recipe(name=name,
                  instrument=str(raw['instrument']).lower(),
                  filters=tuple(f.upper() for f in raw['filters']),
                  phases=tuple(raw['phases']),
                  env=dict(env),
                  options=options,
                  expects_env=tuple(raw.get('expects_env') or ()))


def select_recipe(target, proposal_id, instrument, filternames, environ=None):
    """The recipe of this run, or ``None``.

    A run with another instrument, or with a filter the recipe does not list,
    gets none.
    """
    environ = os.environ if environ is None else environ
    name = (environ.get(RECIPE_ENV) or '').strip()
    if name.lower() in _OFF:
        return None
    if not name:
        name = field_registry.cataloging_recipe(target, proposal_id, instrument)
    if not name:
        return None
    recipe = load_recipe(name)
    outside = sorted({f.upper() for f in filternames} - set(recipe.filters))
    if recipe.instrument != str(instrument).lower() or outside:
        print(f"cataloging: recipe {name} not used (it covers "
              f"{recipe.instrument} {list(recipe.filters)}; this run is "
              f"{instrument} {list(filternames)})", flush=True)
        return None
    return recipe


class PendingRecipe:
    """A selected recipe, waiting for the first phase it covers."""

    def __init__(self, recipe, option_values):
        self.recipe = recipe
        #: dest -> (value, '--name=value'), only options the user did not type
        self.option_values = option_values
        self.applied = False

    def apply(self, options, phase, environ=None):
        """Apply to ``environ`` and ``options`` if ``phase`` is covered."""
        environ = os.environ if environ is None else environ
        if self.applied or phase not in self.recipe.phases:
            return self.applied
        kept = sorted(k for k in self.recipe.env if k in environ)
        for key, value in self.recipe.env.items():
            environ.setdefault(key, value)
        for dest, (value, _) in self.option_values.items():
            setattr(options, dest, value)
        applied_options = ' '.join(s for _, s in self.option_values.values())
        environ[APPLIED_ENV] = self.recipe.name
        environ[OPTIONS_ENV] = applied_options
        self.applied = True
        print(f"cataloging: recipe {self.recipe.name} applied at {phase}: "
              f"{len(self.recipe.env) - len(kept)} environment settings, "
              f"{len(self.option_values)} options", flush=True)
        for key in kept:
            if environ[key] != self.recipe.env[key]:
                print(f"cataloging: recipe {self.recipe.name}: keeping {key}="
                      f"{environ[key]!r} from the environment (recipe "
                      f"{self.recipe.env[key]!r})", flush=True)
        for key in self.recipe.expects_env:
            if not environ.get(key):
                print(f"cataloging: WARNING: recipe {self.recipe.name} was "
                      f"validated with {key} set, and it is unset", flush=True)
        return True


def prepare(parser, argv, target, proposal_id, instrument, filternames,
            environ=None):
    """Select this run's recipe and resolve its options with ``parser``.

    Nothing is changed until ``apply_for_phase`` reaches a covered phase.
    """
    global _pending
    _pending = None
    recipe = select_recipe(target, proposal_id, instrument, filternames,
                           environ=environ)
    if recipe is None:
        return None
    # An empty Values receives only the options present in ``argv``.
    typed = optparse.Values()
    parser.parse_args(list(argv), values=typed)
    parsed, _ = parser.parse_args(list(recipe.options))
    option_values = {}
    for text in recipe.options:
        flag = text.split('=', 1)[0]
        if not parser.has_option(flag):
            raise ValueError(f'recipe {recipe.name}: cataloging has no option '
                             f'{flag}')
        dest = parser.get_option(flag).dest
        if dest not in vars(typed):
            option_values[dest] = (getattr(parsed, dest), text)
    _pending = PendingRecipe(recipe, option_values)
    return _pending


def apply_for_phase(options, phase, environ=None):
    """Apply the prepared recipe, if any, when ``phase`` is one it covers."""
    if _pending is None:
        return False
    return _pending.apply(options, phase, environ=environ)

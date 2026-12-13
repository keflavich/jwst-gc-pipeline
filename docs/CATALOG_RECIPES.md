# Cataloging recipes

A cataloging recipe is the set of environment switches and command-line options
that a field's cataloging was validated with. Cataloging applies it by itself,
so a launch or a resubmit from a clean shell runs those settings.

## Where it is declared

- The settings are in `jwst_gc_pipeline/recipes/<name>.yaml`.
- A field names its recipe in `jwst_gc_pipeline/fields.yaml`, under the
  proposal, per instrument:

```yaml
cataloging_recipe:
  nircam: gc_treasury_nircam_residual
```

GC Treasury (program 10678) NIRCam is the one field with a recipe.

## When it applies

- At the phases the recipe lists, m7 and m8 for 10678. A run that starts at an
  earlier phase and continues to m7 applies it on reaching m7.
- Only to the instrument and filters the recipe lists.

m8 is listed because it reads the m7 saturated-star products. Cached products
are checked against the saturated-star fit switches, and a difference makes m8
refit them over the m7 files.

## Overriding it

| to | do |
|---|---|
| change one setting | export the variable, or type the option; both win over the recipe |
| run without any recipe | `export GC_CATALOG_RECIPE=off` |
| use a recipe on another field | `export GC_CATALOG_RECIPE=<name>` |

The log states which recipe applied and lists every environment value that
differed from it.

## What a recipe leaves to the launcher

- `PSF_EPSF_CORE_DIR` is a site directory. The 10678 recipe was validated with
  it set, and cataloging warns when it is unset.
- The CRDS context.
- `merge_catalogs` run as a separate program does not read recipes. The merges
  that cataloging performs itself do.

## Provenance

The catalog provenance sidecar records the environment switches under
`inputs.env.switches`. A recipe run adds `GC_CATALOG_RECIPE_APPLIED` (the recipe
name) and `GC_CATALOG_RECIPE_OPTIONS` (the options taken from it) there. The
recipe file is part of the m7 and m8 code fingerprint, so editing it marks those
stages as changed.

## Editing a recipe

Change the YAML file in a pull request, with the run that validates the new
values. The tests check that every environment name in a recipe is one the
package reads and that every option is a cataloging option.

The evidence behind the 10678 values is in
`docs/evidence/production_recipe_2026_12/`.
`docs/RESIDUAL_CLEANUP_SUMMARY.md` summarizes what each of those settings fixes.

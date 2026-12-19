<!-- Copy of `<scratch>/e2e9/RECIPE.md` (2026-12-04). Changes for this folder: scratch paths are
written as `<scratch>`, and the test module name test_seed_round_bright.py is written without
code formatting, because that module is not on main (it comes with #1376). -->

# e2e9 recipe (opt arm only), 2026-12-04 (user answer j)

Tiles: gc-treasury 10678 o045, o105, o118, o130, o138; bands F212N and F480M. Each tile runs the m7 fan-out (8 shards), then finalize, then post, on hpg-dev / astronomy-dept-b. This is the same job layout as e2e8 (`submit.sh`, `e2e9_post.sbatch`).

## Code tree

`<scratch>/wt_e2e9`, local branch `e2e9-recipe`, pushed as **`recipe-2026-12-reference`** on origin (plain push, no PR), tip **77160018**:

```
77160018 Document the finalize replay of the single-exposure guard              <- #1414 bd78321f (clean cherry-pick)
b4bc77a0 Run the single-exposure guard after the replacement vetoes (local integration of 851c3990)   <- wt_e2e8g 1a901540
a5398456 Opt-in single-exposure guard for the replace_saturated second pass        <- wt_e2e8g 8dcb3ff1 (= #1414 21e19659 on the e8 tree)
2c76082c Per-band fraction floor and an opt-in satstar exclusion for the bright seed window   <- #1413 (diag12 fork; = af8c0d24 + the #1413 commit)
af8c0d24 (wt_e2e8 tip; the e8 tree, see e2e8/RECIPE.md)
```

The #1414 commits 21e19659 and 851c3990 do not cherry-pick onto this tree, because their context is main and this tree carries #1360 and #1410 in `merge_catalogs.py` and its tests. So the tree takes the wt_e2e8g integration commits instead; they were validated in the Guard A replay. On this tree, `merge_catalogs.py` and `test_merge_catalogs_regressions.py` are byte-identical to wt_e2e8g 1a901540.

Tests on 77160018 (`pytest_one.sbatch`, job 54144057): 192 passed. The run covered lints (doc references + SIP frame astrometry), merge regressions, test_seed_round_bright.py and `test_phase_seed_switches.py`.

## Environment and command line against e8

The diff below is from the dry-run snapshot (`envsnap/opt_o105.txt` against `e2e8/envsnap/opt_o105.txt`, leaving out PIPE_ROOT, GC_BASEPATH and the submit time). Two snapshot lines differ: `EXTRA_ARGS`, which gains two options, and the new guard variable.

| item | e8 | e9 |
|---|---|---|
| `SATSTAR_REPLACE_SINGLE_EXPOSURE_GUARD` | (unset) | 1 (#1414 guard A) |
| `--manual-seed-round-bright-frac-min` | (default 0.9) | `F212N=0.7,F480M=0.7` (#1413 per-band fraction floor) |
| `--manual-seed-round-bright-satstar-excl-px` | (default 0, off) | 3 (#1413 satstar exclusion) |
| PIPE_ROOT | wt_e2e8 | wt_e2e9 |

The env files are `env_common9.sh`, which is `e2e6/env_common6.sh` with PIPE_ROOT set to wt_e2e9, and `env_opt9.sh`, which is `e2e8/env_opt8.sh` (read only, unchanged) plus the guard. Everything else in e8 is unchanged:

- KFAC `F212N=4,F480M=3`;
- Fix A, N=5, F212N only;
- the snowball veto at 0.05;
- the production F480M hand-off settings;
- every e7 opt switch.

Full command line (`EXTRA_ARGS`):

```
--manual-ext-star-prom-robust-min=-1 --residual-bg-median-size=0 --residual-bg-satstar-mask-fwhm=3.75 --manual-seed-round-loose-max=-1
--manual-m7-seed-own-band-companion-keep-snr=F212N=50,F480M=0 --manual-seed-round-bright-max=1.5 --manual-seed-round-bright-snr-min=F212N=30,F480M=100
--manual-m7-seed-own-band-companion-keep-fwhm=1.5 --manual-seed-round-bright-frac-min=F212N=0.7,F480M=0.7 --manual-seed-round-bright-satstar-excl-px=3
```

## Inputs

Staging job 54144054 (rc 0) staged all five tiles under `<scratch>/e2e9/opt/<tile>/gc-treasury`. Each staging plan is byte-identical to the e8 plan of the same tile, and each verification found 0 wrong and 0 unplanned files. The CRDS snapshot `crds_before.txt` was taken at 2026-12-04 07:30.

## What the new items act on

- **Fraction floor 0.7**: the bright-roundness i2d seed window, in both bands. It lowers the unsubtracted-fraction floor of that window from 0.9 to 0.7.
- **Satstar exclusion 3 px**: drops a bright-window seed within 3 px of a `replaced_saturated` row of the band's own m6 vetted catalog.
- **Guard A**: the second pass of `replace_saturated`. It runs in the per-band merges and in the cross-band merge.

## References

- **e8**: `e2e8/` (tags e8fin and e8nm), all five tiles.
- **e8g**: `e2e8g/`, a guard-only finalize replay of o045, o105 and o138 (tags e8gfin and e8gnm).

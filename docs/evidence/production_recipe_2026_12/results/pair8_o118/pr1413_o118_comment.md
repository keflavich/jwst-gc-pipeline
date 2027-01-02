## o118 one-tile test of the recipe value (`F212N=0.7,F480M=0.7` + `--manual-seed-round-bright-satstar-excl-px=3`)

**Arms**
- **P8:** the commit of this PR cherry-picked onto the vetoneg e7 stack (ba0e5f41 → 0819e954). Run as o118 m7 fan-out (8 shards) + finalize, with `--manual-seed-round-bright-frac-min=F212N=0.7,F480M=0.7 --manual-seed-round-bright-satstar-excl-px=3` on top of the e2e7 opt recipe.
- **X8:** floor 0.9, finalize only, on a copy of the e2e7 opt o118 fan-out.

X8 seed tables equal e2e7 opt in all six co-adds (2 bands × merged, nrca, nrcb). The four X8 renders are pixel-equal to the earlier vetoneg renders of o118, with the same counts. So X8 is the reference for floor 0.9.

**Renders.** Masked and unmasked re-renders of both bands, snowball veto 0.05.

**Scoring.**
- Whole-star leftover: residual/data > 0.7 and residual peak above each threshold.
- Crater: depth above each threshold and depth/model > 0.3.

### Sites

Values are the 3×3 residual maximum. The masked and unmasked renders agree at both sites.

| site | X8 rows within 0.15″ | P8 rows within 0.15″ | X8 | P8 |
|---|---|---|---|---|
| o118 F212N (220,4407) | 7134 at 3.10 px | 7134 at 3.10 px; **new 3403 at 0.40 px** | 427 | 349 |
| o118 F480M (368,334) | none | **new 4309 at 0.84 px** | 259 | 15 |

**F480M (368,334)** is cleared.

**F212N (220,4407)** is partly cleared:
- At the site pixel the residual falls from 427 to 121.
- A residual of 349 remains 2.2 px WSW at (218,4406); it was 377 in X8.
- The new row's core is slightly over-subtracted (−85, −90).
- The leftover scan drops the site because the residual/data ratio there is about 0.59, below the 0.7 rule. The residual itself stays.
- We read this as a two-component site with one fitted row. It is accepted as a known site and was not run further.

### Scores (X8 → P8)

Counts at ≥ 50 / 100 / 200 / 500.

| band, render | leftovers | craters |
|---|---|---|
| F212N masked | 79 / 16 / 4 / 1 → 74 / 15 / 3 / 1 | 5 / 2 / 0 / 0 (unchanged) |
| F212N unmasked | 94 / 18 / 7 / 3 → 89 / 17 / 6 / 3 | 51 / 39 / 23 / 2 (unchanged) |
| F480M masked | 44 / 6 / 1 / 0 → 43 / 5 / 0 / 0 | 0 (unchanged) |
| F480M unmasked | 111 / 63 / 51 / 45 → 110 / 62 / 50 / 45 | 5 / 4 / 4 / 3 (unchanged) |

- No new leftover and no new crater, in either band or render.
- No matched feature changed by more than 10 %.
- Leftovers gone in P8:
  - F212N: (220,4407) 423, see above; (7825,1833) 81 → 13; (3534,3444) 60 → 12; (1937,2214) 59 → 9; (8431,673) 50 → 28.
  - F480M: (368,334) 253 → 19.

### Vetted rows

Rows are matched within 0.031″.

**F212N: 298,586 → 298,591 (5 added, 0 lost)**
- The added rows have fluxes 3403 / 994 / 759 / 690 / 643 and flux/flux_err 36–92.
- Each added row lies within 0.41 px of a P8 bright-window seed.
- The brightest older row within 6 px of each lies 2.4–4.4 px away, with flux 844–7134.
- None of the added rows or those older rows is `is_saturated` or `replaced_saturated`.
- The older rows lose 0–17.5 % of their flux. (added + older row in P8) / older row in X8 = 1.21–1.64.
- 1 of the 5 added rows has its own F480M row: 170 at 0.005″. For the other 4, the nearest F480M row lies 0.009–0.034″ from the older row.

**F480M: 140,281 → 140,282 (2 added, 1 lost)**
- The X8 row of flux 6818 was replaced by 5418 (0.032″ from the old position) and 4309 (0.143″ from it).
- Each of the two new rows matches an F212N row within 0.004″.
- The flux sum is 1.43 × the old row.

### Exclusion counts (P8 fan-out logs, 3 px)

| band, merged co-add | detections at frac ≥ 0.7 | width test | ERR S/N gate | dropped by the exclusion | `replaced_saturated` reference rows | window seeds P8 (X8) |
|---|---|---|---|---|---|---|
| F212N | 20 | 18 | 16 (S/N ≥ 30) | 0 | 3371 | 16 (11) |
| F480M | 18 | 14 | 13 (S/N ≥ 100) | 1 | 666 | 12 (10) |

- Per module, the exclusion dropped one more F480M seed (nrcb) and none in F212N nrca/nrcb or F480M nrca.
- No X8 seed is missing from P8 in any co-add, so both dropped seeds were 0.7–0.9 seeds.
- Their catalog effect was not measured, because no arm ran the floor without the exclusion.
- On o105 (offline), the exclusion alone drops exactly the two rows next to replaced-saturated hosts, fluxes 33,715 and 11,423.

### Brick seed-level purity with the exclusion

**Seeds.** 2221/o001 seeds were confirmed by 1182/o004, and 1182/o004 seeds by 2221/o001.

**Confirmation.**
- A: a row of the other visit's primary catalogue within 60 mas.
- B: a row of any catalogue of the other visit within 60 mas.

**Purity.** purity = (f − c)/(1 − c), se = √(f(1 − f)/n)/(1 − c). The chance rate c is measured from the host offset rotated by 60/120/240/300°.

**Exclusion reference.** The `replaced_saturated` rows of the seed visit's m6 vetted catalogue of the same band.

| class | group | n kept (excluded) | purity A kept | purity B kept |
|---|---|---|---|---|
| all | frac ≥ 0.9 | 66 (8) | 0.57 ± 0.07 (was 0.52 ± 0.06) | 0.75 ± 0.06 (was 0.74 ± 0.06) |
| all | frac 0.7–0.9 | 159 (2) | 0.61 ± 0.04 | 0.79 ± 0.04 |
| SW o001 (F182M F187N F212N) | frac ≥ 0.9 | 20 (5) | 0.22 ± 0.11 | 0.52 ± 0.16 |
| SW o001 | frac 0.7–0.9 | 36 (0) | 0.52 ± 0.09 | 0.93 ± 0.05 |
| SW o004 (F200W) | frac ≥ 0.9 | 44 (1) | 0.73 ± 0.07 | 0.85 ± 0.06 |
| SW o004 | frac 0.7–0.9 | 119 (1) | 0.65 ± 0.05 | 0.75 ± 0.05 |
| LW (o001 F405N F410M F466N; o004 F444W) | frac ≥ 0.9 | 2 (2) | n too small | |
| LW | frac 0.7–0.9 | 4 (1) | n too small | |

- 5 of the 8 excluded default seeds are F182M o001 seeds at frac 0.997–1.000. Each lies 1.1–3.0 px from a replaced-saturated host.
- The changes in purity are within one standard error.
- Excluded seeds lie at 1.12–2.96 px from a replaced-saturated row. The nearest kept seeds lie at 3.06–3.13 px, so the result depends on the 3 px choice.

### Runtime

| step | elapsed |
|---|---|
| P8 fan-out | 8 shards × 2 CPU, 0:48–1:29 each, 10.16 shard-h in all |
| P8 finalize | 1:38:25 |
| X8 finalize | 1:34:07 |
| renders | F212N 8–10.5 min, F480M 2.5 min |

The e2e7 opt o118 fan-out took 13.32 shard-h, but on an older tree and other nodes, so the difference is not attributed to this switch.

The recipe value chosen is `--manual-seed-round-bright-frac-min=F212N=0.7,F480M=0.7 --manual-seed-round-bright-satstar-excl-px=3`. The PR stays draft and the code defaults are unchanged (0.9 and 0).

Written by claude 5803da77-292b-4dee-b758-444f6db8990e

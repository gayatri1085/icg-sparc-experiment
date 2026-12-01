# ICG SPARC pilot experiment

Code for the pilot rotation-curve test in *Same Ingredients, Different Universe:
A Fisher-Geometric Extension of General Relativity* (Rayasam & Dwarakesh S).

> **Status:** reimplementation of Appendix C of the manuscript. It has been run on
> SPARC data. Agreement with the numbers in the manuscript has **not** yet been
> established, and result files are not included in this repository.

## Background

Stars and gas in the outer parts of disk galaxies orbit faster than the
Newtonian gravity of the visible (baryonic) matter predicts. The usual
explanation is a dark matter halo; MOND instead modifies the law of dynamics.
The manuscript explores a third idea: that gradients in the information content
of the matter distribution contribute an extra term. It proposes

    G_mn = 8 pi G T_mn + alpha I_mn

where `I_mn` is built from the Fisher information metric, and tests the
phenomenological rotation-curve formula

    Vobs^2(r) = Vbar^2(r) + alpha I(r) r^2

This repository tests **only that formula**. It does not test or derive the
field equations.

## Question being tested

1. Does adding `alpha I r^2`, with one fitted `alpha` per galaxy, describe the
   rotation curves better than baryons alone?
2. Is `alpha` similar from galaxy to galaxy, as a universal constant should be?
3. How does the fit compare with MOND at a fixed acceleration scale?

## Data

SPARC (Lelli, McGaugh & Schombert 2016) provides 175 disk galaxies. Each
`*_rotmod.dat` file lists, by radius:

| Column | Meaning | Unit |
|---|---|---|
| `r` | galactocentric radius | kpc |
| `v_obs` | observed rotation velocity | km/s |
| `err` | uncertainty on `v_obs` | km/s |
| `v_gas` | gas contribution | km/s |
| `v_disk` | stellar disk contribution at mass-to-light ratio 1 | km/s |
| `v_bul` | bulge contribution at mass-to-light ratio 1 | km/s |

The pilot sample is NGC 3198, DDO 154, UGC 2885, NGC 2403, IC 2574, UGC 128,
NGC 5585 and NGC 7793.

## Layout

| Path | Purpose |
|---|---|
| `icg_sparc/model.py` | data loading, baryonic model, `I(r)`, fit, MOND, chi^2 |
| `icg_sparc/run.py` | command line, sample selection, summaries, output files |
| `scripts/get_data.py` | checksum verification and extraction of SPARC data |
| `tests/test_model.py` | tests on synthetic inputs |
| `.github/workflows/tests.yml` | runs the tests on GitHub |

## Run

    python -m venv .venv && source .venv/bin/activate
    pip install -r requirements.txt
    python -m pytest
    python scripts/get_data.py            # or: --zip path/to/Rotmod_LTG.zip
    python -m icg_sparc.run --pilot --out results_pilot
    python -m icg_sparc.run --out results_full
    python -m icg_sparc.run --no-clip --out results_noclip

Each run writes `per_galaxy.csv` and `summary.json`.

On Windows, create the environment with `py -m venv .venv` and use
`.\.venv\Scripts\python` in place of `python`.

Options: `--threshold`, `--ups-disk`, `--ups-bul` and `--no-clip`.

## Outputs

| Field | Meaning |
|---|---|
| `alpha` | fitted coupling for the galaxy, (km/s)^2 |
| `n`, `n_fit`, `n_dropped` | usable points, points used in the fit, points removed |
| `n_negative_v2` | points where the predicted `V^2` was negative |
| `chi2_baryon`, `chi2_icg`, `chi2_mond` | reduced chi^2; lower means closer to the data |
| `r_fisher` | correlation between `I(r)` and the velocity-squared residual |
| `alpha_cov` | standard deviation of `alpha` divided by the absolute mean |
| `fraction_icg_beats_*` | share of galaxies where ICG has the lower chi^2 |
| `wilcoxon_p_icg_better_than_baryon` | paired one-sided test, given at least 6 galaxies |
| `skipped` | galaxies that could not be fitted, with the reason |

A large `alpha_cov` argues against a single universal coupling. A lower chi^2
than baryons alone is expected when a free parameter is added to fill a missing
velocity, so it is not by itself evidence for the theory.

## Tests

The tests check that the code recovers an injected `alpha`, computes `I(r)` for a
power law, treats negative gas velocities correctly, and runs end to end. They
say nothing about whether the physical model is correct.

## Method

1. `Vbar^2 = Vgas|Vgas| + 0.5 Vdisk|Vdisk| + 0.7 Vbul|Vbul|`
2. `I = (dln(Vbar^2/r)/dr)^2`, second-order finite differences
3. `Y = max(Vobs^2 - Vbar^2, 0)`; keep `Y > 4 (km/s)^2`
4. Unweighted least squares `Y = alpha * I r^2`
5. Reduced chi^2 for baryons only, ICG and MOND

## Choices not fixed by the manuscript

| Choice | Used here |
|---|---|
| Negative component velocities | signed square, `V\|V\|` |
| Points with `Vbar^2 <= 0`, `r <= 0` or zero error | dropped, counted in `n_dropped` |
| Points in chi^2 | all usable points |
| Degrees of freedom | `N` (baryons, MOND), `N-1` (ICG) |
| MOND function | `g = g_bar / (1 - exp(-sqrt(g_bar/a0)))` |
| Pearson `r_fisher` | `I` against unclipped residual |
| Standard deviation for CoV | population |
| Negative predicted `V^2` | set to 0, counted in `n_negative_v2` |
| Minimum points per galaxy | 3 |

## Known issues

- With clipping on, `X >= 0` and `Y > 0`, so `alpha` cannot be negative. The
  manuscript reports a negative value for IC 2574, so its numbers must come from
  a different procedure. `--no-clip` is a variant that permits negative values.
- `Vbar^2/r` is an acceleration, not a surface density.
- `alpha` has units of (km/s)^2, since `I r^2` is dimensionless.
- The covariant theory does not currently justify `Vinfo^2 = alpha I r^2`; treat
  this as an empirical fitting formula.
- ICG gets one fitted parameter per galaxy while MOND gets none, and the fit is
  unweighted. Neither chi^2 comparison is a like-for-like model test.
- The Wilcoxon test is a descriptive check, not a model-selection criterion.

## Licence

Code: MIT, see [LICENSE](LICENSE). SPARC data are not covered by this licence;
they are CC BY 4.0 and belong to their authors
(https://zenodo.org/records/16284118).

## Reference

Lelli, F., McGaugh, S. S. & Schombert, J. M. 2016, AJ, 152, 157.

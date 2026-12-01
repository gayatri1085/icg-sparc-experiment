# ICG SPARC pilot experiment

Code for the pilot rotation-curve test in *Same Ingredients, Different Universe:
A Fisher-Geometric Extension of General Relativity* (Rayasam & Dwarakesh S).

> **Status:** reimplementation of Appendix C of the manuscript. It has been tested
> on synthetic data only. It has **not** yet been run on SPARC, and the numbers in
> the manuscript have **not** been reproduced with it.

## Run

    python -m venv .venv && source .venv/bin/activate
    pip install -r requirements.txt
    python -m pytest
    python scripts/get_data.py            # or: --zip path/to/Rotmod_LTG.zip
    python -m icg_sparc.run --pilot --out results_pilot
    python -m icg_sparc.run --out results_full
    python -m icg_sparc.run --no-clip --out results_noclip

Each run writes `per_galaxy.csv` and `summary.json`.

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

No licence has been chosen yet. Add a `LICENSE` file before inviting reuse.
SPARC data are CC BY 4.0 and belong to their authors.

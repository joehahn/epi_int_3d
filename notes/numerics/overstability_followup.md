# Viscous overstability: parked for a follow-up paper (2026-12-25)

The paper is on track to be too long, so the author moved the overstability investigation to future work. This note says
what was found, what was kept, and how to resume. The theory and the former Appendix B's LaTeX are in
`resolution_limit.md`.

## What was found

A small axisymmetric epicyclic wave of lattice wavenumber phi was seeded in the ring of `tests/density_waves` (no
satellite), and its growth rate compared with O7 (`notes/equations.md`),

    gamma = -(K/2)[nu_b + (nu_eff - nu_b - 4 x nu_s/3)/(1 - x)],  K = sin^2(phi)/Delta^2,  x = X(phi)/kappa^2.

**These runs (2026-11-27) predate the nearest-particle stencil fix (issue 11, 2026-12-06): rerun before quoting any number.**

| run | nu_s, nu_b | streamlines, orbits | phi/pi | x | gamma/(K nu) measured | O7 | ratio |
|---|---|---|---|---|---|---|---|
| S1 | 1e-11, 0 | 800, 100 | 0.254 | 0.0427 | +0.3919 | +0.3934 | 0.9963 |
| S2 | | | 0.504 | 0.0726 | +0.4245 | +0.4276 | 0.9928 |
| S3 | | | 0.754 | 0.0905 | +0.4461 | +0.4491 | 0.9933 |
| S01 | 1e-11, 0, no ring gravity | 800, 100 | 0.254 | 0 | +0.3477 | +0.3481 | 0.9989 |
| S02 | | | 0.504 | 0 | +0.3471 | +0.3481 | 0.9972 |
| S03 | | | 0.754 | 0 | +0.3477 | +0.3481 | 0.9990 |
| C1 | 0, 1e-11 | 800, 100 | 0.254 | 0.0427 | -0.5010 | -0.5000 | 1.0019 |
| C2 | | | 0.504 | 0.0726 | -0.5021 | -0.5000 | 1.0042 |
| C3 | | | 0.754 | 0.0905 | -0.5008 | -0.5000 | 1.0017 |
| A1 | 1e-11, 1e-11 | 800, 500 | 0.269 | 0.0448 | -0.1094 | -0.1042 | 1.0498 |
| A2 | | | 0.519 | 0.0741 | -0.0795 | -0.0707 | 1.1245 |
| A3 | | | 0.769 | 0.0912 | -0.0553 | -0.0501 | 1.1040 |
| D1 | 1e-11, 2e-11 | 800, 100 | 0.254 | 0.0427 | -0.3087 | -0.3033 | 1.0176 |
| D2 | | | 0.504 | 0.0726 | -0.2959 | -0.2862 | 1.0338 |
| D3 | | | 0.754 | 0.0905 | -0.2810 | -0.2754 | 1.0201 |
| AH1 | 2.5e-12, 2.5e-12 | 1600, 500 | 0.259 | 0.0871 | -0.0607 | -0.0551 | 1.1029 |
| AH2 | | | 0.510 | 0.1465 | +0.0122 | +0.0222 | 0.5490 |
| AH3 | | | 0.760 | 0.1817 | +0.0656 | +0.0734 | 0.8938 |

(nu is nu_s, or nu_b in runs C.) No streamlines crossed.

- Shear viscosity alone makes every wave grow, and bulk viscosity alone damps it, both within 1% of O7.
- Self-gravity is destabilizing: for nu_b = nu_s the onset is x_c = 0.130, and the wave below it decays while the two above grow.
- A viscous lattice is stable at every wavelength only if R = 2 pi^2 G sigma/(kappa^2 Delta) < 2/7 for nu_b = nu_s, or < 4/5
  for nu_b = 2 nu_s. This limits how many streamlines a viscous, self-gravitating run can use.

## Open questions

- With both viscosities on, the measured rates sit up to 0.011 K nu below O7 (waves damp slightly faster than the sum of the
  separate viscosities' rates). Cause not found; first see whether it survives the stencil fix.
- Only the linear growth of seeded waves was tested: not saturation, nor a viscosity that varies with sigma (the code has beta = 0).

## What was kept

- Theory: O1-O7 in `notes/equations.md`, `notes/sympy/viscous_overstability.py`. O6 is still used by the paper (viscous damping
  of the density wave), and O7 by its one-sentence remark in the section on the viscous damping rate.
- Test: `tests/overstability/inputs.py` and `overstability.ipynb` (executed, with its plots), `tests/overstability_analysis.py`,
  `seed_mode` in `tools/patches.py`, and the figure script `paper/figures/overstability.py`, which the notebook calls.

## What was deleted on 2026-12-25

- The 24 runs' outputs and logs (1.6 GB, git-ignored, pre-stencil-fix).
- `paper/numbers/overstability.tex` and `overstability_numbers()` in `tools/paper_numbers.py` (the `\os...` macros), the figure's
  PDF and PNG, and the chain nodes of those numbers, the figure and the notebook. The tracked ones are in git at `842ed3e`.

## To resume

1. `NUMBA_NUM_THREADS=5 uv run python tools/run_simulations.py tests/overstability -j 1`. The test must be named: a run of all
   the tests skips it.
2. Re-execute the notebook and compare it with the table above.
3. For a paper, restore the macros, their function and the chain nodes from `842ed3e`.

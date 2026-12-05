# Issues found in epi_int_lite

Problems found in epi_int_lite (master, commit 5e0942a) while porting and extending it. `source/`
stays a straight port of epi_int_lite, so these are fixed in the faster code and epi_int_3d,
not there, unless noted. Changes made by the Python 3 port itself are in `port_changes.md`.

## Summary of the fixes

The fixes are applied at run time (`tools/patches.py`, called from a test's `inputs.py`) or in the
faster driver (`fast/epi_int_3d.py`). The ring-gravity fixes (issues 7 and 9) are on by default in
`fast/epi_int_3d.py` since 2026-10-24, and so are the seam fix (issue 10), the shear-torque fix
(issue 12, since 2026-11-25), the viscosity-gating fix (issue 6, since 2026-11-25) and the Toomre fix (issue 13, since 2026-12-05); its input `epi_int_lite_gravity = True` turns them all off. The
others, except the crossing check, are opt-in. So the reference driver, and `fast/epi_int_3d.py`
with `epi_int_lite_gravity = True`, give epi_int_lite's results bit for bit.

| issue | what is wrong | fix | changes results? |
|---|---|---|---|
| 1 | the streamline-crossing check misfires near θ = ±π and stops runs | `patches.apply()` | no (only when a run stops) |
| 4 | the outer edge's viscous/pressure flux is taken at the wrong longitudes | `patches.apply(fix_edge='own')` | slightly |
| 6 | bulk viscosity is skipped when shear viscosity is 0, and shear's radial stress when bulk is 0 | `patches.apply(fix_viscosity=True)`; `fast/epi_int_3d.py` input `fix_viscosity` (default on) | only with one viscosity off |
| 7 | each streamline's gravity uses the perturbed particle's linear density λ, not its own | input `fix_lambda` (`fast/epi_int_3d.py` only; default on) | slightly |
| 9 | the wire's pull is measured at the crossing point, and its direction taken from the velocity | inputs `nearpoint`, `shape_slope` (`fast/epi_int_3d.py` only; default on) | slightly (m = 1); by ~m for m ≥ 2 |
| 10 | `delta_f` pairs the first and last particle of a streamline without the 2π offset: surface-density plots made from unwrapped arrays notch at θ = ±π, and the viscous forces on the particles beside θ = ±π are off by up to a few % | `patches.apply(fix_seam=True)`; `fast/epi_int_3d.py` input `fix_seam` (default on) | the plots, yes; the evolution, no (≤ 6×10⁻⁵ in q) |
| 12 | the interior shear-viscous acceleration is −(1/σ)∂(F/r)/∂r, not hahn13's −(1/σr)∂F/∂r: an extra F/σr² on every interior particle | `patches.apply(fix_shear_torque=True)`; `fast/epi_int_3d.py` input `fix_shear_torque` (default on) | slightly (net torque ≲ the ring's fractional width × the edge torques) |

Still open: closely spaced eccentric streamlines go unstable when sampled by too few particles
(issue 3), properties of the pressure and viscosity scheme (issue 5), and index-based interpolation
stencils, harmless so far (issue 11). Issue 8, the omitted pull
of a particle's own streamline, was a deliberate choice and stays as it is for now. Issue 2 was an outdated
test input, fixed in this repo's copy.

## 1. The streamline-crossing check misfires near θ = ±π

- **Found:** Phase 0b benchmark (`notes/phase0b/benchmark.md`), 2026-10-18.
- **What:** `monitor_streamlines()` (`source/helper_fns.py:423`) estimates each streamline's gap
  to its inner neighbor with `interpolate_fn()` on arrays that are not wrapped in longitude. For
  a streamline's first and last particle, `sidestep()` borrows a point from the other end of the
  array without adding ±2π to its longitude, so the 3-point Lagrange fit spans
  θ ≈ (2.8, 3.1, −3.1) and extrapolates wildly. The check then reports crossing streamlines
  that have not crossed, and `update_display()` stops a self-interacting run.
- **When it bites:** the error grows with eccentricity and with the longitude gap between
  particles, and is compared with the streamline spacing. In the benchmark ringlet (spacing
  10⁻⁵, e = 0.005, 10–40 particles per streamline) it fired after 7–143 steps in every case,
  while the true smallest gap stayed at 0.5–0.7 of the spacing. Bending-wave runs are in the
  same regime.
- **Effect on hahn25:** none found. None of the 21 self-interacting test runs (`tests/spreading`,
  the 20 libration runs) was flagged. The forces are unaffected, since `accelerations()` wraps the
  ring with `wrap_ring()` first.
- **Fix:** run the check on `wrap_ring()`-padded arrays, as `benchmark/benchmark.py`'s
  `min_separation()` does. To be made in the faster driver (Phase 0b), with tests that it does
  not misfire on the benchmark ringlet and still catches a ringlet whose streamlines do cross.
  **Done** in `tools/patches.py` (`patches.apply()`, used by `tests/nominal/inputs.py` and
  `explore/run.py`); `fast/epi_int_3d.py` runs that wrapped check as a kernel. Runs whose inputs.py
  does not call `patches.apply()` still use the original check. Fixed.

## 2. `tests/unperturbed/inputs.py` predates the current driver

- **Found:** Python 3 port (Phase 0), 2026-10-17.
- **What:** it defines `confine_edges`, which the driver no longer reads, and lacks
  `confine_inner_edge` and `confine_outer_edge`, which the driver requires, so the test stops
  with a `NameError`.
- **Effect on hahn25:** none; it is a test input only.
- **Fix:** both set to `False` (the old setting) in this repo's `tests/unperturbed/inputs.py`;
  see `port_changes.md`. Fixed.

## 3. Closely spaced eccentric streamlines go unstable when sparsely sampled

- **Found:** checking that the Phase 0b benchmark ringlet stayed well behaved, 2026-10-18.
- **What:** an eccentric ringlet with streamline spacing 10⁻⁵ (e = 0.005, a de/da = 0.336, the
  wide 10⁻⁹ libration ringlet's surface density, 10–100 streamlines) stays smooth for a few tens
  of orbits; then a kink localized in longitude appears in every streamline's r(θ), grows by
  ~20× in ~25 orbits, the streamlines cross and the code makes NaNs. Run with the reference
  helper functions, without the driver's (misfiring, issue 1) stop:

  | variant (Nr = 30, Nt = 20 unless noted) | unstable after |
  |---|---|
  | as above | ~100 orbits |
  | Nt = 40 | ~70 orbits |
  | Nt = 80 | ~50 orbits |
  | Nt = 241 (the libration tests' sampling) | stable for 480 orbits |
  | Nr = 10 | ~140 orbits |
  | Nr = 100 | ~90 orbits |
  | ring gravity off (viscosity only) | ~110 orbits |
  | viscosity off (gravity only) | ~200 orbits |
  | dt = 0.25 instead of 0.5 | ~100 orbits |
  | a de/da = 0 | ~130 orbits |
  | circular streamlines | stable for 380 orbits |

- **So far:** it needs eccentric streamlines and some ring force, but not self-gravity, and it is
  not the timestep. It is not monotonic in Nt. The cause (numerical, e.g. the 3-point Lagrange
  interpolation between sparsely sampled eccentric streamlines, or physical) is unknown.
- **Effect on hahn25:** none known; the libration tests (2 streamlines, Nt = 241, spacing
  5×10⁻⁴–10⁻³) are stable.
- **Effect on epi_int_3d:** bending-wave runs have closely spaced streamlines with Nt ≈ 20, and
  satellite forcing makes them eccentric, so this needs to be understood before Phase 5. The
  Phase 0b benchmark uses circular streamlines meanwhile. Open.
- **Update (2026-10-19), the nominal ringlet at 333 streamlines** (`explore/twist0_n333_*`): every
  crossing checked (7 runs), except shear-only (issue 6), is a sawtooth along the streamlines at the particle
  scale, azimuthal wavenumber m ≈ Nt/2 (Nt = 20: m = 9; 40: m = 17–20; 320: m = 157), growing near
  (a − a_mid)/Δa₀ ≈ +0.2 from round-off. It needs neither eccentricity (circular streamlines crossed
  at ~216 orbits, m = 20) nor self-gravity (~168 orbits) nor viscosity (~849 orbits), and more bulk
  viscosity barely delays it. The code's axisymmetric modes (`notes/numerics/viscous_stability.py`,
  exact interpolation) are stable for all these cases, so the instability lives in the discretization
  along the streamlines, i.e. the 3-point Lagrange interpolation between neighbouring streamlines'
  particles. That is also why it depends on Nt. The shear-only crossings are different: a viscous
  overstability of the code's axisymmetric modes (growth 0.2–0.5 per orbit, wavelength ~4 spacings).

## 4. The outer-edge flux in `A_P()` is evaluated at the wrong longitudes

- **Found:** checking the ring-pressure code against hahn13, 2026-10-18.
- **What:** hahn13 (Eq. 23 and text) gives the outermost streamline the acceleration
  p(r − Δ)/λ, the pressure of its inner neighbor at the particle's longitude. `A_P()`
  (`source/helper_fns.py:189`) uses `interpolate_fn(t, P, 1)[-2]`: the outer streamline's own P,
  interpolated to the longitudes of the inner neighbor's particles, then applied column by column to
  the outer streamline's particles. Using the outer streamline's own (one-sided) P would match the
  inner edge, `A[0] = -P[0]/λ`, but the longitudes are off by up to ~1.6 particle spacings in an
  eccentric ringlet, which changed the outer-edge value by up to 70% in one test state.
- **Scope:** `A_P()` also gives the shear- and bulk-viscous accelerations, so this affects
  viscosity, used in hahn25, as well as pressure (unused there).
- **Test:** the tapered π-twist nominal ringlet (`explore/taper/nr0100_pi*`, 100 streamlines,
  10⁴ orbits, viscosity on, pressure off) with three outer-edge terms:

  | outer-edge term | max q | width | last gap, outer/inner | max raggedness |
  |---|---|---|---|---|
  | as coded | 0.387 | ×2.655 | 23.67/23.51 | 1.0×10⁻⁴ |
  | own P, own longitudes (`--fix-edge-own`) | 0.387 | ×2.655 | 23.67/23.51 | 3.4×10⁻⁵ |
  | hahn13's p(r − Δ) (`--fix-edge`) | 0.297 | ×2.792 | 34.89/23.51 | 3.3×10⁻⁵ |

- **So:** the code's choice of the outer streamline's own one-sided flux is right: it mirrors the
  inner edge and keeps the edges symmetric, while hahn13's literal p(r − Δ) does not. The only
  error is the longitudes, which adds a little raggedness (×3) and nothing else visible.
- **Effect on hahn25:** probably negligible (smooth streamlines, Nt = 241); not checked.
- **Fix:** `A[-1] = P[-1]/lambda_[-1]`: `tools/patches.py`, `apply(fix_edge='own')` (opt-in; the
  table's second row). Not yet in a kernel or a regression test. Minor. Fixed (opt-in).

## 5. Ring-pressure scheme: omitted term and two properties of the discretization

- **Found:** same check; sympy checks P1–P7 in `notes/sympy/ring_pressure.py`.
- **Omitted term:** hahn13 also has the pressure gradient along a streamline,
  A_p = −(∂p/∂θ)/(rσ). The code omits it; it is smaller than the radial term by ~qΔa/a.
- **Momentum:** with the edge terms, the net radial pressure force on the ring is
  (−p₀ + p₁ + p_{N−2} − p_{N−1})/2 ≠ 0 (P3). The same holds for the viscous fluxes.
- **Odd–even decoupling:** central differences do not see a grid-scale zigzag of the
  streamlines, so pressure exerts no restoring force on it (P6), and likewise for the viscous
  fluxes. This may be why viscously spreading ringlet edges develop alternating gaps (seen in
  `explore/nominal`, 1000 streamlines).
- **Status:** properties of the published scheme, recorded for epi_int_3d's design. Open.

Issues 4 and 5 are minor for the nominal simulation. Decision (2026-10-18): if the z ≠ 0 runs use
pressure, pressure gets a deep dive then (physics and code) before it is relied on.

## 6. Bulk viscosity is skipped when shear viscosity is zero, and vice versa for the radial stress

- **Found:** switching viscosity terms off separately in the 333-streamline nominal ringlet
  (`explore/twist0_n333_off`), 2026-10-19.
- **What:** `accelerations()` in `source/helper_fns.py` computes the viscous accelerations only
  `if ((c > 0.0) or (shear_viscosity > 0.0))`, so with pressure off and `shear_viscosity = 0` the
  bulk viscosity is silently skipped: the bulk-only run is bit-for-bit the run with no viscosity.
  Conversely the radial viscous stress, which carries shear viscosity's 4ν_s/3 and −2ν_s/3 parts as
  well as the bulk terms, is computed only `if (bulk_viscosity > 0.0)`, so with `bulk_viscosity = 0`
  shear viscosity exerts only its azimuthal stress.
- **Effect on hahn25:** none: its runs have both viscosities on.
- **Effect on epi_int_3d:** setting one viscosity to zero does not do what it says.
- **Fix:** `tools/patches.py`, `apply(fix_viscosity=True)` (opt-in): σ is computed when any of c, ν_s,
  ν_b is positive, and the radial stress when ν_s or ν_b is. Runs with both viscosities on are
  unchanged bit for bit (checked, nominal ringlet, 300 steps). `fast/epi_int_3d.py` applies it by default
  since 2026-11-25 (input `fix_viscosity`, off with `epi_int_lite_gravity = True`), for viscous density-wave
  runs with one viscosity off; `tests/test_viscosity.py::test_viscosity_gating` tests it.
- **What it showed** (333-streamline nominal ringlet, Nt = 40, gravity on, to 10³ orbits; this is
  probably issue 3's instability): both viscosities, crossed at ~145 orbits; shear only, full stress,
  ~57 orbits; shear's azimuthal stress only (the unfixed shear-only run), ~23 orbits; bulk only, no
  crossing; no viscosity, ~849 orbits; viscosity but no gravity, ~168 orbits. So the shear stress
  drives the crossing, and the radial stresses (shear's radial part, and bulk) slow it.

## 7. Each perturbing streamline's gravity uses the perturbed particle's own λ

- **Found:** deriving the vertical streamline gravity (`notes/phase2/streamline_gravity.md`),
  2026-10-20.
- **What:** `ring_gravity()` computes A = 2Gλ/Δ_r with λ = `lambda_` of the perturbed particle,
  m₁Ω/(2πv) evaluated at that particle, for every perturbing streamline. The pull of streamline a′
  should use that streamline's own λ′ at the particle's longitude.
- **Effect:** λ′ − λ ≈ (a′ − a)∂λ/∂a, so each term is off by about 2G∂λ/∂a, whichever side a′ lies
  on. For circular, equal-mass streamlines λ = m₁/(2πa), so the fix adds −Σ_{a′} Gm₁/(πaa′) ≈
  −Gm_r/(πa²): a nearly uniform inward pull, about m_r/M_p of the planet's. That is the same order as
  the streamlines' curvature, which the wire approximation already neglects.
  - Nominal ringlet at 100 streamlines, 5000 orbits (`benchmark/runs/lamfix`, git-ignored): the
    mean precession rate changes by 1.4×10⁻⁷ of itself, the periapse twist (oscillating between
    −0.39 and −0.01 rad) by at most 9×10⁻⁶ rad, e by 6×10⁻⁵ of itself and a by 10⁻¹¹.
- **Fix:** in `fast/epi_int_3d.py`, input `fix_lambda = True` (on by default since 2026-10-24;
  `epi_int_lite_gravity = True` turns it off, so the reference results stay reproducible bit for bit). The kernel `kernels.ring_gravity_lam_parallel` interpolates λ
  of the perturbing streamline to the particle's longitude with the same Lagrange weights as r′.
  Tested by `tests/test_kernels.py` (closed-form sums on a circular ringlet, including the
  correction above). With the fix off, all benchmark final states still match the reference. Fixed.
- **Origin:** new in epi_int_lite. epi_int's 2D `ring_gravity` (IDL, `subroutines.pro`,
  github.com/joehahn/epi_int commit df16977, 2015) uses the perturbing streamline's own λ′,
  `g = 2*shift(lambda, 0, -j)/(r_j - r)`. It takes λ′ from the same-index particle, without
  interpolating, and takes v_r′/v_θ′ the same way (marked "approximate"; the interpolated "exact"
  form is commented out).

## 8. The pull of the particle's own streamline is left out (deliberately)

- **Found:** comparing with epi_int's 2D `ring_gravity` (same version as above), 2026-10-23.
- **What:** hahn13 Eq. 21 adds the tangential pull of the particle's neighbors along its own
  streamline, A_θ = 2G(λ₊/Δ₊ − λ₋/Δ₋), with Δ± the distances to the leading and trailing neighbors.
  epi_int computes it, as `At_sl = 2*(lambda_plus/delta_plus - lambda_minus/delta_minus)`, and adds
  `At_sl*vr/vt` to A_r. epi_int_lite's `ring_gravity()` sums over the other streamlines only. The
  author dropped the term from epi_int_lite on purpose, but no longer recalls why (2026-10-23).
- **Effect:** not assessed. The term vanishes for evenly spaced particles of equal λ. It is nonzero
  where particles bunch along a streamline, as in a wave that compresses the streamline along its
  length.
- **Decision:** leave it out of epi_int_3d too, for now (the user, 2026-10-23). Revisit if a test
  needs the pull of along-streamline bunching.

## 9. The wire's distance and direction

- **Found:** reviewing epi_int_lite's `ring_gravity()` against hahn13 Fig. 3 (the user), 2026-10-24.
- **What:** two approximations in the wire's geometry.
  - *Distance:* hahn13 Fig. 3 and Eq. 19 take A_g = 2Gλ/Δ with Δ the perpendicular distance to the
    wire's nearest point, Δ = d_r cos φ, where d_r = r′ − r is the radial gap at the particle's longitude
    (the crossing point). `ring_gravity()` uses Δ = d_r but keeps the near point's direction,
    A = (2Gλ/d_r)(cos φ, −sin φ). The exact wire is (2Gλ/d_r)(1, −tan φ) (`notes/equations.md` G3,
    G14), which is hahn13 Eq. 20 without its small-e approximation. So epi_int_lite's pull is too weak by
    cos φ = 1 − O(φ²), about 10⁻¹⁰ in a planetary ring. epi_int (IDL) coded (2Gλ′/d_r)(1, −v_r′/v_θ′), the
    exact form.
  - *Direction:* tan φ = v_r′/v_θ′, the perturbing streamline's velocity at the crossing point. That is
    the streamline's tangent only if its shape is stationary. For a pattern rotating at Ω_p the velocity's
    slope is smaller than the shape's by 1 − Ω_p/Ω (G6), about 1/m at an m-armed resonance, so the torques
    between the streamlines of an m ≥ 2 wave would be too small by about m. For epi_int_lite's slowly
    precessing m = 1 ringlets the error is O(ϖ̇/Ω).
- **Fix:** in `fast/epi_int_3d.py`, inputs `nearpoint = True` (Δ = d_r cos φ) and `shape_slope = True`
  (tan φ = s_r = (∂r′/∂θ)/r′, the derivative of the same Lagrange polynomial). Both are on by default;
  `epi_int_lite_gravity = True` turns them off, for bit-for-bit regression against the reference. Tested by `tests/test_kernels.py` (m = 2 streamlines whose
  velocities are along half the shape's slope).
- **Effect** (nominal ringlet, 100 streamlines, 5000 orbits, `fix_lambda` on, `benchmark/runs/wire`,
  git-ignored): `nearpoint` changes r by 2×10⁻⁹ of the ringlet's width and e by 10⁻⁸ of itself;
  `shape_slope` changes r by 4×10⁻⁸ of the width and e by 2×10⁻⁶ of itself. With `shape_slope` the
  total angular momentum drifts 2×10⁻¹³ over the run, against 1.1×10⁻¹² with the velocity slope
  (`notes/numerics/angular_momentum.md`). Same run time.
- **Effect on hahn25's libration tests** (2026-10-29; all 20 of `tests/libration`, two-streamline ringlets,
  `fast/epi_int_3d.py` with its default gravity versus `epi_int_lite_gravity = True`;
  `explore/libration_gravity/run_all.py`, `compare.py`, results in `compare.txt`): the libration frequency
  changes by at most 1.5×10⁻⁴ of itself, against simulation-versus-BGT ratios of 1.005 to 2.77, so the
  libration figure is unchanged. The libration amplitude I and the equilibrium Δe change by up to 1% (largest
  at the highest masses), and that is all `shape_slope`: with it off (two masses rerun), `fix_lambda` and
  `nearpoint` change I and Δe by ≤ 1.5×10⁻⁴. The velocity's slope underestimates an m = 1 ringlet's tilt by
  ϖ̇/Ω ≈ (3/2)J₂(R_p/a)² ≈ 0.4% (G6), so epi_int_lite's tangential pull is that much too weak. Positions
  differ by up to 1.5% of the ringlet's width by the run's end, an along-orbit phase drift of ~10⁻⁴ rad. The
  `epi_int_lite_gravity` runs match the reference's outputs bit for bit. Note when comparing runs: the driver
  re-indexes a particle that crosses θ = ±π, and two runs can do so one output apart, so align each
  streamline's particles first.

## 10. `delta_f` across θ = ±π: a notch in surface-density plots, and slightly wrong viscous forces at the seam

- **Found:** the user, 2026-10-29: a notch in the surface density versus longitude of the nominal
  self-confining ringlet (`tests/self_confining/nominal.ipynb`, the t/τ_ν = 0.3 curve), seen before in
  other epi_int_lite runs. It is in the original epi_int_lite run's figure too.
- **What:** `interpolate_fn` (which `delta_f` uses) takes a particle's longitude neighbours with
  `sidestep`, which rolls each streamline's row around without adding ±2π. So for the first and last
  particle in a row, sorted by longitude, the three-point Lagrange stencil spans θ ≈ −π to +π and the
  interpolated neighbour streamline, hence Δr and σ, is wrong there.
  - *Plots:* the notebooks compute σ with `delta_f(r, t)` on unwrapped arrays, so σ is wrong at
    θ = ±π. In the nominal run's outputs the second difference of σ along a streamline spikes there,
    10² to 4×10⁴ times its median, at 836 of 1001 outputs; with the arrays wrapped first (`wrap_ring`,
    as `accelerations` does) the spike is gone (≈ 1.5× the median, not at the seam). In a plot against
    true anomaly the notch lands wherever periapse is relative to θ = ±π. The particles themselves have
    no feature at the seam: r along a streamline minus a smooth fit is never largest there.
  - *Dynamics:* `accelerations` wraps the arrays, so `delta_rw` is right in the interior columns but
    wrong in the wrapped edge columns 0 and Nt + 1. The viscosity routines then take `delta_f` of
    quantities built from it (`delta_P`, `delta_w`, `delta_vr`), whose stencils at columns 1 and Nt
    reach those edge columns. Test: rotate the whole ring by α = 1.234 rad, recompute the viscous
    accelerations and map them back. At outputs 3 and 200 they are identical bit for bit except at the
    particles beside the old and the new seam, where A_r differs by up to 3.5% (output 3) and 4×10⁻⁵
    (output 200) of the largest |A_r|, and A_θ by 4×10⁻⁴ and 5×10⁻⁵. (At the run's end, q ≈ 0.88,
    differences appear everywhere, median 5×10⁻⁴, largest near θ ≈ 0.4π rather than at the seam;
    not yet understood.) Since the seam is fixed in inertial longitude and every particle passes through
    it, the error is spread over the ring; its effect on the evolution has not been measured.
  - *Pressure* (`ring_pressure`, off: `Q_ring = -1`) and the initial sound speed (`initialize_streamline`,
    only with `Q_ring > 0`) call `delta_f` the same way.
- **Origin:** epi_int_lite's helper_fns; epi_int (IDL) not checked.
- **Fix** (2026-10-29): `tools/patches.py` `fix_seam=True` (`apply_seam()`), on by default in
  `fast/epi_int_3d.py` (input `fix_seam`; off with `epi_int_lite_gravity = True`, so the regression runs
  stay the reference's). Pressure and viscosity are computed on the ring wrapped with two ghost columns
  per side instead of one: each nested `delta_f` spreads the outermost column's error one column inward,
  and they nest two deep (`delta_r` → P → `delta_P`, and `A_P`'s edge interpolation of P), so two ghost
  columns keep it off the real particles. Gravity keeps one ghost column (its stencil is not nested).
  Giving `sidestep` the ±2π offset instead would not do: `accelerations` calls `delta_f` on arrays
  already wrapped, and rolling those brings a ghost copy of a particle around as its own neighbour.
  With `confine_inner_edge` or `confine_outer_edge` the edge torque is now averaged over the real
  particles only. For plots, wrap with one ghost column before `delta_f` (σ is not nested), as
  `tests/self_confining/nominal.ipynb` now does.
- **Tests:** `tests/test_seam.py`, on an eccentric four-streamline ringlet with viscosity: rotating the
  ring by α changes the viscous accelerations beside the seam by up to 8×10⁻⁴ of the largest without the
  fix, and by ≤ 3×10⁻¹² (roundoff) everywhere with it; away from the seam the fix changes nothing, bit
  for bit (with and without issue 6's fix). The regression suite passes.
- **Effect** (`tests/self_confining`, the run before the fix kept in `explore/self_confining_seam/before/`,
  git-ignored): over 135 000 orbits q changes by ≤ 6×10⁻⁵, the mean e by ≤ 1×10⁻⁶ of itself, Δa by
  ≤ 3×10⁻⁶; total angular momentum is conserved to 9.6×10⁻⁸ (9.2×10⁻⁸ before). The seam is fixed in
  inertial longitude and every particle passes through it, so its error was spread thinly over the
  ring. Fixed; the σ plot's notch is gone.


## 11. Interpolation stencils are chosen by particle index, not by longitude

- **Found:** GPT's code review of `fast/bookkeeping.py` (`reviews/2026-11-08-code-gpt.md`, finding 1;
  verdict in `reviews/2026-11-08-code-verdicts.json`), 2026-11-08.
- **What:** `interpolate_fn` takes the neighbour streamline's particles j − 1, j, j + 1 as the
  three-point Lagrange stencil for particle j, assuming same-index particles on neighbouring streamlines
  stay near the same longitude. If they drift apart by more than a particle spacing 2π/Nt, the stencil
  no longer brackets the target and the interpolation becomes extrapolation. Everything built on
  `interpolate_fn` assumes this: the crossing check (`fast/bookkeeping.crossed`), `delta_f` and so the
  viscous and pressure forces, and the surface density.
- **How large:** in the final states of our runs the largest offset is 1.37 particle spacings
  (`tests/self_confining`, 135,000 orbits, Nt = 241) and 0.78 (`tests/bending_waves`, 3,500 orbits),
  measured 2026-11-08. So the stencil brackets or nearly brackets the target, and the streamlines are
  smooth on that scale; no effect has been seen.
- **Origin:** epi_int_lite's helper_fns; epi_int (IDL) not checked.
- **Fix:** none needed yet. To do: a check of the largest same-index offset in the regression tests, so
  a run where streamlines shear apart is caught.

## 12. The interior shear-viscous acceleration is −(1/σ)∂(F/r)/∂r, not −(1/σr)∂F/∂r

- **Found:** writing out hahn13's Eqs. (26)–(29) in the paper's Section 3.3, 2026-11-25; the author asked
  which form the code uses.
- **What:** with F = −ν_sσr²∂θ̇/∂r, the angular momentum flux, a particle's tangential acceleration is
  the torque per unit mass over r, A_ν,θ = −(1/σr)∂F/∂r (hahn13 Eq. 27). `ring_shear_viscosity` in
  `source/helper_fns.py` instead sets P = F/r and `A_P` returns −(1/σ)∂P/∂r in the ring's interior, which
  adds F/σr² ≈ (3/2)ν_sΩ/r. The edge forms, −F/λr and F₋/λr, match hahn13.
- **How large:** in a uniform circular Keplerian ring (101 streamlines spanning 1 ≤ r ≤ 1.01, ν_s = 10⁻¹²)
  the code's interior A_ν,θ is 1.67 times hahn13's (3.70 vs 2.22 × 10⁻¹²), while its inner-edge value
  matches to 10⁻⁴ (−1.4998 vs −1.5000 × 10⁻⁸). The extra term is smaller than the edge acceleration by
  the streamline spacing over r, and its torque summed over the ring is smaller than the edges' by about
  the ring's fractional width; it would drift a ring outward at ~3ν_s/r, slower than it spreads by about
  that fraction. Consistent with `tests/spreading` matching Pringle (1981).
- **Effect on hahn25:** probably negligible (ringlet width/r ~ 10⁻⁴); not yet measured.
- **Origin:** epi_int_lite's helper_fns; epi_int (IDL) not checked.
- **Fix:** `tools/patches.py` `ring_shear_viscosity` applies `A_P` to F and divides by r, which gives −(1/σr)∂F/∂r inside
  the ring and leaves the edges as they were; `fast/epi_int_3d.py` applies it by default (input `fix_shear_torque`,
  off with `epi_int_lite_gravity = True`, so the regression tests still match the reference bit for bit), the
  author's choice (2026-11-25: "the new paper and the new code to be correct with no opt-in fix").
  `tests/test_viscosity.py` checks it against hahn13's Eq. (27) in a uniform Keplerian ring.

## 13. The dispersion velocity is set from Q with Ω, not κ

- **Found:** writing out the pressure in the paper's Section 3.2, 2026-12-05.
- **What:** `initialize_streamline` in `source/helper_fns.py` sets the ring's dispersion velocity to
  c = ⟨Q_ring πGσ/Ω⟩, the mean over the ring, but Toomre's Q is cκ/πGσ (Toomre 1964; hahn13 sets Q = cκ/πGσ₀ = 2).
- **How large:** c is larger by Ω/κ ≃ 1 + (3/2)J₂(R_p/a)², 1.0037 for J₂ = 0.01, R_p = 0.5 at a = 1; zero for a
  Keplerian ring.
- **Effect on hahn25:** negligible: only the ringlet of its Section 3.1 has pressure, which it found had no effect
  (and c changes by under 1% for Saturn's J₂ at a ≳ 2R_p); the others have c = 0.
- **Origin:** epi_int_lite's helper_fns; epi_int (IDL) not checked.
- **Fix:** `tools/patches.py` `toomre` wraps `initialize_streamline`, intercepts its call to `accelerations`
  (which sets the initial v_θ against pressure), rescales c there by ⟨σ/κ⟩/⟨σ/Ω⟩ and returns that c;
  `fast/epi_int_3d.py` applies it by default (input `fix_toomre`, off with `epi_int_lite_gravity = True`).
  `tests/test_pressure.py` checks c against ⟨QπGσ/κ⟩ with σ computed from its definition. No run in the paper
  uses pressure, so none changes.

#!/usr/bin/env python3
"""Changes to the reference implementation (source/) that are applied at run time, leaving source/
unchanged. Used by explore/run.py and by tests/nominal/inputs.py.

- The streamline-crossing check wraps the ring in longitude first, because the original misfires
  near theta = +-pi for eccentric, closely spaced streamlines and stops the run (issue 1 in
  notes/epi_int_lite_issues.md). A run still stops on a real crossing or a NaN. Always applied.
- taper=f tapers the ringlet's edges: streamlines still have equal masses, but are placed at
  equal-mass quantiles of a surface density that is flat across the middle and falls as cos^2 to
  zero over a fraction f of the width at each edge, so the initial sigma has no step at the edges.
- fix_edge='own' gives the outer streamline its own one-sided pressure or viscous flux at its own
  longitudes, the mirror image of the inner edge (issue 4); fix_edge='hahn13' instead uses hahn13's
  p(r - Delta), the inner neighbor's flux at the outer particles' longitudes. fast/epi_int_3d.py applies 'own' by default.
- fix_viscosity=True computes the viscous accelerations whenever either viscosity is on (issue 6):
  the reference skips bulk viscosity when shear_viscosity = 0 and pressure is off, and skips shear
  viscosity's radial stress when bulk_viscosity = 0. Runs with both viscosities on, or both off,
  are unchanged bit for bit. fast/epi_int_3d.py applies it by default.
- fix_seam=True computes pressure and viscosity on the ring wrapped with two ghost columns per side
  instead of one (issue 10). delta_f's three-point stencil takes a particle's longitude neighbours by
  rolling the row around without the 2 pi offset, so it is wrong in the outermost column, and each
  nested delta_f (P from delta_r, then delta_P, and A_P's edge interpolation of P) spreads that one
  column inward: with one ghost column the particles beside theta = +-pi got wrong viscous forces.
  Gravity still sees one ghost column, as its stencil is not nested. Particles away from the seam get
  the same accelerations bit for bit. With confine_inner_edge or confine_outer_edge, the edge torque
  is averaged over the real particles only, not also over the ghost columns as before.
- fix_shear_torque=True gives shear viscosity hahn13's tangential acceleration in the ring's interior,
  A = -(1/sigma r) dF/dr with F = -nu_s sigma r^2 d(omega)/dr, the angular momentum flux (issue 12). The
  reference uses -(1/sigma) d(F/r)/dr, which adds F/sigma r^2. The edges, -F/lambda r and F_-/lambda r,
  are unchanged. fast/epi_int_3d.py applies it by default. With either fix, bulk_viscosity < 0 means
  nu_b = 0 (off), as the inputs say, rather than entering the radial stress.
- fix_toomre=True sets the ring's dispersion velocity from Toomre's Q = c kappa/pi G sigma (toomre64, hahn13), c the
  ring-wide mean of Q pi G sigma/kappa, rather than the reference's Q pi G sigma/Omega, larger by Omega/kappa, about
  1 + 3 J2 (Rp/r)^2/2 (issue 13). fast/epi_int_3d.py applies it by default.
- seed_mode(phi, amplitude) starts the ring with one axisymmetric epicyclic wave of lattice wavenumber phi,
  streamline j displaced radially by xi_0 cos(phi j) and kicked by v_r = kappa xi_0 sin(phi j), xi_0 =
  amplitude x the streamline spacing, for tests/overstability.

Usage, before source/epi_int_lite.py runs `from helper_fns import *`:
    import patches; patches.apply(taper=0.2)
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'source'))
import helper_fns
from helper_fns import wrap_ring, interpolate_fn, df_dr


def monitor_streamlines(monitor, r, t, timestep):
    """As helper_fns.monitor_streamlines, but with r and t wrapped in longitude first."""
    monitor['current_timestep'] = timestep
    if np.isnan(r).any() and monitor['nan_timestep'] is None:
        print('nan coordinate at timestep = ', timestep)
        monitor['nan_timestep'] = timestep
    rw = wrap_ring(r, longitude=False)
    tw = wrap_ring(t, longitude=True)
    dr = (rw - interpolate_fn(tw, rw, -1, interpolate=True))[1:, 1:-1]
    if (dr < 0).any() and monitor['streamline_crossing_timestep'] is None:
        print('steamlines cross at timestep = ', timestep)
        monitor['streamline_crossing_timestep'] = timestep
    return monitor


def tapered_spacing(n, f):
    """n points in [0, 1] at equal-mass quantiles (k + 1/2)/n of the tapered profile."""
    x = np.linspace(0.0, 1.0, 100001)
    edge = np.minimum(x, 1.0 - x)/f
    sigma = np.where(edge < 1.0, np.sin(0.5*np.pi*np.minimum(edge, 1.0))**2, 1.0)
    cdf = np.concatenate(([0.0], np.cumsum(0.5*(sigma[1:] + sigma[:-1])*np.diff(x))))
    q = (np.arange(n) + 0.5)/n
    return np.interp(q*cdf[-1], cdf, x)


def tapered(initialize, f):
    """initialize_streamline() with its uniform streamline spacing replaced by tapered_spacing()."""
    def wrapped(number_of_streamlines, particles_per_streamline, radial_width, *args, **kwargs):
        linspace = np.linspace
        def spacing(start, stop, num=50, endpoint=True, **kw):
            if num == number_of_streamlines and endpoint and start == 1.0:
                return start + (stop - start)*tapered_spacing(num, f)
            return linspace(start, stop, num=num, endpoint=endpoint, **kw)
        np.linspace = spacing
        try:
            return initialize(number_of_streamlines, particles_per_streamline, radial_width, *args, **kwargs)
        finally:
            np.linspace = linspace
    return wrapped


def seed_mode(phi, amplitude):
    """Wrap helper_fns.initialize_streamline so that it displaces streamline j radially by xi_0 cos(phi j), at
    fixed angular momentum, and kicks it by v_r = kappa xi_0 sin(phi j), xi_0 = amplitude x the streamline spacing:
    one axisymmetric epicyclic wave, xi = xi_0 cos(phi j - kappa t), of uniform amplitude. Idempotent (rewraps the unseeded
    initializer), so re-reading inputs.py does not seed twice."""
    initialize = getattr(helper_fns.initialize_streamline, 'unseeded', helper_fns.initialize_streamline)
    def wrapped(number_of_streamlines, particles_per_streamline, radial_width, *args, **kwargs):
        r, t, vr, vt, c, monitor = initialize(number_of_streamlines, particles_per_streamline, radial_width,
                                              *args, **kwargs)
        J2, Rp = args[8], args[9]
        j = np.arange(number_of_streamlines)[:, None]
        xi_0 = amplitude*radial_width/(number_of_streamlines - 1)
        vr = vr + helper_fns.Kappa(J2, Rp, r)*xi_0*np.sin(phi*j)
        r_new = r + xi_0*np.cos(phi*j)
        vt = vt*r/r_new                       #same angular momentum, so the guiding centers stay put
        print('seeded axisymmetric wave: phi =', phi, ' xi_0/spacing =', amplitude)
        return r_new, t, vr, vt, c, monitor
    wrapped.unseeded = initialize
    helper_fns.initialize_streamline = wrapped


def A_P_hahn13(lambda_, sd, P, t, delta_P, delta_r):
    """As helper_fns.A_P, but the outer edge uses the inner neighbor's P at the outer particles' longitudes."""
    A = -df_dr(delta_P, delta_r)/sd
    A[0] = -P[0]/lambda_[0]
    A[-1] = interpolate_fn(t, P, -1)[-1]/lambda_[-1]
    return A


def A_P_own(lambda_, sd, P, t, delta_P, delta_r):
    """As helper_fns.A_P, but the outer edge uses its own (one-sided) P at its own longitudes,
    the mirror image of the inner edge's -P[0]/lambda."""
    A = -df_dr(delta_P, delta_r)/sd
    A[0] = -P[0]/lambda_[0]
    A[-1] = P[-1]/lambda_[-1]
    return A


def accelerations(lambda_, G_ring, shear_viscosity, bulk_viscosity, c, r, t, vr, vt, fast_gravity, confine_inner_edge, confine_outer_edge):
    """As helper_fns.accelerations, but sigma is computed when either viscosity is on, and the radial
    viscous stress (bulk viscosity plus shear viscosity's radial part) when either is on (issue 6)."""
    h = helper_fns
    rw = h.wrap_ring(r, longitude=False)
    tw = h.wrap_ring(t, longitude=True)
    vrw = h.wrap_ring(vr, longitude=False)
    vtw = h.wrap_ring(vt, longitude=False)
    vw = np.sqrt(vrw*vrw + vtw*vtw)
    lw = h.wrap_ring(lambda_, longitude=False)
    Ar = 0
    At = 0
    if (G_ring > 0.0):
        A = h.ring_gravity(lw, G_ring, rw, tw, vrw, vtw, fast_gravity)
        Ar += A[0]
        At += A[1]
    if ((c > 0.0) or (shear_viscosity > 0.0) or (bulk_viscosity > 0.0)):          #was: c or shear only
        delta_rw = h.delta_f(rw, tw)
        sdw = h.surface_density(lw, delta_rw)
        if (c > 0.0):
            A = h.ring_pressure(c, lw, sdw, rw, tw, vrw, vtw, vw, delta_rw)
            Ar += A[0]
            At += A[1]
        if (shear_viscosity > 0.0):
            At += h.ring_shear_viscosity(shear_viscosity, lw, sdw, rw, tw, vrw, vtw, vw, delta_rw)
        if ((shear_viscosity > 0.0) or (bulk_viscosity > 0.0)):                     #was: bulk only
            Ar += h.ring_bulk_viscosity(shear_viscosity, max(bulk_viscosity, 0.0), lw, sdw, rw, tw, vrw, vtw, vw,
                delta_rw)                                                           #bulk < 0 means off
    if (confine_inner_edge or confine_outer_edge):
        At = h.edge_torques(rw, At, confine_inner_edge, confine_outer_edge)
    if (type(Ar) != int):
        Ar = Ar[:, 1:-1]
    if (type(At) != int):
        At = At[:, 1:-1]
    return Ar, At


def wrap(c, n, longitude=False):
    """helper_fns.wrap_ring with n ghost columns per side (n = 1 is wrap_ring, bit for bit)."""
    left = c[:, -n:].copy()
    right = c[:, :n].copy()
    if (longitude):
        twopi = 2*np.pi
        left -= twopi
        right += twopi
    return np.concatenate((left, c, right), axis=1)


def seam_accelerations(fix_viscosity):
    """accelerations (helper_fns' or, with fix_viscosity, this module's) with issue 10 fixed: gravity on
    the ring wrapped with one ghost column per side, pressure and viscosity with two."""
    def accelerations(lambda_, G_ring, shear_viscosity, bulk_viscosity, c, r, t, vr, vt, fast_gravity,
                      confine_inner_edge, confine_outer_edge):
        h = helper_fns
        rw = wrap(r, 2)
        tw = wrap(t, 2, longitude=True)
        vrw = wrap(vr, 2)
        vtw = wrap(vt, 2)
        lw = wrap(lambda_, 2)
        Ar = 0
        At = 0
        if (G_ring > 0.0):
            one = (slice(None), slice(1, -1))                 #the one-ghost wrap, as wrap_ring gives
            A = h.ring_gravity(np.ascontiguousarray(lw[one]), G_ring, np.ascontiguousarray(rw[one]),
                np.ascontiguousarray(tw[one]), np.ascontiguousarray(vrw[one]), np.ascontiguousarray(vtw[one]),
                fast_gravity)
            Ar += A[0][:, 1:-1]
            At += A[1][:, 1:-1]
        viscous = (shear_viscosity > 0.0) or (fix_viscosity and bulk_viscosity > 0.0)
        if ((c > 0.0) or viscous):
            vw = np.sqrt(vrw*vrw + vtw*vtw)
            delta_rw = h.delta_f(rw, tw)
            sdw = h.surface_density(lw, delta_rw)
            if (c > 0.0):
                A = h.ring_pressure(c, lw, sdw, rw, tw, vrw, vtw, vw, delta_rw)
                Ar += A[0][:, 2:-2]
                At += A[1][:, 2:-2]
            if (shear_viscosity > 0.0):
                At += h.ring_shear_viscosity(shear_viscosity, lw, sdw, rw, tw, vrw, vtw, vw, delta_rw)[:, 2:-2]
            if ((bulk_viscosity > 0.0) or (fix_viscosity and shear_viscosity > 0.0)):
                Ar += h.ring_bulk_viscosity(shear_viscosity, max(bulk_viscosity, 0.0), lw, sdw, rw, tw, vrw, vtw,
                    vw, delta_rw)[:, 2:-2]                                  #bulk < 0 means off
        if (confine_inner_edge or confine_outer_edge):
            At = h.edge_torques(r, At, confine_inner_edge, confine_outer_edge)
        return Ar, At
    accelerations.fix_seam = True
    accelerations.fix_viscosity = fix_viscosity
    return accelerations


def ring_shear_viscosity(shear_viscosity, lambda_, sd, r, t, vr, vt, v, delta_r):
    """Tangential acceleration due to shear viscosity, hahn13 Eqs. (26)-(27) (notes/equations.md W1):
    A = -(1/sigma r) dF/dr in the interior, -F/lambda r and F_-/lambda r at the edges, from helper_fns.A_P
    (or its fix_edge replacement) applied to F and divided by r."""
    h = helper_fns
    w = vt/r
    dw_dr = h.df_dr(h.delta_f(w, t), delta_r)
    F = -(shear_viscosity*sd)*r*r*dw_dr
    return h.A_P(lambda_, sd, F, t, h.delta_f(F, t), delta_r)/r


def apply_shear_torque():
    """Fix issue 12: hahn13's interior shear-viscous acceleration; idempotent."""
    if helper_fns.ring_shear_viscosity is not ring_shear_viscosity:
        print('shear-viscous torque fixed (issue 12)')
        helper_fns.ring_shear_viscosity = ring_shear_viscosity


def toomre(initialize):
    """initialize_streamline() with c = <Q pi G sigma/kappa> (issue 13). The reference computes c = <Q pi G sigma/Omega>
    and passes it to accelerations() to set the initial vt; this intercepts that call, rescales c by
    <sigma/kappa>/<sigma/Omega> (sigma and the semimajor axes as the reference computes them) and returns that c."""
    def wrapped(number_of_streamlines, particles_per_streamline, radial_width, total_ring_mass, G_ring, fast_gravity,
                shear_viscosity, bulk_viscosity, confine_inner_edge, confine_outer_edge, Q_ring, J2, Rp, *args, **kwargs):
        h = helper_fns
        acc = h.accelerations
        fixed = {}
        def intercept(lambda_, G_ring_, nu_s, nu_b, c, r, t, vr, vt, *rest):
            if c > 0.0:
                a = h.coords2elem(J2, Rp, r, t, vr, vt)[0]
                sd = h.surface_density(lambda_, h.delta_f(r, t))
                c *= (sd/h.Kappa(J2, Rp, a)).mean()/(sd/h.Omega(J2, Rp, a)).mean()
            fixed['c'] = c
            return acc(lambda_, G_ring_, nu_s, nu_b, c, r, t, vr, vt, *rest)
        h.accelerations = intercept
        try:
            r, t, vr, vt, c, monitor = initialize(number_of_streamlines, particles_per_streamline, radial_width,
                total_ring_mass, G_ring, fast_gravity, shear_viscosity, bulk_viscosity, confine_inner_edge,
                confine_outer_edge, Q_ring, J2, Rp, *args, **kwargs)
        finally:
            h.accelerations = acc
        return r, t, vr, vt, fixed.get('c', c), monitor
    wrapped.toomre = True
    return wrapped


def apply_toomre():
    """Fix issue 13: c from Q with kappa, as Toomre's Q is defined; idempotent. Apply it after any other wrapper of
    initialize_streamline, or before: it intercepts the accelerations() call either way."""
    if not getattr(helper_fns.initialize_streamline, 'toomre', False):
        print("dispersion velocity from Toomre's Q with kappa (issue 13)")
        helper_fns.initialize_streamline = toomre(helper_fns.initialize_streamline)


def apply(taper=None, fix_edge=None, fix_viscosity=False, fix_seam=False, fix_shear_torque=False):
    """Patch helper_fns: the wrapped crossing check always, and optionally an edge taper, edge fix,
    viscosity fix, seam fix and shear-torque fix."""
    helper_fns.monitor_streamlines = monitor_streamlines
    if fix_shear_torque:
        apply_shear_torque()
    if fix_viscosity:
        apply_viscosity()
    if fix_seam:
        apply_seam()
    if fix_edge == 'own':
        apply_edge()
    elif fix_edge is not None:
        print('outer-edge flux fixed (issue 4):', fix_edge)
        helper_fns.A_P = {'hahn13': A_P_hahn13}[fix_edge]
    if taper is not None and not getattr(helper_fns.initialize_streamline, 'tapered', False):
        print('edge taper fraction =', taper)
        helper_fns.initialize_streamline = tapered(helper_fns.initialize_streamline, taper)
        helper_fns.initialize_streamline.tapered = True


def apply_edge():
    """Fix issue 4: the outer streamline's pressure or viscous edge acceleration from its own flux at its own particles'
    longitudes, the mirror image of the inner edge; idempotent."""
    if helper_fns.A_P is not A_P_own:
        print('outer-edge flux fixed (issue 4): own')
        helper_fns.A_P = A_P_own


def apply_viscosity():
    """Fix issue 6: the viscous accelerations whenever either viscosity is on, with or without the seam fix;
    idempotent."""
    acc = helper_fns.accelerations
    if acc is accelerations or getattr(acc, 'fix_viscosity', False):
        return
    print('viscosity gating fixed (issue 6)')
    helper_fns.accelerations = seam_accelerations(True) if getattr(acc, 'fix_seam', False) else accelerations


def apply_seam():
    """Fix issue 10 in helper_fns.accelerations, keeping issue 6's fix if it is applied; idempotent."""
    if getattr(helper_fns.accelerations, 'fix_seam', False):
        return
    print('seam fixed (issue 10)')
    helper_fns.accelerations = seam_accelerations(helper_fns.accelerations is accelerations)


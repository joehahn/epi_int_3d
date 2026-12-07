#test_pressure.py
#
#Unit test of tools/patches.py's Toomre fix (epi_int_lite issue 13, notes/epi_int_lite_issues.md), which
#fast/epi_int_3d.py applies by default: the ring's dispersion velocity c is the ring-wide mean of Q pi G sigma/kappa,
#from Toomre's Q = c kappa/pi G sigma (notes/equations.md P5), rather than the reference's Q pi G sigma/Omega. sigma
#is computed here from its definition, lambda over the streamlines' spacing, independently of the code's
#surface_density, and the initial vt, which balances pressure, must come out the same as the reference's when that is
#given the same c.
#
#Run:  uv run pytest tests/test_pressure.py

import sys

import numpy as np

from analysis import REPO

sys.path.insert(0, str(REPO/'source'))
sys.path.insert(0, str(REPO/'tools'))
import helper_fns
import patches

REFERENCE = helper_fns.initialize_streamline              #as imported, before any patch
CIRCULAR = {'shape': 'circular'}


def ring(initialize, Q, J2=0.01, Rp=0.5, Nr=21, Nt=16, width=0.02, mass=1.0e-8):
    return initialize(Nr, Nt, width, mass, -1.0, False, -1.0, -1.0, False, False, Q, J2, Rp, CIRCULAR)


def test_toomre():
    Q, J2, Rp = 2.0, 0.01, 0.5
    fixed = patches.toomre(REFERENCE)
    r, t, vr, vt, c, monitor = ring(fixed, Q)
    r0, t0, vr0, vt0, c0, monitor0 = ring(REFERENCE, Q)
    #sigma = lambda/spacing, the streamlines evenly spaced in a, lambda = m/2 pi N a for circular orbits (v = a Omega)
    a = np.linspace(1.0, 1.02, 21)
    sigma = 1.0e-8/(2*np.pi*21*a)/(a[1] - a[0])
    c_kappa = (Q*np.pi*sigma/helper_fns.Kappa(J2, Rp, a)).mean()
    c_omega = (Q*np.pi*sigma/helper_fns.Omega(J2, Rp, a)).mean()
    assert abs(c0/c_omega - 1.0) < 1.0e-6               #the reference's c, so sigma here is the code's
    assert abs(c/c_kappa - 1.0) < 1.0e-6                #the fix's c, Toomre's
    assert c > c0                                        #Omega > kappa with J2 > 0
    assert helper_fns.accelerations is REFERENCE.__globals__['accelerations']   #restored
    assert np.array_equal(r, r0)                        #vr differs at roundoff: barycentric velocities mix in vt
    assert not np.array_equal(vt, vt0)                  #vt balances the larger pressure


def test_toomre_off():
    """No pressure (Q < 0): the fix changes nothing."""
    out = ring(patches.toomre(REFERENCE), -1.0)
    out0 = ring(REFERENCE, -1.0)
    assert out[4] == out0[4] == 0.0
    assert all(np.array_equal(x, y) for x, y in zip(out[:4], out0[:4]))


def test_outer_edge():
    """Issue 4: with the fix, the outer streamline's edge acceleration is its own P/lambda at its own particles; the
    reference evaluates that P at its inner neighbor's longitudes. Rows offset in longitude by 0.6 particle spacings,
    with P varying along the outer row, tell the two apart; the inner edge is the same in both."""
    Nr, Nt = 5, 24
    th = np.linspace(-np.pi, np.pi, Nt, endpoint=False)
    t = np.array([np.sort(np.angle(np.exp(1j*(th + 0.6*j*2*np.pi/Nt)))) for j in range(Nr)])
    t = helper_fns.wrap_ring(t, longitude=True)
    lam = 1.0e-9 + 0.0*t
    sd = 1.0e-6 + 0.0*t
    P = 1.0e-12*(1.0 + 0.3*np.cos(2*t))
    delta_P = helper_fns.delta_f(P, t)
    delta_r = 1.0e-3 + 0.0*t
    reference = helper_fns.A_P(lam, sd, P, t, delta_P, delta_r)
    A_P = helper_fns.A_P
    try:
        patches.apply_edge()
        fixed = helper_fns.A_P(lam, sd, P, t, delta_P, delta_r)
    finally:
        helper_fns.A_P = A_P
    assert np.array_equal(fixed[-1], P[-1]/lam[-1])
    assert not np.allclose(reference[-1], fixed[-1], rtol=1e-3)
    assert np.array_equal(fixed[:-1], reference[:-1])

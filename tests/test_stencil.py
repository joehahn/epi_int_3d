#test_stencil.py
#
#by Joe Hahn and Claude Code, joe.hahn@jmh-datasciences.com, 6 December 2026.
#
#Unit tests of the nearest-particle interpolation stencil (epi_int_lite issue 11; the paper's Section 3.1.2 and
#Appendix A): fast/kernels.py's gravity kernels with nearest = True, and interpolate_nearest, which replaces
#helper_fns.interpolate_fn for pressure and viscosity. On streamlines whose particles are offset in longitude by less
#than half a spacing the stencil is the reference's, bit for bit. Offset further, the gravity kernel matches a NumPy
#sum over the nearest particles; the result does not depend on where the streamlines' first particles lie, so
#rotating the ring leaves it unchanged, which epi_int_lite's index stencil does not; and a particle-scale zigzag is
#interpolated with the nearest particle's sign, which epi_int_lite's stencil flips between 1/2 and 1/sqrt(2) of a
#spacing.
#
#Run:  uv run pytest tests/test_stencil.py

import sys

import numpy as np

from analysis import REPO

sys.path.insert(0, str(REPO/'source'))
sys.path.insert(0, str(REPO/'fast'))
import helper_fns
from helper_fns import get_lambda, wrap_ring
import kernels

TWO_PI = 2*np.pi


def ringlet(offsets, Nt=16, a0=1.0, width=2.0e-3, e=2.0e-4, m_ring=1.0e-9, J2=0.01, Rp=0.5, rotate=0.0):
    """Streamlines with an m = 2 shape r = a (1 + e cos 2 theta), each one's particles offset in longitude by
    offsets[i] spacings, the ring rotated by rotate and each streamline sorted by longitude in [-pi, pi). Returns the
    unwrapped (lambda, t, r, vr, vt) and each particle's label (streamline, index before sorting)."""
    Nr = len(offsets)
    a = a0 + width*np.arange(Nr)/(Nr - 1)
    t = -np.pi + TWO_PI*(np.arange(Nt)[None, :] + np.asarray(offsets)[:, None])/Nt + rotate
    t = (t + np.pi) % TWO_PI - np.pi
    label = np.tile(np.arange(Nt), (Nr, 1))
    order = t.argsort(axis=1)
    t, label = np.take_along_axis(t, order, 1), np.take_along_axis(label, order, 1)
    theta = t - rotate                                   #the shape rotates with the ring
    r = a[:, None]*(1 + e*np.cos(2*theta))
    Omg = np.sqrt((1.0/a**3)*(1 + 1.5*J2*(Rp/a)**2))[:, None]
    vr = -2*a[:, None]*Omg*e*np.sin(2*theta)/2
    vt = r*Omg
    lam = get_lambda(m_ring, Nr, J2, Rp, r, t, vr, vt)
    return (lam, t, r, vr, vt), label


def wrapped(arrays):
    return [np.ascontiguousarray(wrap_ring(x, longitude=(k == 1))) for k, x in enumerate(arrays)]


def gravity_numpy(lam, t, r, vr, vt, G=1.0):
    """The reference kernel's sum (perturbed particle's lambda, velocity slope), each term through streamline s's
    three particles centred on its nearest in longitude, the indices taken around the streamline."""
    Nr, Nt = r.shape
    Ar, At = np.zeros_like(r), np.zeros_like(r)
    for i in range(Nr):
        for s in range(Nr):
            if s == i:
                continue
            for j in range(Nt):
                x = t[i, j]
                c = np.argmin(np.abs((t[s] - x + np.pi) % TWO_PI - np.pi))
                k = c + np.array([-1, 0, 1])
                ts = t[s, k % Nt] + TWO_PI*(k//Nt)
                ts += TWO_PI*np.round((x - ts[1])/TWO_PI)    #the image of c nearest x
                w = [np.prod([(x - ts[b])/(ts[a_] - ts[b]) for b in range(3) if b != a_]) for a_ in range(3)]
                ri, vri, vti = (np.dot(w, f[s, k % Nt]) for f in (r, vr, vt))
                A = 2*G*lam[i, j]/(ri - r[i, j])
                v = np.hypot(vri, vti)
                Ar[i, j] += A*vti/v
                At[i, j] -= A*vri/v
    return Ar, At


def test_aligned_bit_for_bit():
    """Offsets under half a spacing: every kernel, and the interpolation, is the reference's bit for bit."""
    rng = np.random.default_rng(1)
    arrays, _ = ringlet(rng.uniform(0.0, 0.49, 7))
    lw, tw, rw, vrw, vtw = wrapped(arrays)
    for options in ((False, False, False), (True, False, False), (True, True, False), (True, True, True)):
        ref = kernels.get_kernel(*options)(lw, 1.0, rw, tw, vrw, vtw)
        new = kernels.get_kernel(*options, nearest=True)(lw, 1.0, rw, tw, vrw, vtw)
        for a_, b in zip(ref, new):
            assert np.array_equal(a_[:, 1:-1], b[:, 1:-1])
    zw = np.ascontiguousarray(wrap_ring(1.0e-4*np.sin(arrays[1] - 0.3)*arrays[2]))
    ref = kernels.get_kernel_3d(True)(lw, 1.0, rw, tw, zw)
    new = kernels.get_kernel_3d(True, nearest=True)(lw, 1.0, rw, tw, zw)
    for a_, b in zip(ref, new):
        assert np.array_equal(a_[:, 1:-1], b[:, 1:-1])
    for n in (1, -1):
        for f in (rw, vtw, lw):
            assert np.array_equal(kernels.interpolate_nearest(tw, f, n)[:, 1:-1],
                                  helper_fns.interpolate_fn(tw, f, n)[:, 1:-1])


def test_gravity_nearest():
    """Offsets up to many spacings: the kernel is the NumPy sum over nearest particles, serial and parallel."""
    offsets = [0.0, 0.83, -0.71, 3.42, 7.97, -5.36]      #fractional parts no two 1/2 apart: no ties
    arrays, _ = ringlet(offsets, Nt=12)
    expect = gravity_numpy(*arrays)
    for parallel in (False, True):
        lw, tw, rw, vrw, vtw = wrapped(arrays)
        got = kernels.get_kernel(parallel=parallel, nearest=True)(lw, 1.0, rw, tw, vrw, vtw)
        for g, e in zip(got, expect):
            np.testing.assert_allclose(g[:, 1:-1], e, rtol=1e-11, atol=1e-11*np.abs(expect[0]).max())


def test_rotation():
    """Rotating the ring moves particles across theta = +-pi by different numbers in different streamlines, which
    changes epi_int_lite's index pairing but not the nearest particles: the nearest kernel's accelerations on each
    particle are unchanged, to roundoff, the reference's are not."""
    offsets = [0.0, 0.31, 0.62, 0.93, 0.24, 0.55, 0.86]     #no two 1/2 apart: no ties
    change = {}
    for nearest in (False, True):
        kernel = kernels.get_kernel(True, True, True, nearest=nearest)
        A = []
        for rotate in (0.0, 0.37*TWO_PI/16, 2.1):
            arrays, label = ringlet(offsets, rotate=rotate)
            lw, tw, rw, vrw, vtw = wrapped(arrays)
            Ar = kernel(lw, 1.0, rw, tw, vrw, vtw)[0][:, 1:-1]
            A.append(np.take_along_axis(Ar, label.argsort(axis=1), 1))       #by particle
        change[nearest] = max(np.abs(b - A[0]).max() for b in A[1:])/np.abs(A[0]).max()
    assert change[True] < 1e-12
    assert change[False] > 1e3*change[True]


def test_zigzag():
    """f = +-1 alternating along streamline s, offset by 0.6 of a spacing from streamline i. The reference's parabola,
    centred on the same-index particle 0.6 away, gives 1 - 2(0.6)^2 = 0.28 times that particle's f, the sign opposite
    to the nearer particle's and to the alternation's smooth interpolant cos(pi u); the parabola has the wrong sign
    between 1/2 and 1/sqrt(2) of a spacing from its middle particle. The nearest stencil, centred 0.4 away, gives
    1 - 2(0.4)^2 = 0.68 times the nearest particle's f."""
    Nt = 16
    t = -np.pi + TWO_PI*(np.arange(Nt)[None, :] + np.array([[0.0], [0.6]]))/Nt
    t = np.sort((t + np.pi) % TWO_PI - np.pi, axis=1)
    f = np.where(np.arange(Nt) % 2 == 0, 1.0, -1.0)[None, :]*np.ones((2, 1))
    tw, fw = wrap_ring(t, longitude=True), wrap_ring(f)
    nearest = kernels.interpolate_nearest(tw, fw, 1)[0, 1:-1]
    ref = helper_fns.interpolate_fn(tw, fw, 1)[0, 1:-1]
    k = np.argmin(np.abs((t[1][None, :] - t[0][:, None] + np.pi) % TWO_PI - np.pi), axis=1)
    np.testing.assert_allclose(nearest, f[1, k]*(1 - 2*0.4**2), rtol=1e-9)
    np.testing.assert_allclose(ref, -f[1, k]*(1 - 2*0.6**2), rtol=1e-9)


def test_ghosts():
    """interpolate_nearest gives the same values at the real particles whether the ring is unwrapped, wrapped by one
    ghost column per side (wrap_ring) or by two (the seam fix's wrap), offsets of many spacings included."""
    sys.path.insert(0, str(REPO/'tools'))
    import patches
    arrays, _ = ringlet([0.0, 0.83, -0.71, 3.42, 7.97, -5.36], Nt=12)
    t, r = arrays[1], arrays[2]
    assert kernels.ghosts(t) == 0
    for n in (1, -1, 3):
        expect = kernels.interpolate_nearest(t, r, n)
        for g in (1, 2):
            tw, rw = patches.wrap(t, g, longitude=True), patches.wrap(r, g)
            assert kernels.ghosts(tw) == g
            np.testing.assert_array_equal(kernels.interpolate_nearest(tw, rw, n)[:, g:-g], expect)

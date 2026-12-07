"""Numba kernels for epi_int_3d's faster code (Phase 0b, step 2).

ring_gravity(lambda_, G_ring, r, t, vr, vt) does what source/helper_fns.py's ring_gravity does with
fast_gravity = False, as one compiled loop instead of a Python loop over streamlines that builds
about ten temporary arrays per pass. The arrays are the ring wrapped in longitude by wrap_ring,
shape (Nr, Nt + 2). The acceleration on particle (i, j) due to streamline s = i - shft (mod Nr),
for shft = 1, ..., Nr - 1, is 2 G lambda_ij/dr along the unit normal to streamline s, where dr and
streamline s's velocity are interpolated to longitude t_ij by a 2nd-order Lagrange polynomial
through particles j - 1, j, j + 1 of streamline s.

Each particle's sum runs over shft in the reference's order, and each term is evaluated with the
reference's operations in the reference's order, without fastmath, so the result is bit-for-bit
the reference's. Only the interior columns 1, ..., Nt are computed: the wrapped edge columns 0 and
Nt + 1 are dropped by accelerations() and are left zero here.

The loop over shft sits outside the loop over j, so the innermost loop runs along contiguous
memory over independent particles, which LLVM can vectorize without reordering any sum. The
outer loop over target streamlines i is a prange: with parallel=True each thread handles whole
streamlines, which also leaves every sum's order unchanged.

ring_gravity_lam_parallel (and _serial) fixes epi_int_lite issue 7 (notes/epi_int_lite_issues.md):
the pull of streamline s uses s's own linear density, lambda_ of s interpolated to longitude t_ij
with the same Lagrange weights, instead of the perturbed particle's lambda_ij. Otherwise it is the
same arithmetic.

Two more options correct the wire's geometry in the plane (notes/equations.md G14; G3, G12):
- nearpoint: the pull is 2 G lambda/Delta along the wire's normal, with Delta = dr cos(phi) the
  perpendicular distance to the wire's near point, i.e. A = (2 G lambda/dr)(1, -tan(phi)), which is
  hahn13 Eq. 20 without approximation. The reference uses Delta = dr, the gap at the crossing point,
  and so pulls weaker by cos(phi) = 1 - O(phi^2).
- shape_slope: the wire's direction comes from streamline s's shape, tan(phi) = s_r = (dr'/dtheta)/r',
  the derivative of the same Lagrange polynomial at t_ij, instead of its velocity, tan(phi) =
  v_r'/v_theta'. The two agree only for a stationary shape; for a pattern rotating at Omega_p the
  velocity's slope is smaller by 1 - Omega_p/Omega (G6), about 1/m at an m-armed resonance.
With all options off the kernel is the reference's, bit for bit.

ring_gravity_3d (get_kernel_3d) is the wire out of the plane, the paper's Eqn. (23) (notes/equations.md
G16, G17): with the crossing-point gaps d_r = r' - r and d_z = z' - z and the shape's slopes
s_r = (dr'/dtheta)/r' and s_z = (dz'/dtheta)/r', all from the same Lagrange polynomials at t_ij,
N^2 = 1 + s_r^2 + s_z^2 and c = (d_r s_r + d_z s_z)/N^2, the near point lies at
Delta = (d_r - c s_r, -c, d_z - c s_z), Delta^2 = d_r^2 + d_z^2 - c (d_r s_r + d_z s_z), and the pull is
2 G lambda Delta/Delta^2. It is the nearpoint and shape_slope wire with z added, so it has those two
options built in; in the plane (d_z = s_z = 0) it is (2 G lambda/d_r)(1, -s_r, 0), and a term with
d_z = s_z = 0 exactly is computed with the planar kernel's arithmetic, so that a ring at z = 0 gets that
kernel's result bit for bit.

nearest (epi_int_lite issue 11; the paper's Section 3.1.2): the three particles of streamline s through which the
Lagrange polynomial runs are centred on s's particle nearest in longitude to t_ij, within half a particle spacing
dtheta = 2 pi/Nt of it, rather than on s's particle of the same index j, which drifts up to a whole spacing away as
neighboring streamlines shear past each other between sorts. Each streamline's phase, the circular mean of
theta_k - k dtheta over its particles (_phases, once per call), places its particle k near phase + k dtheta, so the
nearest is particle j + k_is with k_is the whole number of spacings nearest the two streamlines' phase difference
(_shift, or _bases for all s at once): one integer per pair of streamlines, so the loop over j stays contiguous and
vectorizes. For evenly spaced
particles that is each particle's nearest; ties, half a spacing apart, may go either way. Indices run modulo Nt
over three turns of the streamline (_extend), particle k of turn q at longitude t + 2 pi q, the same arithmetic as
wrap's ghost columns, so with k_is = 0 for every pair, as for aligned streamlines, the result is the reference's bit
for bit. Unsigned indices spare the loop Numba's negative-index checks, which would stop it vectorizing; with them
the kernels cost about 10% (3D) to 20% (planar) more than the reference's at 20 particles per streamline, and
nothing measurable at 100.
interpolate_nearest(t, f, n) is helper_fns.interpolate_fn with the same choice, for pressure and viscosity.
"""
import numba
import numpy as np


@numba.njit
def _phases(t, g):
    """Each streamline's mean longitude phase, the circular mean of theta_k - k dtheta over its particles k = 0..Nt - 1
    (column g + k of t, wrapped by g ghost columns per side), dtheta = 2 pi/Nt: particle k lies near phase + k dtheta."""
    Nr, W = t.shape
    Nt = W - 2*g
    dtheta = 2.0*np.pi/Nt
    phase = np.empty(Nr)
    for i in range(Nr):
        sx = 0.0
        sy = 0.0
        for k in range(Nt):
            u = t[i, g + k] - k*dtheta
            sx += np.cos(u)
            sy += np.sin(u)
        phase[i] = np.arctan2(sy, sx)
    return phase


@numba.njit(inline='always')
def _shift(phase, i, s, Nt):
    """The whole number of particles k by which streamline s's particle nearest particle j of streamline i is offset,
    j + k, from the two streamlines' phases."""
    dtheta = 2.0*np.pi/Nt
    d = phase[i] - phase[s]
    d -= 2.0*np.pi*np.floor(d/(2.0*np.pi) + 0.5)
    return int(np.rint(d/dtheta))


@numba.njit(inline='always')
def _bases(phase, i, Nt, bases):
    """bases[s] = Nt - 1 + _shift(phase, i, s, Nt) for every streamline s, in one vectorizable loop: the column of
    _extend's array holding streamline s's middle particle for target column j of streamline i is j + bases[s]."""
    dtheta = 2.0*np.pi/Nt
    for s in range(phase.shape[0]):
        d = phase[i] - phase[s]
        d -= 2.0*np.pi*np.floor(d/(2.0*np.pi) + 0.5)
        bases[s] = Nt - 1 + int(np.rint(d/dtheta))


@numba.njit
def _extend(w, offset):
    """A ring wrapped by wrap_ring (one ghost column per side) extended to three turns, particle k of turn q = -1, 0, 1
    in column (q + 1) Nt + k, its value w + q offset (offset = 2 pi for longitudes, else 0), the same arithmetic as
    wrap's ghost columns."""
    Nr, W = w.shape
    Nt = W - 2
    e = np.empty((Nr, 3*Nt))
    for i in range(Nr):
        for k in range(Nt):
            v = w[i, k + 1]
            if offset != 0.0:
                e[i, k] = v - offset
                e[i, 2*Nt + k] = v + offset
            else:
                e[i, k] = v
                e[i, 2*Nt + k] = v
            e[i, Nt + k] = v
    return e


def _make_ring_gravity(perturber_lambda, nearpoint=False, shape_slope=False, nearest=False):
    """The kernel, with lambda_ of the perturbed particle (the reference) or of the perturbing
    streamline (issue 7), and the nearpoint, shape_slope and nearest options; Numba freezes the closure's
    flags as compile-time constants."""
    def _ring_gravity(lambda_, G_ring, r, t, vr, vt):
        Nr, W = r.shape
        Ar = np.zeros((Nr, W))
        At = np.zeros((Nr, W))
        two_G = 2.0*G_ring
        Nt = W - 2
        if nearest:
            T, R, VR, VT, L = (_extend(t, 2.0*np.pi), _extend(r, 0.0), _extend(vr, 0.0), _extend(vt, 0.0),
                               _extend(lambda_, 0.0))
            phase = _phases(t, 1)
        else:
            T, R, VR, VT, L = t, r, vr, vt, lambda_
            phase = np.zeros(Nr)
        for i in numba.prange(Nr):
            bases = np.zeros(Nr, np.int64)
            if nearest:
                _bases(phase, i, Nt, bases)
            for shft in range(1, Nr):
                s = i - shft
                if s < 0:
                    s += Nr
                #column of T holding the middle particle for target column j: j + base
                base = bases[s]
                for j in range(1, W - 1):
                    x = t[i, j]
                    #unsigned, so that Numba drops its negative-index wraparound, which would stop LLVM vectorizing
                    jm, jc, jp = np.uint64(j + base - 1), np.uint64(j + base), np.uint64(j + base + 1)
                    x0 = T[s, jm]
                    x1 = T[s, jc]
                    x2 = T[s, jp]
                    #lagrange_poly_fit's weights
                    dx0 = x - x0
                    dx1 = x - x1
                    dx2 = x - x2
                    dx10 = x1 - x0
                    dx20 = x2 - x0
                    dx21 = x2 - x1
                    l0 = (dx1*dx2)/(dx10*dx20)
                    l1 = -(dx0*dx2)/(dx10*dx21)
                    l2 = (dx0*dx1)/(dx20*dx21)
                    ri = R[s, jm]*l0 + R[s, jc]*l1 + R[s, jp]*l2
                    vri = VR[s, jm]*l0 + VR[s, jc]*l1 + VR[s, jp]*l2
                    vti = VT[s, jm]*l0 + VT[s, jc]*l1 + VT[s, jp]*l2
                    dr = ri - r[i, j]
                    if perturber_lambda:
                        lam = L[s, jm]*l0 + L[s, jc]*l1 + L[s, jp]*l2
                    else:
                        lam = lambda_[i, j]
                    A = (two_G*lam)/dr
                    tan_phi = 0.0
                    if shape_slope:
                        #(dr'/dtheta)/r', from the derivatives of the Lagrange weights
                        dl0 = (dx1 + dx2)/(dx10*dx20)
                        dl1 = -(dx0 + dx2)/(dx10*dx21)
                        dl2 = (dx0 + dx1)/(dx20*dx21)
                        tan_phi = (R[s, jm]*dl0 + R[s, jc]*dl1 + R[s, jp]*dl2)/ri
                    elif nearpoint:
                        tan_phi = vri/vti
                    if nearpoint:
                        Ar[i, j] += A
                        At[i, j] -= A*tan_phi
                    elif shape_slope:
                        cos_phi = 1.0/np.sqrt(1.0 + tan_phi*tan_phi)
                        Ar[i, j] += A*cos_phi
                        At[i, j] -= A*(tan_phi*cos_phi)
                    else:
                        vi = np.sqrt(vri*vri + vti*vti)
                        cos_phi = vti/vi
                        sin_phi = vri/vi
                        Ar[i, j] += A*cos_phi
                        At[i, j] -= A*sin_phi
        return Ar, At

    return _ring_gravity


def _make_ring_gravity_3d(perturber_lambda, nearest=False):
    """The 3D kernel, with lambda_ of the perturbed particle or of the perturbing streamline (issue 7), and the
    nearest option."""
    def _ring_gravity_3d(lambda_, G_ring, r, t, z):
        Nr, W = r.shape
        Ar = np.zeros((Nr, W))
        At = np.zeros((Nr, W))
        Az = np.zeros((Nr, W))
        two_G = 2.0*G_ring
        Nt = W - 2
        if nearest:
            T, R, Z, L = _extend(t, 2.0*np.pi), _extend(r, 0.0), _extend(z, 0.0), _extend(lambda_, 0.0)
            phase = _phases(t, 1)
        else:
            T, R, Z, L = t, r, z, lambda_
            phase = np.zeros(Nr)
        for i in numba.prange(Nr):
            bases = np.zeros(Nr, np.int64)
            if nearest:
                _bases(phase, i, Nt, bases)
            for shft in range(1, Nr):
                s = i - shft
                if s < 0:
                    s += Nr
                #column of T holding the middle particle for target column j: j + base
                base = bases[s]
                for j in range(1, W - 1):
                    x = t[i, j]
                    #unsigned, so that Numba drops its negative-index wraparound, which would stop LLVM vectorizing
                    jm, jc, jp = np.uint64(j + base - 1), np.uint64(j + base), np.uint64(j + base + 1)
                    x0 = T[s, jm]
                    x1 = T[s, jc]
                    x2 = T[s, jp]
                    #lagrange_poly_fit's weights, and their derivatives
                    dx0 = x - x0
                    dx1 = x - x1
                    dx2 = x - x2
                    dx10 = x1 - x0
                    dx20 = x2 - x0
                    dx21 = x2 - x1
                    l0 = (dx1*dx2)/(dx10*dx20)
                    l1 = -(dx0*dx2)/(dx10*dx21)
                    l2 = (dx0*dx1)/(dx20*dx21)
                    dl0 = (dx1 + dx2)/(dx10*dx20)
                    dl1 = -(dx0 + dx2)/(dx10*dx21)
                    dl2 = (dx0 + dx1)/(dx20*dx21)
                    ri = R[s, jm]*l0 + R[s, jc]*l1 + R[s, jp]*l2
                    dr = ri - r[i, j]
                    if perturber_lambda:
                        lam = L[s, jm]*l0 + L[s, jc]*l1 + L[s, jp]*l2
                    else:
                        lam = lambda_[i, j]
                    s_r = (R[s, jm]*dl0 + R[s, jc]*dl1 + R[s, jp]*dl2)/ri
                    dz = (Z[s, jm]*l0 + Z[s, jc]*l1 + Z[s, jp]*l2) - z[i, j]
                    s_z = (Z[s, jm]*dl0 + Z[s, jc]*dl1 + Z[s, jp]*dl2)/ri
                    if dz == 0.0 and s_z == 0.0:
                        #in the plane: the planar kernel's arithmetic (nearpoint, shape_slope)
                        A = (two_G*lam)/dr
                        Ar[i, j] += A
                        At[i, j] -= A*s_r
                    else:
                        N2 = 1.0 + s_r*s_r + s_z*s_z
                        p = dr*s_r + dz*s_z
                        c = p/N2
                        A = (two_G*lam)/(dr*dr + dz*dz - c*p)
                        Ar[i, j] += A*(dr - c*s_r)
                        At[i, j] -= A*c
                        Az[i, j] += A*(dz - c*s_z)
        return Ar, At, Az

    return _ring_gravity_3d


def get_kernel_3d(perturber_lambda=True, parallel=True, nearest=False):
    """The 3D kernel (compiled on first call)."""
    key = ('3d', bool(perturber_lambda), bool(parallel), bool(nearest))
    if key not in _KERNELS:
        _KERNELS[key] = numba.njit(_make_ring_gravity_3d(key[1], key[3]), parallel=key[2])
    return _KERNELS[key]


_ring_gravity = _make_ring_gravity(False)
ring_gravity_serial = numba.njit(_ring_gravity)
ring_gravity_parallel = numba.njit(_ring_gravity, parallel=True)
ring_gravity_lam_serial = numba.njit(_make_ring_gravity(True))
ring_gravity_lam_parallel = numba.njit(_make_ring_gravity(True), parallel=True)


def get_kernel(perturber_lambda=False, nearpoint=False, shape_slope=False, parallel=True, nearest=False):
    """The kernel with these options (compiled on first call)."""
    key = (bool(perturber_lambda), bool(nearpoint), bool(shape_slope), bool(parallel))
    if nearest:
        key = key + (True,)
    if key not in _KERNELS:
        _KERNELS[key] = numba.njit(_make_ring_gravity(*key[:3], nearest=bool(nearest)), parallel=key[3])
    return _KERNELS[key]


_KERNELS = {(False, False, False, False): ring_gravity_serial, (False, False, False, True): ring_gravity_parallel,
            (True, False, False, False): ring_gravity_lam_serial, (True, False, False, True): ring_gravity_lam_parallel}


def _interpolate_nearest(t, f, n, g):
    """helper_fns.interpolate_fn(t, f, n) with nearest's stencil: row i gets f of row i + n (mod Nr) at row i's
    longitudes, through the three particles of row i + n centred on particle j + k, k from the two rows' phases. t is
    wrapped in longitude by g ghost columns per side (0, 1 as wrap_ring, or 2 with the seam fix), each row sorted;
    particle m (0..Nt - 1) is column g + m, and indices run modulo Nt, particle m + q Nt taking longitude t + 2 pi q,
    so that a ghost column's value is the same arithmetic as wrap's. Ghost columns are computed too; the callers
    drop them."""
    Nr, W = t.shape
    Nt = W - 2*g
    TWO_PI = 2.0*np.pi
    phase = _phases(t, g)
    out = np.empty((Nr, W))
    for i in numba.prange(Nr):
        s = (i + n) % Nr
        k = _shift(phase, i, s, Nt)
        for j in range(W):
            x = t[i, j]
            c = j - g + k
            k0, k1, k2 = (c - 1) % Nt, c % Nt, (c + 1) % Nt
            x0 = t[s, g + k0]
            x1 = t[s, g + k1]
            x2 = t[s, g + k2]
            q0, q1, q2 = (c - 1)//Nt, c//Nt, (c + 1)//Nt
            if q0 != 0:
                x0 += q0*TWO_PI
            if q1 != 0:
                x1 += q1*TWO_PI
            if q2 != 0:
                x2 += q2*TWO_PI
            #helper_fns.lagrange_poly_fit's arithmetic
            dx0 = x - x0
            dx1 = x - x1
            dx2 = x - x2
            dx10 = x1 - x0
            dx20 = x2 - x0
            dx21 = x2 - x1
            l0 = (dx1*dx2)/(dx10*dx20)
            l1 = -(dx0*dx2)/(dx10*dx21)
            l2 = (dx0*dx1)/(dx20*dx21)
            out[i, j] = f[s, g + k0]*l0 + f[s, g + k1]*l1 + f[s, g + k2]*l2
    return out


_interpolate_serial = numba.njit(_interpolate_nearest)
_interpolate_parallel = numba.njit(_interpolate_nearest, parallel=True)


def ghosts(t):
    """The number of ghost columns per side that wrap_ring (1) or the seam fix's wrap (2) added to t, or 0: wrapping by
    g puts t[:, g] + 2 pi in column W - g, computed as wrap computes it."""
    W = t.shape[1]
    for g in (2, 1):
        if W > 2*g + 2 and t[0, W - g] == t[0, g] + 2*np.pi and t[0, g - 1] == t[0, W - 2*g + g - 1] - 2*np.pi:
            return g
    return 0


def interpolate_nearest(t, f, n, interpolate=True):
    """Drop-in for helper_fns.interpolate_fn (issue 11): nearest's stencil, compiled; interpolate=False is the
    reference's np.roll."""
    if not interpolate:
        return np.roll(f, (-n, 0), axis=(0, 1))
    t = np.ascontiguousarray(t, dtype=float)
    f = np.ascontiguousarray(f, dtype=float)
    kernel = _interpolate_parallel if t.size >= 50000 else _interpolate_serial
    return kernel(t, f, int(n), ghosts(t))

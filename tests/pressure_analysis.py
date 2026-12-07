#pressure_analysis.py
#
#by Joe Hahn and Claude Code, joe.hahn@jmh-datasciences.com, 6 December 2026.
#
#Diagnostics of tests/pressure_waves, the spiral pressure wave that a satellite launches at its inner Lindblad resonance
#in a non-gravitating, pressure-supported ring (the paper's Section 4.2.6): the pressure counterparts of
#tests/density_analysis.py's density-wave diagnostics, whose satellite, simulated_xi and L_L it shares.
#Theory: notes/equations.md S1-S4 (notes/sympy/pressure_wave.py); L1-L4 for the satellite.

import sys
from pathlib import Path

import mpmath
import numpy as np

REPO = Path(__file__).resolve().parent.parent
for folder in ('source', 'fast', 'tests'):
    if str(REPO/folder) not in sys.path:
        sys.path.insert(0, str(REPO/folder))
import helper_fns
from helper_fns import Kappa
from density_analysis import load3d, satellite, simulated_xi, L_L

__all__ = ['load3d', 'satellite', 'simulated_xi', 'L_L', 'dispersion_velocity', 'ell', 'pressure_wave', 'tau',
           'wavelengths', 'compare', 'wave_front', 'X_PHASE']

X_PHASE = (-0.01, 0.0)          #where the wave's phase is compared with S3, whose D = Dcal x drifts from the exact D beyond


def dispersion_velocity(p, o, k=0):
    """The ring's dispersion velocity c as fast/epi_int_3d.py sets it (Section 3.2, issue 13): the ring-wide mean of
    Q pi G sigma/kappa_a over its particles, sigma = lambda/Delta as the reference computes it (surface_density, delta_f)
    and kappa_a at each particle's semimajor axis. The code computes it at t = 0; load3d's first output, which is used
    here, is 10 orbits later, when the ring's semimajor axes have changed by about 1e-12."""
    r, t, vr, vt = (o[q][k] for q in ('r', 't', 'vr', 'vt'))
    h = helper_fns
    a = h.coords2elem(p['J2'], p['Rp'], r, t, vr, vt)[0]
    lam = h.get_lambda(p['total_ring_mass'], p['number_of_streamlines'], p['J2'], p['Rp'], r, t, vr, vt)
    sigma = h.surface_density(h.wrap_ring(lam), h.delta_f(h.wrap_ring(r), h.wrap_ring(t, longitude=True)))[:, 1:-1]
    return (p['Q_ring']*np.pi*sigma/Kappa(p['J2'], p['Rp'], a)).mean()


def ell(sat, c):
    """The resonance zone's width in x, ell = [c^2/(r_L^2 Dcal)]^{1/3} (S3)."""
    return (c**2/(sat.r_L**2*sat.D_L))**(1.0/3.0)


def pressure_wave(sat, c, x):
    """The steady forced pressure wave of S3, r = a + Re[xi e^{i chi}]: xi = (pi L_L/ell)[Gi(z) - i Ai(z)], z = x/ell."""
    l = ell(sat, c)
    LL = L_L(sat)
    return np.array([complex((np.pi*LL/l)*(mpmath.scorergi(z) - 1j*mpmath.airyai(z))) for z in np.atleast_1d(x)/l])


def tau(p, sat, c, x):
    """The time the wave takes to travel from r_L to x < 0 at its group speed c^2 k/kappa (S4):
    tau = 2 kappa_L r_L |x|^{1/2}/(c Dcal^{1/2})."""
    return 2.0*Kappa(p['J2'], p['Rp'], sat.r_L)*sat.r_L*np.sqrt(np.abs(x))/(c*np.sqrt(sat.D_L))


def wavelengths(sat, c, x):
    """The number of wavelengths between r_L and x < 0, the WKB phase (2/3)(|x|/ell)^{3/2} of S3 over 2 pi."""
    return (2.0/3.0)*(np.abs(x)/ell(sat, c))**1.5/(2*np.pi)


def compare(p, o, k, c, x_range):
    """At output k, each streamline's |xi|/|xi_S3| and the phase arg(xi/xi_S3) over x_range, with xi from
    simulated_xi. Returns x, the ratio and the phase difference (radians, in (-pi, pi])."""
    sat, x, xi = simulated_xi(p, o, k)
    s = (x > x_range[0]) & (x < x_range[1])
    theory = pressure_wave(sat, c, x[s])
    return x[s], np.abs(xi[s])/np.abs(theory), np.angle(xi[s]/theory)


def wave_front(p, o, k, c):
    """The wave front at output k: the x, inward of r_L, where |xi|/|xi_S3| first falls below 1/2, moving inward from
    x = -0.002."""
    x, ratio, _ = compare(p, o, k, c, (-1.0, -0.002))
    order = np.argsort(-x)                       #from r_L inward
    below = np.nonzero(ratio[order] < 0.5)[0]
    return x[order][below[0]] if len(below) else x.min()

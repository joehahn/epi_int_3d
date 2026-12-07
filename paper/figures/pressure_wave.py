#pressure_wave.py
#
#by Joe Hahn and Claude Code, joe.hahn@jmh-datasciences.com, 6 December 2026.
#
#the paper's pressure-wave figure (Section 4.2.6), the counterpart of density_wave.py for tests/pressure_waves' non-gravitating,
#pressure-supported ring. Top: each streamline's Re(xi)/r at the run's end, xi from a least-squares fit of its
#particles' radii to r_0 + Re[xi e^{i m(theta - Omega_p t)}] (simulated_xi), versus its fractional distance from
#resonance x, and linear theory's, xi the steady wave of Eqn. (S3) (notes/equations.md S3), whose wavelength shrinks
#inward as |x|^{-1/2}. Bottom: the radial amplitude |xi|/r at four times, in units of the time tau_0.01 that the wave
#takes to reach x = -0.01 (S4), as the wave propagates inward, and linear theory's. The range in x ends short of the
#ring's inner edge at x = -0.08, which the wave has not reached.
#Needs tests/pressure_waves' output: uv run python tools/run_simulations.py tests/pressure_waves
#
#Drawn by figure(p, o), which tests/pressure_waves/pressure_waves.ipynb also calls, so the two are identical.
#
#usage, from the repo's top folder:
#   uv run python paper/figures/pressure_wave.py     (writes pressure_wave.pdf and pressure_wave.png)

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
for folder in ('source', 'fast', 'tests'):
    if str(REPO/folder) not in sys.path:
        sys.path.insert(0, str(REPO/folder))
sys.path.insert(0, str(HERE))
from figstyle import style
from pressure_analysis import satellite, simulated_xi, dispersion_velocity, pressure_wave, tau

X_MIN, X_MAX = -0.045, 0.004


def figure(p, o):
    """The figure, from the run's parameters p and output o (load3d)."""
    sat = satellite(p)
    c = dispersion_velocity(p, o)
    tau_001 = tau(p, sat, c, -0.01)
    xs = np.linspace(X_MIN, X_MAX, 6000)
    theory = pressure_wave(sat, c, xs)/(sat.r_L*(1.0 + xs))/1.0e-6
    with style(font_scale=1.5) as color_seq:
        f, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 10), sharex=True)
        #top: the wave form at the run's end
        k = len(o['times']) - 1
        sat_unused, x, xi = simulated_xi(p, o, k)
        ax1.plot(x, np.real(xi)/(sat.r_L*(1.0 + x))/1.0e-6, linestyle='-', linewidth=2, color=color_seq[0],
            label=r'simulation, $t/\tau_{0.01}$ = ' + str(np.round(o['times'][k]/tau_001, 2)))
        ax1.plot(xs, np.real(theory), linestyle='dashed', linewidth=1.5, color=color_seq[1], label='linear theory')
        ax1.set_ylabel(r'Re$(\xi)/r$    ($10^{-6}$)')
        ax1.legend(loc='lower left')
        ax1.text(0.97, 0.06, '(a)', transform=ax1.transAxes, ha='right')
        #bottom: |xi|/r at four times
        time_fractions = [0.5, 1.0, 1.5, 2.0]
        for idx, time_fraction in enumerate(time_fractions):
            tidx = np.argmin(np.abs(o['times'] - time_fraction*tau_001))
            sat_unused, x, xi = simulated_xi(p, o, tidx)
            linewidth = 2 if (idx == len(time_fractions) - 1) else 1
            ax2.plot(x, np.abs(xi)/(sat.r_L*(1.0 + x))/1.0e-6, linestyle='-', linewidth=linewidth,
                color=color_seq[idx], label=r'$t/\tau_{0.01}$ = ' + str(np.round(o['times'][tidx]/tau_001, 2)))
        ax2.plot(xs, np.abs(theory), linestyle='dashed', linewidth=2, color=color_seq[len(time_fractions) - 1],
            label='linear theory')
        ax2.set_xlim(X_MIN, X_MAX)
        ax2.set_ylim(0.0, 1.3*np.abs(theory).max())
        ax2.set_xlabel(r'fractional distance from resonance $x$')
        ax2.set_ylabel(r'radial amplitude $|\xi|/r$    ($10^{-6}$)')
        ax2.legend(loc='upper left', ncol=2)
        ax2.text(0.97, 0.06, '(b)', transform=ax2.transAxes, ha='right')
    return f


if __name__ == '__main__':
    import matplotlib
    matplotlib.use('Agg')
    from pressure_analysis import load3d
    p, o = load3d(REPO/'tests'/'pressure_waves')
    f = figure(p, o)
    for ext in ('pdf', 'png'):
        f.savefig(HERE/f'pressure_wave.{ext}', bbox_inches='tight', dpi=130)
        print('wrote', HERE/f'pressure_wave.{ext}')

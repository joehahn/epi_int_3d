#vertical_resonance.py
#
#by Joe Hahn and Claude Code, joe.hahn@jmh-datasciences.com; one figure with the notebook's, 16 November 2026.
#
#The paper's vertical-resonance figure (Appendix B.3), which tests/vertical_resonance/vertical_resonance.ipynb draws
#with this same function: for the zero-mass ring of tests/vertical_resonance, with each streamline's semimajor axis a
#and inclination i averaged over its particles and the outputs after 6 growth times (late_outputs): i versus
#x = (a - r_V)/r_V, and the forced inclination i_f of Eqn. (38). (Panel (a), D = nu_a^2 - omega_m^2 at each streamline,
#was dropped 2026-12-07 at the author's request; the notebook still checks it.)
#Needs that test's output: uv run python tools/run_simulations.py tests/vertical_resonance
#
#usage, from the repo's top folder:
#   uv run python paper/figures/vertical_resonance.py     (writes vertical_resonance.pdf and .png)

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
for folder in ('source', 'fast', 'tests'):
    if str(REPO/folder) not in sys.path:
        sys.path.insert(0, str(REPO/folder))
from vertical_analysis import resonance_D, late_outputs
sys.path.insert(0, str(HERE))
from figstyle import style

def figure(p, o):
    """The figure, from the run's parameters p and output o (load3d)."""
    late = late_outputs(p, o)
    a_avg = o['a'][late].mean(axis=(0, 2))
    i_avg = o['inc'][late].mean(axis=(0, 2))
    sat = resonance_D(p, a_avg)[0]
    x = (a_avg - sat.r_V)/sat.r_V
    xs = np.linspace(x.min(), x.max(), 4000)                    #an even number of points skips x = 0
    i_f = sat.mass_final*sat.inclination*sat.beta_V**2*sat.b/(6*(sat.m - 1)*np.abs(xs))
    with style(font_scale=1.0):
        f, ax = plt.subplots(1, 1, figsize=(6, 4))
        ax.axvline(0.0, color='gray', linewidth=1)
        ax.plot(x, i_avg, marker='o', markersize=2.6, linestyle='none', color='gray', label='simulation', zorder=3)
        ax.plot(xs, i_f, linewidth=1, color='black', label='theory')
        ax.set_yscale('log')
        ax.set_ylim(1.0e-8, 1.0e-5)
        ax.set_xticks([-0.02, -0.01, 0.0, 0.01, 0.02])
        ax.set_xlabel(r'fractional distance from resonance $x$')
        ax.set_ylabel(r'inclination $i$  (radians)')
        ax.legend(loc='upper left', fontsize=9)
        f.tight_layout()
    return f


if __name__ == '__main__':
    import matplotlib
    matplotlib.use('Agg')
    from vertical_analysis import load3d
    p, o = load3d(REPO/'tests'/'vertical_resonance')
    f = figure(p, o)
    for ext in ('pdf', 'png'):
        f.savefig(HERE/f'vertical_resonance.{ext}', dpi=130)
        print('wrote', HERE/f'vertical_resonance.{ext}')

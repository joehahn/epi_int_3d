# epi_int_3d

**This project:** An AI coding agent (Claude Code) drives a real astrophysics research project end to
end: reviewing the literature, deriving and symbolically checking the equations, porting and extending
a published N-body code, testing it, running the simulations and drafting the journal paper. Along the
way the author checks every equation and finding by hand, and every citation is checked against the
literature database.

**The science:** This project simulates spiral bending waves, which are vertical corrugations of the
ring plane that are ubiquitous in Saturn's rings. A bending wave is launched by a moon whose orbit is
inclined to the rings, at the ring location where the moon's periodic vertical tug is in resonance with
the ring particles' own vertical oscillation, and the wave then propagates away from that resonance as a
tightly wound spiral. Comparing the simulated waves and bending-wave theory with Cassini spacecraft
observations of those waves will then allow us to infer the rings' physical properties, such as their
surface mass density and viscosity. epi_int_3d will also simulate spiral density waves, the in-plane waves
that a moon launches at its Lindblad resonances (planned).

A secondary and riskier subtask of this project is to test whether Claude can learn the [Cassini data
archive](https://pds-rings.seti.org/cassini/) (NASA PDS Ring-Moon Systems Node) well enough to find the relevant observations of bending waves and then compare them with the
epi_int_3d simulations directly, a task that has usually required the help of a Cassini data expert.

**Author:** Joseph M. Hahn, Ph.D.  
Research Scientist, [Space Science Institute](https://www.spacescience.org/bio.php?emp=JHAHN) (planetary ring dynamics) · jhahn@SpaceScience.org  
Independent AI and machine learning consultant, [JMH DataSciences](https://jmh-datasciences.com) · [LinkedIn](https://www.linkedin.com/in/hahnjoe/) · joe.hahn@jmh-datasciences.com

**License:** [MIT](LICENSE), [details](#license)  
**Project:** Started 2026-Oct-11 · branch `main`  
Built end-to-end with [Claude Code](https://claude.com/claude-code).

**For researchers:** epi_int_3d extends the 2D streamline N-body code epi_int_lite (Hahn et al. 2025,
ApJ, 986, 220) into the vertical direction, to simulate spiral bending waves (and, planned, spiral density waves) in
self-gravitating planetary rings. Its faster drivers reproduce the published code bit for bit, every derived equation
has a symbolic (sympy) check, and the code, tests, notes and the draft paper are all open.

**For R&D and industry:** this repo shows that an AI agent can carry a long, open-ended technical
investigation when a domain expert builds the checks around it: symbolic algebra for every derivation,
every citation checked against the literature database, regression against a reference
implementation, and every prompt, hour and token of work logged ([prompts/](prompts/), [PLAN.md](PLAN.md),
[tools/session_time.py](tools/session_time.py)).
It is the same pattern as my other repos, applied to research rather than to a business decision.

---

*Work in progress — Phase 3, the 3D code ([notes/phases.csv](notes/phases.csv)). epi_int_lite has been
ported to Python 3 (the reference implementation, in `source/`), and faster drivers (`fast/`) give its
results bit for bit. epi_int_3d adds the vertical motion and the 3D ring gravity. It now simulates a spiral
bending wave in a self-gravitating ring, launched by a satellite at a vertical resonance. The wave's amplitude
and torque agree with Shu (1984)'s linear theory to about 3%, and its wavenumber agrees to 1% once the
finite ring's streamline spacing and edges are allowed for
([bending_waves.ipynb](tests/bending_waves/bending_waves.ipynb); animations at
[joehahn.github.io/epi_int_3d](https://joehahn.github.io/epi_int_3d/)). The paper's Sections 2–4 (the vertical
motion, a streamline's 3D gravity, bending-wave theory and its tests, Section 4.3's self-gravitating ring
included) are drafted.*

epi_int_3d extends the 2D [epi_int_lite](https://github.com/joehahn/epi_int_lite) streamline
N-body integrator for gravitating planetary rings (Hahn et al. 2025, ApJ, 986, 220; `source/`
started as a copy of its master branch, commit 5e0942a) into the vertical direction, and uses
it to simulate spiral bending waves, and later spiral density waves.
The project also serves as a demo of using an AI coding agent (Claude Code) to accelerate
research: reviewing papers, deriving equations, porting and extending code, testing,
running simulations, and drafting the journal paper.

- Plan: [PLAN.md](PLAN.md)
- Prompts that drive the project: [prompts/](prompts/)
- Equation verification status: [notes/equations.md](notes/equations.md)
- Cost so far (2026-11-10): what the author paid, about US$103: a US$100/month Claude Code subscription over
  the project's first month, plus US$2.96 for outside reviews (OpenRouter, [reviews/costs.jsonl](reviews/costs.jsonl)).
  At API prices, Claude Code's work would have cost US$267 (Phases pre-0 to 3; the current session not yet counted),
  from its session logs ([tools/session_time.py](tools/session_time.py)).
- Reference papers: [papers/](papers/); the author's own papers and the style guide drawn from them:
  [joes_papers/](joes_papers/)
- Python 3 port of epi_int_lite, and how it compares with the Python 2 results:
  [notes/port_changes.md](notes/port_changes.md),
  [notes/phase0/port_comparison.md](notes/phase0/port_comparison.md)

**The paper's writing style.** The paper should read as the author's own writing, not the AI's. So the
AI drafts its text by following a style guide, [joes_papers/writing_style.md](joes_papers/writing_style.md),
drawn from the author's own papers, which are kept in [joes_papers/](joes_papers/), apart from other
authors' papers in [papers/](papers/). The guide records the author's habits, such as voice and tense,
how equations, figures and citations are introduced, and how a paper is structured, with examples
quoted from those papers. It also records each choice the author makes while editing this paper, with
its date. The AI proposes each change to the guide, and the author approves it. The papers it is drawn
from are listed in [joes_papers/README.md](joes_papers/README.md); only the openly licensed one is committed.

**Issues found in epi_int_lite.** Porting and extending epi_int_lite turned up a few bugs. All are
minor, and none is known to change the findings of Hahn et al. (2025). `source/` stays a straight
port, bugs included. The fixes are applied at run time (`tools/patches.py`) or in
`fast/epi_int_3d.py`. epi_int_3d's ring gravity has its three fixes on by default (the paper's
Appendix A); its input `epi_int_lite_gravity = True` turns them off. The other fixes, except the
crossing check, are opt-in. So the reference driver, and `fast/epi_int_3d.py` with
`epi_int_lite_gravity = True` (as the regression tests set it, and `run_simulations.py --fast` for
the tests ported from epi_int_lite),
reproduce epi_int_lite bit for bit. The list, each fix's effect on Hahn et al. (2025) and how to turn each fix
on are in [notes/epi_int_lite_issues.md](notes/epi_int_lite_issues.md).

### Setup (macOS or Linux):

- Python: [uv](https://docs.astral.sh/uv/) manages the interpreter and packages, pinned in
  `pyproject.toml`, `.python-version` and `uv.lock`, and installed in this folder's `.venv/`
  only. Run scripts with `uv run python <script>`; `uv sync` rebuilds the environment.
- The paper: the last public draft is [this PDF](https://github.com/joehahn/epi_int_3d/blob/842ed3eb7cc15780d67b9fc86e35c377c5e323b7/paper/epi_int_3d.pdf),
  little more than a collection of research notes and findings. **Drafts are no longer published here as of 26 December
  2026; the final version will be posted here and on [arXiv](https://arxiv.org/archive/astro-ph) once the draft is
  finalized.** So the paper's text is not in this repository's current version, and tools that read it need a copy
  of it in `paper/`.
- LaTeX: the paper compiles with [tectonic](https://tectonic-typesetting.github.io/) (`brew install tectonic`;
  `cd paper && tectonic epi_int_3d.tex`). The AASTeX v7.0.2 class and bibliography style, and the paper's
  bibliography, are kept in `paper/`. `uv run python tools/lint_paper.py` checks references, citations,
  figure files and the style guide's equation and figure naming; `uv run python tools/paper_diff.py`
  marks up the changes since an earlier version ([latexdiff](https://ctan.org/pkg/latexdiff),
  `brew install latexdiff`) and lists the pages they fall on, for review.

### Tests:

Each tests folder holds a test's inputs.py, its output/, and a Jupyter notebook that compares that
output to theory:

- unperturbed: 51 eccentric streamlines without ring forces should stay on their initial orbits, [check_orbits.ipynb](tests/unperturbed/check_orbits.ipynb) (compare to [the same test run with epi_int_lite](https://github.com/joehahn/epi_int_lite/blob/master/tests/unperturbed/check_orbits.ipynb))
- spreading: a viscous ringlet's surface density should spread like the analytic solution, [spreading.ipynb](tests/spreading/spreading.ipynb) (compare to [the same test run with epi_int_lite](https://github.com/joehahn/epi_int_lite/blob/master/tests/spreading/spreading.ipynb))
- libration: 20 narrow and wide ringlets of differing mass should librate at the rate predicted by
  Borderies, Goldreich & Tremaine, [libration_frequency.ipynb](tests/libration/libration_frequency.ipynb) (compare to [the same test run with epi_int_lite](https://github.com/joehahn/epi_int_lite/blob/master/tests/libration/libration_frequency.ipynb))
- nominal: epi_int_3d's nominal ringlet, 1000 streamlines, eccentric with aligned periapses, inviscid,
  should stay smooth for 5×10⁴ orbits while self-gravity keeps J2 from winding it up, [nominal.ipynb](tests/nominal/nominal.ipynb)
  (about 3 h; see [notes/phase0b/nominal.md](notes/phase0b/nominal.md))
- inclined: inclined test particles should keep their inclinations while their nodes regress at the
  rate set by J2, [inclined.ipynb](tests/inclined/inclined.ipynb) (epi_int_3d only; see [notes/phase3/vertical_drift.md](notes/phase3/vertical_drift.md))
- self_confining: Hahn et al. (2025)'s nominal model, a viscous two-streamline ringlet that should confine itself as
  its eccentricity gradient grows to q ≈ 0.88, run with epi_int_3d's ring gravity, [nominal.ipynb](tests/self_confining/nominal.ipynb)
  (each figure is shown beside [the same model run with epi_int_lite](https://github.com/joehahn/epi_int_lite/blob/master/runs/self_confining/nominal/nominal.ipynb); about 11 min)
- vertical_resonance: a zero-mass ring straddling a satellite's m = 2 inner vertical resonance, as the satellite's mass
  grows slowly; each particle's vertical motion should follow the exact solution and settle into the forced oscillation,
  [vertical_resonance.ipynb](tests/vertical_resonance/vertical_resonance.ipynb) (epi_int_3d only; see [notes/phase2c/bending_wave_theory.md](notes/phase2c/bending_wave_theory.md); about 30 s)
- bending_waves: a self-gravitating ring whose outer part straddles a satellite's m = 2 inner vertical resonance; the
  spiral bending wave launched there should match Shu (1984)'s amplitude, wavelength and torque, once the ring's
  finite width and streamline spacing are allowed for, [bending_waves.ipynb](tests/bending_waves/bending_waves.ipynb)
  (epi_int_3d only; about 11 min); its animations, with play and pause, are at
  [joehahn.github.io/epi_int_3d](https://joehahn.github.io/epi_int_3d/)
- lindblad_resonance: the in-plane counterpart of vertical_resonance, a zero-mass ring straddling a satellite's m = 2
  inner Lindblad resonance; each streamline's eccentricity should settle to the forced eccentricity,
  [lindblad_resonance.ipynb](tests/lindblad_resonance/lindblad_resonance.ipynb) (epi_int_3d only; about 6 min)
- density_waves: bending_waves' ring with its inner part straddling a satellite's m = 2 inner Lindblad resonance; the
  spiral density wave launched there should match Shu (1984)'s amplitude and wavelength and Goldreich & Tremaine
  (1979)'s torque, [density_waves.ipynb](tests/density_waves/density_waves.ipynb) (epi_int_3d only; about 20 min);
  its animation is at [joehahn.github.io/epi_int_3d](https://joehahn.github.io/epi_int_3d/)

To run all 29 epi_int_3d test simulations in parallel (about 3 h, set by the nominal ringlet), or just
one, or one with the faster driver. The tests ported from epi_int_lite (unperturbed, spreading,
libration) run with the reference driver, or with `--fast` with `fast/epi_int_3d.py` set to give the
same results bit for bit. epi_int_3d's own tests (nominal, inclined, self_confining, vertical_resonance, bending_waves, lindblad_resonance,
density_waves) always run with
`fast/epi_int_3d.py` and its default ring gravity, as described in the paper:

    uv run python tools/run_simulations.py
    uv run python tools/run_simulations.py tests/spreading
    uv run python tools/run_simulations.py tests/spreading --fast

then use Jupyter to inspect a test's output, e.g.

    cd tests/unperturbed
    uv run jupyter lab check_orbits.ipynb

and click Run > Run All Cells.

The regression suite reruns those tests (some shortened) and checks their results in about 40 s:

    uv run pytest

### Performance:

Time per timestep on an Apple M5 laptop, for a ringlet of Nr circular streamlines with 20 particles each
(`uv run python benchmark/benchmark.py`, details in [notes/phase0b/benchmark.md](notes/phase0b/benchmark.md)):

| code | Nr = 10 | Nr = 100 | Nr = 1000 |
|---|---:|---:|---:|
| epi_int_lite, Python 3 port (1 core) | 0.49 ms | 6.3 ms | 450 ms |
| + Numba gravity kernel, 10 threads (`fast/epi_int_fast.py`) | 0.38 ms | 0.88 ms | 14 ms |
| + own driver, bookkeeping kernels (`fast/epi_int_3d.py`) | 0.30 ms | 0.73 ms | 12 ms |

and for the former nominal ringlet (eccentric, viscous, 40 particles per streamline; `--ringlet nominal`):

| code | Nr = 33 | Nr = 100 | Nr = 333 |
|---|---:|---:|---:|
| epi_int_lite, Python 3 port (1 core) | 1.8 ms | 12.4 ms | 105 ms |
| + Numba gravity kernel, 10 threads (`fast/epi_int_fast.py`) | 0.66 ms | 1.7 ms | 6.3 ms |
| + own driver, bookkeeping kernels (`fast/epi_int_3d.py`) | 0.49 ms | 1.1 ms | 4.3 ms |

The faster drivers give bit-for-bit the same results ([notes/phase0b/numba.md](notes/phase0b/numba.md),
[notes/phase0b/driver.md](notes/phase0b/driver.md)).

## Talk

[Using Anthropic's Claude Code for Research](outreach/2026-10-28_ssi_talk/Using_Claude_Code_for_Research.pdf)
(PDF, 6 slides), a 10-minute talk to the Space Science Institute's AI Working Group on 2026-10-28 about
how this project was built with Claude Code. The slides are generated by
[make_pptx.py](outreach/2026-10-28_ssi_talk/make_pptx.py).

## About the author

I am Joseph M. Hahn, Ph.D., an independent AI and machine learning consultant. Through **JMH DataSciences** I build AI and machine learning systems that automate real decisions. Before going independent I spent eight years at Oracle as a Principal Cloud Architect, the last three in its AI Center of Excellence, delivering AI systems for enterprise clients in manufacturing, oil and gas, public sector, and retail, and before that four years building machine learning systems on large data platforms.

I am also a planetary dynamicist: a Research Scientist at the [Space Science Institute](https://www.spacescience.org/bio.php?emp=JHAHN) (Ph.D., University of Notre Dame, 1997), working on the dynamics of planetary rings; my most recent paper is Hahn et al. (2025, ApJ, 986, 220), on self-confining eccentric ringlets, which describes epi_int_lite. For academic correspondence and citations, use jhahn@SpaceScience.org.

This repo applies an AI agent to research rather than to a business decision. The agent does the work, while the scaffolding keeps it honest: every derived equation gets a symbolic check, every citation is checked against the literature database, and every faster code path must reproduce the reference implementation bit for bit. If that shape matches a problem in your business, the work I do and what it costs are at [jmh-datasciences.com](https://jmh-datasciences.com).

**Related work:**

- [**epi_int_lite**](https://github.com/joehahn/epi_int_lite). The 2D streamline N-body code for planetary rings that this project extends (Hahn et al. 2025, ApJ, 986, 220).
- [**geo-herd-rider**](https://github.com/joehahn/geo-herd-rider). An AI agent reads a continuous feed of unstructured news and makes a routine judgment call a person would otherwise make by hand, while deterministic code handles everything that can be computed rather than judged.
- [**diplomacy-A2A**](https://github.com/joehahn/diplomacy-A2A). Seven AI agents play the seven nations of *Diplomacy*, the classic negotiation board game, forming alliances, bargaining, and betraying each other over the A2A protocol. Playtested with several LLMs powering the agents, including different LLMs head to head.

## License

[MIT](LICENSE): anyone may use, change and redistribute this code and writing, commercially or not,
as long as the copyright notice is kept.

**Citing this work.** If you use the code or results in published research, please cite Hahn et al.
(2025, ApJ, 986, 220) and this repository ([CITATION.cff](CITATION.cff); GitHub's "Cite this
repository" button gives the reference).

**Third-party content.** The AASTeX class and bibliography style in `paper/` belong to the American
Astronomical Society and are distributed under their own terms; `joes_papers/hahn25.pdf` is published by
the AAS under CC BY 4.0. They are not covered by the MIT license above.

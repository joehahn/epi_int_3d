# epi_int_3d

Extends the 2D epi_int_lite streamline N-body integrator for gravitating planetary rings
(Hahn et al. 2025) into the vertical direction, to simulate spiral bending waves. It is also a
demo of AI-assisted research, so the record of the work matters: see `PLAN.md` (phases,
decisions, ground rules) and `README.md`.

## Layout

- `source/`: epi_int_lite ported to Python 3 — the **reference implementation**. It is a straight
  translation of the Python 2 code (changes in `notes/port_changes.md`); don't optimize or
  restructure it. Faster code (Phase 0b) and the 3D code (Phase 3) are checked against it.
- `tests/`: each test folder holds an `inputs.py`, its epi_int_lite notebook ported to Python 3
  (executed on the port's output) and a git-ignored `output/`. The Python 2 notebooks, with
  their original outputs, are git commit `99a7753`. `tests/analysis.py` reproduces the notebooks'
  calculations for `tests/test_regression.py`, the 2D regression suite. `tests/inclined/` (inclined
  test particles), `tests/vertical_analysis.py` and `tests/test_vertical.py` test the vertical motion,
  which only `fast/epi_int_3d.py` has. `tests/test_kernels.py` unit-tests the gravity kernels, `tests/test_seam.py` the seam fix (issue 10), `tests/test_viscosity.py` the viscosity fixes (issues 6 and 12), `tests/test_pressure.py` the Toomre and outer-edge fixes (issues 13 and 4), `tests/test_stencil.py` the nearest-particle stencil (issue 11).
- `notes/`: `epi_int_lite_issues.md` (bugs found in epi_int_lite; log each new one there),
  `equations.md` (equation verification tracker), `sympy/` (symbolic checks),
  `numerics/`, `phases.csv` and `human_time.md` (time tracking), per-phase write-ups.
- `benchmark/`: the Phase 0b benchmark (`benchmark.py`, `line_profile.py`, the benchmark ringlet's
  `inputs.py`), its results (`results/`) and the reference final states that faster code must
  match (`reference/`); scratch runs go in the git-ignored `runs/`.
- `paper/`: the mock ApJ paper (AASTeX 7.0.2); its text and PDF are local, not in git (see Rules), with dated copies in `paper/old/`. `papers/`: reference PDFs by others (git-ignored).
  `joes_papers/`: the author's own papers (git-ignored except hahn25) and `writing_style.md`, the author's
  style for the paper, drawn from them.
- `style/`: the author's style guides, drawn from his pre-AI work, with numbered rules: `code.md` (C),
  `testing.md` (T), `dataviz.md` (V) and `derivations.md` (D); the paper's is
  `joes_papers/writing_style.md`. Follow the matching guide for all new code, test notebooks, figures and derivations.
- `prompts/`: the final version of each prompt that drove the project, `NN-short-name.md`.
- `tools/`: `session_time.py` (time/token/cost per phase), `compare_notebooks.py` (Python 2
  versus Python 3 notebook outputs), `run_simulations.py` (runs the test simulations in parallel),
  `patches.py` (run-time changes to `source/`: the fixed crossing check, edge taper, edge-flux fix, seam fix, the Toomre fix),
  `review.py` (outside reviews through OpenRouter: `--derive`, `--code`, `--test`, `--paper`; raw replies and costs in `reviews/`), `tiebreak.py` (a model not involved rules on findings Claude disputed), `openrouter.py` (what those two share), `chain.py` (the dependency chain in `notes/chain.json`: marks what is downstream of a change as stale), `paper_numbers.py` (the paper's numbers, computed from the runs, as LaTeX macros in `paper/numbers/`), `ledger.py` (the paper ledger, https://claude.ai/artifact/KpgQvmghBVn7c4nTmFWxLZ: one card per section with its text, open issues and the author's notes; builds the cards with `ledger_cards.py`; Claude uploads them after each paper change and applies the notes as `notes/ledger/README.md` says), `make_bib.py` (the paper's bibliography), `lint_paper.py` (the paper's mechanical checks), `paper_diff.py`
  (the paper's changes since a dated copy or old git revision, marked up, in the git-ignored `paper/diff/`; `--save` makes a copy), `export_notebooks.py` (the executed test notebooks as HTML in `docs/notebooks/`, which the ledger links to section by section).
- `fast/`: the faster code (Phase 0b), bit-for-bit the reference's results. `epi_int_3d.py` is
  epi_int_3d's own driver, with vertical motion (the drift and 3D ring gravity: `notes/phase3/`); its ring gravity fixes epi_int_lite issues 7 and 9, its viscosity issues 6, 10 and 12, its pressure issues 13 and 4, and all three issue 11 (the stencil), by default (inputs `fix_lambda`, `nearpoint`, `shape_slope`, `fix_stencil`, and `vertical_gravity` for the 3D wire; `epi_int_lite_gravity = True` restores the reference's, which the regression tests and benchmark set), Numba kernels for ring gravity (`kernels.py`)
  and the bookkeeping (`bookkeeping.py`); `epi_int_fast.py` is the earlier step, the reference driver
  with only ring gravity swapped for the kernel.
- `docs/`: the GitHub Pages site (https://joehahn.github.io/epi_int_3d/), animations with play and pause; written by
  each test's `animate.py`.
- `tests/nominal/`: epi_int_3d's own nominal ringlet (not from epi_int_lite); its `inputs.py`
  applies `tools/patches.py`.
- `tests/self_confining/`: epi_int_lite's nominal model (hahn25; its `runs/self_confining/nominal`), run by
  `fast/epi_int_3d.py` with its default gravity; `nominal.ipynb`, its notebook ported to Python 3, shows
  each figure beside the original run's (`original_figs/`, taken from the original notebook) and compares
  the numbers that notebook printed. `tests/vertical_resonance/`: test particles at a satellite's vertical
  resonance (`fast/satellite.py`, the Fourier satellite set by inputs.py's `satellite` dict; theory in
  `notes/phase2c/`). `tests/bending_waves/`: the spiral bending wave that satellite launches in a self-gravitating
  ring, compared with Shu (1984) and with B13, the finite lattice's restoring force. `tests/lindblad_resonance/` and
  `tests/density_waves/` are their in-plane counterparts at an inner Lindblad resonance (the satellite's `'horizontal'`
  resonance; theory L1–L9 in `notes/equations.md`, diagnostics `tests/density_analysis.py`, unit test `tests/test_satellite.py`); `tests/density_waves` also has viscous runs A, C, D and 400/1600-streamline runs (`output_*`, made by `tools/run_simulations.py`) for the wave's viscous damping, theory O6. `tests/overstability/`: the viscous overstability of seeded axisymmetric epicyclic waves in that ring (no satellite; `tools/patches.py` `seed_mode`), 3 wavelengths x 6 viscosity mixes plus unseeded controls (`output_*`, made by `tools/run_simulations.py`), theory O7, diagnostics `tests/overstability_analysis.py`, `notes/numerics/resolution_limit.md` (the paper's former Appendix B); parked for a follow-up paper, its runs deleted: `notes/numerics/overstability_followup.md`. `tests/pressure_waves/`: the spiral density wave a satellite launches in a non-gravitating, pressure-supported ring (`Q_ring = 10`), compared with Ward (1986)'s Airy-Scorer solution, theory S1–S4, diagnostics `tests/pressure_analysis.py`, the paper's Appendix D.6. `explore/`: scratch parameter studies (`run.py`, `diagnose.py`),
  outputs git-ignored.

## Running

- Python is managed by uv (Python 3.14, `pyproject.toml`, `uv.lock`, project-local `.venv/`).
  Always run through it: `uv run python ...`, `uv run pytest`.
- A simulation runs from its test folder, which supplies `inputs.py`:
  `cd tests/spreading && uv run python ../../source/epi_int_lite.py`. Parameters can be
  overridden with `-m '{"total_number_of_outputs": 20}'`. Outputs go to `output/`.
- Faster driver: `cd tests/spreading && uv run python ../../fast/epi_int_3d.py` (all cores; set
  `NUMBA_NUM_THREADS` for fewer). `EPI_INT_DRIVER=fast/epi_int_3d.py uv run pytest` checks it.
- Regression suite: `uv run pytest` (about 40 s; `tests/test_vertical.py` always uses `fast/epi_int_3d.py`). It compares final states with
  `tests/golden/*.npz` to relative precision 1e-11. Regenerate those (`UPDATE_GOLDEN=1 uv run
  pytest`) only when the reference implementation itself is meant to change.
- Notebooks read their test's git-ignored `output/`; make it with `uv run python
  tools/run_simulations.py [tests/<test>]` (skips runs that have `output/`). Then
  `uv run jupyter lab <notebook>`, or `uv run jupyter nbconvert --to notebook --execute
  --inplace <notebook>`. Each notebook's first cell puts `source/` on the import path.
- Paper: `cd paper && tectonic epi_int_3d.tex`.
- Symbolic checks: `uv run python notes/sympy/vertical_motion.py`.

## Units and notation

- Code units: G = 1, planet mass = 1, the ringlet's inner streamline starts at r = 1, so the
  orbit period there is ≈ 2π. Typical tests use planet radius Rp = 0.5 and J2 = 0.01.
- Cylindrical coordinates r, θ (`t` in code), z; velocities v_r, v_θ (`vr`, `vt`), v_z.
- Paper notation follows Goldreich & Tremaine: Ω_a, κ_a, ν_a are the mean angular velocity,
  epicyclic and vertical frequencies at semimajor axis a; Ω is the longitude of ascending node
  (`node` in code); M_p, R_p are the planet's mass and radius; M is the mean anomaly.
  Shu's papers use other conventions (e.g. GT's m = −Shu's m, vertical frequency μ).

## Rules

- Every derived equation gets a sympy check before it is used in code, and is tracked in
  `notes/equations.md`; the user hand-verifies them later.
- Check every new citation against SciX (scixplorer.org). The user's bibliography,
  `paper/jmh_bibliography.bib`, is the master copy: it stays local and is never committed. Add each
  new entry there, with a `% SciX check: done <date>, ADS bibcode ...` line above it. The paper's
  `paper/epi_int_3d.bib` is generated from it (`uv run python tools/make_bib.py`); rerun that when
  citations change and commit it (it is public; the paper and its PDF are not).
- A number the paper quotes from a simulation or its inputs is a macro written by `tools/paper_numbers.py`
  into `paper/numbers/<test>.tex`, never typed into the text; add new ones there, with their source.
- Every plot and quoted number, in the paper and the notebooks, is computed by code that reads the simulation's
  output directly (`load3d`), never from saved derived values, another notebook's output, or a plot (`style/testing.md` T23),
  and is compared only with theory the paper itself presents, never with one derived only in `notes/` (T24); a quantity
  is computed from its definition (D = ν_a² − ω_m²), never inferred through a theoretical relation (T25). A paper figure
  is drawn by its script's `figure(p, o)`, which its notebook calls too, so the two are identical (T28). Test numbers are unique across the notebooks (T29).
- The paper is local from 2026-12-26 until the author says it is final: never commit or push `paper/epi_int_3d.tex`, its PDF,
  `paper/old/`, or anything about its Section 5 (the git-ignored files listed at the end of `.gitignore`), nor describe Section 5's
  results in a public file, notebook, commit message or `docs/` page. Its plan, equations and chain nodes go in `notes/phase5/`
  (`plan.md`, `equations.md`, `chain.json`), not in their public counterparts; the ledger's
  records (`notes/ledger/notes.json`, `assets.json`, `citations.json`) are local as well, the ledger page stays private, and outside reviews of the paper stay out of git. A local pre-push hook checks for this;
  don't bypass it.
- Before each round of paper edits run `uv run python tools/paper_diff.py --save <label>`: git no longer keeps its versions.
- Paper revisions. After each edit the author asks for: run `uv run python tools/lint_paper.py --compile`
  and fix what it finds; check the edit against `joes_papers/writing_style.md`; render the changed pages
  and look at them. Then report what changed and why, and any question where the request was ambiguous.
  For larger revisions, give the author `uv run python tools/paper_diff.py` (it prints the changed
  pages) to review instead of the whole paper. When an edit request reflects a general preference, add
  it as a rule to the style guide's "From the author's edits to this paper" section.
- Knock-on pass: after each change, run `uv run python tools/chain.py`. Clear what it lists: `--run` reruns
  the sympy checks and tests and confirms those that pass; check the rest (code, notebooks, figures, paper
  passages) and `--confirm` them; report each with a one-line reason, so the author can veto it. Give each
  new equation, code unit, test, figure and paper claim a node in `notes/chain.json` when it is made.
- epi_int (IDL) is treated as a 2D code.
- Ask before creating or deleting any cloud resource, and before any outside review that costs money
  (show the `--dry-run` estimate). After a review, record a verdict on each finding (agree, partly,
  disagree, with the reason and the fix) in `reviews/<date>-<activity>-verdicts.json`, and run
  `tools/tiebreak.py` on the disputed ones. The OpenRouter key is in the git-ignored `.env`: never print it.
- Always run with `fast_gravity = False`, and `Q_ring = -1` except in `tests/pressure_waves`: the fast-gravity
  approximation is untested and unused (`fast_gravity` is dropped in epi_int_3d), and ring pressure is tested only
  in-plane and without self-gravity, by that test.

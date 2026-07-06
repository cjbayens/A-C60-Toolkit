# A-C60-Toolkit

A modern Python (NumPy/SciPy) reproduction of Valeriy Dolmatov's model of low-energy electron elastic scattering off endohedral fullerenes (A@C60), starting from the Dolmatov–Bayens work (Phys. Rev. A 91, 062703, 2015) and its 2014 predecessor. The original model's code was FORTRAN (Amusia & Chernysheva's ATOM package); this project reimplements the physics from scratch in a modular, tested form and extends it from there.

This project has an installed Claude Code Agent Skill, `electron-c60-scattering` (`.claude/skills/electron-c60-scattering/`), that carries the exact parameters, formalism, partial-wave conventions, and staged validation gates. Consult it before writing solver code.

## Status: Stage 0 complete (engine validated against analytic cases)

The Numerov integration + phase-shift-matching engine has been validated against a free particle and the closed-form Dirac-bubble (delta-shell) model. See [`results/validation_report.md`](results/validation_report.md) for the full gate table, numbers, and an honest account of what's assumed vs. validated.

Not yet built: the empty-C60 cage reproduction (Stage 1: shape resonances near 2/5/8.5 eV, Levinson's theorem), guest atoms, spin effects, or any extension. See the skill for the full staged roadmap.

## Setup

Requires Python 3.11+.

```powershell
py -m venv .venv
.venv\Scripts\python.exe -m pip install -e ".[dev]"
```

## Running the tests

```powershell
.venv\Scripts\python.exe -m pytest tests/test_gates.py -v
```

All gates currently pass (57 tests): free-particle sanity, numerical-vs-analytic Dirac-bubble phase shifts across ℓ=0–6 and several energies, and a time-delay cross-check near a bubble near-unitarity point.

## Repository layout

```
src/c60_scattering/
    potentials.py     # swappable cage potentials (FreeSpace, DiracBubbleCage, SquareWellCage)
    solver.py         # Numerov integrator, radial equation, delta-shell jump handling
    scattering.py      # phase-shift extraction, cross sections, time delay, unwrapping
tests/
    test_gates.py     # acceptance gates as automated tests
results/
    validation_report.md
    figures/
research-notes/        # (gitignored) raw planning/reference markdowns from the project's setup
```

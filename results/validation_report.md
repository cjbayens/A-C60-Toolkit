# Validation Report — Stage 0 (Engine Unit Test)

*Per the skill's working discipline: what was reproduced (with benchmark cited), what was assumed, what remains unvalidated, and what the next gate is.*

## Scope

Stage 0 only: validate the Numerov integrator + phase-shift-matching engine against exact, closed-form results, independent of any physical C60 cage model. No cage physics (square well, resonances, Levinson counting for C60) is claimed here — that is Stage 1.

## What was built

- `src/c60_scattering/potentials.py` — `CagePotential` interface; `FreeSpace` (V=0), `DiracBubbleCage` (analytic delta-shell, Stage-0-only), `SquareWellCage` (the Stage 1 cage, implemented but not yet exercised by a gate).
- `src/c60_scattering/solver.py` — Numerov outward integration of `u_l''(r) + [k^2 - l(l+1)/r^2 - 2V(r)] u_l(r) = 0` from the origin. Delta-shell potentials are handled via a derivative-jump condition at the shell radius rather than pointwise `V(r)` evaluation.
- `src/c60_scattering/scattering.py` — phase-shift extraction by two-point matching to spherical Bessel/Neumann functions beyond the potential; the closed-form Dirac-bubble reference formula; total/partial cross sections; time delay; phase-shift unwrapping for continuity across an energy sweep.
- `tests/test_gates.py` — the gates below as automated pytest cases.

## Gates

| ID | Gate | Result | Benchmark |
|----|------|--------|-----------|
| G0a | Free-particle sanity: V(r)=0 gives delta_l = 0 mod pi for all l | **PASS** — worst case \|sin(delta_l)\| = 1.0e-8 (l=1, E=10 eV), well under the 1e-6 test threshold | Analytic (trivial): a free particle does not scatter |
| G0b | Analytic engine test: numerical Dirac-bubble delta_l matches the closed-form formula | **PASS** — worst case mod-pi deviation = 2.8e-6 rad (l=3, E=1 eV) across l=0..6 and E=1,3,6,10 eV, far under the 1e-3 rad target | Skill's closed-form bubble formula (`references/physics-formalism.md`): `tan(delta_l) = x j_l^2(x) / [x j_l(x) n_l(x) - 1/(R*Delta_L)]`, `Delta_L = -2 U0` |
| G0b (extended) | Time delay tau_l = 2 d(delta_l)/dE from the numerical engine tracks the analytic formula's tau_l through a near-unitarity point | **PASS** — numerical and analytic tau_l agree to rtol=0.02 across the interior of a 21-point window around the l=2 bubble near-unitarity point (E~3.39 eV) | Analytic Dirac-bubble formula (same as G0b), differentiated |

All gates are automated in `tests/test_gates.py`; run with `pytest tests/test_gates.py -v`.

## Notable finding during this session: a real Numerov sign bug

The first implementation had the standard Numerov recurrence's middle coefficient with the wrong sign (`1 + 5h²g/12` instead of `1 - 5h²g/12`). This is invisible from inspection but is numerically catastrophic: the free-particle test showed an unbounded, exponentially growing `u(r)` instead of the expected bounded `sin(kr)/k`, immediately caught by G0a. This is exactly the discipline the skill asks for — benchmark before believing, and a "plausible-looking" wrong result (it still produced *some* number) would have silently corrupted every later stage. Fixed and reverified against the analytic free-particle solution to 1e-8 before moving on to G0b.

A second, more subtle issue: the delta-shell jump condition originally landed on a grid that had one non-uniform interval (snapped to the shell radius), degrading convergence from Numerov's native ~O(h⁴) to ~O(h). Fixed by choosing `dr` so the shell radius falls exactly on a grid point, keeping the grid uniform throughout — convergence is now consistent with the free-particle case.

## What was assumed

- The two-point matching formula for phase-shift extraction (`phase_shift_from_two_points` in `scattering.py`) is mathematically equivalent to the skill's log-derivative formula but avoids a finite-difference derivative; it was derived from the same asymptotic form `R_l(r) = C[cos(delta_l) j_l(kr) - sin(delta_l) n_l(kr)]` and cross-checked to agree with the log-derivative formula in early debugging, but is not itself named in the skill — worth flagging if anyone diffs this implementation against the reference formula literally.
- The tan-based phase-shift extraction only fixes `delta_l` modulo pi (same physical S-matrix `e^{2i*delta}`); G0a and G0b compare mod pi (`sin(delta)` and a mod-pi-wrapped difference respectively) rather than raw angle equality. This is a property of the physics/formula, not a numerical shortcut, but it does mean per-point extraction alone cannot recover the true, unbounded `delta_l(E)` needed for Levinson's theorem in Stage 1 — that requires continuity tracking across an energy sweep, implemented here as `unwrap_phase_shifts` and exercised once (time-delay gate) but not yet stress-tested across a full resonance sweep.
- The l=2 Dirac-bubble near-unitarity point (E~3.39 eV) turned out to be a broad, slowly-varying background crossing of `delta_2` through pi/2 rather than a sharp trapped-state resonance (`sin^2(delta)` stays above 0.99 across the whole 0.2 eV scan window). No claim is made about the sign or size of `tau_l` there — only that the numerical and analytic derivatives agree.

## What remains unvalidated

- The square-well C60 cage potential itself (Stage 1): no resonance positions, no Levinson check, no cross-section magnitude check against Dolmatov's Fig. 1 yet. `SquareWellCage` is implemented but has no gate exercising it.
- `unwrap_phase_shifts` has only been exercised on one narrow, well-behaved window; it has not been tested across a full 0.01–15 eV sweep with multiple resonances, which is what Stage 1's Levinson gate (G1c) will require.
- No plots or figures have been produced yet (`results/figures/` is empty).

## Next gate

Stage 1 (empty cage): implement the energy sweep driver (`run_empty_cage.py`), reproduce the ℓ=4/5/6 shape resonances near 2/5/8.5 eV in `σ_tot(E)` for the square-well cage, and add G1a–G1d per `research-notes/stage1_implementation_spec.md` (resonance positions, dominant-partial-wave check, Levinson's theorem, cross-section magnitude sanity), benchmarked against Fig. 1 of arXiv:1401.2632 / Winstead–McKoy.

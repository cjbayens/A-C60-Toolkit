---
name: electron-c60-scattering
description: >
  Reproduce and extend Valeriy Dolmatov's model of low-energy electron elastic scattering
  off endohedral fullerenes (A@C60) in modern Python. Use this skill whenever the work
  touches: the C60 annular-square-well cage potential; partial-wave analysis or phase-shift
  extraction; the radial Schrödinger equation solved by Numerov integration; total or
  differential elastic cross sections for e–C60 or e–A@C60; shape resonances near 2/5/8.5 eV;
  the spin-charging effect or spin-polarized Hartree–Fock (SPHF) scattering; Eisenbud–Wigner–Smith
  time delay for this system; or validating results against Dolmatov's papers. Trigger it even
  when the request only names a piece of this — "add the cage potential," "why is my resonance at
  the wrong energy," "extract the phase shift," "check Levinson," "reproduce Mn@C60" — because
  the project's conventions (atomic units, exact parameters, partial-wave labeling, validation
  gates) must stay consistent across every session. When in doubt on this project, use it.
---

# Electron–C60 Scattering Simulator

This skill carries the physics conventions, exact parameters, and validation gates for reproducing — and then extending — Dolmatov's electron-scattering model of endohedral fullerenes. It exists so every coding session starts from the same contract instead of re-deriving conventions or re-pasting context. The goal is a modern Python (NumPy/SciPy) reimplementation of a model whose original code was FORTRAN (Amusia & Chernysheva's ATOM package).

Read this file fully when the skill triggers. Load the reference files as the task demands:

- `references/physics-formalism.md` — every equation (radial equation, Numerov recurrence, phase-shift matching, cross sections, time delay, HF/SPHF, the analytic Dirac-bubble check). Read before writing any solver code.
- `references/parameters-and-validation.md` — exact parameters, resonance targets, Levinson checks, the shielding test, partial-wave labeling. Read before setting up a run or judging output.
- `references/project-context.md` — source papers, the spin-charging effect, field state, open questions, honesty caveats. Read when framing, writing up, or deciding what to build next.

## The non-negotiable contract

These five things must hold in every session. They are the cheapest bugs to prevent and the most expensive to discover late.

**Atomic units throughout (Hartree).** ℏ = mₑ = e = 1. Energy E = k²/2, so k = √(2E). 1 Hartree = 27.211 eV; 1 Bohr = 0.529 Å. The radial equation carries the potential as **2V(r)**, not V(r) — that factor of 2 is a Hartree-units artifact and is the single most common source of wrong-energy bugs. If a resonance lands at half or double its target energy, check this and the Hartree-vs-Rydberg convention (some older papers use E = k², 1 Ry = 13.6 eV) before touching anything else.

**The cage is three numbers.** The C60 model is an attractive annular square well: V_cage(r) = −U₀ for r₀ ≤ r ≤ r₀+Δ, else 0. Use r₀ = 5.262 a.u., Δ = 2.9102 a.u., U₀ = 0.2599 a.u. (= 7.07 eV) for the scattering reproduction. Do not silently substitute the photoionization-tuned parameter sets; they are noted in the reference file as alternatives only.

**The engine is one pipeline.** For each partial wave ℓ and energy E: integrate the radial equation outward from r = 0 with Numerov → match to spherical Bessel/Neumann functions beyond the wall → extract δ_ℓ → sum the partial-wave series for σ(E). Store the phase shifts themselves, not just cross sections — differential cross sections, time delay, and bremsstrahlung all reuse them, and time delay τ_ℓ = 2 dδ_ℓ/dE is where the modern literature lives.

**Partial-wave labeling is Dolmatov's.** The empty-cage shape resonances are ℓ = 4 (~2 eV), ℓ = 5 (~5 eV), ℓ = 6 (~8.5 eV). The Aiswarya–Jose group labels the same physical peaks ℓ = 3/4/5; the peak energies agree, only the index differs. Use 4/5/6, confirm the assignment from phase shifts and Levinson's theorem rather than by convention, and flag the alternative wherever it would matter for cross-referencing.

**Validation is the whole point.** Every stage has published benchmarks (see the reference file). Reproduce the benchmark before believing anything new. This field has almost no experimental ground truth, so a wrong result looks as clean as a right one — the discipline of benchmarking against Dolmatov's figures, checking Levinson's theorem, and cross-checking against the analytic Dirac-bubble model is what makes the work trustworthy, not an optional nicety.

## Architecture guidance

Make the cage potential a **swappable module** from the start: square well (primary), diffuse/Woods–Saxon, analytic Dirac-bubble (delta shell), and a slot for a tabulated DFT/jellium potential. Two reasons. First, the Dirac bubble has closed-form phase shifts, so it is the unit test that validates the Numerov-plus-matching engine against exact numbers before you trust it on the square well, where there is no analytic answer. Second, a controlled cross-model comparison done consistently is the field's clearest open gap and the most defensible "new" contribution — the architecture should make it cheap.

Keep the guest-atom potential a separate additive term: V(r) = V_cage(r) + V_atom(r). Start with a frozen Hartree–Fock potential for a compact inert atom; add spin-polarized HF (two potentials, ↑ and ↓) only at the spin stage. Prefer adapting an existing atomic-structure routine over reimplementing Hartree–Fock from scratch.

## Staged roadmap with pass/fail gates

Work in this order. Do not advance a stage until its gate passes — later stages assume the earlier engine is correct.

**Stage 0 — Engine unit test (analytic).** Implement the Dirac-bubble delta-shell model, which has closed-form phase shifts. Gate: numerical Numerov+matching phase shifts agree with the analytic formula to a tight tolerance across ℓ and E. This proves the engine before any non-analytic potential.

**Stage 1 — Empty cage (the grounding reproduction).** Square-well cage, no guest. Gate: total elastic cross section shows shape resonances near 2, 5, 8.5 eV from ℓ = 4, 5, 6; threshold phase shifts satisfy Levinson's theorem; results match Fig. 1 of arXiv:1401.2632 / the Winstead–McKoy benchmark qualitatively and in peak position. This is "reproduce the paper with modern code" — the first real deliverable.

**Stage 2 — Inert/compact guest.** Add a frozen-HF Ar or Xe potential at center. Gate: the shielding effect — σ(e–Ar@C60) ≈ σ(e–Xe@C60) ≈ σ(e–C60) — and the independent-scattering relation δ_ℓ^{A@C60} ≈ δ_ℓ^A + δ_ℓ^{C60} hold.

**Stage 3 — SPHF and the spin effect (the remembered result).** Spin-polarized HF for a semifilled-shell atom; Mn is canonical. Gate: spin-up and spin-down cross sections diverge most below ~4 eV (driven by ℓ = 1 and ℓ = 2; ℓ ≥ 3 nearly spin-independent), and the Mn@C60 Levinson checks hold — in particular δ_{ℓ=2↑}(0) = 2π but δ_{ℓ=2↓}(0) = π, a one-π difference forced by the 3d⁵↑-present / 3d⁵↓-absent structure, not fitted. This reproduces the spin-charging effect.

**Stage 4 — Extensions (new science).** Options, roughly in order of tractability: time delay τ_ℓ across the system; low-frequency bremsstrahlung (β, ζ₃) matching the Bayens paper; charged-cage Coulomb terms; the cross-model comparison enabled by the swappable potential; and the genuinely open questions — does the spin-charging effect survive a correlated/DFT treatment, and what happens with molecular or multi-atom guests. See `references/project-context.md` for why these are open.

**Pragmatic shortcut** if full SPHF is too heavy at Stage 3: approximate the spin-charged cage by two slightly different well depths (↑ vs ↓). It captures the qualitative asymmetry without a full self-consistent solve — a legitimate first pass, clearly labeled as such.

## Working discipline

Honesty and provenance are load-bearing here, not stylistic. Apply these throughout:

- **Benchmark before believing.** When you produce a new number, state what published result it was checked against, or say plainly that it is unvalidated. Keep reproduced results distinct from assumed or extrapolated ones.
- **Units first when debugging.** Wrong-energy resonances are almost always the factor of 2 or a Hartree/Rydberg mix-up. Check units before rewriting logic.
- **The spin-charging effect is qualitative in the literature.** There is no published transferred-charge or cage-polarization number. Target the behavior (wavefunctions drawn into the wall, cross sections splitting by spin), not a specific figure. Do not invent quantitative agreement.
- **Citation-check any "nobody has done this" claim** before it goes in a write-up. Absence of evidence from a few searches is not proof; a fresh search is cheap and a reviewer will check.
- **AI is an accelerant, not the physicist.** This skill and the model can generate confident, plausible, wrong derivations. The user's judgment and the benchmarks are the check. Surface uncertainty rather than smoothing it over.

When producing a written summary or report of results, use this structure: what was reproduced (with the benchmark cited), what was assumed, what remains unvalidated, and what the next gate is.

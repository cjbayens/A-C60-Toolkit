# Parameters & Validation Targets — Reference

*Exact parameters and the benchmarks each stage must hit. Read before setting up a run or judging output.*

## C60 annular-square-well cage (primary model)

    V_cage(r) = −U₀   for  r₀ ≤ r ≤ r₀ + Δ,   else 0

| param | value (a.u.) | note |
|-------|-------------|------|
| r₀    | 5.262       | inner radius |
| Δ     | 2.9102      | wall thickness (≈ 1.54 Å ≈ 2× C covalent radius) |
| U₀    | 0.2599      | = 7.0725 eV; fixed by C60 electron affinity |
| wall span | 5.262 → 8.172 | |

Source: Winstead & McKoy (PRA 73, 012711, 2006), as adopted by Dolmatov. R_c (skeleton radius) = 6.7173 a.u., r₀ = R_c − Δ/2.

**Alternative parameter sets — do NOT use for the scattering reproduction, listed only to avoid confusion:**
- Photoionization (Dolmatov, King & Oglesby 2012): U₀ = 0.422, Δ = 1.25, R₀ = 6.01 a.u.
- Common alt: U₀ = 0.302, R_c = 5.8, Δ = 1.89 a.u.

## Dirac-bubble parameters (Stage 0 analytic unit test)

R = 6.639 a.u., U₀ = 0.443 a.u., ΔL = −0.885 a.u.

## Validation targets by stage

### Stage 0 — analytic engine test
Numerical phase shifts from Numerov+matching must agree with the closed-form Dirac-bubble δ_ℓ (see physics-formalism.md) to tight tolerance across ℓ and E. Also confirm time delay τ_ℓ = 2 dδ_ℓ/dE behaves sensibly at the bubble's resonances.

### Stage 1 — empty cage
Shape resonances in σ_tot (Dolmatov ℓ-convention):

| ℓ | resonance energy |
|---|------------------|
| 4 | ≈ 2 eV  |
| 5 | ≈ 5 eV  |
| 6 | ≈ 8.5 eV |

- Peaks occur where δ_ℓ passes through π/2 (sin²δ_ℓ = 1, unitarity ceiling).
- Cross-section magnitude order 100–300 a₀² (~30–80 Å²).
- Threshold phase shifts satisfy Levinson's theorem.
- Benchmark: Fig. 1 of arXiv:1401.2632; Winstead–McKoy static-exchange result.
- Alt labeling (Aiswarya–Jose, arXiv:2401.03370): same peaks called ℓ = 3/4/5. Peak energies agree; index differs. This project uses 4/5/6.

### Stage 2 — compact guest (shielding)
- σ(e–Ar@C60) ≈ σ(e–Xe@C60) ≈ σ(e–C60): compact guests are shielded by the cage.
- Independent-scattering relation: δ_ℓ^{A@C60} ≈ δ_ℓ^A + δ_ℓ^{C60}.

### Stage 3 — Mn@C60 spin effect
- σ↑ vs σ↓ diverge most below ~4 eV, driven by ℓ = 1 (p) and ℓ = 2 (d); ℓ ≥ 3 nearly spin-independent.
- Scattering weaker than empty C60 in ε ≈ 0–1.9 eV and 2.2–4.2 eV.
- **Levinson checks (threshold phase shifts, units of π):**

      δ_{ℓ=0}(0)  = 5π
      δ_{ℓ=1}(0)  = 3π
      δ_{ℓ=2↑}(0) = 2π      ← 3d⁵↑ subshell present
      δ_{ℓ=2↓}(0) = 1π      ← 3d⁵↓ absent  →  the ↑/↓ difference of exactly 1π is FORCED, not fitted
      δ_{ℓ≥3}(0)  = 0

  Reproducing the exactly-1π spin split of the d-wave threshold is the cleanest single confirmation that the SPHF spin bookkeeping is correct.
- Benchmark: Figs. 1–3 of arXiv:1401.2632; SPHF figures of arXiv:1502.05117 (the Bayens paper).

## Partial-wave labeling convention

Use Dolmatov's ℓ = 4/5/6 for the ~2/5/8.5 eV empty-cage resonances throughout. Aiswarya–Jose label the same physical peaks ℓ = 3/4/5. Confirm assignments from phase shifts and Levinson counting rather than trusting labels; explain *why* labels differ (partial-wave/node counting) rather than just picking one when it comes up.

## Optional Stage-4 polarization term

Static dipole polarization potential: −α/(2(r²+b²)²), with α ≈ 850 a.u. and b ≈ 8 a.u. (from the 2017 Dolmatov–Amusia–Chernysheva polarization work).

# Physics Formalism — Equations Reference

*All equations for the electron–C60 scattering engine. Atomic units (ℏ = mₑ = e = 1) throughout. Read before writing solver code.*

## Contents
- Units
- Radial equation
- Numerov integrator
- Phase-shift extraction
- Amplitude and cross sections
- Time delay
- Levinson's theorem
- Hartree–Fock / SPHF
- Analytic Dirac-bubble model (unit test)

## Units

- Energy: E = k²/2, so k = √(2E). 1 Hartree = 27.211 eV; 1 Rydberg = 13.606 eV = ½ Ha.
- Length: 1 a.u. = 1 Bohr = 0.529 Å.
- **Trap:** if resonances land at ½× or 2× the target energy, suspect a Hartree↔Rydberg factor of 2 in the potential term.

## Radial equation (the thing you integrate)

Write the wavefunction as ψ = R_ℓ(r)·Y_ℓm(θ,φ) and substitute u_ℓ(r) = r·R_ℓ(r). This removes the first-derivative term and gives the boundary condition u_ℓ(0) = 0:

    u_ℓ″(r) + [ k² − ℓ(ℓ+1)/r² − 2V(r) ] u_ℓ(r) = 0

- ℓ(ℓ+1)/r² is the centrifugal barrier (zero for ℓ = 0 — hence no s-wave shape resonance).
- The potential enters as **2V(r)** (Hartree-units factor of 2). V(r) = V_cage(r) + V_atom(r).
- The starting slope u₁ (small) is arbitrary: the equation is linear, so overall scale cancels in the phase shift (extracted from a log-derivative ratio). Scale only matters if you later need absolute wavefunction amplitude (e.g., bremsstrahlung matrix elements).

## Numerov integrator (outward march)

For u″ = −g(r)·u with g(r) = k² − ℓ(ℓ+1)/r² − 2V(r), sixth-order accurate:

    (1 + h²gₙ₊₁/12)·uₙ₊₁ = 2(1 − 5h²gₙ/12)·uₙ − (1 + h²gₙ₋₁/12)·uₙ₋₁

Start: u₀ = 0, u₁ = small. March outward to a matching radius a beyond the wall (r > r₀ + Δ).

## Phase-shift extraction (match beyond the wall)

Beyond the potential the exact solution is R_ℓ(r) ∝ cos δ_ℓ · j_ℓ(kr) − sin δ_ℓ · n_ℓ(kr), with j_ℓ, n_ℓ the spherical Bessel/Neumann functions (scipy.special.spherical_jn, spherical_yn). Compute the logarithmic derivative L_ℓ = R_ℓ′(a)/R_ℓ(a) from the numerical solution at a, then:

    tan δ_ℓ = [ k·j_ℓ′(ka) − L_ℓ·j_ℓ(ka) ] / [ k·n_ℓ′(ka) − L_ℓ·n_ℓ(ka) ]

(primes on j_ℓ, n_ℓ = derivative w.r.t. argument). Note L_ℓ is the log-derivative of R = u/r, not of u; convert accordingly (R = u/r ⇒ R′/R = u′/u − 1/r).

## Amplitude and cross sections

    f(θ)   = (1/k) Σ_ℓ (2ℓ+1) · e^{iδ_ℓ} sin δ_ℓ · P_ℓ(cos θ)
    dσ/dΩ  = |f(θ)|²
    σ_tot  = (4π/k²) Σ_ℓ (2ℓ+1) sin²δ_ℓ            ← workhorse
    σ_ℓ   ≤ (4π/k²)(2ℓ+1)   (unitarity ceiling, reached at δ_ℓ = π/2 = resonance)

Truncate at ℓ_max ≈ 9 for E ≲ 15 eV (semiclassical impact parameter b ≈ ℓ/k exceeds cage range).

## Time delay (Eisenbud–Wigner–Smith)

    τ_ℓ(E) = 2 · dδ_ℓ/dE

Large and positive at a resonance (δ_ℓ rising steeply), ~zero off resonance. More sensitive to the guest than σ_tot because it uses the derivative of the phase shift. Compute it from Stage 1 onward — cheap once phase shifts are stored.

## Levinson's theorem (free consistency check)

    δ_ℓ(E→0) = n_ℓ · π      (n_ℓ = number of bound states of that ℓ; taking δ_ℓ(∞) = 0)

Independent check on the numerics: the threshold phase shift (in units of π) must equal the bound-state count for that ℓ. Verify by a separate bound-state solve of the same potential.

## Hartree–Fock / SPHF (guest-atom potential)

    Fock:  F̂ φᵢ = εᵢ φᵢ ,   F̂ = ĥ + Σⱼ (Ĵⱼ − K̂ⱼ)
           ĥ = −½∇² − Z/r   (kinetic + nucleus)
           Ĵ = direct/Coulomb (classical average repulsion)
           K̂ = exchange (nonlocal, SAME-SPIN ONLY, no classical analog)

Solve self-consistently (SCF): guess orbitals → build F̂ → solve → repeat to convergence.
**SPHF:** separate ↑ and ↓ orbitals and potentials. Closed shell ⇒ ↑ = ↓ (Ar scatters both spins identically). Open shell with net spin ⇒ ↑ ≠ ↓ (Mn's 3d⁵↑) — the origin of spin-dependent scattering and the spin-charging effect.
**Endohedral:** the A@C60 potential is V_cage(r) + V_atom(r); the "endohedral HF equation" is the ordinary HF equation with V_cage added.

## Analytic Dirac-bubble model (Stage 0 unit test)

Delta-shell potential V(r) = −U₀ δ(r − R) has closed-form phase shifts:

    tan δ_ℓ = x·j_ℓ²(x) / [ x·j_ℓ(x)·n_ℓ(x) − 1/(R·ΔL) ] ,   x = kR,   ΔL = −2U₀

C60 bubble parameters: R = 6.639 a.u., U₀ = 0.443 a.u., ΔL = −0.885 a.u. Use to validate the Numerov+matching engine against exact numbers before trusting it on the square well.

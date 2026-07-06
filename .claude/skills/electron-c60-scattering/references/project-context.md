# Project Context — Reference

*Source papers, the physics story, field state, open questions, and the honesty caveats. Read when framing the work, writing up results, or deciding what to build next.*

## Source papers

- **The "Bayens" paper (primary reproduction target):** V. K. Dolmatov, C. Bayens, M. B. Cooper, M. E. Hunter, "Electron elastic scattering and low-frequency bremsstrahlung on A@C60: A model static-exchange approximation," Phys. Rev. A 91, 062703 (2015). Preprint arXiv:1502.05117 (titled "A model static approximation"). Core case-study atoms: Ar, Xe, Ba, Cr, Mn, Eu.
- **The framework + spin-charging origin:** V. K. Dolmatov, M. B. Cooper, M. E. Hunter, "Electron elastic scattering off endohedral fullerenes A@C60: The initial insight," J. Phys. B 47, 115002 (2014). arXiv:1401.2632. This is the main figure-benchmark source for Stages 1 and 3.
- **Spin-charging + quantum computing:** J.-P. Connerade, V. K. Dolmatov, "'C60 spin-charging' with an eye on a quantum computer," arXiv:1409.4475.
- **FORTRAN heritage:** M. Ya. Amusia & L. V. Chernysheva, ATOM package (IOP 1997; Springer "ATOM-M" 2021). The original simulator lineage; the modern build reimplements this in Python.
- **Modern time-delay reproduction (independent benchmark):** Aiswarya et al., Atoms 12, 18 (2024), arXiv:2401.03370.

## The spin-charging effect

For a high-spin guest (semifilled subshell, e.g. Mn 3d⁵↑), same-spin exchange draws the spin-up and spin-down valence orbitals into the C60 wall by different amounts, so the cage acquires a net spin polarization ("spin-down charged" for Mn@C60 and Tc@C60; "spin-up charged" for Cr@C60 and Mo@C60; "spin-neutral" for Eu@C60). Incoming spin-up vs spin-down electrons then feel different potentials and scatter differently — a scattering-based readout of the guest's spin.

**Documented qualitatively only.** No published number for transferred charge or cage polarization. Reproduction targets the behavior (wavefunctions pulled into the wall; cross sections splitting by spin below ~4 eV), not a figure.

## Field state (2015–2026), condensed

- **Dolmatov's later work:** added dynamical polarization of atom and cage (PRA 92, 042709, 2015; PRA 95, 012709, 2017); charged-cage Coulomb confinement resonances; a "polarization matters less for bigger cages" size-effect claim. Retired 2022, still adjunct-active.
- **Active community lines:** Chakraborty/Jose/Varma (DFT-jellium + EWS time delay; the current center of gravity for elastic e–C60); Amusia–Baltenkov (analytic Dirac bubble); Msezane–Felfli (Regge poles, negative-ion binding); Dubey–Ciappina (positron scattering); molecular/open-shell guests (N@C60, N2@C60, Cl@C60) and correlated methods (R-matrix, TDCC) at the frontier.
- **Method ladder:** static square well → diffuse wall → analytic bubble → jellium DFT/TDLDA → polarization-corrected → relativistic Dirac partial wave → fully correlated. Observable of choice shifted from total cross section to time delay and differential/momentum-resolved quantities, which see the guest more sharply.

## The two spin threads (keep distinct)

- **Scattering-based spin-charging** (Dolmatov's, this project): dormant. Rests on two 2014 papers; follow-up scattering work carried forward shielding/polarization/time-delay but not the spin-asymmetry piece. Still qualitative, never tested against a correlated method, never measured.
- **Qubit spin community** (N@C60/P@C60): very active, but a *different* mechanism — spin coherence and electrical/optical readout, not scattering asymmetry.

The dormancy of the scattering line is an opening for a reproduce-and-extend project, not a dead end.

## Experimental status

No clean gas-phase measurement of low-energy electron *elastic* scattering off free C60 exists. Adjacent measurements (energy-loss, impact ionization, C60–atom collisions, photoionization) probe different observables. All model validation is currently model-against-model (Winstead–McKoy static-exchange as the usual anchor). Computation sharpens/falsifies predictions but cannot close the experimental gap.

## Open questions worth targeting (Stage 4 candidates)

Computationally addressable without a lab:
1. Cross-model comparison (square well vs diffuse vs DFT-jellium) done consistently behind one interface — the field's clearest gap.
2. Quantitative weight of the polarization correction vs guest polarizability and cage size; re-examine the "less for bigger cages" claim.
3. Confirm partial-wave assignments from phase shifts + Levinson (explains the 4/5/6 vs 3/4/5 labeling).
4. **Does the spin-charging effect survive a correlated/DFT treatment, or is it an SPHF artifact?** (If artifact, that is itself a finding.)
5. A concretely modeled spin-readout measurement geometry — can scattering actually read the spin?
6. **Molecular or multi-atom guests** (N2@C60, dimers) — nearly untouched for scattering; the stated ambition of this project.
7. Time delay (spin/angle-resolved) as the sensitive probe.
8. Charged-cage Coulomb confinement resonances in scattering (vs photoionization).

Bottlenecked on experiment (long-horizon): direct confirmation of any of the above.

## Honesty caveats (carry into every write-up)

- Spin-charging is qualitative in the literature — no number to match. Target behavior, not a figure.
- The square well is semi-empirical — reproduces qualitative/semi-quantitative features, not every icosahedral molecular resonance.
- Partial-wave labeling differs across groups (4/5/6 vs 3/4/5 for the same peaks) — settle it by physics, not by fiat.
- No direct experiment exists — all validation is model-against-model. Say so.
- "Nobody has done X" is an inference from non-exhaustive search — citation-check before asserting it.

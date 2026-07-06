"""Phase-shift extraction, cross sections, time delay, and the analytic
Dirac-bubble reference formula.

All formulas per the skill's physics-formalism reference. Energies in
Hartree, lengths in Bohr, throughout.
"""

from __future__ import annotations

import numpy as np
from scipy.special import spherical_jn, spherical_yn

from .potentials import CagePotential
from .solver import integrate_radial, log_derivative_R


def wavenumber(E: float) -> float:
    """k = sqrt(2E), Hartree units."""
    return np.sqrt(2.0 * E)


def phase_shift_from_log_derivative(l: int, k: float, a: float, L: float) -> float:
    """delta_l from the log-derivative L = R_l'(a)/R_l(a) at matching radius a.

    tan(delta_l) = [k j_l'(ka) - L j_l(ka)] / [k n_l'(ka) - L n_l(ka)]

    This is the skill's reference formula. It is exposed for cross-checking
    but ``compute_phase_shift`` uses the two-point variant below by default,
    since it avoids a finite-difference derivative and is markedly more
    accurate for a given grid spacing.
    """
    x = k * a
    jl = spherical_jn(l, x)
    jlp = spherical_jn(l, x, derivative=True)
    nl = spherical_yn(l, x)
    nlp = spherical_yn(l, x, derivative=True)
    numerator = k * jlp - L * jl
    denominator = k * nlp - L * nl
    return np.arctan2(numerator, denominator)


def phase_shift_from_two_points(
    l: int, k: float, r1: float, u1: float, r2: float, u2: float
) -> float:
    """delta_l by matching u(r) = r*R_l(r) at two points beyond the potential.

    R_l(r) = C [cos(delta_l) j_l(kr) - sin(delta_l) n_l(kr)]. Dividing the
    relation at r1 by the one at r2 eliminates the unknown overall amplitude
    C and solves directly for delta_l without differentiating the numerical
    solution:

        tan(delta_l) = (rho j_l(k r2) - j_l(k r1)) / (rho n_l(k r2) - n_l(k r1))
        rho = (u1 r2) / (u2 r1)
    """
    j1, n1 = spherical_jn(l, k * r1), spherical_yn(l, k * r1)
    j2, n2 = spherical_jn(l, k * r2), spherical_yn(l, k * r2)
    rho = (u1 * r2) / (u2 * r1)
    numerator = rho * j2 - j1
    denominator = rho * n2 - n1
    return np.arctan2(numerator, denominator)


def compute_phase_shift(
    l: int, E: float, potential: CagePotential, r_match: float, dr: float = 0.01
) -> float:
    """Integrate the radial equation and extract delta_l near r_match.

    Uses the last two grid points of the integration for two-point matching
    (see ``phase_shift_from_two_points``).
    """
    sol = integrate_radial(l, E, potential, r_match=r_match, dr=dr)
    k = wavenumber(E)
    return phase_shift_from_two_points(
        l, k, sol.r[-2], sol.u[-2], sol.r[-1], sol.u[-1]
    )


def dirac_bubble_phase_shift(l: int, E: float, R: float, U0: float) -> float:
    """Closed-form phase shift for V(r) = -U0 * delta(r - R).

    tan(delta_l) = x j_l^2(x) / [x j_l(x) n_l(x) - 1/(R * Delta_L)],
    x = kR, Delta_L = -2 U0.
    """
    k = wavenumber(E)
    x = k * R
    jl = spherical_jn(l, x)
    nl = spherical_yn(l, x)
    delta_L = -2.0 * U0
    numerator = x * jl**2
    denominator = x * jl * nl - 1.0 / (R * delta_L)
    return np.arctan2(numerator, denominator)


def total_cross_section(deltas: np.ndarray, k: float) -> float:
    """sigma_tot = (4 pi / k^2) sum_l (2l+1) sin^2(delta_l)."""
    l = np.arange(len(deltas))
    return (4.0 * np.pi / k**2) * np.sum((2 * l + 1) * np.sin(deltas) ** 2)


def partial_cross_sections(deltas: np.ndarray, k: float) -> np.ndarray:
    """sigma_l = (4 pi / k^2) (2l+1) sin^2(delta_l), per partial wave."""
    l = np.arange(len(deltas))
    return (4.0 * np.pi / k**2) * (2 * l + 1) * np.sin(deltas) ** 2


def unwrap_phase_shifts(deltas_raw: np.ndarray) -> np.ndarray:
    """Stitch raw per-energy arctan2 phase shifts into a continuous curve.

    The tan-based extraction only fixes delta_l mod pi (see
    ``phase_shift_from_two_points``), so as energy increases the raw
    arctan2 branch can jump by +-pi at a resonance (where the extraction's
    denominator crosses zero) even though the physical delta_l(E) is
    smooth. This greedily adds multiples of pi whenever a consecutive step
    exceeds pi/2 in magnitude, which is the right threshold as long as the
    energy grid is fine enough that the true physical change per step is
    much smaller than pi/2 (true near resonances too, if the grid resolves
    them). Needed before computing time delay or checking Levinson's
    theorem, both of which depend on the true, unbounded delta_l(E), not
    its mod-pi residue.
    """
    unwrapped = np.array(deltas_raw, dtype=float, copy=True)
    for i in range(1, len(unwrapped)):
        while unwrapped[i] - unwrapped[i - 1] > np.pi / 2:
            unwrapped[i] -= np.pi
        while unwrapped[i] - unwrapped[i - 1] < -np.pi / 2:
            unwrapped[i] += np.pi
    return unwrapped


def time_delay(deltas_vs_E: np.ndarray, E_grid: np.ndarray) -> np.ndarray:
    """tau_l(E) = 2 d(delta_l)/dE, per partial wave.

    Args:
        deltas_vs_E: shape (n_energies, n_l), CONTINUOUS phase shifts vs
            energy (each column already passed through
            ``unwrap_phase_shifts`` if it spans a resonance) — a raw
            mod-pi arctan2 branch jump would otherwise register as a huge
            spurious spike.
        E_grid: shape (n_energies,), the energy grid (need not be uniform).

    Returns:
        Array of the same shape as deltas_vs_E.
    """
    return 2.0 * np.gradient(deltas_vs_E, E_grid, axis=0)

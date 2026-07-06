"""Acceptance gates for the electron-C60 scattering engine.

Stage 0 (this file, so far): validate the Numerov + phase-shift-matching
engine itself, independent of any physical cage model.

- G0a: free-particle sanity — V(r) = 0 must give delta_l ~ 0 for all l.
- G0b: analytic engine test — numerical Dirac-bubble delta_l must match the
  closed-form formula to tight tolerance across l and several energies, and
  the derived time delay tau_l must track the analytic tau_l near a
  near-unitarity point.

Later stages (empty-cage resonances, Levinson, shielding, spin) get their
own gates appended here as they come online; see the skill and
research-notes/stage1_implementation_spec.md for the full gate table.
"""

import numpy as np
import pytest

from c60_scattering.potentials import DiracBubbleCage, FreeSpace
from c60_scattering.scattering import (
    compute_phase_shift,
    dirac_bubble_phase_shift,
    time_delay,
    unwrap_phase_shifts,
)

ENERGIES_EV = [1.0, 3.0, 6.0, 10.0]
HARTREE_TO_EV = 27.211
L_VALUES = range(7)  # l = 0..6


def ev_to_hartree(e_ev: float) -> float:
    return e_ev / HARTREE_TO_EV


@pytest.mark.parametrize("E_eV", ENERGIES_EV)
@pytest.mark.parametrize("l", L_VALUES)
def test_g0a_free_particle_phase_shift_is_zero(l: int, E_eV: float) -> None:
    """G0a: with V(r) = 0, delta_l ~ 0 (mod pi) for all l across the energy grid.

    The tan-based extraction only determines delta_l mod pi (delta and
    delta+pi give the same S-matrix e^{2i*delta}), so the physically
    meaningful check is sin(delta_l) ~ 0, not delta_l itself ~ 0.
    """
    potential = FreeSpace()
    E = ev_to_hartree(E_eV)
    delta = compute_phase_shift(l, E, potential, r_match=15.0, dr=0.01)
    assert abs(np.sin(delta)) < 1e-6


@pytest.mark.parametrize("E_eV", ENERGIES_EV)
@pytest.mark.parametrize("l", L_VALUES)
def test_g0b_dirac_bubble_matches_analytic_formula(l: int, E_eV: float) -> None:
    """G0b: numerical bubble delta_l vs. closed-form, target |delta| < 1e-3 rad.

    Compared mod pi: the tan-based extraction only fixes delta_l up to a
    shift of pi (same S-matrix e^{2i*delta}), and the numerical and closed
    -form code paths can land on either branch. sin(2*diff)/cos(2*diff)
    wraps the raw difference into (-pi/2, pi/2] before halving, which is
    branch-insensitive while still catching a genuine physics mismatch.
    """
    potential = DiracBubbleCage()
    E = ev_to_hartree(E_eV)
    numerical = compute_phase_shift(
        l, E, potential, r_match=15.0, dr=0.002
    )
    analytic = dirac_bubble_phase_shift(l, E, potential.R, potential.U0)
    raw_diff = numerical - analytic
    diff = np.arctan2(np.sin(2 * raw_diff), np.cos(2 * raw_diff)) / 2.0
    assert abs(diff) < 1e-3, (
        f"l={l}, E={E_eV} eV: numerical={numerical:.6f}, "
        f"analytic={analytic:.6f}, diff(mod pi)={diff:.2e}"
    )


def test_g0b_time_delay_matches_analytic_near_a_bubble_resonance() -> None:
    """G0b (extended): tau_l = 2 d(delta_l)/dE from the numerical engine
    tracks the analytic Dirac-bubble formula's tau_l through a near-unitarity
    point (sin^2(delta_2) ~ 1 near E=3.39 eV, found by direct scan).

    This exercises unwrap_phase_shifts + time_delay end to end (not just
    the pointwise phase shift), without assuming a particular sign or
    magnitude for tau — a single delta-shell need not produce a sharp,
    long-lived resonance, so only cross-checking the derivative itself
    against the closed-form reference is a claim this project can stand
    behind.
    """
    l = 2
    potential = DiracBubbleCage()
    E_grid_eV = np.linspace(3.29, 3.49, 21)
    E_grid = ev_to_hartree(E_grid_eV)

    analytic_raw = np.array(
        [dirac_bubble_phase_shift(l, E, potential.R, potential.U0) for E in E_grid]
    )
    numerical_raw = np.array(
        [compute_phase_shift(l, E, potential, r_match=15.0, dr=0.002) for E in E_grid]
    )
    analytic_cont = unwrap_phase_shifts(analytic_raw)
    numerical_cont = unwrap_phase_shifts(numerical_raw)

    tau_analytic = time_delay(analytic_cont[:, None], E_grid)[:, 0]
    tau_numerical = time_delay(numerical_cont[:, None], E_grid)[:, 0]

    # Compare interior points only; np.gradient's one-sided edge estimates
    # are lower order and not the thing under test here.
    interior = slice(2, -2)
    assert np.allclose(tau_numerical[interior], tau_analytic[interior], rtol=0.02, atol=0.5), (
        f"tau mismatch near resonance:\nnumerical={tau_numerical[interior]}\n"
        f"analytic={tau_analytic[interior]}"
    )

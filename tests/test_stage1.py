"""Stage 1 gates (Lab A CVL-C60-S1): independent routes agree; Levinson matches bound states."""
import numpy as np
import pytest
from c60_scattering.stage1 import HARTREE_EV, phase_shift_exact, phase_shift_ivp, bound_state_count, continuous_phase

@pytest.mark.parametrize("l", [0, 3, 4, 6, 9])
@pytest.mark.parametrize("E_eV", [0.3, 2.26, 5.0, 12.0])
def test_exact_matches_dop853(l, E_eV):
    E = E_eV / HARTREE_EV
    d = phase_shift_exact(l, E) - phase_shift_ivp(l, E)
    assert abs((d + np.pi / 2) % np.pi - np.pi / 2) < 1e-8

@pytest.mark.parametrize("l", range(8))
def test_levinson_equals_bound_states(l):
    d0 = continuous_phase(l, np.array([1e-6 / HARTREE_EV, 0.01 / HARTREE_EV]))[0]
    assert round(d0 / np.pi) == bound_state_count(l)

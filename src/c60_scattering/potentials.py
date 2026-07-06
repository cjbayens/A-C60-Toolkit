"""Swappable cage-potential interface.

All potentials are in Hartree atomic units (hbar = m_e = e = 1) and act on the
radial coordinate r only. Two kinds are supported by the solver:

- Smooth potentials (``delta_shell is None``): the solver evaluates ``V(r)``
  pointwise inside the Numerov recurrence.
- Delta-shell potentials (``delta_shell = (R, U0)``): V(r) = -U0 * delta(r - R)
  is not pointwise-integrable, so the solver instead integrates the free
  equation up to R, applies the derivative-jump condition there, and
  continues. ``V(r)`` still returns 0 everywhere for this case (it is not
  used by the solver, but keeps the interface uniform for callers that just
  want to plot the potential).

New cage models (diffuse wall, tabulated DFT/jellium, ...) should subclass
``CagePotential`` and implement ``V``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np


@dataclass(frozen=True)
class CagePotential:
    """Base interface for a spherically symmetric cage potential.

    Attributes:
        outer_radius: radius beyond which V(r) is exactly zero. Matching
            radii for phase-shift extraction must be chosen safely beyond
            this.
        delta_shell: ``(R, U0)`` if this potential is a delta-shell handled
            via the solver's jump condition; ``None`` for smooth potentials.
    """

    outer_radius: float
    delta_shell: Optional[tuple[float, float]] = None

    def V(self, r: np.ndarray) -> np.ndarray:  # noqa: N802 (physics notation)
        raise NotImplementedError


@dataclass(frozen=True)
class SquareWellCage(CagePotential):
    """Annular attractive square well: V(r) = -U0 for r0 <= r <= r0+delta, else 0.

    Primary C60 cage model (Winstead & McKoy parameters, as adopted by
    Dolmatov). Default parameters: r0 = 5.262 a.u., delta = 2.9102 a.u.,
    U0 = 0.2599 a.u. (= 7.0725 eV).
    """

    r0: float = 5.262
    delta: float = 2.9102
    U0: float = 0.2599
    outer_radius: float = 0.0  # overwritten in __post_init__
    delta_shell: Optional[tuple[float, float]] = None

    def __post_init__(self) -> None:
        object.__setattr__(self, "outer_radius", self.r0 + self.delta)

    def V(self, r: np.ndarray) -> np.ndarray:  # noqa: N802
        r = np.asarray(r)
        return np.where(
            (r >= self.r0) & (r <= self.r0 + self.delta), -self.U0, 0.0
        )


@dataclass(frozen=True)
class DiracBubbleCage(CagePotential):
    """Analytic delta-shell model: V(r) = -U0 * delta(r - R).

    Has closed-form phase shifts (see ``scattering.dirac_bubble_phase_shift``)
    and is not smoothly Numerov-integrable — it is handled via a
    derivative-jump condition at r = R. Used exclusively as a Stage 0 unit
    test of the Numerov + matching engine, not as a physical cage model.

    Default parameters: R = 6.639 a.u., U0 = 0.443 a.u. (=> Delta_L = -0.885
    a.u. in the skill's convention, Delta_L = -2*U0).
    """

    R: float = 6.639
    U0: float = 0.443
    outer_radius: float = 0.0  # overwritten in __post_init__
    delta_shell: Optional[tuple[float, float]] = None

    def __post_init__(self) -> None:
        object.__setattr__(self, "outer_radius", self.R)
        object.__setattr__(self, "delta_shell", (self.R, self.U0))

    def V(self, r: np.ndarray) -> np.ndarray:  # noqa: N802
        return np.zeros_like(np.asarray(r, dtype=float))


@dataclass(frozen=True)
class FreeSpace(CagePotential):
    """V(r) = 0 everywhere. Used for the G0a free-particle sanity gate."""

    outer_radius: float = 1.0
    delta_shell: Optional[tuple[float, float]] = None

    def V(self, r: np.ndarray) -> np.ndarray:  # noqa: N802
        return np.zeros_like(np.asarray(r, dtype=float))

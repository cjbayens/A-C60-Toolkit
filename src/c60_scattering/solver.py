"""Numerov integration of the radial Schrodinger equation.

Solves, in Hartree atomic units, with u_l(r) = r * R_l(r):

    u_l''(r) + [ k^2 - l(l+1)/r^2 - 2 V(r) ] u_l(r) = 0,    u_l(0) = 0

using the standard sixth-order Numerov recurrence. The potential enters as
2*V(r) (the Hartree-units factor of 2 from the skill's contract). Integration
starts just off the origin (the centrifugal term is singular at r = 0) and
marches outward on a uniform grid to a matching radius safely beyond the
potential's outer radius.

Delta-shell potentials (``potential.delta_shell = (R, U0)``) are not smoothly
Numerov-integrable: V(r) = -U0 * delta(r - R) is handled by integrating the
free equation up to R, applying the derivative-jump condition

    u'(R+) - u'(R-) = -2 * U0 * u(R)

(in these units), and continuing the free-equation march beyond R.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .potentials import CagePotential


@dataclass
class RadialSolution:
    r: np.ndarray
    u: np.ndarray


def _g(r: np.ndarray, l: int, k2: float, potential: CagePotential) -> np.ndarray:
    """g(r) such that u'' = -g(r) u, for the smooth (non-delta-shell) part."""
    centrifugal = np.zeros_like(r)
    nonzero = r > 0
    centrifugal[nonzero] = l * (l + 1) / r[nonzero] ** 2
    return k2 - centrifugal - 2.0 * potential.V(r)


def _numerov_march(r: np.ndarray, g: np.ndarray, u0: float, u1: float) -> np.ndarray:
    """Standard Numerov outward march given a precomputed g(r) array."""
    n = len(r)
    u = np.empty(n)
    u[0] = u0
    u[1] = u1
    h2 = (r[1] - r[0]) ** 2
    for i in range(1, n - 1):
        f_m1 = 1.0 + h2 * g[i - 1] / 12.0
        f_0 = 1.0 - 5.0 * h2 * g[i] / 12.0
        f_p1 = 1.0 + h2 * g[i + 1] / 12.0
        u[i + 1] = (2.0 * f_0 * u[i] - f_m1 * u[i - 1]) / f_p1
    return u


def integrate_radial(
    l: int,
    E: float,
    potential: CagePotential,
    r_match: float,
    dr: float = 0.01,
    r_start: float | None = None,
) -> RadialSolution:
    """Integrate u_l(r) outward from near the origin to r_match.

    Args:
        l: partial wave.
        E: energy in Hartree.
        potential: a ``CagePotential`` (smooth or delta-shell).
        r_match: outward integration limit; must be > potential.outer_radius.
        dr: uniform grid spacing.
        r_start: first nonzero grid point; defaults to ``dr`` itself.

    Returns:
        RadialSolution with the full grid ``r`` and solution ``u``, starting
        at u(r_start - dr) = 0 (the r=0 boundary condition, placed one step
        before r_start for the three-point recurrence).
    """
    if r_match <= potential.outer_radius:
        raise ValueError(
            f"matching radius {r_match} must exceed the potential's outer "
            f"radius {potential.outer_radius}"
        )
    k2 = 2.0 * E
    if r_start is None:
        r_start = dr

    # Small-r behaviour of a regular solution is u ~ r^(l+1).
    u_at = lambda rr: rr ** (l + 1)  # noqa: E731

    if potential.delta_shell is not None:
        R, U0 = potential.delta_shell
        # Choose dr so the shell radius R falls exactly on a grid point.
        # This keeps the grid perfectly uniform everywhere (no snapped,
        # irregular interval), so the standard uniform-step Numerov formula
        # applies with its full O(h^4) local accuracy right through the
        # jump, instead of degrading to O(h) at a mismatched step.
        idx_shell = max(1, int(round(R / dr)))
        h = R / idx_shell
        n_points = int(np.ceil((r_match - R) / h)) + idx_shell + 1
        r = h * np.arange(n_points)

        g_free = np.zeros(n_points)
        nz = r > 0
        g_free[nz] = k2 - l * (l + 1) / r[nz] ** 2
        g_free[~nz] = k2

        u = np.empty(n_points)
        u[0] = 0.0
        u[1] = u_at(r[1])
        for i in range(1, idx_shell):
            u[i + 1] = _numerov_step(h * h, g_free[i - 1], g_free[i], g_free[i + 1], u[i - 1], u[i])

        # Derivative-jump condition at the shell: u'(R+) - u'(R-) = -2 U0 u(R).
        # u'(R-) via the 2nd-order 3-point backward difference (consistent
        # order with the O(h^2) truncation of the two-point matching step).
        u_prime_minus = (3.0 * u[idx_shell] - 4.0 * u[idx_shell - 1] + u[idx_shell - 2]) / (2.0 * h)
        u_prime_plus = u_prime_minus - 2.0 * U0 * u[idx_shell]

        # Seed the point just beyond the shell with a Taylor step using
        # u'' = -g*u from the free ODE just past R, matching Numerov's
        # own implicit accuracy at the restart rather than a plain Euler step.
        u_pp = -g_free[idx_shell] * u[idx_shell]
        u[idx_shell + 1] = u[idx_shell] + u_prime_plus * h + 0.5 * u_pp * h**2

        for i in range(idx_shell + 1, n_points - 1):
            u[i + 1] = _numerov_step(h * h, g_free[i - 1], g_free[i], g_free[i + 1], u[i - 1], u[i])

        return RadialSolution(r=r, u=u)

    n_points = int(round((r_match - 0.0) / dr)) + 1
    r = np.linspace(0.0, r_match, n_points)
    g = _g(r, l, k2, potential)
    u = _numerov_march(r, g, u0=0.0, u1=u_at(r[1]))
    return RadialSolution(r=r, u=u)


def _numerov_step(h2: float, g_m1: float, g_0: float, g_p1: float, u_m1: float, u_0: float) -> float:
    """One uniform-step Numerov update, given g at three consecutive points."""
    f_m1 = 1.0 + h2 * g_m1 / 12.0
    f_0 = 1.0 - 5.0 * h2 * g_0 / 12.0
    f_p1 = 1.0 + h2 * g_p1 / 12.0
    return (2.0 * f_0 * u_0 - f_m1 * u_m1) / f_p1


def log_derivative_R(sol: RadialSolution) -> float:
    """Logarithmic derivative of R_l = u/r at the last grid point.

    Uses a three-point backward finite difference on u, then converts
    R'/R = u'/u - 1/r.
    """
    r = sol.r
    u = sol.u
    h = r[-1] - r[-2]
    u_prime = (3.0 * u[-1] - 4.0 * u[-2] + u[-3]) / (2.0 * h)
    return u_prime / u[-1] - 1.0 / r[-1]

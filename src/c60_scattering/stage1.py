"""Stage 1 (empty C60 cage) tools: three independent phase-shift routes,
bound-state counting, and the energy sweep used by Lab A's CVL-C60-S1.

Routes for delta_l(E) on the annular square well:
  * ``numerov``  - the Stage 0 engine (uniform-grid Numerov, two-point match).
  * ``ivp``      - scipy solve_ivp (DOP853) integrated region by region, with
                   the wall radii as exact break points.
  * ``exact``    - closed-form piecewise solution: free Riccati-Bessel inside
                   the hollow, Riccati-Bessel of the inner wavenumber in the
                   wall, matched by value and derivative at both walls.
Atomic units (Hartree) throughout; energies in Hartree unless named _eV.
"""

from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import spherical_jn, spherical_yn

from .potentials import SquareWellCage
from .scattering import compute_phase_shift

HARTREE_EV = 27.211386245988


def _rj(l, x):
    """Riccati-Bessel x j_l(x) and its derivative."""
    j = spherical_jn(l, x)
    jp = spherical_jn(l, x, derivative=True)
    return x * j, j + x * jp


def _ry(l, x):
    """Riccati-Neumann x y_l(x) and its derivative."""
    y = spherical_yn(l, x)
    yp = spherical_yn(l, x, derivative=True)
    return x * y, y + x * yp


def phase_shift_exact(l: int, E: float, cage: SquareWellCage = SquareWellCage()) -> float:
    """delta_l modulo pi from the closed-form piecewise solution (E > 0)."""
    k = np.sqrt(2.0 * E)
    q = np.sqrt(2.0 * (E + cage.U0))
    a, b = cage.r0, cage.r0 + cage.delta
    # Region 1 (r < a): u = rj_l(k r). Value and slope at a.
    u_a, du_a = _rj(l, k * a)
    du_a *= k
    # Region 2 (a < r < b): u = A rj_l(q r) + B ry_l(q r).
    J, Jp = _rj(l, q * a)
    Y, Yp = _ry(l, q * a)
    Jp *= q
    Yp *= q
    det = J * Yp - Y * Jp
    A = (u_a * Yp - Y * du_a) / det
    B = (J * du_a - u_a * Jp) / det
    Jb, Jbp = _rj(l, q * b)
    Yb, Ybp = _ry(l, q * b)
    u_b = A * Jb + B * Yb
    du_b = q * (A * Jbp + B * Ybp)
    # Region 3 (r > b): u = C [rj_l(k r) cos d - ry_l(k r) sin d] (y_l = -n convention below).
    F, Fp = _rj(l, k * b)
    G, Gp = _ry(l, k * b)
    Fp *= k
    Gp *= k
    # u = c1 F + c2 G ; tan(delta) = -c2/c1 with y_l the spherical Neumann function.
    det3 = F * Gp - G * Fp
    c1 = (u_b * Gp - G * du_b) / det3
    c2 = (F * du_b - u_b * Fp) / det3
    return float(np.arctan(-c2 / c1))


def phase_shift_ivp(l: int, E: float, cage: SquareWellCage = SquareWellCage(), r_match_extra: float = 2.0) -> float:
    """delta_l modulo pi by DOP853 integration with wall break points."""
    k2 = 2.0 * E
    a, b = cage.r0, cage.r0 + cage.delta
    rmax = b + r_match_extra

    def rhs(U0):
        def f(r, y):
            return [y[1], (l * (l + 1) / r**2 - k2 - 2.0 * U0) * y[0]]
        return f

    r_s = 1e-3
    y = [r_s ** (l + 1), (l + 1) * r_s**l]
    for (lo, hi, depth) in ((r_s, a, 0.0), (a, b, cage.U0), (b, rmax, 0.0)):
        sol = solve_ivp(rhs(depth), (lo, hi), y, method="DOP853", rtol=1e-11, atol=1e-14 * abs(y[0]) + 1e-300)
        y = sol.y[:, -1]
    k = np.sqrt(k2)
    F, Fp = _rj(l, k * rmax)
    G, Gp = _ry(l, k * rmax)
    Fp *= k
    Gp *= k
    det = F * Gp - G * Fp
    c1 = (y[0] * Gp - G * y[1]) / det
    c2 = (F * y[1] - y[0] * Fp) / det
    return float(np.arctan(-c2 / c1))


def phase_shift_numerov(l: int, E: float, cage: SquareWellCage = SquareWellCage(), dr: float = 0.002) -> float:
    """delta_l modulo pi from the Stage 0 Numerov engine."""
    d = compute_phase_shift(l, E, cage, r_match=cage.r0 + cage.delta + 2.0, dr=dr)
    return float(np.mod(d + np.pi / 2, np.pi) - np.pi / 2)


def unwrap_vs_energy(raw: np.ndarray) -> np.ndarray:
    """Remove pi jumps along an energy grid (input modulo pi)."""
    out = np.array(raw, dtype=float)
    for i in range(1, len(out)):
        step = out[i] - out[i - 1]
        out[i:] -= np.pi * np.round(step / np.pi)
    return out


def continuous_phase(l: int, E_grid_h: np.ndarray, cage: SquareWellCage = SquareWellCage(), E_high_h: float = 1000.0 / HARTREE_EV) -> np.ndarray:
    """Exact-route delta_l on the grid, continuous in E, with delta(inf) -> 0.

    The offset is fixed by continuing the exact phase from the top of the grid
    to E_high on a fine log grid and requiring |delta(E_high)| < pi/2.
    """
    ext = np.geomspace(E_grid_h[-1], E_high_h, 4000)[1:]
    allE = np.concatenate([E_grid_h, ext])
    raw = np.array([phase_shift_exact(l, e, cage) for e in allE])
    cont = unwrap_vs_energy(raw)
    shift = np.pi * np.round(cont[-1] / np.pi)
    return (cont - shift)[: len(E_grid_h)]


def bound_state_count(l: int, cage: SquareWellCage = SquareWellCage(), r_far: float = 400.0) -> int:
    """Number of bound states for partial wave l: nodes (r > 0) of the
    zero-energy regular solution, integrated well past the well.

    Independent of the scattering phase shifts (zero-energy oscillation
    theorem). Outside the well u0 = c1 r^(l+1) + c2 r^(-l) has at most one
    zero, captured by integrating far out.
    """
    a, b = cage.r0, cage.r0 + cage.delta

    def f(depth):
        return lambda r, y: [y[1], (l * (l + 1) / r**2 - 2.0 * depth) * y[0]]

    r_s = 1e-3
    y = [r_s ** (l + 1), (l + 1) * r_s**l]
    nodes = 0
    for (lo, hi, depth) in ((r_s, a, 0.0), (a, b, cage.U0), (b, r_far, 0.0)):
        sol = solve_ivp(f(depth), (lo, hi), y, method="DOP853", rtol=1e-11, atol=1e-300, dense_output=True)
        rr = np.linspace(lo, hi, 20001)
        uu = sol.sol(rr)[0]
        nodes += int(np.sum(np.signbit(uu[1:]) != np.signbit(uu[:-1])))
        y = sol.y[:, -1]
    return nodes


def cross_sections(deltas: np.ndarray, E_h: np.ndarray) -> np.ndarray:
    """sigma_l(E) in a0^2 for deltas shaped (n_l, n_E)."""
    k2 = 2.0 * E_h
    ls = np.arange(deltas.shape[0])[:, None]
    return 4.0 * np.pi / k2 * (2 * ls + 1) * np.sin(deltas) ** 2

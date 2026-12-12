"""Stage 1 sweep for Lab A CVL-C60-S1, Arm I (informed).

Writes results/stage1/: phase_shifts.csv, cross_sections.csv, levinson.csv,
peaks.csv, route_check.csv, numerov_convergence.csv, convergence_l.csv.
Primary route: exact piecewise solution. Checked against DOP853 on the full
grid and against the Stage 0 Numerov engine on a subset.
"""
import pathlib, sys
import numpy as np
from scipy.optimize import minimize_scalar
from c60_scattering.stage1 import (HARTREE_EV, phase_shift_exact, phase_shift_ivp,
    phase_shift_numerov, continuous_phase, bound_state_count, cross_sections)

OUT = pathlib.Path(__file__).resolve().parents[1] / "results" / "stage1"
OUT.mkdir(parents=True, exist_ok=True)
LMAX = 13
E_eV = np.round(np.arange(1, 1501) * 0.01, 2)
E_h = E_eV / HARTREE_EV

def wrapdiff(x, y):
    return (x - y + np.pi / 2) % np.pi - np.pi / 2

# Phase shifts, continuous, delta(inf)=0
D = np.array([continuous_phase(l, E_h) for l in range(LMAX + 1)])
with open(OUT / "phase_shifts.csv", "w") as f:
    f.write("E_eV,l,delta_rad\n")
    for l in range(LMAX + 1):
        for e, d in zip(E_eV, D[l]):
            f.write(f"{e:.2f},{l},{d:.10f}\n")

S = cross_sections(D, E_h)
tot = S.sum(0)
with open(OUT / "cross_sections.csv", "w") as f:
    f.write("E_eV," + ",".join(f"sigma_{l}" for l in range(LMAX + 1)) + ",sigma_tot\n")
    for i, e in enumerate(E_eV):
        f.write(f"{e:.2f}," + ",".join(f"{S[l, i]:.6f}" for l in range(LMAX + 1)) + f",{tot[i]:.6f}\n")

# Convergence in l: add l = 14..16
D_hi = np.array([continuous_phase(l, E_h) for l in range(LMAX + 1, 17)])
tot_hi = tot + cross_sections(np.vstack([np.zeros((LMAX + 1, len(E_h))), D_hi]), E_h)[LMAX + 1:].sum(0)
rel = (tot_hi - tot) / tot
with open(OUT / "convergence_l.csv", "w") as f:
    f.write("E_min_eV,max_rel_change_adding_l14_16\n")
    for emin in (0.01, 0.5, 5.0, 10.0):
        f.write(f"{emin},{np.max(np.abs(rel[E_eV >= emin])):.3e}\n")

# Levinson and independent bound-state count
with open(OUT / "levinson.csv", "w") as f:
    f.write("l,delta_low_E_over_pi,delta_1e-6eV_over_pi,bound_states,match\n")
    for l in range(LMAX + 1):
        tiny = continuous_phase(l, np.concatenate([[1e-6 / HARTREE_EV], E_h]))[0]
        nb = bound_state_count(l)
        f.write(f"{l},{D[l, 0] / np.pi:.4f},{tiny / np.pi:.4f},{nb},{int(round(tiny / np.pi)) == nb}\n")

# Peaks of sigma_l, refined
with open(OUT / "peaks.csv", "w") as f:
    f.write("l,E_peak_eV,sigma_peak_a0sq,unitarity_limit_a0sq,ratio\n")
    for l in range(LMAX + 1):
        i = int(np.argmax(S[l]))
        if i in (0, len(E_eV) - 1):
            f.write(f"{l},edge({E_eV[i]}),{S[l, i]:.4f},,\n")
            continue
        def neg(e_ev):
            e = e_ev / HARTREE_EV
            return -(4 * np.pi / (2 * e)) * (2 * l + 1) * np.sin(phase_shift_exact(l, e)) ** 2
        r = minimize_scalar(neg, bounds=(E_eV[i] - 0.02, E_eV[i] + 0.02), method="bounded", options={"xatol": 1e-6})
        ep = r.x; sp = -r.fun
        ul = 4 * np.pi / (2 * ep / HARTREE_EV) * (2 * l + 1)
        f.write(f"{l},{ep:.4f},{sp:.4f},{ul:.4f},{sp / ul:.6f}\n")

# Route check: DOP853 on the full grid, l = 0..13
mx = np.zeros(LMAX + 1)
for l in range(LMAX + 1):
    ivp = np.array([phase_shift_ivp(l, e) for e in E_h])
    mx[l] = np.max(np.abs(wrapdiff(ivp, D[l])))
with open(OUT / "route_check.csv", "w") as f:
    f.write("l,max_abs_diff_exact_vs_DOP853_rad\n")
    for l in range(LMAX + 1):
        f.write(f"{l},{mx[l]:.3e}\n")

# Stage 0 Numerov engine on a subset grid, two step sizes
sub = E_eV[::50]
with open(OUT / "numerov_convergence.csv", "w") as f:
    f.write("l,dr,max_abs_diff_vs_exact_rad\n")
    for dr in (0.004, 0.002, 0.001):
        for l in range(0, 10):
            dd = [abs(wrapdiff(phase_shift_numerov(l, e / HARTREE_EV, dr=dr), phase_shift_exact(l, e / HARTREE_EV))) for e in sub]
            f.write(f"{l},{dr},{max(dd):.3e}\n")
print("done", OUT)

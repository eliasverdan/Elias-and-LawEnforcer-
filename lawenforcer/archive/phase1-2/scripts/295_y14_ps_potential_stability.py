#!/usr/bin/env python3
"""SC295 -- analytic Y14 Pati-Salam Delta-sector stability gate.

This version deliberately uses only NumPy.  The displayed Hessian factors are
closed formulas; finite differences of the full 8-by-8 composite potential
provide an independent numerical check.
"""

import sys
import numpy as np


checks = []


def check(label, condition, detail=""):
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def h_from_delta(delta, kappa):
    """H_(aI,bJ)=kappa Delta_(aJ) Delta_(bI)."""
    hmat = np.zeros((8, 8), dtype=complex)
    for a in range(2):
        for i in range(4):
            for b in range(2):
                for j in range(4):
                    hmat[4*a+i, 4*b+j] = (
                        kappa * delta[a, j] * delta[b, i]
                    )
    return hmat


def delta_potential(delta, kappa, f0, f2, weights):
    """H-dependent potential at fixed diagonal S background."""
    a, b, c, d = weights
    smat = np.diag([a, c, c, c, b, d, d, d]).astype(complex)
    hmat = h_from_delta(delta, kappa)
    xmat = hmat @ hmat.conjugate().T
    return float(np.real(
        f0 * (
            0.5 * np.trace(xmat @ xmat)
            + 2 * np.linalg.norm(hmat @ smat, "fro")**2
        )
        - f2 * np.trace(xmat)
    ))


def second_difference(fun, step=2e-4):
    return (fun(step) + fun(-step) - 2*fun(0.0)) / step**2


print("SC295 -- analytic constrained Delta stability")

# A generic on-shell point used only to check the closed formulas.
f0, f2, kappa = 1.3, 2.1, 0.8
a, b, c, d = 0.2, 0.9, 0.7, 1.1
weights = (a, b, c, d)
w4 = (f2 - 2*f0*a*a)/(f0*kappa*kappa)
w = w4**0.25
vac = np.zeros((2, 4), dtype=complex)
vac[0, 0] = w

vvac_formula = (
    f0*(0.5*kappa**4*w**8 + 2*kappa**2*a*a*w**4)
    - f2*kappa**2*w**4
)
check("A1: nonzero on-shell solution exists", w4 > 0)
check("A2: direct vacuum potential equals the closed formula",
      abs(delta_potential(vac, kappa, f0, f2, weights)-vvac_formula) < 1e-10)

stationarity = f0*kappa*kappa*w**4 + 2*f0*a*a - f2
check("A3: radial stationarity factor vanishes", abs(stationarity) < 1e-12)

# Closed on-shell real Hessian eigenvalues (the phase direction is the orbit
# zero mode).  The colour labels stand for any of the three equivalent modes.
analytic = {
    "radial_real": 16*kappa*(f2-2*f0*a*a)**1.5/np.sqrt(f0),
    "phase_imag": 0.0,
    "same_R_color_real": 4*f0*kappa*kappa*w*w*(c*c-a*a),
    "other_R_lepton_real": 4*f0*kappa*kappa*w*w*(b*b-a*a),
    "other_R_color_real": 4*kappa*kappa*w*w*(f0*(c*c+b*b)-f2),
}

modes = {
    "radial_real": (0, 0, 1.0),
    "phase_imag": (0, 0, 1.0j),
    "same_R_color_real": (0, 1, 1.0),
    "other_R_lepton_real": (1, 0, 1.0),
    "other_R_color_real": (1, 1, 1.0),
}

for number, (name, (row, col, phase)) in enumerate(modes.items(), start=4):
    def varied(epsilon):
        delta = vac.copy()
        delta[row, col] += phase*epsilon
        return delta_potential(delta, kappa, f0, f2, weights)

    numeric = second_difference(varied)
    scale = max(1.0, abs(analytic[name]))
    check(f"A{number}: {name} Hessian factor",
          abs(numeric-analytic[name]) < 2e-5*scale,
          f"numeric={numeric:.9g}, analytic={analytic[name]:.9g}")

print("\nClosed on-shell Hessian factors:")
print("  radial = 16 kappa (F2-2 F0 a^2)^(3/2)/sqrt(F0)")
print("  phase = 0")
print("  same-R/colour = 4 F0 kappa^2 w^2 (c^2-a^2)")
print("  other-R/lepton = 4 F0 kappa^2 w^2 (b^2-a^2)")
print("  other-R/colour = 4 kappa^2 w^2 [F0(c^2+b^2)-F2]")

# Explicit strict interior point from the analytic aligned family.
mu = 1.0
C, D = 1.0, 2.0
B = np.sqrt((C**4+D**4)/(C**2+D**2))
explicit = (0.0, 1.0, np.sqrt(5/17), 2*np.sqrt(5/17))
ae, be, ce, de = explicit
aligned_minor = 16*(B-D)**2 * 3*(C*C+D*D)
check("B1: explicit family has B^2=17/5", abs(B*B-17/5) < 1e-12)
check("B2: nonzero Majorana radius exists", mu > 2*ae*ae)
check("B3: same-R colour inequality is strict", ce*ce > ae*ae)
check("B4: other-R lepton inequality is strict", be*be > ae*ae)
check("B5: entangled inequality is strict", ce*ce+be*be > mu)
check("B6: competing component inequality is strict", de*de > ae*ae)
check("B7: aligned radial Hessian minor is positive", aligned_minor > 0)

passed = sum(checks)
failed = len(checks)-passed
print("\nVerdict:")
print("  The decomposable Majorana line has a nonempty strict stability")
print("  domain in the fixed-background/aligned Delta-sector problem.")
print("  This gate does not claim full-field local stability.")
print(f"Summary: {passed} PASS, {failed} FAIL")
sys.exit(0 if failed == 0 else 1)

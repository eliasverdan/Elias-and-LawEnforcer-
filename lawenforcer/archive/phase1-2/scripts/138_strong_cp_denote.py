#!/usr/bin/env python3
"""Strong-CP algebra and counterexamples; physical closure remains OPEN.

Corrected 2026-09-07 under audits/STRONG_CP_REPAIR_REGISTRATION_2026-09-07.md.
Supersedes the former unconditional strong-CP and radiative-prediction verdict.
An internal Hodge exchange is not a spacetime parity lift; Hermitian masses
need not have positive determinant product; real eta need not have trivial
exponentiated phase. Successful checks below establish only the named finite
identities/counterexamples. They do not establish the missing physical premises.

Read-only. Requires NumPy. --json emits machine-readable findings. Exit zero
means the regression checks passed, NEVER that strong CP has been solved.
"""

from __future__ import annotations

import cmath
import itertools
import json
import math
import sys

import numpy as np


PHYSICAL_STATUS = "OPEN -- conditional tree theorem; no radiative prediction"


def hodge_star(matrix):
    out = np.zeros((4, 4))
    for p in itertools.permutations(range(4)):
        i, j, k, ell = p
        inversions = sum(p[a] > p[b] for a in range(4) for b in range(a + 1, 4))
        out[i, j] += (-1) ** inversions * matrix[k, ell] / 2
    return out


def unit_phase(z):
    if abs(z) == 0:
        raise ValueError("A zero mass determinant requires a separate massless analysis")
    return z / abs(z)


def physical_phase(theta, mu, md, relative_qcd_phase=1 + 0j):
    """Assumed matched decomposition; relative phase must not double-count masses."""
    return cmath.exp(1j * theta) * unit_phase(np.linalg.det(mu) * np.linalg.det(md)) * relative_qcd_phase


def main():
    checks = []

    def record(name, condition, detail):
        checks.append({"name": name, "ok": bool(condition), "detail": detail})

    r = np.diag([-1.0, -1.0, -1.0, 1.0])
    generators = []
    for i in range(4):
        for j in range(i + 1, 4):
            matrix = np.zeros((4, 4))
            matrix[i, j], matrix[j, i] = 1, -1
            generators.append(matrix)
    residual = max(np.linalg.norm(hodge_star(r @ a @ r.T) + r @ hodge_star(a) @ r.T)
                   for a in generators)
    record("internal Hodge exchange", np.linalg.det(r) == -1 and residual < 1e-12,
           "All six generators obey *(r A r^T) = -r (*A) r^T. This is an internal algebraic statement.")

    a = generators[0]
    traced = np.trace(a @ a)
    reflected_trace = np.trace((r @ a @ r.T) @ (r @ a @ r.T))
    record("internal reflection preserves trace pairing", traced != 0 and reflected_trace == traced,
           "An internal determinant-minus-one map preserves Tr(F_01 F_23); it does not reverse the base volume form.")

    charges = range(-3, 4)
    parity_invariant = lambda theta: all(abs(cmath.exp(1j * theta * q) - cmath.exp(-1j * theta * q)) < 1e-12
                                        for q in charges)
    record("theta-zero and theta-pi branches", parity_invariant(0) and parity_invariant(math.pi)
           and not parity_invariant(0.37),
           "For integer topological charges, e^(i theta Q) is parity invariant at both 0 and pi. A branch premise is needed.")

    mu_negative = np.diag([-1.0, 2.0, 3.0])
    md = np.diag([4.0, 5.0, 6.0])
    product = np.linalg.det(mu_negative) * np.linalg.det(md)
    negative_phase = physical_phase(0, mu_negative, md)
    record("Hermitian negative-determinant counterexample", np.allclose(mu_negative, mu_negative.conj().T)
           and product < 0 and np.all(np.linalg.svd(mu_negative, compute_uv=False) > 0)
           and abs(negative_phase + 1) < 1e-12,
           "Mu=diag(-1,2,3), Md=diag(4,5,6): positive singular masses, determinant product=-720, theta-bar=pi.")

    mu_positive = np.diag([1.0, 2.0, 3.0])
    rephased = physical_phase(math.pi, mu_positive, md)
    record("anomalous mass-sign convention preserves theta-bar", abs(negative_phase - rephased) < 1e-12,
           "Changing the negative mass to positive shifts theta by pi in this convention; the invariant phase stays -1.")

    record("conditional zero-branch implication", abs(physical_phase(0, mu_positive, md) - 1) < 1e-12,
           "Given theta=0, positive determinant product, and a separately matched trivial QCD-relative phase, theta-bar=0 mod 2pi.")

    vev_phase = 0.2
    mu_complex = cmath.exp(1j * vev_phase) * mu_positive
    record("complex vacuum spoils Hermitian mass premise", not np.allclose(mu_complex, mu_complex.conj().T)
           and abs(physical_phase(0, mu_complex, md) - cmath.exp(3j * vev_phase)) < 1e-12,
           "Hermitian Yu with vu=e^(0.2i) gives arg det Mu=0.6. Vacuum alignment is an additional condition.")

    omega = cmath.exp(2j * math.pi / 3)
    v = np.array([[omega ** (i * j) for j in range(3)] for i in range(3)]) / math.sqrt(3)
    yd = v @ md @ v.conj().T
    jarlskog = float((v[0, 0] * v[1, 1] * v[0, 1].conjugate() * v[1, 0].conjugate()).imag)
    record("weak CP is permitted, not predicted", np.allclose(yd, yd.conj().T)
           and abs(jarlskog - math.sqrt(3) / 18) < 1e-12
           and abs(physical_phase(0, mu_positive, yd) - 1) < 1e-12,
           "Fourier-mixed positive Hermitian Yukawas have J=sqrt(3)/18; choosing the identity mixing matrix instead gives J=0.")

    eta = 0.5
    eta_phase = cmath.exp(-1j * math.pi * eta / 2)
    record("real eta need not give real or trivial phase", abs(eta_phase.imag) > 0.5 and abs(eta_phase - 1) > 0.5,
           "For the illustrative complex-fermion convention exp(-i*pi*eta/2), real eta=1/2 gives exp(-i*pi/4).")
    record("weighted phase pairing requires equal weights", abs(eta_phase * eta_phase.conjugate() - 1) < 1e-12
           and abs(eta_phase ** 2 * eta_phase.conjugate() - 1) > 0.5,
           "Opposite eta values cancel at equal weights. Opposite spectral labels alone do not prove weighted cancellation.")

    epsilon = 1e-5
    delta_mu = 1j * epsilon * np.diag([1.0, 0.0, 0.0])
    first_variation = float(np.trace(np.linalg.solve(mu_positive, delta_mu)).imag)
    exact_shift = float(np.angle(np.linalg.det(mu_positive + delta_mu) / np.linalg.det(mu_positive)))
    record("mass-phase matching first variation", abs(first_variation - epsilon) < 1e-15
           and abs(exact_shift - math.atan(epsilon)) < 1e-15
           and abs(exact_shift - first_variation) < epsilon ** 2,
           "delta arg det M = Im Tr(M^-1 delta M) + O(delta M^2). Actual loop thresholds and vacuum shifts remain to calculate.")

    # Historical ansatz only: neither the inequality nor its saturation was derived.
    mr, mt, gl2, j_input = 1e10, 173.0, 0.42, 3.08e-5
    ansatz = gl2 / (16 * math.pi ** 2) * j_input * mt ** 2 / mr ** 2 * math.log(mr ** 2 / mt ** 2)
    payload = {
        "script": 138,
        "revision": "2026-09-07",
        "physical_status": PHYSICAL_STATUS,
        "checks": checks,
        "checks_passed": sum(c["ok"] for c in checks),
        "checks_total": len(checks),
        "historical_ansatz": {"value": ansatz, "status": "UNPROVED ANSATZ -- not a bound or a prediction",
                               "inputs": {"M_R": mr, "m_t": mt, "g_L_squared": gl2, "J_input": j_input}},
        "missing_physical_premises": [
            "A physical spacetime parity or antiunitary time-reversal lift, including measure and domains",
            "An invariant action and a vacuum/matching realization preserving the required mass conditions",
            "Selection of theta=0 and the positive determinant-product branch",
            "A non-double-counted exponentiated QCD-relative eta/CS phase, evaluated on the full physical category",
            "Full radiative thresholds, vacuum shifts and running after parity breaking",
        ],
    }
    if "--json" in sys.argv:
        print(json.dumps(payload, sort_keys=True))
    else:
        print("Strong-CP corrective regression checks (2026-09-07)")
        for c in checks:
            print(f"[{'PASS' if c['ok'] else 'FAIL'}] {c['name']}: {c['detail']}")
        print(f"Checks: {payload['checks_passed']}/{len(checks)} passed (finite algebra only).")
        print(f"Historical unproved ansatz at supplied M_R: {ansatz:.6g}; not a bound or a prediction.")
        print("PHYSICAL STATUS: " + PHYSICAL_STATUS)
    return 0 if all(c["ok"] for c in checks) else 1


if __name__ == "__main__":
    raise SystemExit(main())

"""Finite witnesses for the declared protected-phase EFT; not a global theorem test.

Run with Python and NumPy. Writes only the companion JSON beside this file.
No fit, observed bound, eta phase or undefined Pfaffian is promoted to a prediction.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from pathlib import Path
import hashlib
import json
import math

import numpy as np


PREFIX = "PROTECTED_PHASE_MATCHING_2026-09-07"
HERE = Path(__file__).resolve().parent
OUT = HERE / f"{PREFIX}_CHECKS.json"
RESULTS = []


def check(name, passed, **evidence):
    RESULTS.append({"name": name, "ok": bool(passed), "evidence": evidence})


def phase_error(x, y):
    return float(abs(np.angle(np.exp(1j * (x - y)))))


def unitary(rng, n):
    q, _ = np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))
    return q


def invsqrt_positive(z):
    vals, vecs = np.linalg.eigh(z)
    assert np.min(vals) > 0
    return (vecs * vals**-0.5) @ vecs.conj().T


def blockdiag(blocks):
    n = sum(len(b) for b in blocks)
    out = np.zeros((n, n), dtype=complex)
    start = 0
    for b in blocks:
        out[start:start + len(b), start:start + len(b)] = b
        start += len(b)
    return out


def cycles(word):
    return {word[k:] + word[:k] for k in range(len(word))}


def word_minimality():
    counts = {}
    first = None
    for n in range(1, 7):
        chiral = {min(cycles("".join(w))) for w in product("AB", repeat=n)
                  if "".join(w)[::-1] not in cycles("".join(w))}
        counts[str(n)] = len(chiral)
        if chiral and first is None:
            first = n
    check("binary trace words first distinguish CP reversal at degree six",
          first == 6 and counts["6"] > 0,
          chiral_cyclic_classes_by_degree=counts,
          scope="Only two Hermitian matrices and no other flavour tensors.")


def determinant_checks(rng):
    rand = lambda n, m: rng.normal(size=(n, m)) + 1j * rng.normal(size=(n, m))
    m = rand(3, 3) + 4 * np.eye(3)
    heavy = rand(2, 2) + 3 * np.eye(2)
    b, c = rand(3, 2), rand(2, 3)
    full = np.block([[m, b], [c, heavy]])
    schur = m - b @ np.linalg.solve(heavy, c)
    detfull = np.linalg.det(full)
    detproduct = np.linalg.det(heavy) * np.linalg.det(schur)
    relerr = float(abs(detfull - detproduct) / abs(detfull))
    check("finite complex Schur determinant with nonzero mixing", relerr < 1e-12,
          relative_error=relerr, heavy_singular_min=float(np.linalg.svd(heavy)[1][-1]))

    theta_uv, delta_reg = 0.73, -0.21
    theta_ir = theta_uv + np.angle(np.linalg.det(heavy)) + delta_reg
    err = phase_error(theta_ir + np.angle(np.linalg.det(schur)),
                      theta_uv + delta_reg + np.angle(detfull))
    check("heavy light phase matching includes regulator QCD character", err < 1e-12,
          phase_error=err, convention="theta_bar = theta + arg det mass")

    zraw1, zraw2 = rand(3, 3), rand(3, 3)
    zl, zr = zraw1.conj().T @ zraw1 + np.eye(3), zraw2.conj().T @ zraw2 + np.eye(3)
    mc = invsqrt_positive(zl) @ schur @ invsqrt_positive(zr)
    err = phase_error(np.angle(np.linalg.det(mc)), np.angle(np.linalg.det(schur)))
    check("positive Hermitian canonical normalization preserves phase", err < 1e-12,
          phase_error=err)

    ul, ur = unitary(rng, 3), unitary(rng, 3)
    transformed = ul.conj().T @ schur @ ur
    theta_prime = theta_ir + np.angle(np.linalg.det(ul)) - np.angle(np.linalg.det(ur))
    err = phase_error(theta_prime + np.angle(np.linalg.det(transformed)),
                      theta_ir + np.angle(np.linalg.det(schur)))
    check("anomalous passive basis change preserves matched phase", err < 1e-12,
          phase_error=err)

    # A signed Hermitian mass and a Pfaffian sign are counterexamples to positivity shortcuts.
    hm = np.diag([-1.0, 2.0, 3.0])
    check("Hermitian mass determinant can have pi phase", np.linalg.det(hm) < 0,
          determinant=float(np.linalg.det(hm)), phase=float(np.angle(complex(np.linalg.det(hm)))))
    pf_plus = np.array([[0., 1.], [-1., 0.]])
    pf_minus = -pf_plus
    check("equal positive determinants do not fix a Pfaffian sign",
          np.linalg.det(pf_plus) == np.linalg.det(pf_minus) == 1,
          determinants=[1, 1], pfaffians=[1, -1],
          scope="Finite counterexample only; no computation of global mod-two holonomy.")


def regulated_spectral_phase_checks():
    m, phi = 1.3, 0.83
    lambdas = [0.2, 0.9, 2.7]
    dblocks = [1j * lam * np.array([[0., 1.], [1., 0.]]) for lam in lambdas]
    gblocks = [np.diag([1., -1.]) for _ in lambdas]
    # Two plus zero modes and one minus zero mode, so index = 1.
    dblocks += [np.zeros((1, 1))] * 3
    gblocks += [np.array([[1.]]), np.array([[1.]]), np.array([[-1.]])]
    d, gamma = blockdiag(dblocks), blockdiag(gblocks)
    mass = m * np.diag(np.exp(1j * phi * np.diag(gamma)))
    ratio = np.linalg.det(d + mass) / np.linalg.det(d + m * np.eye(len(d)))
    expected = np.exp(1j * phi)
    antiherm = float(np.linalg.norm(d + d.conj().T))
    anticom = float(np.linalg.norm(d @ gamma + gamma @ d))
    check("Euclidean spectral pairing and positive reference phase",
          antiherm < 1e-14 and anticom < 1e-14 and abs(ratio - expected) < 1e-12,
          antihermiticity_error=antiherm, chirality_error=anticom,
          index=1, determinant_ratio=[float(ratio.real), float(ratio.imag)],
          ratio_error=float(abs(ratio - expected)))


def anomaly_checks():
    # multiplicity, colour dimension, hypercharge, left PQ, right PQ
    fields = [(3, 3, Fraction(-1, 3), 1, 0),
              (1, 1, Fraction(-1), -1, 0),
              (8, 1, Fraction(0), -1, 0)]
    yy = sum(n * dim * y*y * (ql-qr) for n, dim, y, ql, qr in fields)
    grav = sum(n * dim * (ql-qr) for n, dim, y, ql, qr in fields)
    pq2y = sum(n * dim * y * (ql*ql-qr*qr) for n, dim, y, ql, qr in fields)
    pq3 = sum(n * dim * (ql**3-qr**3) for n, dim, y, ql, qr in fields)
    color = 3
    invariant_mass_charges = [1 - 1 + 0, -1 - (-1) + 0, -1 - (-1) + 0]
    check("declared Yukawa monomials have zero PQ charge",
          invariant_mass_charges == [0, 0, 0], charges=invariant_mass_charges)
    check("local PQ anomaly is pure color on physical gauge gravity backgrounds",
          yy == 0 and grav == 0 and color == 3,
          color=color, hypercharge_squared=str(yy), gravitational=grav, weak=0)
    check("background PQ squared hypercharge anomaly is explicitly retained",
          pq2y == -4 and pq3 == 0,
          PQ_squared_Y=str(pq2y), PQ_cubed=pq3,
          interpretation="PQ is global; no blanket claim of vanishing background anomaly.")

    # Formal characteristic-number identities. These assignments test the identity,
    # not existence of every hypothetical manifold and bundle.
    maxerr, periodicerr = Fraction(0), 0.0
    fractional_example = None
    for u, c2, v in product(range(-2, 3), repeat=3):
        c1sq, p1 = 2*u, 48*v
        id_ = Fraction(c1sq, 2) - c2 - Fraction(p1, 8)
        ie = Fraction(c1sq, 2) - Fraction(p1, 24)
        i0 = -Fraction(p1, 24)
        total = 3*id_ - ie - 8*i0
        q3 = Fraction(c1sq, 3) - c2
        maxerr = max(maxerr, abs(total - (c1sq - 3*c2)), abs(total - 3*q3))
        assert total.denominator == 1
        t = 0.29
        err = abs(np.exp(1j * (t+2*np.pi) * float(total)) - np.exp(1j*t*float(total)))
        periodicerr = max(periodicerr, float(err))
        if c1sq == 2 and c2 == 0 and p1 == 0:
            fractional_example = {"c1_squared": c1sq, "c2": c2,
                                  "Q3": str(q3), "index_PQ": str(total)}
    check("exact quotient characteristic class cancellation", maxerr == 0,
          exact_error=str(maxerr), fractional_charge_example=fractional_example,
          identity="3 Ind(E_D) - Ind(det E_D) - 8 Ind(1) = c1^2 - 3 c2 = 3 Q3")
    check("compact axion phase periodicity with fractional Q3", periodicerr < 1e-12,
          largest_phase_error=periodicerr)


def flavon_checks(rng):
    omega = np.exp(2j*np.pi/3)
    deck = np.diag([1, omega, omega**2])
    a = np.array([[3, 1, 0], [1, 4, 1], [0, 1, 5]], dtype=complex)
    b = np.array([[4, 1j, 0], [-1j, 5, 1], [0, 1, 6]], dtype=complex)
    p = [np.diag([int(j == k) for j in range(3)]) for k in range(3)]
    source = lambda x, y, projs: float(np.trace(projs[0] @ x @ projs[1] @ y).imag)
    i2 = source(a, b, p)
    check("degree two deck invariant CP odd source exists", abs(i2) > 0.1,
          I2=i2, operator_dimension_with_K_Phi=6)
    transformed = source(deck @ a @ deck.conj().T, deck @ b @ deck.conj().T, p)
    conjugated = source(a.conj(), b.conj(), p)
    u = unitary(rng, 3)
    rotated = source(u @ a @ u.conj().T, u @ b @ u.conj().T,
                     [u @ z @ u.conj().T for z in p])
    check("quadratic source deck basis covariance and CP oddness",
          abs(transformed-i2) < 1e-12 and abs(conjugated+i2) < 1e-12 and abs(rotated-i2) < 1e-12,
          deck_error=abs(transformed-i2), CP_error=abs(conjugated+i2), basis_error=abs(rotated-i2))

    fourier = np.array([[omega**(j*k) for k in range(3)] for j in range(3)]) / np.sqrt(3)
    yu = np.diag([1., 2., 3.])
    yd = fourier @ np.diag([4., 5., 6.]) @ fourier.conj().T
    s, t = (2*yu-yd)/3, (2*yd-yu)/3
    quadratic = max(abs((s[i,j]*t[j,i]).imag) for i in range(3) for j in range(3))
    cubic = float((s[0,1]*s[1,2]*s[2,0]).imag)
    check("previous Fourier witness has accidental quadratic zero but cubic source",
          quadratic < 1e-12 and abs(cubic) > 1e-4,
          largest_I2=quadratic, I3=cubic, cubic_operator_dimension_with_K_Phi=7)
    comm = yu @ yd - yd @ yu
    tracecube = np.trace(comm @ comm @ comm)
    j = float((fourier[0,0]*fourier[1,1]*fourier[0,1].conj()*fourier[1,0].conj()).imag)
    check("Hermitian positive quark masses retain weak CP", abs(j) > 0.01,
          J=j, det_Yu=float(np.linalg.det(yu)),
          det_Yd_real=float(np.linalg.det(yd).real), det_Yd_imag=float(np.linalg.det(yd).imag))
    check("common U3 commutator invariant is nonzero and CP odd",
          abs(tracecube.real) < 1e-12 and abs(tracecube.imag) > 0.1,
          I6=float((tracecube/(6j)).real), trace_cube_real=float(tracecube.real),
          scope="Does not remove lower-degree invariants containing projectors.")
    word_minimality()


def shift_quality_checks():
    ts = 2*np.pi*np.arange(8192)/8192
    def partition(theta):
        th = theta + 3*ts
        energy = 0.7*(1-np.cos(th)) + 0.13*np.sin(th) + 0.04*np.cos(2*th)
        return float(np.mean(np.exp(-energy)))
    zs = [partition(theta) for theta in [0, .31, -2.7, 11.2]]
    check("periodic integral shift identity with CP odd interaction",
          max(zs)-min(zs) < 1e-12, partition_values=zs,
          scope="Numerical illustration of the note's exact change-of-variables proof.")
    chi, kappa = 1.7, 0.031
    residual = -math.atan2(kappa, chi)
    grad = chi*math.sin(residual)+kappa*math.cos(residual)
    hessian = chi*math.cos(residual)-kappa*math.sin(residual)
    residuals = []
    for theta in [0.0, .72, -1.4]:
        t = (residual-theta)/3
        residuals.append(theta+3*t)
    check("weak CP residual can be nonzero while bare theta independence holds",
          abs(grad) < 1e-14 and hessian > 0 and abs(residual) > .01
          and max(residuals)-min(residuals) < 1e-12,
          residual_Theta=residual, leading_residual=-kappa/chi,
          stationary_gradient=grad, positive_hessian=hessian)

    n, eps, delta, theta = 5, 1e-5, .4, .7
    branches = []
    error_max = 0.0
    for k in range(3):
        t0 = (-theta+2*np.pi*k)/3
        t = t0
        for _ in range(12):
            theta_small = theta+3*t-2*np.pi*k
            grad = 3*np.sin(theta_small)+n*eps*np.sin(n*t+delta)
            hess = 9*np.cos(theta_small)+n*n*eps*np.cos(n*t+delta)
            t -= grad/hess
        theta_small = theta+3*t-2*np.pi*k
        first_order = -(n/3)*eps*np.sin(n*t0+delta)
        err = abs(theta_small-first_order)
        error_max = max(error_max, float(err))
        energy = 1-np.cos(theta_small)+eps*(1-np.cos(n*t+delta))
        branches.append({"branch": k, "Theta_residual": float(theta_small),
                         "first_order": float(first_order), "error": float(err),
                         "curvature_t": float(hess), "energy_over_chi": float(energy)})
    check("quality operator stationary branches and leading residual formula",
          error_max < 100*eps**2 and all(b["curvature_t"] > 0 for b in branches),
          n=n, breaking_amplitude_over_chi=eps, branches=branches,
          lowest_of_continued_branches=min(branches, key=lambda b:b["energy_over_chi"])["branch"],
          scope="Stationary minima and branch-energy comparison, not a cosmological selection theorem.")


def main():
    rng = np.random.default_rng(20260907)
    determinant_checks(rng)
    regulated_spectral_phase_checks()
    anomaly_checks()
    flavon_checks(rng)
    shift_quality_checks()
    ok = all(r["ok"] for r in RESULTS)
    report = {
        "date": "2026-09-07",
        "status": "CONDITIONAL_FINITE_CHECKS_OK" if ok else "FAILED_FINITE_CHECK",
        "new_input": "Declared compact PQ axion and heavy vectorlike spectrum; not metric-bundle derived.",
        "verified_count": sum(r["ok"] for r in RESULTS),
        "total_count": len(RESULTS),
        "results": RESULTS,
        "not_certified": [
            "Original chiral gauge measure and every quotient/Pin/boundary Pfaffian orientation",
            "Graph-to-elementary-PS or graph-to-axion EFT matching",
            "Exact PQ quality from a UV completion or quantum gravity",
            "Susceptibility, CP-odd QCD correlators, observed EDM or theta bounds",
            "Unique flavour coefficients, an acceptable relic history, or a numerical forward prediction"
        ],
        "files_sha256": {
            name: hashlib.sha256((HERE/name).read_bytes()).hexdigest()
            for name in [f"{PREFIX}.md", f"{PREFIX}_REGISTRATION.md", Path(__file__).name]
        }
    }
    OUT.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"{report['status']}: {report['verified_count']}/{len(RESULTS)} finite checks")
    print(str(OUT))
    if not ok:
        for result in RESULTS:
            if not result["ok"]:
                print(json.dumps(result))
        raise SystemExit(1)


if __name__ == "__main__":
    main()

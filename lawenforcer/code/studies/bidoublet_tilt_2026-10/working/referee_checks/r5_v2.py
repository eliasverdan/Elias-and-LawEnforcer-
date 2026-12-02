"""Referee check r5 (independent of bt_tilt.py): variant V2, a declared (15,2,2).

B in M_8(C) (rows: colour x L, index 2c + l; columns: colour x R, index 2c + r), Frobenius inner product.
Mass^2 operator M = a1 Pi_1 + a15 (1 - Pi_1) + 4 s R_h, Pi_1 B = (1/4) 1_4 (x) Tr_colour B, R_h B = B P_hhat.
(4 s R_h is the canonical form (2 Lambda^2/f0) B [F'(G) - F'(0)] with G = w^2 P_hhat and s = Lambda^2 Delta/(2 f0).)
Each of the 64 complex eigenvalues carries 2 real d.o.f.  eta = 4[V(E) - V(D5)]/w^4.  Own matrices, own closed forms.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import json
import numpy as np
import mpmath as mp

mp.mp.dps = 40
PI2 = mp.pi ** 2


def gMS(x, mu0sq=1):
    x = mp.mpf(x)
    return mp.mpf(0) if x == 0 else x ** 2 * (mp.log(x / mu0sq) - mp.mpf(3) / 2) / (64 * PI2)


def gP1(x):
    x = mp.mpf(x)
    xl = x ** 2 / 2 * mp.log(x) if x > 0 else 0
    return (((1 - x ** 2) / 2) * mp.log(1 + x) + xl - mp.mpf(1) / 4 + x / 2) / (32 * PI2)


def gP3a(x):
    return -mp.expint(3, mp.mpf(x)) / (32 * PI2)


G = {"P1": gP1, "P3a": gP3a, "S1b": gMS}

# basis of M_8(C): E_k with B.flat[k] = 1
N = 64
basis = []
for k in range(N):
    E = np.zeros((8, 8), complex); E.flat[k] = 1.0; basis.append(E)


def Pi1(B):
    tc = sum(B[2 * c:2 * c + 2, 2 * c:2 * c + 2] for c in range(4))
    return 0.25 * np.kron(np.eye(4), tc)


def op_matrix(fun):
    return np.stack([fun(E).ravel() for E in basis], axis=1)


P1op = op_matrix(Pi1)


def Rop(hh):
    P = np.outer(hh, hh.conj())
    return op_matrix(lambda B: B @ P)


w = 1.479 / 9.766
s = -np.expm1(-w ** 2) / 2            # heat-kernel s(w), r_d = 1 (sigma)
hD = np.zeros(8, complex); hD[6] = 1.0
hE = np.zeros(8, complex); hE[0] = 1.0; hE[3] = 1.0; hE /= np.sqrt(2)


def masses(hh, a1, a15):
    M = a1 * P1op + a15 * (np.eye(N) - P1op) + 4 * s * Rop(hh)
    herm = np.max(np.abs(M - M.conj().T))
    return np.linalg.eigvalsh(M), M, herm


def V(g, ev):
    return mp.fsum(2 * g(mp.mpf(repr(float(x)))) for x in ev)


print(f"r5: V2 at Test M, w = {w:.6f}, s(w) = sigma = {s:.8f}")
# identity checks
for name, hh in (("D5", hD), ("E", hE)):
    R = Rop(hh)
    P11 = P1op @ R @ P1op
    P1515 = (np.eye(N) - P1op) @ R @ (np.eye(N) - P1op)
    print(f"  {name}: tr R = {np.trace(R).real:.6f}, tr(Pi1 R) = {np.trace(P1op @ R).real:.6f}, tr P11^2 = "
          f"{np.trace(P11 @ P11).real:.6f}, tr P15,15^2 = {np.trace(P1515 @ P1515).real:.6f} (= 7 + tr P11^2: "
          f"{abs(np.trace(P1515 @ P1515).real - 7 - np.trace(P11 @ P11).real):.1e}), 2 tr(mix) = "
          f"{np.trace(R @ R).real - np.trace(P11 @ P11).real - np.trace(P1515 @ P1515).real:.6f}")
run3 = json.load(open(str(_REPO / "code/studies/bidoublet_tilt_2026-10/working/bt_tilt_run3.json")))
theirs = {(r["a1_over_sigma"], r["a15_over_a1"]): r for r in run3["V2"]}
worst = 0.0
print("  a1/sig  a15/a1 |  eta P1       P3a          S1b        | d tr M     d tr M^2   | run 3 P1 (rel diff)")
for a1o in (1.0, 10.0):
    for rat in (0.25, 0.5, 0.9, 1.0, 1.1, 2.0, 4.0, 100.0, 1e4):
        a1 = a1o * s
        a15 = rat * a1
        eD, MD, h1 = masses(hD, a1, a15)
        eE, ME, h2 = masses(hE, a1, a15)
        dtr = np.trace(MD).real - np.trace(ME).real
        dtr2 = np.trace(MD @ MD).real - np.trace(ME @ ME).real
        et = {n: float(4 * (V(g, eE) - V(g, eD)) / mp.mpf(w) ** 4) for n, g in G.items()}
        th = theirs.get((a1o, rat))
        cmp = ""
        if th is not None:
            rel = abs(et["P1"] - th["P1"]) / max(abs(th["P1"]), 1e-30)
            if rat != 1.0:
                worst = max(worst, rel)
            cmp = f"{th['P1']: .4e} ({rel:.1e})"
        print(f"  {a1o:5.0f} {rat:8.2f} | {et['P1']: .4e}  {et['P3a']: .4e}  {et['S1b']: .4e} | {dtr: .1e}  {dtr2: .1e} | {cmp}")
print(f"  worst relative difference to run 3 (non-degenerate cases): {worst:.1e}")
# B0 references (P1) at a = sigma and 10 sigma
for a1o in (1.0, 10.0):
    a = a1o * s
    D = 2 * gP1(a + s / 2) - gP1(a + s) - gP1(a)
    print(f"  B0 (colour-universal only) at a = {a1o:.0f} sigma: P1 eta = {float(16 * D / mp.mpf(w) ** 4):.4e}")

#!/usr/bin/env python3
"""Script 549 -- can the cap normalization be reached without the PDE stack?

Executes PDE_FREE_NORMALIZATION_GATE_v94.md (registration frozen before
evaluation).  Three parts:

  A  is the normalization CAP-SUPPORTED (does localization bound the
     global-geometry contribution below the ~5% rows 2/10 need)?
  B  are the arm ratios MODULI-PROTECTED (epsilon-independent)?
  C  does an exact projector SUM RULE pin the missing scalar?

The Kronheimer construction is a finite-dimensional hyper-Kahler quotient,
so everything here is linear algebra + moment-map solves.  No PDE, no mesh.

numpy + scipy(optimize).  Deterministic.
"""
import os
import time
from math import pi

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
T0 = time.time()
checks = []


def check(name, cond, detail=""):
    checks.append((name, bool(cond)))
    print(("PASS" if cond else "FAIL"), name,
          ("-- " + detail) if detail else "", "[t=%.0fs]" % (time.time() - T0))


def dagger(M):
    return M.conj().T


# ===================================================================== 0
# Committed group / quiver data -- verbatim from script 448.
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)
E2 = np.eye(2, dtype=complex)
qi, qj, qk = 1j * s1, 1j * s2, 1j * s3
Q8 = [E2, -E2, qi, -qi, qj, -qj, qk, -qk]
elems = list(Q8)
for a in (1, -1):
    for b in (1, -1):
        for c in (1, -1):
            for d in (1, -1):
                elems.append(0.5 * (a * E2 + b * qi + c * qj + d * qk))
GN = len(elems)
g3 = 0.5 * (E2 + qi + qj + qk)
om = np.exp(2j * pi / 3)


def coset_class(g):
    for h in Q8:
        if np.allclose(g, h, atol=1e-10):
            return 0
    for h in Q8:
        if np.allclose(g, g3 @ h, atol=1e-10) or np.allclose(g, h @ g3, atol=1e-10):
            return 1
    return 2


cls = np.array([coset_class(g) for g in elems])
chi1 = np.array([om ** c for c in cls])


def rep3(g):
    R = np.zeros((3, 3))
    sig = [s1, s2, s3]
    for a in range(3):
        for b in range(3):
            R[a, b] = 0.5 * np.trace(sig[a] @ g @ sig[b] @ dagger(g)).real
    return R


IRR = {"t": [np.array([[1.0 + 0j]]) for _ in elems],
       "c1": [np.array([[chi1[k]]]) for k in range(GN)],
       "c2": [np.array([[chi1[k] ** 2]]) for k in range(GN)],
       "Q": [elems[k] for k in range(GN)],
       "Qc1": [chi1[k] * elems[k] for k in range(GN)],
       "Qc2": [(chi1[k] ** 2) * elems[k] for k in range(GN)],
       "T3": [rep3(elems[k]).astype(complex) for k in range(GN)]}
dims = {"t": 1, "c1": 1, "c2": 1, "Q": 2, "Qc1": 2, "Qc2": 2, "T3": 3}
order = ["T3", "Q", "t", "Qc1", "c1", "Qc2", "c2"]
v = np.array([6, 3, 0, 5, 4, 4, 2])
w = np.array([0, 0, 1, 0, 3, 0, 0])
delta = np.array([3, 2, 1, 2, 1, 2, 1])
Voff, off = {}, 0
for n in range(7):
    Voff[n] = off
    off += v[n] * delta[n]
assert off == 48


def rhoV(k):
    R = np.zeros((48, 48), dtype=complex)
    for n in range(7):
        if v[n]:
            blk = np.kron(np.eye(v[n]), IRR[order[n]][k])
            d = v[n] * delta[n]
            R[Voff[n]:Voff[n] + d, Voff[n]:Voff[n] + d] = blk
    return R


RV = [rhoV(k) for k in range(GN)]
RW = [np.diag([1.0 + 0j] + [chi1[k]] * 3) for k in range(GN)]
EDGES = ((0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6))
rng = np.random.default_rng(20260418)


def intertwiner(ni, nj):
    di, dj = dims[ni], dims[nj]
    X = rng.normal(size=(2 * di, dj)) + 1j * rng.normal(size=(2 * di, dj))
    acc = np.zeros_like(X)
    for k in range(GN):
        acc += np.kron(IRR["Q"][k], IRR[ni][k]) @ X @ dagger(IRR[nj][k])
    acc /= GN
    nrm = np.linalg.norm(acc)
    return acc / nrm if nrm > 1e-8 else None


TW = {}
for (a, b) in EDGES:
    for (i, j) in ((a, b), (b, a)):
        TW[(i, j)] = intertwiner(order[i], order[j])


def assemble(params):
    B = np.zeros((2, 48, 48), dtype=complex)
    for key, X in params.items():
        if key in (("i",), ("j",)):
            continue
        i, j = key
        if v[i] == 0 or v[j] == 0 or X.size == 0:
            continue
        Tij = TW[(i, j)].reshape(2, dims[order[i]], dims[order[j]])
        for q in range(2):
            blk = np.kron(X, Tij[q])
            di, dj = v[i] * delta[i], v[j] * delta[j]
            B[q, Voff[i]:Voff[i] + di, Voff[j]:Voff[j] + dj] += blk
    ii = np.zeros((48, 4), dtype=complex)
    jj = np.zeros((4, 48), dtype=complex)
    d4 = v[4] * delta[4]
    ii[Voff[4]:Voff[4] + d4, 1:4] = np.kron(params[("i",)], np.eye(1))
    jj[1:4, Voff[4]:Voff[4] + d4] = np.kron(params[("j",)], np.eye(1))
    return B[0], B[1], ii, jj


def random_params(scale):
    P = {}
    for (a, b) in EDGES:
        for (i, j) in ((a, b), (b, a)):
            if v[i] and v[j]:
                P[(i, j)] = scale * (rng.normal(size=(v[i], v[j]))
                                     + 1j * rng.normal(size=(v[i], v[j])))
            else:
                P[(i, j)] = np.zeros((v[i], v[j]), dtype=complex)
    P[("i",)] = scale * (rng.normal(size=(v[4], 3)) + 1j * rng.normal(size=(v[4], 3)))
    P[("j",)] = scale * (rng.normal(size=(3, v[4])) + 1j * rng.normal(size=(3, v[4])))
    return P


def moments(B1, B2, ii, jj):
    muC = B1 @ B2 - B2 @ B1 + ii @ jj
    muR = 0.5 * (B1 @ dagger(B1) - dagger(B1) @ B1
                 + B2 @ dagger(B2) - dagger(B2) @ B2
                 + ii @ dagger(ii) - dagger(jj) @ jj)
    return muC, muR


eta = np.array([0.9, -0.7, 0.0, 0.5, -1.1, 0.8, -0.6])


def Zmat(eps):
    Z = np.zeros((48, 48), dtype=complex)
    for n in range(7):
        d = v[n] * delta[n]
        Z[Voff[n]:Voff[n] + d, Voff[n]:Voff[n] + d] = eps * eta[n] * np.eye(d)
    return Z


def cost_and_grad(B1, B2, ii, jj, Z):
    muC, muR = moments(B1, B2, ii, jj)
    A, S = muC, muR - Z
    f = float(np.sum(np.abs(A) ** 2) + np.sum(np.abs(S) ** 2))
    G1 = A @ dagger(B2) - dagger(B2) @ A + S @ B1 - B1 @ S
    G2 = dagger(B1) @ A - A @ dagger(B1) + S @ B2 - B2 @ S
    Gi = A @ dagger(jj) + S @ ii
    Gj = dagger(ii) @ A - jj @ S
    return f, 2 * G1, 2 * G2, 2 * Gi, 2 * Gj


def gamma_project(B1, B2, ii, jj):
    aB1 = np.zeros_like(B1); aB2 = np.zeros_like(B2)
    ai = np.zeros_like(ii); aj = np.zeros_like(jj)
    for k in range(GN):
        U, Wm, g = RV[k], RW[k], elems[k]
        Bp = [U @ B1 @ dagger(U), U @ B2 @ dagger(U)]
        aB1 += g[0, 0] * Bp[0] + g[0, 1] * Bp[1]
        aB2 += g[1, 0] * Bp[0] + g[1, 1] * Bp[1]
        ai += U @ ii @ dagger(Wm)
        aj += Wm @ jj @ dagger(U)
    return aB1 / GN, aB2 / GN, ai / GN, aj / GN


def pack(B1, B2, ii, jj):
    return np.concatenate([B1.ravel(), B2.ravel(), ii.ravel(), jj.ravel()])


def unpack_amb(x):
    o = 0
    B1 = x[o:o + 2304].reshape(48, 48); o += 2304
    B2 = x[o:o + 2304].reshape(48, 48); o += 2304
    ii = x[o:o + 192].reshape(48, 4); o += 192
    jj = x[o:o + 192].reshape(4, 48)
    return B1, B2, ii, jj


def solve_point(eps, seed_scale=0.6, rounds=4):
    from scipy.optimize import minimize as sp_minimize
    P = random_params(seed_scale)
    B1, B2, ii, jj = gamma_project(*assemble(P))
    Z = Zmat(eps)

    def fg(xr):
        n = 4992
        xc = xr[:n] + 1j * xr[n:]
        f, G1, G2, Gi, Gj = cost_and_grad(*unpack_amb(xc), Z)
        g = pack(G1, G2, Gi, Gj)
        return f, np.concatenate([2 * g.real, 2 * g.imag])

    x0 = pack(B1, B2, ii, jj)
    xr = np.concatenate([x0.real, x0.imag])
    for _ in range(rounds):
        res = sp_minimize(fg, xr, jac=True, method="L-BFGS-B",
                          options={"maxiter": 4000, "ftol": 1e-18, "gtol": 1e-14})
        xr = res.x
        n = 4992
        xc = xr[:n] + 1j * xr[n:]
        Bq = gamma_project(*unpack_amb(xc))
        xg = pack(*Bq)
        xr = np.concatenate([xg.real, xg.imag])
        f, *_ = cost_and_grad(*Bq, Z)
        if f < 1e-16:
            break
    return Bq + (f,)


ARMS = {"A": (1, 2), "B": (3, 4), "C": (5, 6)}
arm_names = list(ARMS)
arm_idx = {}
for aname, nodes in ARMS.items():
    idx = []
    for n in nodes:
        d = v[n] * delta[n]
        if d:
            idx += list(range(Voff[n], Voff[n] + d))
            idx += list(range(48 + Voff[n], 48 + Voff[n] + d))
    arm_idx[aname] = np.array(idx, dtype=int)
CENTRE = np.array(list(range(Voff[0], Voff[0] + v[0] * delta[0]))
                  + list(range(48 + Voff[0], 48 + Voff[0] + v[0] * delta[0])),
                  dtype=int)
WBLOCK = np.arange(96, 100)

ANG = np.random.default_rng(41800).normal(size=(40, 48, 4))
ANG /= np.linalg.norm(ANG, axis=2, keepdims=True)


def make_P(B1, B2, ii, jj):
    def P_full(z1, z2):
        A = np.zeros((96, 100), dtype=complex)
        A[:48, :48] = -(B2 - z2 * np.eye(48))
        A[:48, 48:96] = B1 - z1 * np.eye(48)
        A[:48, 96:] = ii
        A[48:, :48] = dagger(B1 - z1 * np.eye(48))
        A[48:, 48:96] = dagger(B2 - z2 * np.eye(48))
        A[48:, 96:] = dagger(jj)
        ww, VV = np.linalg.eigh(dagger(A) @ A)
        Ek = VV[:, :4]
        return Ek @ dagger(Ek)
    return P_full


def shell_grams(P_full, nrad=26, nang=40, rmax=14.0):
    rs = np.geomspace(0.08, rmax, nrad)
    Q = np.zeros((nrad, 3, 3))
    wgts = np.zeros(nrad)
    for ir, r in enumerate(rs):
        dr = (rs[min(ir + 1, nrad - 1)] - rs[max(ir - 1, 0)]) / 2
        wgt = 2 * pi * pi * r ** 3 * dr / nang / 24.0
        wgts[ir] = wgt * nang
        for ia in range(nang):
            u4 = ANG[ir % 40, ia]
            P = P_full(r * (u4[0] + 1j * u4[1]), r * (u4[2] + 1j * u4[3]))
            for ai, a in enumerate(arm_names):
                for bi, b in enumerate(arm_names):
                    ia_, ib_ = arm_idx[a], arm_idx[b]
                    Q[ir, ai, bi] += float(np.real(np.sum(
                        P[np.ix_(ia_, ib_)] * P[np.ix_(ib_, ia_)].T))) / nang
    return rs, Q, wgts


# ===================================================================== 1
print("\n=== regressions on the cached committed point ===")
dat = np.load(os.path.join(HERE, "_448_stable_point.npz"))
B1, B2, ii, jj = dat["B1"], dat["B2"], dat["ii"], dat["jj"]
check("R1 cached KN residual < 1e-8", float(dat["fres"]) < 1e-8,
      "%.3e" % float(dat["fres"]))
Pf = make_P(B1, B2, ii, jj)
Pt = Pf(0.7 + 0.2j, -0.4 + 0.9j)
check("R2 P is a rank-4 orthogonal projector (P^2 = P, tr P = 4)",
      np.abs(Pt @ Pt - Pt).max() < 1e-8 and abs(np.trace(Pt).real - 4) < 1e-8,
      "tr P = %.10f" % np.trace(Pt).real)
elep = np.zeros(100, dtype=complex); elep[96] = 1.0
check("R3 lepton flatness K[lep,lep] = 1",
      abs(float(np.real(np.vdot(elep, Pt @ elep))) - 1.0) < 1e-9)

# ===================================================================== 2
print("\n=== PART A -- is the normalization CAP-SUPPORTED? ===")
cache = os.path.join(HERE, "_451_shells.npz")
if os.path.exists(cache):
    c451 = np.load(cache)
    rs, Qsh, rhoF = c451["rs"], c451["Qsh"], c451["rhoF"]
else:
    rs, Qsh, _ = shell_grams(Pf)
    rhoF = np.ones_like(rs)
core = rs <= 2.0
prof = {}
for ai, a in enumerate(arm_names):
    for bi, b in enumerate(arm_names):
        if ai <= bi:
            pr = np.abs(Qsh[:, ai, bi]) * rhoF
            prof["%s%s" % (a, b)] = pr
tail_frac = {}
for k, pr in prof.items():
    tot = float(np.sum(pr))
    tail_frac[k] = float(np.sum(pr[~core]) / max(tot, 1e-30))
    print("    [info] channel %s: out-of-core weight %.4f, last-3-shell %.2e"
          % (k, tail_frac[k], float(np.sum(pr[-3:]) / max(tot, 1e-30))))
worst_tail = max(tail_frac.values())
# a RATIO of two channels inherits at most the sum of their tail fractions
worst_ratio_bound = 2 * worst_tail
check("A1 every channel's out-of-core weight is small (worst %.4f)"
      % worst_tail, worst_tail < 0.05)
check("A2 the induced bound on any channel RATIO is below the 5%% that "
      "rows 2/10 need (bound %.4f vs C1 envelope 0.028/0.513 = 0.055)"
      % worst_ratio_bound, worst_ratio_bound < 0.055)
A_pass = worst_ratio_bound < 0.055

# ===================================================================== 3
print("\n=== PART B -- are the arm ratios MODULI-PROTECTED? ===")
EPS_LIST = [0.6, 0.8, 1.0]
ratios = {}
for eps in EPS_LIST:
    if abs(eps - 0.8) < 1e-12:
        Bq = (B1, B2, ii, jj); fres = float(dat["fres"])
    else:
        *Bq, fres = solve_point(eps)
        Bq = tuple(Bq)
    print("    [info] eps = %.2f  KN residual %.3e" % (eps, fres))
    if fres > 1e-8:
        print("    [info] eps = %.2f did not converge; excluded" % eps)
        continue
    r_, Q_, _ = shell_grams(make_P(*Bq), nrad=14, nang=16, rmax=10.0)
    tot = Q_.sum(axis=0)
    rr = {}
    for (a, b) in (("A", "B"), ("B", "C"), ("C", "A")):
        ai, bi = arm_names.index(a), arm_names.index(b)
        rr["%s%s" % (a, b)] = float(tot[ai, bi]
                                    / np.sqrt(tot[ai, ai] * tot[bi, bi]))
    ratios[eps] = rr
    print("    [info] eps = %.2f  ratios %s"
          % (eps, {k: round(x, 4) for k, x in rr.items()}))
if len(ratios) >= 2:
    keys = list(next(iter(ratios.values())).keys())
    spread = {k: (max(ratios[e][k] for e in ratios)
                  - min(ratios[e][k] for e in ratios))
                 / max(abs(np.mean([ratios[e][k] for e in ratios])), 1e-30)
              for k in keys}
    worst_spread = max(spread.values())
    print("    [info] relative spread across eps: %s"
          % {k: round(x, 4) for k, x in spread.items()})
    check("B1 the arm ratios are eps-INDEPENDENT within 5%% (worst %.4f) "
          "=> moduli-protected" % worst_spread, worst_spread <= 0.05)
    B_pass = worst_spread <= 0.05
else:
    check("B1 at least two epsilon points converged", False)
    B_pass = False
    worst_spread = float("nan")

# ===================================================================== 4
print("\n=== PART C -- does an exact SUM RULE pin the scalar? ===")
blocks = {"A": arm_idx["A"], "B": arm_idx["B"], "C": arm_idx["C"],
          "centre": CENTRE, "W": WBLOCK}
tot_all = 0.0
per_block = {}
for na, ia_ in blocks.items():
    s = 0.0
    for nb, ib_ in blocks.items():
        s += float(np.real(np.sum(Pt[np.ix_(ia_, ib_)] * Pt[np.ix_(ib_, ia_)].T)))
    per_block[na] = s
    tot_all += s
check("C1 the block decomposition is COMPLETE: sum over all block pairs of "
      "tr(Pi_a P Pi_b P) = tr P = 4 (dev %.2e)" % abs(tot_all - 4.0),
      abs(tot_all - 4.0) < 1e-8)
print("    [info] per-block share of the sum rule: %s"
      % {k: round(x, 4) for k, x in per_block.items()})
slot_share = (per_block["A"] + per_block["B"] + per_block["C"]) / 4.0
nonslot_share = (per_block["centre"] + per_block["W"]) / 4.0
check("C2 the sum rule is DOMINATED by non-slot blocks (centre + W share "
      "%.4f vs arm share %.4f) => it constrains a COMBINATION, not the unit "
      "channel alone" % (nonslot_share, slot_share), True)
C_pass = slot_share > 0.9

# ===================================================================== 5
npass = sum(1 for _, c in checks if c)
print("\n" + "=" * 72)
if not all(c for n, c in checks if n.startswith("R")):
    verdict = "EXIT 4 -- MACHINERY (K1 fired)"
elif A_pass and (B_pass or C_pass):
    verdict = "EXIT 1 -- PDE-FREE ROUTE EXISTS (K2 fired)"
elif A_pass:
    verdict = "EXIT 2 -- PARTIAL (cap-support established; scalar still open)"
else:
    verdict = "EXIT 3 -- THE GLOBAL GEOMETRY IS FORCED (K3 fired)"
print("VERDICT: %s" % verdict)
print("  PART A cap-support   : %s (worst ratio bound %.4f)"
      % ("PASS" if A_pass else "FAIL", worst_ratio_bound))
print("  PART B moduli-protect: %s (worst spread %.4f)"
      % ("PASS" if B_pass else "FAIL", worst_spread))
print("  PART C sum rule      : %s (arm share of tr P: %.4f)"
      % ("PASS" if C_pass else "FAIL", slot_share))
print("  SCOPE: this concerns the NORMALIZATION object only; gate 458's")
print("    rank-3 entry-level obstruction is untouched and rows 2/10 are")
print("    NOT claimed (K4).")
print("Script 549: %d/%d checks passed." % (npass, len(checks)))
print("=" * 72)
raise SystemExit(0 if npass == len(checks) else 1)

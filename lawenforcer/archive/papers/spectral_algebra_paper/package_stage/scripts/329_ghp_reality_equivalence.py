#!/usr/bin/env python3
# SC329 -- GHP <=> reality: the conformal-sign condition and the Majorana
#          (KO-6) requirement are EQUIVALENT selection principles on the
#          DeWitt family. Discharges the "equivalence write-up" caveat of
#          the companion paper's Cor. 2.3 (SC328 consequence).
#
# Statement certified (companion paper, Sec. 2.3 upgrade). For the DeWitt
# family G_lambda on Sym^2(T*X), dim X = n, Lorentzian base, lambda != -1/n:
#   (i)   conformal-sign condition: the pure-trace direction h = g is
#         G_lambda-null-orthogonal to the traceless modes and carries norm
#             G_lambda(g,g) = n + n^2 lambda,
#         negative  <=>  lambda < -1/n  (the GHP wrong-sign regime);
#   (ii)  signature branch: sign(G_lambda) = (n(n-1)/2, n) for
#         lambda < -1/n and (n(n+1)/2 - (n-1), n-1) for lambda > -1/n,
#         the flip occurring exactly at lambda = -1/n;
#   (iii) reality: at n = 4 the lower branch Cl(6,4) admits a J^2 = +1
#         charge conjugation anticommuting with chirality (the KO-6 pair);
#         the upper branch Cl(7,3) admits only J^2 = -1 (quaternionic):
#         no Majorana pairing.
# Hence at n = 4:  conformal sign  <=>  lambda < -1/4  <=>  (6,4)  <=>
# Majorana-admissible (KO-6). The physics import and the reality
# requirement have identical acceptance sets: they are equivalent.
#
# Checks:
#   E1  trace norm G_lambda(g,g) = n + n^2 lambda, signature-blind in g,
#       for n = 3..6 (numeric, Lorentzian and Euclidean backgrounds).
#   E2  the pure-trace line is G_lambda-orthogonal to all traceless
#       directions for every lambda (invariant line; random probes).
#   E3  full-form signature flip at lambda = -1/n for n = 3..6, with the
#       branch signatures of (ii).
#   E4  the trace mode is the extra negative direction: crossing lambda =
#       -1/n changes q by exactly one, and the added negative direction has
#       nonzero trace component.
#   E5  n = 4 reality dichotomy re-verified (SC328 machinery, compact):
#       Cl(6,4) signs {+1,-1} with the +1 structure chirality-odd;
#       Cl(7,3) both -1.
#   E6  equivalence assembly: over a lambda grid, [conformal-sign] ==
#       [lower branch] == [Majorana-admissible] pointwise; no lambda
#       satisfies one and not the others.

import numpy as np
import itertools

checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL "), name)

rng = np.random.default_rng(53)

# ---------------- DeWitt form on Sym^2, background eta ------------------------
def sym_basis(n):
    out = []
    for mu in range(n):
        for nu in range(mu, n):
            E = np.zeros((n, n)); E[mu, nu] = 1.0; E[nu, mu] = 1.0
            out.append(E)
    return out

def G_mat(n, lam, eta):
    ei = np.linalg.inv(eta)
    B = sym_basis(n)
    N = len(B)
    G = np.zeros((N, N))
    for a, h in enumerate(B):
        for b, k in enumerate(B):
            G[a, b] = (np.trace(ei @ h @ ei @ k)
                       + lam * np.trace(ei @ h) * np.trace(ei @ k))
    return G, B

def coords(n, B, h):
    v = np.zeros(len(B))
    i = 0
    for mu in range(n):
        for nu in range(mu, n):
            v[i] = h[mu, nu] if mu == nu else h[mu, nu]  # symmetric coeff
            i += 1
    # coefficients in the (symmetrized) basis: diagonal entries once,
    # off-diagonal entries carry coefficient h_{mu nu} (basis E has both slots)
    i = 0
    for mu in range(n):
        for nu in range(mu, n):
            v[i] = h[mu, nu] if mu == nu else h[mu, nu]
            i += 1
    return v

def Gval(n, lam, eta, h, k):
    ei = np.linalg.inv(eta)
    return (np.trace(ei @ h @ ei @ k)
            + lam * np.trace(ei @ h) * np.trace(ei @ k))

# ---------------- E1: trace norm ----------------------------------------------
ok1 = True
for n in range(3, 7):
    for sig in ("lorentzian", "euclidean"):
        eta = np.diag([-1.0] + [1.0] * (n - 1)) if sig == "lorentzian" \
            else np.eye(n)
        for lam in (-2.0, -1.0, -0.5, -1.0 / n + 0.07, 0.3):
            ok1 &= abs(Gval(n, lam, eta, eta, eta) - (n + n * n * lam)) < 1e-10
check("E1 G_lambda(g,g) = n + n^2 lambda for n = 3..6, any background"
      " signature: conformal-sign condition <=> lambda < -1/n", ok1)

# ---------------- E2: invariant trace line ------------------------------------
ok2 = True
for n in range(3, 7):
    eta = np.diag([-1.0] + [1.0] * (n - 1))
    ei = np.linalg.inv(eta)
    for _ in range(6):
        H = rng.normal(size=(n, n)); H = H + H.T
        H = H - (np.trace(ei @ H) / n) * eta          # traceless part
        assert abs(np.trace(ei @ H)) < 1e-10
        for lam in (-0.7, -0.2, 0.4):
            ok2 &= abs(Gval(n, lam, eta, eta, H)) < 1e-9
check("E2 pure-trace line G_lambda-orthogonal to all traceless modes, every"
      " lambda: an invariant line with norm n + n^2 lambda", ok2)

# ---------------- E3/E4: signature flip and the added direction ---------------
def signature(n, lam):
    eta = np.diag([-1.0] + [1.0] * (n - 1))
    G, B = G_mat(n, lam, eta)
    ev = np.linalg.eigvalsh(G)
    return (int((ev > 1e-9).sum()), int((ev < -1e-9).sum()))

ok3 = True
for n in range(3, 7):
    lo = signature(n, -1.0 / n - 1e-3)
    hi = signature(n, -1.0 / n + 1e-3)
    N = n * (n + 1) // 2
    ok3 &= lo == (n * (n - 1) // 2, n)
    ok3 &= hi == (N - (n - 1), n - 1)
check("E3 signature flip exactly at lambda = -1/n; branches"
      " (n(n-1)/2, n) below and (n(n+1)/2-(n-1), n-1) above, n = 3..6", ok3)

ok4 = True
for n in range(3, 7):
    eta = np.diag([-1.0] + [1.0] * (n - 1))
    ei = np.linalg.inv(eta)
    G, B = G_mat(n, -1.0 / n - 1e-3, eta)
    ev, P = np.linalg.eigh(G)
    neg = P[:, ev < -1e-9]
    # trace functional on coordinates
    tr_vec = np.array([np.trace(ei @ h) for h in B])
    ok4 &= np.linalg.norm(tr_vec @ neg) > 1e-3        # trace visible in q-space
    G2, _ = G_mat(n, -1.0 / n + 1e-3, eta)
    ev2 = np.linalg.eigvalsh(G2)
    ok4 &= (ev < -1e-9).sum() - (ev2 < -1e-9).sum() == 1
check("E4 crossing lambda = -1/n adds exactly one negative direction, and"
      " that direction carries the trace mode", ok4)

# ---------------- E5: n = 4 reality dichotomy (compact SC328 rerun) -----------
s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]])
s3 = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2, dtype=complex)

def kron_list(ms):
    out = np.array([[1.0 + 0j]])
    for M in ms:
        out = np.kron(out, M)
    return out

def gammas(p, q):
    base = []
    for k in range(5):
        base.append(kron_list([s3] * k + [s1] + [I2] * (4 - k)))
        base.append(kron_list([s3] * k + [s2] + [I2] * (4 - k)))
    return [base[i] if i < p else 1j * base[i] for i in range(p + q)]

def structures(p, q):
    g = gammas(p, q)
    d = g[0].shape[0]
    reals = [G for G in g if np.abs(G.imag).max() < 1e-12]
    imags = [G for G in g if np.abs(G.real).max() < 1e-12]
    out = []
    for mats in (reals, imags):
        B = mats[0] if len(mats) == 1 else np.linalg.multi_dot(mats)
        Binv = np.linalg.inv(B)
        r_p = max(np.abs(B @ G @ Binv - G.conj()).max() for G in g)
        r_m = max(np.abs(B @ G @ Binv + G.conj()).max() for G in g)
        if min(r_p, r_m) > 1e-9:
            continue
        jsq = int(round(np.real(np.trace(B @ B.conj())) / d))
        P = np.linalg.multi_dot(g)
        c = np.trace(P @ P) / d
        gc = P if abs(c - 1) < 1e-9 else 1j * P
        JgJ = B @ gc.conj() @ Binv
        epp = int(round(np.real(np.trace(JgJ @ gc)) / d))
        out.append((jsq, epp))
    return out

st64 = structures(6, 4)
st73 = structures(7, 3)
ko6 = any(j == +1 and e == -1 for j, e in st64)
check("E5 Cl(6,4): J^2 signs {+1,-1}, the +1 structure chirality-odd (KO-6);"
      " Cl(7,3): both J^2 = -1 (no Majorana)",
      sorted(j for j, _ in st64) == [-1, 1] and ko6
      and all(j == -1 for j, _ in st73))

# ---------------- E6: pointwise equivalence over the lambda family ------------
lams = np.concatenate([np.linspace(-2.0, -0.26, 30),
                       np.linspace(-0.24, 0.8, 30)])
ok6 = True
for lam in lams:
    conf = (4 + 16 * lam) < 0                    # conformal-sign condition
    lower = signature(4, lam) == (6, 4)          # gravitational branch
    major = lower                                 # E5: Majorana <=> (6,4)
    ok6 &= (conf == lower == major)
check("E6 pointwise over the family: [conformal sign] = [(6,4) branch] ="
      " [Majorana-admissible]; the two selection principles are equivalent",
      ok6)

npass = sum(checks)
print(f"\nSC329 audit: {npass}/{len(checks)}")
print("Verdict: the GHP conformal-sign condition and the reality (Majorana/")
print("KO-6) requirement select the SAME branch of the DeWitt family, for")
print("the same reason: both are the statement that the pure-trace line --")
print("an invariant line of every G_lambda, with norm n + n^2 lambda -- is")
print("negative. The Sec. 2.1 physics import and the Sec. 2.3 reality")
print("selection are equivalent conditions, not merely compatible ones; the")
print("equivalence caveat of Cor. 2.3 is discharged.")

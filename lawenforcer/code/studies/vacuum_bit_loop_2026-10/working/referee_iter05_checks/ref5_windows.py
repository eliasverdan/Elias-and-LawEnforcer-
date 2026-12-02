"""Referee check for ITER_05 sec. 4 (vacuum-bit loop, iteration 5): the windows at gamma = 0, by other methods.

Method (independent of s5b_sources.py):
 (a) Reduction. W = c1|G151|^2 + c3|G13|^2 + c13|G153|^2 + d t^2 depends on H only through G = H H^dagger, and by Takagi
     (H = U Sigma U^T) every positive semi-definite G arises. With G = t rho (rho a density matrix on C^4 (x) C^2),
     V = -2 c2 t + t^2 Q(rho), Q = b q + gamma - W(rho), and the global minimum is at argmin Q (V unbounded iff min Q <= 0).
     Q is LINEAR in the purity triple (q, pA, pB) = (tr rho^2, tr rho_A^2, tr rho_B^2):
       |G151|^2 = (pA - 1/4)/2, |G13|^2 = (pB - 1/2)/4, |G153|^2 = q - 1/8 - |G151|^2 - |G13|^2   (checked below by
       generator moments, not partial traces).
 (b) Theorem [A]. For every density matrix, (q,pA,pB) - (1,1,1) = a r_E + b' r_S + c' r_T with
       a  = (1 + q - pA - pB)/2 = 2 tr[(rho x rho) P_A^- P_B^-] >= 0,
       b' = (1 - q + pA - pB)/2 = 2 tr[(rho x rho) P_A^+ P_B^-] >= 0,
       c' = (1 - q - pA + pB)/2 = 2 tr[(rho x rho) P_A^- P_B^+] >= 0,
     r_E = (0,-1,-1), r_S = (-1,0,-1), r_T = (-1,-1,0), realised by E (a = 1/2), the S-invertible decuplet (b' = 1/2) and
     the rank-two colour T (c' = 1/2). Hence D5 is the strict global fixed-norm minimum iff
       (i) 2c1 + c3 - 3c13 > 0, (ii) c3 + 3c13 > 4b, (iii) c1 + c13 > 2b,
     and V is bounded iff in addition (iv) 3c1 + c3 + 3c13 + 8d < 8(b + gamma).
 (c) Direct global minimisation of Q over density matrices rho = M M^dagger / tr (M general complex 8x8, analytic
     gradient), on a dense (r, s) grid at c just inside and outside the predicted edges; the E side for r, s up to 20;
     random coupling triples; LPs for the consequences of (i)-(iv).
Units b = 2 c4 = 1, gamma = 0 unless stated.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import os
import sys
import time

sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np  # noqa: E402
from scipy.optimize import minimize, linprog  # noqa: E402

rng = np.random.default_rng(5171018)
T0 = time.time()
checks = []


def check(name, cond, detail=""):
    checks.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""), flush=True)


# ------------------------------------------------------------------ (a) pieces by generator moments
def gellmann(n):
    mats = []
    for j in range(n):
        for k in range(j + 1, n):
            m = np.zeros((n, n), complex); m[j, k] = m[k, j] = 1; mats.append(m)
            m = np.zeros((n, n), complex); m[j, k] = -1j; m[k, j] = 1j; mats.append(m)
    for l in range(1, n):
        m = np.zeros((n, n), complex)
        m[:l, :l] = np.eye(l); m[l, l] = -l
        mats.append(m * np.sqrt(2 / (l * (l + 1))))
    return mats                                   # tr(T_a T_b) = 2 delta_ab


L4, L2 = gellmann(4), gellmann(2)
B151 = [np.kron(T, np.eye(2)) for T in L4]
B13 = [np.kron(np.eye(4), s) for s in L2]
B153 = [np.kron(T, s) for T in L4 for s in L2]


def moment_norm(G, basis):
    return float(sum(np.real(np.trace(G @ B)) ** 2 / np.real(np.trace(B @ B)) for B in basis))


def purities(rho):
    r4 = rho.reshape(4, 2, 4, 2)
    rA = np.einsum('iaja->ij', r4)
    rB = np.einsum('iaib->ab', r4)
    return np.trace(rho @ rho).real, np.trace(rA @ rA).real, np.trace(rB @ rB).real, rA, rB


worst = 0.0
for _ in range(50):
    M = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    if _ % 3 == 0:
        M[:, rng.integers(1, 8):] = 0                  # low-rank states too
    rho = M @ M.conj().T
    rho /= np.trace(rho).real
    q, pA, pB, _, _ = purities(rho)
    n151, n13, n153 = moment_norm(rho, B151), moment_norm(rho, B13), moment_norm(rho, B153)
    worst = max(worst, abs(n151 - (pA - 0.25) / 2), abs(n13 - (pB - 0.5) / 4), abs(n153 - (q - 1 / 8 - n151 - n13)))
check("W1 by generator moments: |G151|^2 = (pA - 1/4)/2, |G13|^2 = (pB - 1/2)/4, |G153|^2 = q - 1/8 - the others",
      worst < 1e-12, f"{worst:.1e}")
# Takagi: every PSD G arises as H H^dagger with H symmetric
worstT = 0.0
for _ in range(10):
    M = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    G = M @ M.conj().T
    lam, U = np.linalg.eigh(G)
    H = U @ np.diag(np.sqrt(np.clip(lam, 0, None))) @ U.T
    worstT = max(worstT, np.abs(H - H.T).max(), np.abs(H @ H.conj().T - G).max() / np.abs(G).max())
check("W1b Takagi: H = U diag(sqrt(lambda)) U^T is symmetric with H H^dagger = G for random PSD G", worstT < 1e-12,
      f"{worstT:.1e}")

# ------------------------------------------------------------------ (b) the swap identities
d8 = 8
# basis of C^8 (x) C^8 with index (p, p'), p = 2I + a. F_A swaps I <-> I', F_B swaps a <-> a'.
FA = np.zeros((64, 64)); FB = np.zeros((64, 64))
for I in range(4):
    for a_ in range(2):
        for J in range(4):
            for b_ in range(2):
                src = (2 * I + a_) * 8 + (2 * J + b_)
                FA[(2 * J + a_) * 8 + (2 * I + b_), src] = 1
                FB[(2 * I + b_) * 8 + (2 * J + a_), src] = 1
PAm, PAp = (np.eye(64) - FA) / 2, (np.eye(64) + FA) / 2
PBm, PBp = (np.eye(64) - FB) / 2, (np.eye(64) + FB) / 2
worstS, minS = 0.0, 1.0
for _ in range(200):
    k = rng.integers(1, 9)
    M = rng.normal(size=(8, k)) + 1j * rng.normal(size=(8, k))
    rho = M @ M.conj().T
    rho /= np.trace(rho).real
    q, pA, pB, _, _ = purities(rho)
    RR = np.kron(rho, rho)
    a1 = 2 * np.trace(RR @ PAm @ PBm).real
    b1 = 2 * np.trace(RR @ PAp @ PBm).real
    c1_ = 2 * np.trace(RR @ PAm @ PBp).real
    worstS = max(worstS, abs(a1 - (1 + q - pA - pB) / 2), abs(b1 - (1 - q + pA - pB) / 2), abs(c1_ - (1 - q - pA + pB) / 2))
    minS = min(minS, a1, b1, c1_)
check("W2 swap identities: (1+q-pA-pB)/2 = 2tr[rr P_A^-P_B^-], (1-q+pA-pB)/2 = 2tr[rr P_A^+P_B^-], "
      "(1-q-pA+pB)/2 = 2tr[rr P_A^-P_B^+], all >= 0 (200 random states, ranks 1-8)", worstS < 1e-12 and minS > -1e-12,
      f"{worstS:.1e}; min {minS:.2e}")
# the E-side inequality pA >= q/2 (purification + Cauchy-Schwarz)
vals = []
for _ in range(300):
    k = rng.integers(1, 9)
    M = rng.normal(size=(8, k)) + 1j * rng.normal(size=(8, k))
    rho = M @ M.conj().T
    rho /= np.trace(rho).real
    q, pA, pB, _, _ = purities(rho)
    vals.append(pA - q / 2)
check("W2b pA >= q/2 (d_B = 2) on 300 random states", min(vals) > -1e-12, f"min {min(vals):.3e}")


# ------------------------------------------------------------------ (c) direct minimisation over density matrices
def lin_coeffs(c1, c3, c13, d, gamma=0.0, b=1.0):
    """Q = lq q + lA pA + lB pB + kap."""
    lq = b - c13
    lA = -(c1 - c13) / 2
    lB = -(c3 - c13) / 4
    kap = gamma + (c1 + c3 - c13) / 8 - d
    return lq, lA, lB, kap


def Qval(trip, co):
    return co[0] * trip[0] + co[1] * trip[1] + co[2] * trip[2] + co[3]


def Q_and_grad(x, co):
    M = (x[:64] + 1j * x[64:]).reshape(8, 8)
    n = np.trace(M @ M.conj().T).real
    rho = M @ M.conj().T / n
    q, pA, pB, rA, rB = purities(rho)
    Qv = co[0] * q + co[1] * pA + co[2] * pB + co[3]
    Lam = 2 * (co[0] * rho + co[1] * np.kron(rA, np.eye(2)) + co[2] * np.kron(np.eye(4), rB))
    Lt = Lam - np.trace(Lam @ rho).real * np.eye(8)
    g = 2 / n * (Lt @ M)
    return Qv, np.concatenate([g.real.reshape(64), g.imag.reshape(64)])


e4 = np.eye(4); e2 = np.eye(2)
LEP, UP, DN = 3, 0, 1


def dm(vecs, wts=None):
    wts = wts if wts is not None else [1.0] * len(vecs)
    R = sum(w * np.outer(v, v.conj()) for v, w in zip(vecs, wts))
    return R / np.trace(R).real


v = lambda I, a_: np.kron(e4[I], e2[a_])
REF = {
    'D5': dm([v(LEP, UP)]),
    'E': dm([(v(LEP, UP) + v(0, DN)) / np.sqrt(2)]),
    'Sinv': dm([v(LEP, UP), v(LEP, DN)]),
    'T2': dm([v(LEP, UP), v(0, UP)]),
    'C4': dm([v(I, UP) for I in range(4)]),
    'E2': dm([(v(LEP, UP) + v(0, DN)) / np.sqrt(2), (v(1, UP) + v(2, DN)) / np.sqrt(2)]),
    'I8': np.eye(8) / 8,
    'colour sextet': dm([v(0, UP), v(0, DN), v(1, UP), v(1, DN)]),
}
TRIP = {k: purities(r)[:3] for k, r in REF.items()}
print("   reference triples (q, pA, pB):", {k: tuple(round(x, 4) for x in t) for k, t in TRIP.items()})
check("W3a triples: D5 (1,1,1), E (1,1/2,1/2), Sinv (1/2,1,1/2), T2 (1/2,1/2,1), C4 (1/4,1/4,1), E2 (1/2,1/4,1/2)",
      np.allclose(TRIP['D5'], (1, 1, 1)) and np.allclose(TRIP['E'], (1, .5, .5)) and np.allclose(TRIP['Sinv'], (.5, 1, .5))
      and np.allclose(TRIP['T2'], (.5, .5, 1)) and np.allclose(TRIP['C4'], (.25, .25, 1)) and
      np.allclose(TRIP['E2'], (.5, .25, .5)))


def sqrt_dm(rho):
    lam, U = np.linalg.eigh(rho)
    return U @ np.diag(np.sqrt(np.clip(lam, 0, None))) @ U.conj().T


def global_minQ(co, nrand=30, extra=True):
    starts = [rng.normal(size=128) for _ in range(nrand)]
    if extra:
        for r_ in REF.values():
            M0 = sqrt_dm(r_) + 0.02 * (rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8)))
            starts.append(np.concatenate([M0.real.reshape(64), M0.imag.reshape(64)]))
    best, bx = np.inf, None
    for x0 in starts:
        r = minimize(Q_and_grad, x0, args=(co,), jac=True, method='L-BFGS-B',
                     options={'maxiter': 3000, 'gtol': 1e-12, 'ftol': 1e-15})
        if r.fun < best:
            best, bx = r.fun, r.x
    M = (bx[:64] + 1j * bx[64:]).reshape(8, 8)
    rho = M @ M.conj().T
    rho /= np.trace(rho).real
    return best, purities(rho)[:3]


def fam(kind, x):
    """(c1, c3, c13, d) per unit c."""
    if kind == 'F1':
        return ((1 + x) / 2, 1.0, x, x / 16)
    return (1.0, 1.0, x, 0.0)


def scaled(kind, x, c):
    w = fam(kind, x)
    return tuple(c * wi for wi in w)


def pred_D5(kind, x):
    c1, c3, c13, d = fam(kind, x)
    w5 = (3 * c1 + c3 + 3 * c13) / 8 + d
    lows = [4 / (c3 + 3 * c13), 2 / (c1 + c13)]           # Sinv, T2 rays (per unit c)
    return max(lows), 1 / w5, lows


def pred_E(kind, x):
    c1, c3, c13, d = fam(kind, x)
    wE = c1 / 8 + 3 * c13 / 4 + d                            # W(E) per unit c (|G13(E)|^2 = 0)
    wE2 = 3 * c13 / 8 + d                                    # W(E2): only a (15,3) part, 3/8
    low = 0.5 / (wE - wE2)
    return low, 1 / wE


print("\nW4 dense D5-side scan (density-matrix minimisation; c at 0.997 and 1.003 of each predicted edge, and mid)")
print("   fam   x      c_low     c_high    rho*w   below-low winner (q,pA,pB)      in-window   above-high: Q(D5)")
ok_scan = True
rows = []
for kind, xs in (('F2', [0.55, 0.6, 0.64, 0.66, 0.68, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.98, 0.995]),
                 ('F1', [0.4, 0.45, 0.48, 0.5, 0.52, 0.55, 0.6, 0.7, 0.75, 0.8, 0.9, 0.95, 0.98, 0.995])):
    for x in xs:
        lo, hi, lows = pred_D5(kind, x)
        rw = lo / hi
        tD5 = TRIP['D5']
        if rw < 1:
            res = {}
            for tag, c in (('lo-', 0.997 * lo), ('lo+', 1.003 * lo), ('mid', 0.5 * (lo + hi)), ('hi-', 0.997 * hi),
                           ('hi+', 1.003 * hi)):
                co = lin_coeffs(*scaled(kind, x, c))
                mQ, trip = global_minQ(co, nrand=12)
                res[tag] = (mQ, trip, Qval(tD5, co))
            okb = res['lo-'][0] < res['lo-'][2] - 1e-9
            oki = all(res[t][0] > res[t][2] - 1e-9 and np.allclose(res[t][1], tD5, atol=1e-6) and res[t][2] > 0
                      for t in ('lo+', 'mid', 'hi-'))
            oku = res['hi+'][2] < 0
            ok_scan &= okb and oki and oku
            tb = tuple(round(z, 3) for z in res['lo-'][1])
            print(f"   {kind}  {x:5.3f}  {lo:.5f}  {hi:.5f}  {rw:.4f}  {str(tb):28s}  {'D5' if oki else 'NOT D5':9s}  "
                  f"{res['hi+'][2]:+.2e}  {'ok' if okb and oki and oku else 'MISMATCH'}", flush=True)
            rows.append((kind, x, lo, hi, tb))
        else:
            # predicted empty: at every c either a competitor beats D5 or Q(D5) <= 0
            bad = False
            for c in np.linspace(0.9 * hi, 1.0 * lo * 1.02, 7):
                co = lin_coeffs(*scaled(kind, x, c))
                mQ, trip = global_minQ(co, nrand=8)
                qd5 = Qval(tD5, co)
                if qd5 > 0 and mQ > qd5 - 1e-9:
                    bad = True
            ok_scan &= not bad
            print(f"   {kind}  {x:5.3f}  {lo:.5f}  {hi:.5f}  {rw:.4f}  predicted no window: "
                  f"{'confirmed on 7 c values' if not bad else 'MISMATCH'}", flush=True)
check("W4 every D5 edge as predicted by (i)-(iv): competitor below c_low, D5 inside, Q(D5) < 0 above c_high; "
      "no window where rho*w >= 1", ok_scan)
# which competitor wins just below c_low
f2b = [r for r in rows if r[0] == 'F2' and r[1] < 0.97]
f1b = [r for r in rows if r[0] == 'F1' and r[1] < 0.97]
check("W4b F2 (r <= 0.95): just below c_low the minimum is the S-invertible decuplet (1/2, 1, 1/2)",
      all(np.allclose(r[4], (0.5, 1, 0.5), atol=2e-3) for r in f2b))
check("W4c F1 (s <= 0.95): just below c_low the minimum is the colour-rank-4 decuplet (1/4, 1/4, 1), the far end of "
      "the rank-two-colour (T2) ray, NOT the S-invertible decuplet",
      all(np.allclose(r[4], (0.25, 0.25, 1), atol=2e-3) for r in f1b))
# the F1 tie: the S-invertible decuplet, T2 and C4 ratios are identical
worst_tie = 0.0
for s in np.linspace(0.3, 1.0, 15):
    c1, c3, c13, d = fam('F1', s)
    w5 = (3 * c1 + c3 + 3 * c13) / 8 + d
    rat = {}
    for k in ('Sinv', 'T2', 'C4'):
        co_w = (c13, (c1 - c13) / 2, (c3 - c13) / 4, -(c1 + c3 - c13) / 8 + d)   # W as linear function
        wk = Qval(TRIP[k], co_w)
        rat[k] = (1 - TRIP[k][0]) / (w5 - wk)
    worst_tie = max(worst_tie, abs(rat['Sinv'] - rat['T2']), abs(rat['Sinv'] - rat['C4']), abs(rat['Sinv'] - 4 / (1 + 3 * s)))
check("W4d F1: the S-invertible decuplet, the rank-two colour T and the colour-rank-4 decuplet give the same "
      "ratio 4/(1 + 3s) at every s (exact tie)", worst_tie < 1e-12, f"{worst_tie:.1e}")
worst_f2 = 0.0
for r in np.linspace(0.3, 0.99, 15):
    c1, c3, c13, d = fam('F2', r)
    w5 = (3 * c1 + c3 + 3 * c13) / 8 + d
    co_w = (c13, (c1 - c13) / 2, (c3 - c13) / 4, -(c1 + c3 - c13) / 8 + d)
    rS = (1 - .5) / (w5 - Qval(TRIP['Sinv'], co_w))
    rT = (1 - .5) / (w5 - Qval(TRIP['T2'], co_w))
    worst_f2 = max(worst_f2, abs(rS - 4 / (1 + 3 * r)), abs(rT - 2 / (1 + r)), max(0, rT - rS + 1e-12))
check("W4e F2 (r < 1): the S-invertible decuplet binds strictly (4/(1+3r) > T2's 2/(1+r))", worst_f2 < 1e-9,
      f"{worst_f2:.1e}")

print("\nW5 E side (r, s > 1), including large ratios")
print("   fam   x      c_low     c_high    width      mid winner (q,pA,pB)     below-low winner        above: Q(E)")
ok_E = True
for kind, xs in (('F2', [1.02, 1.1, 1.5, 2.0, 3.0, 5.0, 10.0, 20.0]), ('F1', [1.02, 1.1, 1.5, 2.0, 3.0, 5.0, 10.0, 20.0])):
    for x in xs:
        lo, hi = pred_E(kind, x)
        clo = 4 / (1 + 3 * x) if kind == 'F2' else 8 / (1 + 7 * x)
        chi = 8 / (1 + 6 * x) if kind == 'F2' else 16 / (1 + 14 * x)
        cf_ok = abs(lo - clo) < 1e-12 and abs(hi - chi) < 1e-12
        tE = TRIP['E']
        res = {}
        for tag, c in (('lo-', 0.995 * lo), ('mid', 0.5 * (lo + hi)), ('hi+', 1.005 * hi)):
            co = lin_coeffs(*scaled(kind, x, c))
            mQ, trip = global_minQ(co, nrand=14)
            res[tag] = (mQ, trip, Qval(tE, co))
        okm = res['mid'][0] > res['mid'][2] - 1e-9 and np.allclose(res['mid'][1], tE, atol=1e-6) and res['mid'][2] > 0
        okb = res['lo-'][0] < res['lo-'][2] - 1e-9
        oku = res['hi+'][2] < 0
        ok_E &= cf_ok and okm and okb and oku
        print(f"   {kind}  {x:5.2f}  {lo:.5f}  {hi:.5f}  {hi / lo - 1:8.5f}  {str(tuple(round(z, 3) for z in res['mid'][1])):24s} "
              f"{str(tuple(round(z, 3) for z in res['lo-'][1])):24s} {res['hi+'][2]:+.2e} "
              f"{'ok' if cf_ok and okm and okb and oku else 'MISMATCH'}", flush=True)
check("W5 E windows: (4/(1+3r), 8/(1+6r)) in F2 and (8/(1+7s), 16/(1+14s)) in F1, width 1/(1+6r), 1/(1+14s), "
      "confirmed for r, s up to 20 (minimum at E inside, competitor below, unbounded above)", ok_E)

print("\nW6 random coupling triples: 150 in [0, 3]^3 and 350 in [0.6, 1.6]^3 (where windows live); d in {0, U[0, 0.05]}")
print("   (run 1 drew only from [0, 3]^3 and found no predicted window: the window region is thin; log kept)")
agree, total, skipped, nwin = 0, 0, 0, 0
mism = []
for trial in range(500):
    if trial < 150:
        c1, c3, c13 = rng.uniform(0, 3, size=3)
    else:
        c1, c3, c13 = rng.uniform(0.6, 1.6, size=3)
    d = 0.0 if trial % 2 == 0 else rng.uniform(0, 0.05)
    conds = [2 * c1 + c3 - 3 * c13, (c3 + 3 * c13 - 4) / 4, (c1 + c13 - 2) / 2, 1 - (3 * c1 + c3 + 3 * c13) / 8 - d]
    if min(abs(z) for z in conds) < 0.01:
        skipped += 1
        continue
    pred = all(z > 0 for z in conds)
    co = lin_coeffs(c1, c3, c13, d)
    mQ, trip = global_minQ(co, nrand=6)
    qd5 = Qval(TRIP['D5'], co)
    num = (qd5 > 0) and (mQ > qd5 - 1e-9) and np.allclose(trip, (1, 1, 1), atol=1e-5)
    total += 1
    nwin += pred
    if num == pred:
        agree += 1
    else:
        mism.append((c1, c3, c13, d, pred, num, mQ, qd5, trip))
print(f"   {agree}/{total} agree ({nwin} predicted windows; {skipped} skipped within 0.01 of a boundary)")
for mm in mism[:10]:
    print("   mismatch:", mm)
check("W6 the four conditions (i)-(iv) decide the D5 window exactly on random couplings", agree == total and nwin > 0,
      f"{agree}/{total}, windows {nwin}")
# W6c (added in run 3): sample INSIDE the predicted window region, and just across each single condition
print("   W6c: 60 couplings inside the predicted region, and 4 x 30 violating exactly one of (i)-(iv) by 0.01-0.08")
inside, ok_in = 0, 0
viol = {0: [0, 0], 1: [0, 0], 2: [0, 0], 3: [0, 0]}
tries = 0
while (inside < 60 or min(v_[0] for v_ in viol.values()) < 30) and tries < 400000:
    tries += 1
    c1, c3, c13 = rng.uniform(0.6, 1.8, size=3)
    d = rng.uniform(0, 0.03) if rng.uniform() < 0.3 else 0.0
    conds = [(2 * c1 + c3 - 3 * c13) / 4, (c3 + 3 * c13 - 4) / 4, (c1 + c13 - 2) / 2, 1 - (3 * c1 + c3 + 3 * c13) / 8 - d]
    pos = [z > 0.01 for z in conds]
    if all(pos) and inside < 60:
        co = lin_coeffs(c1, c3, c13, d)
        mQ, trip = global_minQ(co, nrand=6)
        qd5 = Qval(TRIP['D5'], co)
        inside += 1
        ok_in += (qd5 > 0) and (mQ > qd5 - 1e-9) and np.allclose(trip, (1, 1, 1), atol=1e-5)
        continue
    bad = [i for i, z in enumerate(conds) if z <= 0]
    if len(bad) == 1 and -0.08 < conds[bad[0]] < -0.01 and all(conds[i] > 0.01 for i in range(4) if i != bad[0]):
        i = bad[0]
        if viol[i][0] >= 30:
            continue
        co = lin_coeffs(c1, c3, c13, d)
        mQ, trip = global_minQ(co, nrand=6)
        qd5 = Qval(TRIP['D5'], co)
        viol[i][0] += 1
        viol[i][1] += not ((qd5 > 0) and (mQ > qd5 - 1e-9) and np.allclose(trip, (1, 1, 1), atol=1e-5))
print(f"   inside: {ok_in}/{inside} have D5 as the bounded global minimum; violating one condition (none should): "
      + ", ".join(f"({['i', 'ii', 'iii', 'iv'][i]}) {viol[i][1]}/{viol[i][0]} not D5" for i in range(4)))
check("W6c every sampled coupling inside (i)-(iv) has a D5 window, and violating any single one of the four destroys it",
      ok_in == inside == 60 and all(viol[i][1] == viol[i][0] == 30 for i in range(4)))
# targeted: (i)-(ii)-(iv) hold but (iii) fails -> the draft's three conditions are not sufficient
c1, c3, c13, d = 0.1, 3.0, 0.5, 0.0
conds = [2 * c1 + c3 - 3 * c13, c3 + 3 * c13 - 4, c1 + c13 - 2, 8 - (3 * c1 + c3 + 3 * c13) - 8 * d]
co = lin_coeffs(c1, c3, c13, d)
mQ, trip = global_minQ(co, nrand=10)
check("W6b counterexample to sufficiency of the draft's three conditions: (c1,c3,c13) = (0.1, 3, 0.5) obeys "
      "2c1+c3>3c13, c3+3c13>4b, 3c1+c3+3c13<8b, yet the minimum is colour-breaking (pB = 1, pA < 1)",
      conds[0] > 0 and conds[1] > 0 and conds[3] > 0 and conds[2] < 0 and mQ < Qval(TRIP['D5'], co) - 1e-6 and
      abs(trip[2] - 1) < 1e-6 and trip[1] < 0.99, f"minimiser {tuple(round(z, 4) for z in trip)}")

print("\nW7 LPs over (i)-(iv) (b = 1, d >= 0, couplings >= 0; strict inequalities as >= 0)")


def lp(cobj, extra_A=None, extra_b=None, gamma=0.0, sense=1):
    # variables (c1, c3, c13, d); constraints A x <= b
    A = [[-2, -1, 3, 0],               # (i)   2c1 + c3 - 3c13 >= 0
         [0, -1, -3, 0],               # (ii)  c3 + 3c13 >= 4
         [-1, 0, -1, 0],               # (iii) c1 + c13 >= 2
         [3, 1, 3, 8]]                 # (iv)  3c1 + c3 + 3c13 + 8d <= 8(1 + gamma)
    bb = [0, -4, -2, 8 * (1 + gamma)]
    if extra_A is not None:
        A += extra_A
        bb += extra_b
    r = linprog(sense * np.array(cobj), A_ub=A, b_ub=bb, bounds=[(0, None)] * 4, method='highs')
    return r.status, sense * r.fun if r.status == 0 else None, r.x


res_min = {}
for name, cobj in (('c1', [1, 0, 0, 0]), ('c3', [0, 1, 0, 0]), ('c13', [0, 0, 1, 0])):
    st, val, x = lp(cobj)
    res_min[name] = val
    print(f"   inf {name} = {val:.6f} at (c1, c3, c13, d) = {np.round(x, 6)}")
st, sup_c1, x = lp([1, 0, 0, 0], sense=-1)
print(f"   sup c1 = {sup_c1:.6f}")
check("W7a infima: c1 > 4b/5, c3 > 2b/3 (the draft's bound, sharp), c13 > 2b/3; sup c1 = 4b/3 (the draft's bound)",
      abs(res_min['c1'] - 0.8) < 1e-9 and abs(res_min['c3'] - 2 / 3) < 1e-9 and abs(res_min['c13'] - 2 / 3) < 1e-9 and
      abs(sup_c1 - 4 / 3) < 1e-9)
# drop (iii): the draft's three conditions alone allow c1 = 0
A3 = None
r = linprog([1, 0, 0, 0], A_ub=[[-2, -1, 3, 0], [0, -1, -3, 0], [3, 1, 3, 8]], b_ub=[0, -4, 8],
            bounds=[(0, None)] * 4, method='highs')
check("W7b without the T2 condition (iii) the infimum of c1 would be 0 (so (iii) is an independent constraint)",
      r.status == 0 and abs(r.fun) < 1e-12, f"inf c1 = {r.fun:.3e}")
# c3 = 0: least gamma
best_g = None
for g in np.linspace(0.2, 0.3, 1001):
    st, val, x = lp([0, 0, 0, 0], extra_A=[[0, 1, 0, 0]], extra_b=[0.0], gamma=g)
    if st == 0:
        best_g = g
        break
check("W7c with c3 = 0 a window needs gamma > b/4 = c4/2 (the draft's value), feasible just above it",
      best_g is not None and abs(best_g - 0.25) < 2e-4, f"least feasible gamma on the grid {best_g}")
# the widest window over all couplings with d = 0 (width = min(A, B) - 1 with A = 2(c3+3c13)/S, B = 4(c1+c13)/S)
best = (0, None)
for trial in range(200000):
    c1, c3, c13 = rng.uniform(0, 2, size=3)
    if 2 * c1 + c3 - 3 * c13 <= 0:
        continue
    S = 3 * c1 + c3 + 3 * c13
    wdt = min(2 * (c3 + 3 * c13) / S, 4 * (c1 + c13) / S) - 1
    if wdt > best[0]:
        best = (wdt, (c1, c3, c13))
check("W7d over all su(8)-aligned couplings with d = 0 and eta_eff > 0 the D5 window is narrower than 1/7 "
      "(supremum at the degenerate U(8) point)", best[0] < 1 / 7 + 1e-12,
      f"best {best[0]:.6f} at {tuple(round(z, 3) for z in best[1])} (1/7 = {1 / 7:.6f})")
print(f"\n{sum(checks)}/{len(checks)} checks passed  ({time.time() - T0:.0f} s)")

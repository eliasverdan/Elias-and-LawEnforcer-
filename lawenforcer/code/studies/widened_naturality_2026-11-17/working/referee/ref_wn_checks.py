"""Referee checks for Test WN (independent of wn_check.py; nothing imported from it).
Run: py -3.11 ref_wn_checks.py > ref_wn_checks_output.txt
R1  zeroth-order term: a section whose VALUE is Lorentz-fixed but which is not translation invariant gives
    V+V+2x1 a 4-dim null gauge plane from diffeomorphisms alone (counterexample to the wording 'L-fixed section').
R2  parity on Y+1 with P_k compatibility: which twists map P_k to P_{Pk}; determinant.
R3  stage A re-derived with independently built modules (tensor and gamma-matrix constructions): predicted pass
    conditions vs the helicity criterion, on random invariant forms; sector dimensions add up to dim T_0.
"""
import itertools, math
import numpy as np
import sympy as sp

rng = np.random.default_rng(777)
FAILS = []
def check(name, cond, info=""):
    print(f"  [{'PASS' if cond else 'FAIL'}] {name} {info}")
    if not cond: FAILS.append(name)

ETA = np.diag([-1., 1, 1, 1])
# so(1,3) on V: (L_ab)^mu_nu = d^mu_a eta_{b nu} - d^mu_b eta_{a nu}
GENS = []
PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
for a, b in PAIRS:
    L = np.zeros((4, 4))
    for nu in range(4):
        L[a, nu] += ETA[b, nu]; L[b, nu] -= ETA[a, nu]
    GENS.append(L)
H_IDX, J_IDX = 2, 3          # L_03 boost along k, L_12 rotation about k
k = np.array([1., 0, 0, 1])
assert np.allclose(GENS[H_IDX] @ k, k)

def nullsp(M, tol=1e-9):
    M = np.atleast_2d(M)
    if M.size == 0: return np.eye(M.shape[1])
    u, s, vt = np.linalg.svd(M)
    r = int((s > tol).sum())
    return vt[r:].T

def sig(B, tol=1e-8):
    w = np.linalg.eigvalsh((B + B.T) / 2)
    return int((w > tol).sum()), int((w < -tol).sum()), int((abs(w) <= tol).sum())

# ------------------------------------------------------------------ R1
print("=== R1: zeroth-order term (section with L-fixed value, not translation invariant)")
x = sp.symbols('x0:4'); eps = sp.symbols('e0:4'); kk = sp.symbols('k0:4'); a, ap = sp.symbols('a ap')
f = sp.Function('f')
etas = sp.diag(-1, 1, 1, 1)
phase = sum(kk[m] * x[m] for m in range(4))
xi = [eps[m] * f(phase) for m in range(4)]                     # gauge wave along k
def lie_1form(A):
    return [sum(xi[m] * sp.diff(A[n], x[m]) + A[m] * sp.diff(xi[m], x[n]) for m in range(4)) for n in range(4)]
A1 = [a * sum(etas[n, m] * x[m] for m in range(4)) for n in range(4)]     # A_nu = a eta_{nu mu} x^mu
A2 = [ap * sum(etas[n, m] * x[m] for m in range(4)) for n in range(4)]
at0 = {xx: 0 for xx in x}
LA1 = [sp.simplify(e.subs(at0)) for e in lie_1form(A1)]
LA2 = [sp.simplify(e.subs(at0)) for e in lie_1form(A2)]
print("  (L_xi A)_nu at 0:", LA1, "| second copy:", LA2)
expected = [a * sum(etas[n, m] * eps[m] for m in range(4)) * f(0) for n in range(4)]
check("L_xi A at the point is a*xi_flat*f(0): zeroth order in xi, independent of k",
      all(sp.simplify(LA1[n] - expected[n]) == 0 for n in range(4)))
# value of the section at 0 is (0,0,phi1,phi2): Lorentz fixed; its 1-jet is Lorentz invariant (a eta).
# T = V(x)R^2 + R^2 with B = eta (x) C + D, C split with w = (1,0) null, D positive. P = V (x) w (k-independent).
C = np.array([[0., 1], [1, 0]]); w = np.array([1., 0])
B = np.zeros((10, 10)); B[:8, :8] = np.kron(C, ETA); B[8:, 8:] = np.eye(2)
P = np.zeros((10, 4)); P[:8, :] = np.kron(w[:, None], np.eye(4))
GT = [np.block([[np.kron(np.eye(2), g), np.zeros((8, 2))], [np.zeros((2, 10))]]) for g in GENS]
inv_err = max(np.abs(g.T @ B + B @ g).max() for g in GT)
Qp = np.linalg.qr(P)[0]
pinv = max(np.abs((np.eye(10) - Qp @ Qp.T) @ g @ Qp).max() for g in GT)
Pperp = nullsp(Qp.T @ B)
comp = Pperp @ nullsp(Qp.T @ Pperp)
print(f"  B invariant err {inv_err:.1e}, P Lorentz-invariant err {pinv:.1e}, B|P max {np.abs(P.T @ B @ P).max():.1e},"
      f" P^perp/P sig {sig(comp.T @ B @ comp)[:2]}, B sig {sig(B)}")
check("V+V+2x1 passes (N0),(N3a),(N3b+),(6,4) with P_k = zeroth-order diffeo image V(x)w",
      inv_err < 1e-12 and pinv < 1e-12 and np.abs(P.T @ B @ P).max() < 1e-12
      and sig(comp.T @ B @ comp)[:2] == (2, 0) and sig(B) == (6, 4, 0))

# ------------------------------------------------------------------ R2
print("\n=== R2: parity on Y+1 = Sym^2 V with P_k = phi0(k.V), phi0 = a*(traceless) + b*(trace)")
Pm = np.diag([1., -1, -1, -1])
def tr(h): return np.trace(ETA @ h)               # eta_{mu nu} h^{mu nu}
def phi0(h, aa, bb):
    h0 = h - tr(h) / 4 * np.linalg.inv(ETA)
    return h0, bb * tr(h), aa
def vec(h0, s): return np.concatenate([h0[np.triu_indices(4)], [s]])
def Pk_basis(kv, aa, bb):
    out = []
    for e in np.eye(4):
        h = np.outer(kv, e) + np.outer(e, kv)
        h0, s, _ = phi0(h, aa, bb); out.append(vec(aa * h0, s))
    return np.array(out).T
for aa, bb in [(1.0, 0.7), (-0.4, 1.3)]:
    res = {}
    for sY, s0 in itertools.product([1, -1], repeat=2):
        Pk = Pk_basis(k, aa, bb); PPk = Pk_basis(Pm @ k, aa, bb)
        img = []
        for c in Pk.T:
            h0 = np.zeros((4, 4)); h0[np.triu_indices(4)] = c[:10]; h0 = h0 + h0.T - np.diag(np.diag(h0))
            img.append(vec(sY * Pm @ h0 @ Pm, s0 * c[10]))
        img = np.array(img).T
        r = np.linalg.matrix_rank(np.hstack([PPk, img]), tol=1e-9)
        # det on T = Y (9) + 1: det(Sym^2 P) = -1 on 10 dims, +1 on the trace, so -1 on Y
        det = (sY ** 9) * (-1) * s0
        res[(sY, s0)] = (r == 4, det)
    print(f"  a={aa}, b={bb}: (sY,s0) -> (maps P_k to P_Pk, det):", res)
    check("Y+1: P_k-compatible parities are exactly sY = s0, all with det -1",
          all(v[0] == (s[0] == s[1]) for s, v in res.items()) and all(v[1] == -1 for s, v in res.items() if v[0]))

# ------------------------------------------------------------------ R3
print("\n=== R3: stage A predictions with independently built modules")
def rep_V(): return [g.copy() for g in GENS]
def basis_antisym():
    out = []
    for i, j in itertools.combinations(range(4), 2):
        M = np.zeros((4, 4)); M[i, j] = 1; M[j, i] = -1; out.append(M)
    return out
def basis_sym():
    out = []
    for i in range(4):
        for j in range(i, 4):
            M = np.zeros((4, 4)); M[i, j] = M[j, i] = 1; out.append(M)
    return out
def induced(basis, act):
    Bm = np.array([b.ravel() for b in basis]).T
    pinvB = np.linalg.pinv(Bm)
    return [pinvB @ np.array([act(g, b).ravel() for b in basis]).T for g in GENS]
def rep_L2(): return induced(basis_antisym(), lambda g, F: g @ F + F @ g.T)
def rep_Y():
    sb = basis_sym(); Bm = np.array([b.ravel() for b in sb]).T
    trrow = np.array([tr(b) for b in sb])
    Z = nullsp(trrow[None, :])                    # coefficient space of traceless
    basis = [sum(c * b for c, b in zip(col, sb)) for col in Z.T]
    return induced(basis, lambda g, h: g @ h + h @ g.T)
def rep_M():
    sx = np.array([[0., 1], [1, 0]]); sz = np.array([[1., 0], [0, -1]]); ep = np.array([[0., 1], [-1, 0]])
    I2 = np.eye(2)
    gu = [np.kron(ep, sx), np.kron(sx, I2), np.kron(sz, I2), np.kron(ep, ep)]   # gamma^mu, real
    for m in range(4):
        for n in range(4):
            assert np.allclose(gu[m] @ gu[n] + gu[n] @ gu[m], 2 * np.linalg.inv(ETA)[m, n] * np.eye(4))
    gl = [sum(ETA[m, n] * gu[n] for n in range(4)) for m in range(4)]
    S = [0.25 * (gl[a] @ gl[b] - gl[b] @ gl[a]) for a, b in PAIRS]
    return S
def bracket_consistent(R):
    # structure constants from V; check R satisfies them (or -R... choose sign)
    err = 0
    for i in range(6):
        for j in range(6):
            c = GENS[i] @ GENS[j] - GENS[j] @ GENS[i]
            coef = np.linalg.lstsq(np.array([g.ravel() for g in GENS]).T, c.ravel(), rcond=None)[0]
            lhs = R[i] @ R[j] - R[j] @ R[i]; rhs = sum(cc * r for cc, r in zip(coef, R))
            err = max(err, np.abs(lhs - rhs).max())
    return err
IRR = {'1': [np.zeros((1, 1))] * 6, 'V': rep_V(), 'L2': rep_L2(), 'Y': rep_Y()}
M = rep_M()
if bracket_consistent(M) > 1e-10:
    M = [-m for m in M]
IRR['M'] = M
for nm, R in IRR.items():
    check(f"homomorphism on {nm}", bracket_consistent(R) < 1e-10)
def dsum(names):
    dims = [IRR[n][0].shape[0] for n in names]; N = sum(dims); G = [np.zeros((N, N)) for _ in range(6)]
    off = 0; blocks = []
    for n, d in zip(names, dims):
        for i in range(6): G[i][off:off + d, off:off + d] = IRR[n][i]
        blocks.append((n, off, d)); off += d
    return G, blocks
def inv_forms(G):
    N = G[0].shape[0]; idx = [(i, j) for i in range(N) for j in range(i, N)]
    basis = []
    for i, j in idx:
        E = np.zeros((N, N)); E[i, j] = E[j, i] = 1; basis.append(E)
    A = np.vstack([np.array([(g.T @ E + E @ g).ravel() for E in basis]).T for g in G])
    ns = nullsp(A, 1e-9)
    return [sum(c * E for c, E in zip(col, basis)) for col in ns.T]
def sectors(G):
    H = G[H_IDX]; J = G[J_IDX]
    T0 = nullsp(H, 1e-9)
    Jr = np.linalg.lstsq(T0, J @ T0, rcond=None)[0]
    ev, U = np.linalg.eig(Jr)
    secs = {}
    for m in sorted(set(np.round(np.abs(ev.imag), 6))):
        sel = np.abs(np.abs(ev.imag) - m) < 1e-6
        Ssub = U[:, sel]
        Sr = np.linalg.qr(np.hstack([Ssub.real, Ssub.imag]))[0]
        rk = np.linalg.matrix_rank(np.hstack([Ssub.real, Ssub.imag]), tol=1e-8)
        Sr = np.linalg.svd(np.hstack([Ssub.real, Ssub.imag]))[0][:, :rk]
        secs[m] = T0 @ Sr
    return T0, secs
def criterion(B, secs):
    sg = {m: sig(S.T @ B @ S)[:2] for m, S in secs.items()}
    q2 = [m for m, s in sg.items() if s[0] - s[1] == 2]
    return len(q2) == 1 and all(s[0] == s[1] for m, s in sg.items() if m not in q2), sg
def blockform(B, blocks, i, j=None):
    j = i if j is None else j
    _, oi, di = blocks[i]; _, oj, dj = blocks[j]
    return B[oi:oi + di, oj:oj + dj]
def scal_form(B, blocks):
    idx = [o for n, o, d in blocks if n == '1']
    return B[np.ix_(idx, idx)]
def pred(name, B, blocks):
    if name == 'Y+1':
        h = blockform(B, blocks, 0); s = B[9, 9]
        # graviton: traceless transverse e1e1-e2e2 in Y coords -> test via sector instead: B_Y = alpha*tr(h0 h0')
        return None
    if name == 'L2+V':
        return blockform(B, blocks, 1)[1, 1] > 0
    if name == 'L2+1+1+1+1':
        return sig(scal_form(B, blocks))[:2] == (3, 1)
    if name == 'V+V+1+1':
        Cm = np.array([[blockform(B, blocks, i, j)[1, 1] for j in (0, 1)] for i in (0, 1)])
        return sig(Cm)[:2] == (1, 1) and sig(scal_form(B, blocks))[:2] == (2, 0)
    if name == 'V+1+1+1+1+1+1':
        return blockform(B, blocks, 0)[1, 1] > 0 and sig(scal_form(B, blocks))[:2] == (3, 3)
    if name == 'M+M+1+1':
        return sig(scal_form(B, blocks))[:2] == (2, 0)
mods = {'Y+1': ['Y', '1'], 'L2+V': ['L2', 'V'], 'L2+1+1+1+1': ['L2'] + ['1'] * 4, 'V+V+1+1': ['V', 'V', '1', '1'],
        'V+1+1+1+1+1+1': ['V'] + ['1'] * 6, 'M+M+1+1': ['M', 'M', '1', '1'], 'L2+M': ['L2', 'M'],
        'V+M+1+1': ['V', 'M', '1', '1'], 'M+1+1+1+1+1+1': ['M'] + ['1'] * 6}
nform_expected = {'Y+1': 2, 'L2+V': 3, 'L2+1+1+1+1': 12, 'V+V+1+1': 6, 'V+1+1+1+1+1+1': 22, 'M+M+1+1': 5,
                  'L2+M': 2, 'V+M+1+1': 4, 'M+1+1+1+1+1+1': 21}
for name, parts in mods.items():
    G, blocks = dsum(parts); F = inv_forms(G)
    Bs = [sum(c * f for c, f in zip(rng.normal(size=len(F)), F)) for _ in range(600)]
    nondeg = [B for B in Bs if sig(B)[2] == 0]
    msg = f"{name:14s} forms {len(F)} (expected {nform_expected[name]}), nondegenerate {len(nondeg)}/600"
    if not nondeg:
        print("  " + msg + " -> OUT"); check(f"{name}: form count and no nondegenerate form",
                                              len(F) == nform_expected[name]); continue
    T0, secs = sectors(G)
    dimsum = sum(S.shape[1] for S in secs.values())
    npass = 0; agree = True
    for B in nondeg:
        ok, sg = criterion(B, secs); npass += ok
        if name == 'Y+1':
            # graviton = helicity-2 sector; scalar = block 1
            Sg = secs[2.0]; gpos = sig(Sg.T @ B @ Sg)[:2] == (2, 0); spos = B[9, 9] > 0
            p = gpos and not spos
        else:
            p = pred(name, B, blocks)
        agree &= (p == ok)
    print("  " + msg + f", dim T0 {T0.shape[1]} = sum of sectors {dimsum} {sorted(secs)}, pass {npass}")
    check(f"{name}: form count, sector dims, predicted pass condition == criterion",
          len(F) == nform_expected[name] and dimsum == T0.shape[1] and agree and npass > 0)

print(f"\nFAILS: {len(FAILS)} {FAILS}")

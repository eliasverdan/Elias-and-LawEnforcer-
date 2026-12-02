"""ref_cn_loopholes.py -- referee's loophole checks for Test CN (same bimodule model as ref_cn_bimodule.py).

(b) gradings that commute only with E: enumerate the J-odd self-adjoint involutions in the joint commutant of E and
    E^o on Pi_C PPP (the Tier O survivor) and Pi_F PPP; for each, F_E, Y_q, colour-invariant Y_q and the SM anomalies
    of {gamma = +1} (SU(3)^3, SU(3)^2 Y, SU(2)_L^2 Y, Y^3, grav Y).
(c) vacua beyond first order: Omega^1 = span a[D,b], Omega^2 = span ahat[w,bhat] (a, b in A_eps; ahat, bhat in
    J A_eps J^-1) for a generic colour-invariant first-order vacuum D on Pi_F PPP, Pi_C PPA, Pi_C PAP (gamma_F);
    quark doublet-singlet block reached? colour-invariant part?
(f) anomaly of the extra u(1) i chi_+ that trace unimodularity leaves on the Cartan split (Pi_F PAA).
(R1) under the fluctuation reading: the unbroken gauge algebra {X in g^0 : [X, D_z] = 0 = [X, D]} at a generic
    colour-invariant first-order vacuum D, survivor against K_F.
(g) Tier O on the survivor at a rank-two line (D5 is vacuous there).
Run:  python ref_cn_loopholes.py > ref_cn_loopholes_output.txt
"""
import itertools
import time

import numpy as np

T0 = time.time()
rng = np.random.default_rng(777002)
N = 32
EYE = np.eye(N, dtype=complex)
SECT = ['L', 'R', 'Lb', 'Rb']
SI = {s: i for i, s in enumerate(SECT)}
CONJ = {'L': False, 'R': False, 'Lb': True, 'Rb': True}
WEAK = {'L': 'l', 'Lb': 'l', 'R': 'r', 'Rb': 'r'}
GAPS = []


def out(*a):
    print(*a, flush=True)


def idx(s, I, a):
    return 8 * SI[s] + 2 * I + a


def sector_proj(s):
    P = np.zeros((N, N), complex)
    for k in range(8 * SI[s], 8 * SI[s] + 8):
        P[k, k] = 1
    return P


PS_ = {s: sector_proj(s) for s in SECT}
Cm = np.zeros((N, N))
for s, t in (('L', 'Lb'), ('Lb', 'L'), ('R', 'Rb'), ('Rb', 'R')):
    for k in range(8):
        Cm[8 * SI[t] + k, 8 * SI[s] + k] = 1


def Jop(X):
    return Cm @ np.conj(X) @ Cm.T


def Jvec(v):
    return Cm @ np.conj(v)


def opp(b):
    return Jop(b.conj().T)


def embed(s, M8):
    X = np.zeros((N, N), complex)
    X[8 * SI[s]:8 * SI[s] + 8, 8 * SI[s]:8 * SI[s] + 8] = M8
    return X


def rv(X):
    return np.concatenate([X.real.ravel(), X.imag.ravel()])


def mv(v):
    return (v[:N * N] + 1j * v[N * N:]).reshape(N, N)


def rank_tol(s, tag):
    s = np.sort(np.abs(s))[::-1]
    if s.size == 0:
        return 0
    r = int(np.sum(s > 1e-8 * max(1.0, s[0])))
    GAPS.append((tag, (s[r - 1] if r else np.inf) / s[r] if r < s.size and s[r] > 0 else np.inf))
    return r


def orth_rows(rows, tag):
    A = np.asarray(rows, dtype=float)
    if A.size == 0:
        return np.zeros((0, 2 * N * N))
    u, s, vt = np.linalg.svd(A, full_matrices=False)
    return vt[:rank_tol(s, tag)]


def null_coeffs(M, tag):
    m, n = M.shape
    u, s, vt = np.linalg.svd(M, full_matrices=(m < n))
    sf = np.zeros(n)
    sf[:len(s)] = s
    return vt[rank_tol(sf, tag):].T


def su_basis(n):
    B = []
    for j in range(n):
        for k in range(j + 1, n):
            E = np.zeros((n, n), complex)
            E[j, k], E[k, j] = 1, -1
            B.append(E)
            E = np.zeros((n, n), complex)
            E[j, k], E[k, j] = 1j, 1j
            B.append(E)
    for j in range(n - 1):
        E = np.zeros((n, n), complex)
        E[j, j], E[j + 1, j + 1] = 1j, -1j
        B.append(E)
    return B


SU4, SU2 = su_basis(4), su_basis(2)
I2, I4 = np.eye(2), np.eye(4)


def rho_colour(X):
    return sum(embed(s, np.kron(np.conj(X) if CONJ[s] else X, I2)) for s in SECT)


def rho_weak(w, q):
    return sum(embed(s, np.kron(I4, np.conj(q) if CONJ[s] else q)) for s in SECT if WEAK[s] == w)


GEN = {'c': [rho_colour(X) for X in SU4], 'l': [rho_weak('l', q) for q in SU2], 'r': [rho_weak('r', q) for q in SU2]}
RHOK = GEN['c'] + GEN['l'] + GEN['r']
gF = sum((1 if s in ('L', 'Rb') else -1) * PS_[s] for s in SECT)
chiP = sum((1 if s in ('L', 'R') else -1) * PS_[s] for s in SECT)
SPLITS = {'Pi_C': {'P': ['L', 'R'], 'A': ['Lb', 'Rb']}, 'Pi_F': {'P': ['L', 'Rb'], 'A': ['Lb', 'R']}}


def side_of(split, s):
    return 'P' if s in SPLITS[split]['P'] else 'A'


def matrix_units(n):
    o = []
    for j in range(n):
        for k in range(n):
            E = np.zeros((n, n), complex)
            E[j, k] = 1
            o += [E, 1j * E]
    return o


HBASIS = [I2.astype(complex)] + [2 * q for q in SU2]


def block_algebra(split, eps):
    acts = {s: {x for x in 'clr' if eps[x] == side_of(split, s) and (x == 'c' or WEAK[s] == x)} for s in SECT}
    basis = []
    for s in SECT:
        if acts[s] == {'c', WEAK[s]}:
            basis += [embed(s, E) for E in matrix_units(8)]
    for sd in ('P', 'A'):
        grp = [s for s in SECT if side_of(split, s) == sd and acts[s] == {'c'}]
        if grp:
            for E in matrix_units(4):
                basis.append(sum(embed(s, np.kron(np.conj(E) if CONJ[s] else E, I2)) for s in grp))
    for s in SECT:
        if acts[s] == {WEAK[s]}:
            basis += [embed(s, np.kron(I4, np.conj(q) if CONJ[s] else q)) for q in HBASIS]
    grp = [s for s in SECT if not acts[s]]
    if grp:
        basis.append(sum(PS_[s] for s in grp))
    return [mv(v) for v in orth_rows([rv(b) for b in basis], 'A')]


def Dline(z):
    z = z / np.linalg.norm(z)
    Jz = Jvec(z)
    return np.outer(Jz, z.conj()) + np.outer(z, Jz.conj())


z_nu = np.zeros(N, complex)
z_nu[idx('R', 3, 0)] = 1.0
Dnu = Dline(z_nu)
Pd = PS_['L'] + PS_['Lb']
Ps = EYE - Pd
Plep = np.zeros((N, N), complex)
for s in SECT:
    for a in range(2):
        Plep[idx(s, 3, a), idx(s, 3, a)] = 1
Pq = EYE - Plep
SU3 = [rho_colour(np.pad(X, ((0, 1), (0, 1)))) for X in su_basis(3)]


def commutant_in(basis, D, tag):
    C = null_coeffs(np.array([rv(D @ a - a @ D) for a in basis]).T, tag)
    return [sum(C[k, m] * basis[k] for k in range(len(basis))) for m in range(C.shape[1])]


def kinematic(gamma, tag):
    cols = []
    for k in range(2 * N * N):
        v = np.zeros(2 * N * N)
        v[k] = 1
        X = mv(v)
        cols.append(np.concatenate([rv(X - X.conj().T), rv(X @ gamma + gamma @ X), rv(Jop(X) - X)]))
    C = null_coeffs(np.array(cols).T, tag)
    return np.array([mv(C[:, m]) for m in range(C.shape[1])])


def rcombo(mats):
    return np.tensordot(rng.normal(size=len(mats)), np.asarray(mats), axes=(0, 0))


def first_order(Dbasis, alg, tag, nstable=12):
    cur = np.asarray(Dbasis)
    stable = 0
    while stable < nstable and len(cur):
        a, bo = rcombo(alg), opp(rcombo(alg))
        Da = cur @ a - a @ cur
        T = Da @ bo - bo @ Da
        M = np.concatenate([T.real.reshape(len(cur), -1), T.imag.reshape(len(cur), -1)], axis=1)
        u, s, vt = np.linalg.svd(M, full_matrices=False)
        r = rank_tol(s, tag)
        if r:
            cur, stable = np.einsum('km,kij->mij', u[:, r:], cur), 0
        else:
            stable += 1
    return cur


def brank(F, X, Y, tag):
    return orth_rows([rv(X @ D @ Y) for D in F], tag).shape[0] if len(F) else 0


def col_space(F, tag):
    if len(F) == 0:
        return F
    C = null_coeffs(np.array([np.concatenate([rv(D @ G - G @ D) for G in SU3]) for D in F]).T, tag)
    return np.einsum('km,kij->mij', C, F) if C.shape[1] else np.zeros((0, N, N))


# ---------------------------------------------------------------- SM charges (Hermitian) on S
def charge_from(diag4=None, diag2=None, weak=None):
    """Hermitian charge: colour diag4 on 4-sectors (minus on conjugate sectors), or weak diag2 on the sectors of
    the given weak type (minus on conjugate sectors)."""
    X = np.zeros((N, N), complex)
    for s in SECT:
        sg = -1 if CONJ[s] else 1
        if diag4 is not None:
            X += embed(s, sg * np.kron(np.diag(diag4), I2))
        if diag2 is not None and WEAK[s] == weak:
            X += embed(s, sg * np.kron(I4, np.diag(diag2)))
    return X


BL = charge_from(diag4=[1 / 3, 1 / 3, 1 / 3, -1])
T3R = charge_from(diag2=[0.5, -0.5], weak='r')
T3L = charge_from(diag2=[0.5, -0.5], weak='l')
Y = T3R + BL / 2
T8 = charge_from(diag4=[1, 1, -2, 0])
T3c = charge_from(diag4=[1, -1, 0, 0])
assert np.allclose(Jop(Y), -Y) and np.allclose(Jop(chiP), -chiP)


def sm_anomalies(gamma):
    P = (EYE + gamma) / 2
    tr = lambda X: float(np.real(np.trace(P @ X)))
    return dict(SU3cubed=round(tr(T8 @ T8 @ T8), 6), SU3sqY=round(tr(Y @ T3c @ T3c), 6),
                SU2sqY=round(tr(Y @ T3L @ T3L), 6), Ycubed=round(tr(Y @ Y @ Y), 6), gravY=round(tr(Y), 6))


out('SM anomalies, record gradings (sanity): gamma_F', sm_anomalies(gF), '; chi_+', sm_anomalies(chiP))

# ---------------------------------------------------------------- (b) gradings commuting only with E
out('\n(b) J-odd self-adjoint involutions in the joint commutant of E and E^o (E = E_z at the nu_R line)')
for split in ('Pi_C', 'Pi_F'):
    A = block_algebra(split, dict(zip('clr', 'PPP')))
    E = commutant_in(A, Dnu, 'E')
    # joint commutant of E, E^o: exact, from a basis of E and E^o (complex-linear null space)
    Ms = np.vstack([np.kron(np.eye(N), X) - np.kron(X.T, np.eye(N)) for X in [rcombo(E) for _ in range(4)]
                    + [opp(rcombo(E)) for _ in range(4)]])
    u, s, vt = np.linalg.svd(Ms, full_matrices=False)
    r = rank_tol(s, 'jc')
    Cbasis = [vt[k].conj().reshape(N, N, order='F') for k in range(r, N * N)]   # column-major vec convention
    ok_full = all(np.allclose(X @ e, e @ X, atol=1e-9) and np.allclose(X @ opp(e), opp(e) @ X, atol=1e-9)
                  for X in Cbasis for e in E[::9])
    # candidate gradings: diagonal sign patterns on L, R-perp, z (Lb, Rb-perp, Jz by J-oddness), plus a search for
    # non-diagonal J-odd involutions in the commutant on span{z, Jz}
    zv, Jzv = z_nu, Jvec(z_nu)
    Pz, PJz = np.outer(zv, zv.conj()), np.outer(Jzv, Jzv.conj())
    Rperp, Rbperp = PS_['R'] - Pz, PS_['Rb'] - PJz
    found = []
    for sL, sR, sz in itertools.product([1, -1], repeat=3):
        G = sL * (PS_['L'] - PS_['Lb']) + sR * (Rperp - Rbperp) + sz * (Pz - PJz)
        incomm = all(np.allclose(G @ e, e @ G) for e in E[::5])
        found.append(((sL, sR, sz), G, incomm, np.allclose(Jop(G), -G)))
    # general J-odd Hermitian elements of the commutant restricted to span{z, Jz}
    W = np.stack([zv, Jzv], axis=1)
    sub = [W.conj().T @ X @ W for X in Cbasis]
    herm_jodd = []
    for X in Cbasis:
        H = (X + X.conj().T) / 2
        H = (H - Jop(H)) / 2
        herm_jodd.append(W.conj().T @ H @ W)
    dim_zz = orth_rows([np.concatenate([h.real.ravel(), h.imag.ravel()]) for h in herm_jodd], 'zz').shape[0]
    out(f'   {split} PPP: joint commutant complex dim {len(Cbasis)} (verified on a basis sample: {ok_full}); real dim of '
        f'its J-odd Hermitian part on span(z, Jz): {dim_zz} (1 = only diag(1,-1) multiples)')
    kin_cache = {}
    for (sg, G, incomm, jodd) in found:
        if not (incomm and jodd):
            out(f'     signs {sg}: commutes with E {incomm}, J-odd {jodd} -- skipped')
            continue
        dg = np.real(np.diag(G))
        key = tuple(np.round(dg * np.sign(dg[0]), 3))          # gamma and -gamma share the kinematic space
        if key not in kin_cache:
            kin_cache[key] = kinematic(G, 'kinb')
        F = first_order(kin_cache[key], E, 'FEb')
        Yq = brank(F, Pq @ Ps, Pd @ Pq, 'Yqb')
        YqC = brank(col_space(F, 'colb'), Pq @ Ps, Pd @ Pq, 'Yqcb')
        name = {(1, -1, -1): 'gamma_F', (1, 1, 1): 'chi_+', (-1, 1, 1): '-gamma_F', (-1, -1, -1): '-chi_+'}.get(sg, '')
        out(f'     signs (L, R-perp, z) = {sg} {name:8s}: F_E {len(F)}, Y_q {Yq}, colour-invariant Y_q {YqC}; '
            f'SM anomalies {sm_anomalies(G)}')

# ---------------------------------------------------------------- (c) beyond first order
out('\n(c) Fluctuations of a generic colour-invariant first-order vacuum (gamma_F): does a quark block appear?')
KINF = kinematic(gF, 'kinF')


def span_products(sample, batch=80, tag='span'):
    """orthonormal rows spanning the real span of the random samples; stops when a whole batch adds nothing."""
    Q = np.zeros((0, 2 * N * N))
    while True:
        R0 = np.array([rv(sample()) for _ in range(batch)])
        scale = max(1.0, float(np.max(np.linalg.norm(R0, axis=1))))
        R = R0 - (R0 @ Q.T) @ Q if Q.shape[0] else R0
        u, s, vt = np.linalg.svd(R, full_matrices=False)
        k = int(np.sum(s > 1e-8 * scale))
        GAPS.append((tag, (s[k - 1] / s[k]) if 0 < k < s.size and s[k] > 0 else np.inf))
        if k == 0:
            return Q
        new = vt[:k]
        new = new - (new @ Q.T) @ Q if Q.shape[0] else new
        new = np.linalg.qr(new.T)[0].T
        Q = np.vstack([Q, new])


def phys(X):
    X = (X + X.conj().T) / 2
    return (X + Jop(X)) / 2


for split, ew in (('Pi_F', 'PPP'), ('Pi_C', 'PPA'), ('Pi_C', 'PAP'), ('Pi_C', 'PPP')):
    A = block_algebra(split, dict(zip('clr', ew)))
    Ahat = [Jop(a) for a in A]
    E = commutant_in(A, Dnu, 'Ec')
    F = first_order(KINF, E, 'FEc')
    FC = col_space(F, 'colc')
    D = rcombo(FC) if len(FC) else rcombo(F)

    def s1():
        a, b = rcombo(A), rcombo(A)
        return a @ (D @ b - b @ D)
    O1 = span_products(s1, tag='O1')
    O1m = [mv(v) for v in O1]

    def s2():
        w, bh = rcombo(O1m), rcombo(Ahat)
        return rcombo(Ahat) @ (w @ bh - bh @ w)
    O2 = span_products(s2, tag='O2')
    res = {}
    for nm, Q in (('Omega1', O1), ('Omega2', O2)):
        mats = [mv(v) for v in Q]
        qb = brank(mats, Pq @ Ps, Pd @ Pq, 'qb') if mats else 0
        ph = orth_rows([rv(phys(X)) for X in mats], 'ph') if mats else np.zeros((0, 2 * N * N))
        phm = [mv(v) for v in ph]
        phc = col_space(np.array(phm), 'phc') if phm else []
        qbc = brank(list(phc), Pq @ Ps, Pd @ Pq, 'qbc') if len(phc) else 0
        res[nm] = (Q.shape[0], qb, len(phm), len(phc), qbc)
    out(f'   {split} {ew}: F_E {len(F)} (colour-invariant {len(FC)}); Omega^1: dim {res["Omega1"][0]}, quark-block '
        f'real dim {res["Omega1"][1]}, physical colour-invariant fields {res["Omega1"][3]} with quark block '
        f'{res["Omega1"][4]}; Omega^2: dim {res["Omega2"][0]}, quark-block real dim {res["Omega2"][1]}, physical '
        f'colour-invariant fields {res["Omega2"][3]} with quark block {res["Omega2"][4]}   [{time.time() - T0:.0f} s]')

# ---------------------------------------------------------------- (f) the extra u(1) on the Cartan split
out('\n(f) The u(1) i chi_+ that trace unimodularity leaves in g^0 on Pi_F PAA: anomalies of {gamma = +1}')
Q = chiP.copy()                                       # Hermitian charge of i chi_+ (fermion number F)
for gname, G in (('gamma_F', gF), ('chi_+', chiP)):
    P = (EYE + G) / 2
    tr = lambda X: float(np.real(np.trace(P @ X)))
    out(f'   {gname}: Tr Q^3 = {tr(Q @ Q @ Q):.3f}; Tr Q = {tr(Q):.3f}; Tr Q T3L^2 = {tr(Q @ T3L @ T3L):.3f}; '
        f'Tr Q T3R^2 = {tr(Q @ T3R @ T3R):.3f}; Tr Q T3c^2 = {tr(Q @ T3c @ T3c):.3f}; Tr Q Y^2 = {tr(Q @ Y @ Y):.3f}')


# ---------------------------------------------------------------- (R1) unbroken gauge algebra at a vacuum
def g0_of(basis):
    U = [mv(v) for v in orth_rows([rv((a - a.conj().T) / 2) for a in basis], 'u')]
    C = null_coeffs(np.array([[np.trace(x).imag for x in U]]), 'tr')
    U0 = [sum(C[k, m] * U[k] for k in range(len(U))) for m in range(C.shape[1])]
    return [mv(v) for v in orth_rows([rv(x + Jop(x)) for x in U0], 'g0')]


def derived_dim(G):
    if len(G) < 2:
        return 0
    return orth_rows([rv(G[i] @ G[j] - G[j] @ G[i]) for i in range(len(G)) for j in range(i + 1, len(G))], 'dd').shape[0]


out('\n(R1) Unbroken gauge algebra {X in g^0 : [X, D_z] = 0 = [X, D]} at one generic colour-invariant first-order D,')
out('     the same D for K_F and the survivor (their colour-invariant first-order spaces coincide)')
A_KF = block_algebra('Pi_C', dict(zip('clr', 'PAA')))
FC_KF = col_space(first_order(KINF, commutant_in(A_KF, Dnu, 'Er1'), 'FEr1'), 'colr1')
Dv = rcombo(FC_KF)
Dv = Pd @ Dv @ Ps + Ps @ Dv @ Pd                      # Dirac (doublet <-> singlet) part: T_q (x) 1_3 + T_l
Dv = Dv + 0.7 * Dnu                                   # plus the nu_R Majorana line
for split, ew in (('Pi_C', 'PAA'), ('Pi_C', 'PPP')):
    A = block_algebra(split, dict(zip('clr', ew)))
    E = commutant_in(A, Dnu, 'Er1b')
    F = first_order(KINF, E, 'FEr1b')
    inF = orth_rows([rv(X) for X in F], 'inF')
    v = rv(Dv - 0.7 * Dnu)
    member = bool(np.linalg.norm(v - inF.T @ (inF @ v)) < 1e-8 * np.linalg.norm(v))
    G0 = g0_of(A)
    St = commutant_in(G0, Dv, 'stab vac')
    dS = derived_dim(St)
    out(f'   {split} {ew}: Dirac part of the vacuum lies in F_E: {member}; dim g^0 {len(G0)}; unbroken algebra dim '
        f'{len(St)}, derived dim {dS}   [{time.time() - T0:.0f} s]')

# ---------------------------------------------------------------- (g) Tier O on the survivor at a rank-two line
out('\n(g) Survivor (Pi_C PPP, gamma_F) at a rank-two vacuum line, where D5 does not select')
A = block_algebra('Pi_C', dict(zip('clr', 'PPP')))
z2 = np.zeros(N, complex)
z2[idx('R', 3, 0)], z2[idx('R', 2, 1)] = 1 / np.sqrt(2), 1 / np.sqrt(2)
E2 = commutant_in(A, Dline(z2), 'E2g')
F2 = first_order(KINF, E2, 'F2g')
out(f'   dim E_z {len(E2)}; F_E {len(F2)}; Y_q (k-based projectors) {brank(F2, Pq @ Ps, Pd @ Pq, "Yq2")}')

out(f'\n{len(GAPS)} rank decisions; smallest gap {min(g for _, g in GAPS):.2e}; below 1e6: '
    f'{sum(1 for _, g in GAPS if g < 1e6)}; total {time.time() - T0:.0f} s')

"""ref_psg_check.py -- referee checks for Test PSG (own construction; nothing imported from PSG/psg_common.py).

Construction: C^8 = C^4 (x) C^2 (colour (x) weak-R), index 2i + a.  su(4): 15 antihermitian i lambda/2 (generalised
Gell-Mann, -tr_4 X Y = delta/2); su(2)_R: i sigma/2.  PS acts on H in Sym^2(C^8) by dH_a = w_a H + H w_a^T.
Canonical vector mass^2 (derived in the referee report from the a4 of Gamma_F = (1/8) Tr_H f(D^2): kinetic (k/12) F^2,
mass (1/2) A.N.A, N_ab = Re tr(dH_a dH_b^dag), k = -tr_32 T^2 = 4):  M_V^2 = (3/k) N = (3/4) N.
 (A) spectra of M_V^2 at D5, E, S8, the Pf != 0 sextet (unit norm) against REPORT C3;
 (B) the exact two-competitor certificate: A = sum_k F(m_k), B = 3 sum_mu F(mu); eta coefficient B(E)-B(D5) [units M]
     and w_S8 = -(A(S8)-A(D5))/(B(S8)-B(D5)) for f in {e^-u, (1+u)^-3, the C-infinity step} and M in
     {1e-6, 3e-4, 1e-2, 0.3}; F of the step by my own quadrature of the REPORT's step definition;
 (C) a4: w_S8 -> -7/54 and the bounded edge of tr G^2 + 3 w tr M_V^4 from the unit-norm spectra;
 (D) C4 by Gilkey's a4 with my own gamma basis and generators, and the health edge -2/(11 C_A), with form factors
     pi_f = 4 int a f(aq), pi_V = int (3/2 + 2a) f(aq) (a = xi(1-xi)) on [0, 4M]; induced coefficients at w_stat;
 (E) dimension of PS-invariant (2,2) quartics on Sym^2(C^8) by a different method: joint Casimir eigenvalues of
     su(4) and su(2) on S^2(V), V = Sym^2(C^8) (666-dim): multiplicities m_i, dim = sum m_i^2.
Writes ref_psg_check_output.txt.
"""
import os
import itertools
import numpy as np
from scipy.integrate import quad

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []


def log(s=''):
    print(s, flush=True)
    OUT.append(s)


def gellmann(n):
    """generalised Gell-Mann matrices lambda (Hermitian, tr lambda_a lambda_b = 2 delta)."""
    L = []
    for i in range(n):
        for j in range(i + 1, n):
            S = np.zeros((n, n), complex)
            S[i, j] = S[j, i] = 1
            L.append(S)
            A = np.zeros((n, n), complex)
            A[i, j], A[j, i] = -1j, 1j
            L.append(A)
    for k in range(1, n):
        d = np.zeros(n)
        d[:k] = 1
        d[k] = -k
        L.append(np.diag(d) * np.sqrt(2.0 / (k * (k + 1))) + 0j)
    return L


su4 = [0.5j * l for l in gellmann(4)]
su2 = [0.5j * l for l in gellmann(2)]
W = [np.kron(x, np.eye(2)) for x in su4] + [np.kron(np.eye(4), y) for y in su2]   # 18 generators on C^8
Warr = np.array(W)


def Nmat(H):
    dH = np.einsum('aij,jk->aik', Warr, H) + np.einsum('ij,akj->aik', H, Warr)
    return np.real(np.einsum('aij,bij->ab', dH, dH.conj()))


def MV2(H):
    return 0.75 * Nmat(H)


def e(i, n):
    v = np.zeros(n, complex)
    v[i] = 1
    return v


# reference points; colour index i (lepton = 3 here), weak a (0 = up/nu, 1 = down/e)
c = [e(i, 4) for i in range(4)]
up, dn = e(0, 2), e(1, 2)
vD5 = np.kron(c[3], up)
H = {'D5': np.outer(vD5, vD5)}
wE = (np.kron(c[3], up) + np.kron(c[0], dn)) / np.sqrt(2)
H['E'] = np.outer(wE, wE)
H['S8'] = np.eye(8, dtype=complex) / np.sqrt(8)
A = np.zeros((4, 4), complex)
A[0, 1], A[1, 0], A[2, 3], A[3, 2] = 1, -1, 1, -1
eps2 = np.array([[0, 1], [-1, 0]], complex)
Hs = np.kron(A, eps2)
H['sextet Pf!=0'] = Hs / np.linalg.norm(Hs)
log('(A) canonical M_V^2 = (3/4) N spectra at unit norm (own generators)')
spec = {}
for k_, h in H.items():
    assert abs(np.linalg.norm(h) - 1) < 1e-12 and np.allclose(h, h.T)
    mu = np.sort(np.linalg.eigvalsh(MV2(h)))[::-1]
    mu[np.abs(mu) < 1e-13] = 0
    spec[k_] = mu
    vals, cnt = np.unique(np.round(mu, 10), return_counts=True)
    log(f'    {k_:14s}: ' + ' + '.join(f'{n} x {v:.6f}' for v, n in zip(vals[::-1], cnt[::-1]) if v != 0) +
        f'  (tr {mu.sum():.6f}, tr M^4 {np.sum(mu ** 2):.6f}; Takagi^2 {np.round(np.sort(np.linalg.eigvalsh(h @ h.conj().T))[::-1][:3], 6)})')
log('    REPORT C3: D5 8x0.375 + 1x1.875 (tr 4.875, trM^4 4.640625); S8 9x0.375 + 2x0.75 (4.875, 2.390625);')
log('               Pf!=0 sextet 5x0.375 (1.875); E tr 4.125, trM^4 2.109375')

# ------------------------------------------------------------------------------------------- (B) certificate
log('')
log('(B) exact certificate: A = sum_k F(m_k), B = 3 sum_mu F(mu) at norm M (Lambda = 1)')


def _h(x):
    return np.exp(-1.0 / x) if x > 0 else 0.0


def f_step(u):          # the REPORT's step (psg_common l.193-199 definition, re-typed): f = 1 on [0,0.5], 0 beyond 1.5
    x = (1.5 - u) / 1.0
    if x >= 1:
        return 1.0
    if x <= 0:
        return 0.0
    return _h(x) / (_h(x) + _h(1 - x))


def F_step(m):
    if m >= 1.5:
        return 0.0
    lo = max(m, 0.5)
    val = quad(lambda v: (v - m) * f_step(v), lo, 1.5, epsabs=1e-16, epsrel=1e-14, limit=200)[0]
    if m < 0.5:
        val += (0.5 - m) ** 2 / 2          # f = 1 on [m, 0.5]
    return val


Fs = {'exp': lambda m: np.exp(-m), 'cubic': lambda m: 0.5 / (1 + m), 'step': np.vectorize(F_step)}
f2s = {'exp': 1.0, 'cubic': 0.5, 'step': quad(f_step, 0, 1.5, epsabs=1e-16, epsrel=1e-14)[0]}
tak = {k_: np.clip(np.sort(np.linalg.eigvalsh(h @ h.conj().T))[::-1], 0, None) for k_, h in H.items()}
rep_eta = {('exp', 1e-6): 2.249996, ('exp', 3e-4): 2.248861, ('exp', 1e-2): 2.212312, ('exp', 0.3): 1.330066,
           ('cubic', 1e-6): 1.124996, ('cubic', 3e-4): 1.123862, ('cubic', 1e-2): 1.087861, ('cubic', 0.3): 0.454046,
           ('step', 1e-6): 2.249996, ('step', 3e-4): 2.248861, ('step', 1e-2): 2.212031, ('step', 0.3): 1.110938}
rep_wS8 = {('exp', 1e-6): -0.129630, ('exp', 3e-4): -0.129648, ('exp', 1e-2): -0.130238, ('exp', 0.3): -0.148501,
           ('cubic', 1e-6): -0.129630, ('cubic', 3e-4): -0.129684, ('cubic', 1e-2): -0.131446, ('cubic', 0.3): -0.179426,
           ('step', 1e-6): -0.129630, ('step', 3e-4): -0.129630, ('step', 1e-2): -0.129630, ('step', 0.3): -0.129630}
log('    cutoff  M       B(E)-B(D5) [M]  (REPORT)      w_S8       (REPORT)    A(S8)-A(D5)   B(S8)-B(D5)   cert. W_D5')
allok = True
for cut in ('exp', 'cubic', 'step'):
    F = Fs[cut]
    for M in (1e-6, 3e-4, 1e-2, 0.3):
        def AB(k_):
            if cut == 'step':
                # F_step is quadratic (exact) below 0.5: subtract the constant and linear parts analytically for precision
                pass
            m = M * tak[k_]
            mu = M * spec[k_]
            return np.sum(F(m)), 3 * np.sum(F(mu))
        # differences computed via F(m) - F(0) to keep precision at small M
        def dsum(vals_a, vals_b):
            return np.sum(F(vals_a) - F(0.0)) - np.sum(F(vals_b) - F(0.0))
        if cut != 'step':
            Fd = lambda x: F(x) - F(0.0)
        else:
            F0 = F_step(0.0)
            Fd = lambda x: np.array([F_step(v) - F0 for v in np.atleast_1d(x)])
        dB_E = 3 * (np.sum(Fd(M * spec['E'])) - np.sum(Fd(M * spec['D5'])))
        dA_S8 = np.sum(Fd(M * tak['S8'])) - np.sum(Fd(M * tak['D5']))
        dB_S8 = 3 * (np.sum(Fd(M * spec['S8'])) - np.sum(Fd(M * spec['D5'])))
        # small-M precision: for exp and cubic use series-safe expm1 forms
        if cut == 'exp':
            Fd2 = lambda x: np.expm1(-x)
            dB_E = 3 * (np.sum(Fd2(M * spec['E'])) - np.sum(Fd2(M * spec['D5'])))
            dA_S8 = np.sum(Fd2(M * tak['S8'])) - np.sum(Fd2(M * tak['D5']))
            dB_S8 = 3 * (np.sum(Fd2(M * spec['S8'])) - np.sum(Fd2(M * spec['D5'])))
        if cut == 'cubic':
            Fd2 = lambda x: -0.5 * x / (1 + x)
            dB_E = 3 * (np.sum(Fd2(M * spec['E'])) - np.sum(Fd2(M * spec['D5'])))
            dA_S8 = np.sum(Fd2(M * tak['S8'])) - np.sum(Fd2(M * tak['D5']))
            dB_S8 = 3 * (np.sum(Fd2(M * spec['S8'])) - np.sum(Fd2(M * spec['D5'])))
        wS8 = -dA_S8 / dB_S8
        empty = (dB_E > 0) and (wS8 < 0) and (dA_S8 < 0) and (dB_S8 < 0)
        allok &= empty
        log(f'    {cut:6s}  {M:<7g} {dB_E / M:+.6f}  ({rep_eta[(cut, M)]:+.6f})   {wS8:+.6f}  ({rep_wS8[(cut, M)]:+.6f})  '
            f'{dA_S8:+.3e}  {dB_S8:+.3e}  {"EMPTY" if empty else "NOT EMPTY"}')
log(f'    [{"PASS" if allok else "FAIL"}] eta = w (B(E)-B(D5)) with B(E)-B(D5) > 0 and w_S8 < 0 in all 12 blocks => '
    'W_D5 = {w > 0} cap {w < w_S8} = empty')
log(f'    small-M: B(E)-B(D5) -> 3 f2 (trMV2(D5) - trMV2(E)) M = 3 f2 x {spec["D5"].sum() - spec["E"].sum():.4f} M '
    f'= {3 * spec["D5"].sum() - 3 * spec["E"].sum():.4f} f2 M; f2 = 1, 1/2, {f2s["step"]:.6f} (step) -- an a2-level (tr M_V^2) effect')

# ------------------------------------------------------------------------------------------- (C) a4
log('')
trG2 = {k_: float(np.sum(tak[k_] ** 2)) for k_ in tak}
trM4 = {k_: float(np.sum(spec[k_] ** 2)) for k_ in spec}
wS8_a4 = -(trG2['S8'] - trG2['D5']) / (3 * (trM4['S8'] - trM4['D5']))
w_bnd = -trG2['D5'] / (3 * trM4['D5'])
log(f'(C) a4 quartic tr G^2 + 3 w tr M_V^4 (unit norm): trG^2 D5 {trG2["D5"]:.6f}, S8 {trG2["S8"]:.6f}; trM^4 D5 '
    f'{trM4["D5"]:.6f}, S8 {trM4["S8"]:.6f}, E {trM4["E"]:.6f}')
log(f'    D5 below S8 iff w < {wS8_a4:.6f} (-7/54 = {-7 / 54:.6f}); Q_w(D5) > 0 iff w > {w_bnd:.6f} (REPORT -0.071829)')

# ------------------------------------------------------------------------------------------- (D) C4 and health
log('')
log('(D) C4 by Gilkey a4 = tr(E^2/2 + Omega^2/12) with my own gamma basis (chiral) and generators')
rng = np.random.default_rng(5)
s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)
Z2 = np.zeros((2, 2))
# Euclidean chiral basis: gamma_k = [[0, -i s_k],[i s_k, 0]], gamma_4 = [[0, 1],[1, 0]]
gam = [np.block([[Z2, -1j * s], [1j * s, Z2]]) for s in (s1, s2, s3)] + [np.block([[Z2, np.eye(2)], [np.eye(2), Z2]])]
assert all(np.allclose(gam[m] @ gam[n] + gam[n] @ gam[m], 2 * (m == n) * np.eye(4)) for m in range(4) for n in range(4))


def struct(gens):
    n = len(gens)
    # f_abc via [T_a, T_b] = f_abc T_c  with orthogonality -tr(T_a T_b) = (1/2) delta
    fabc = np.zeros((n, n, n))
    for a_ in range(n):
        for b_ in range(n):
            com = gens[a_] @ gens[b_] - gens[b_] @ gens[a_]
            for c_ in range(n):
                fabc[a_, b_, c_] = np.real(-2 * np.trace(com @ gens[c_]))
    return fabc


for nm, gens in (('SU(2)', su2), ('SU(3)', [0.5j * l for l in gellmann(3)]), ('SU(4)', su4)):
    n = len(gens)
    fabc = struct(gens)
    adj = [fabc[a_].T for a_ in range(n)]           # (ad T_a)_cb = f_abc ; adjoint rep matrices (real antisymmetric)
    CA = -np.trace(adj[0] @ adj[0])
    TF = -np.trace(gens[0] @ gens[0]).real
    Fa = rng.normal(size=(4, 4, n))
    Fa = Fa - Fa.transpose(1, 0, 2)
    F2 = np.sum(Fa ** 2)
    Ff = lambda m, v: sum(Fa[m, v, a_] * gens[a_] for a_ in range(n))
    Fad = lambda m, v: sum(Fa[m, v, a_] * adj[a_] for a_ in range(n))
    E = 0.5 * sum(np.kron(gam[m] @ gam[v], Ff(m, v)) for m in range(4) for v in range(4))
    aD = np.real(0.5 * np.trace(E @ E) + sum(4 * np.trace(Ff(m, v) @ Ff(m, v)) for m in range(4) for v in range(4)) / 12) / F2
    Ev = np.zeros((4 * n, 4 * n))
    for m in range(4):
        for v in range(4):
            Ev[m * n:(m + 1) * n, v * n:(v + 1) * n] = 2 * Fad(m, v)
    aV = (0.5 * np.trace(Ev @ Ev) + sum(4 * np.trace(Fad(m, v) @ Fad(m, v)) for m in range(4) for v in range(4)) / 12) / F2
    aG = sum(np.trace(Fad(m, v) @ Fad(m, v)) for m in range(4) for v in range(4)) / 12 / F2
    ferm, vec = 0.5 * aD, -0.5 * aV + 1.0 * aG
    log(f'    {nm}: C_A {CA:.4f}, T_F {TF:.4f}; a4 Dirac {aD:.6f} (2/3 T_F), vector {aV:.6f} (5/3 C_A), ghost {aG:.6f} '
        f'(-1/12 C_A); weighted ratio {vec / ferm:+.6f} vs -(11/3)C_A/((4/3)T_F) = {-(11 / 3) * CA / ((4 / 3) * TF):+.6f}')
log('    statistics weights (proper time, log det): Dirac -log det D = +(1/2) Tr f(D^2); real vector +(1/2) log det -> -1/2;')
log('    complex ghost -log det -> +1.  Majorana (Pfaffian) fermion: one F per Takagi value; real boson mode: -(1/2) F.')
log('    So w_stat = -1/2 relative to Gamma_F = (1/8) Tr_H f(D^2) = sum_k F(m_k)/16pi^2 (the REPORT\'s normalisation).')
log('    Robustness: relative to the RAW trace Tr_H f(D^2) (8x Gamma_F) the same boson weight is -1/16; then SU(4) at q=0:')
log(f'      1/3 - (1/16)(11/6)(4) = {1 / 3 - (1 / 16) * (11 / 6) * 4:+.4f} < 0 (still a ghost); W_D5 is empty for every w anyway.')


def pif(f, q):
    return quad(lambda x: 4 * x * (1 - x) * f(x * (1 - x) * q), 0, 1, epsabs=1e-15, epsrel=1e-13)[0]


def piV(f, q):
    return quad(lambda x: (1.5 + 2 * x * (1 - x)) * f(x * (1 - x) * q), 0, 1, epsabs=1e-15, epsrel=1e-13)[0]


fs = {'exp': lambda u: np.exp(-u), 'cubic': lambda u: (1 + u) ** -3, 'step': f_step}
rep_h = {('exp', 0.3): -0.043915, ('cubic', 0.3): -0.041273, ('step', 0.3): -0.045455, ('exp', 1e-2): -0.045405,
         ('cubic', 1e-2): -0.045306}
log(f'    health edge at q = 0: w > -(1/2)(2/3)/(C_A 11/6) = -2/(11 C_A): SU(4) {-2 / 44:.6f}, SU(2) {-2 / 22:.6f}')
for (cut, M), rv in rep_h.items():
    qs = np.linspace(0, 4 * M, 401)
    edge = max(-0.5 * pif(fs[cut], q) / (4 * piV(fs[cut], q)) for q in qs)
    log(f'    {cut:5s} M={M:<5g}: SU(4) edge with form factors on [0,4M] = {edge:.6f} (REPORT {rv:.6f})')
for G_, CA in (('SU(4)', 4), ('SU(2)', 2)):
    log(f'    at w_stat: {G_} (1/2)(2/3) + (-1/2) C_A (11/6) = {1 / 3 - 0.5 * CA * 11 / 6:+.6f}')

# ------------------------------------------------------------------------------------------- (E) quartic count
log('')
log('(E) dim of PS-invariant (2,2) quartics = dim Hom_PS(S^2 V, S^2 V) = sum m_i^2, by joint Casimirs on S^2 V')
# V = Sym^2(C^8): orthonormal basis
VB = []
for i in range(8):
    for j in range(i, 8):
        Mm = np.zeros((8, 8), complex)
        if i == j:
            Mm[i, i] = 1
        else:
            Mm[i, j] = Mm[j, i] = 1 / np.sqrt(2)
        VB.append(Mm)
VB = np.array(VB)
dV = len(VB)
rhoV = []
for w_ in W:
    R_ = np.zeros((dV, dV), complex)
    for l in range(dV):
        img = w_ @ VB[l] + VB[l] @ w_.T
        R_[:, l] = np.einsum('kij,ij->k', VB.conj(), img)
    rhoV.append(R_)
# S^2 V basis: e_i e_j (i <= j), orthonormalised; the action X -> X (x) 1 + 1 (x) X restricted
pairs = [(i, j) for i in range(dV) for j in range(i, dV)]
dS = len(pairs)
idx = {p: n for n, p in enumerate(pairs)}


# simpler and safe: build S^2 V numerically as the symmetric subspace of V (x) V with an explicit isometry
Psym = []
for (i, j) in pairs:
    v = np.zeros(dV * dV)
    if i == j:
        v[i * dV + i] = 1.0
    else:
        v[i * dV + j] = v[j * dV + i] = 1 / np.sqrt(2)
    Psym.append(v)
Psym = np.array(Psym).T          # (dV^2) x dS isometry
I_V = np.eye(dV)
cas4 = np.zeros((dS, dS), complex)
cas2 = np.zeros((dS, dS), complex)
for a_, R_ in enumerate(rhoV):
    # restrict R (x) 1 + 1 (x) R to the symmetric subspace without forming the 1296^2... dV^2 = 1296: fine
    X = np.kron(R_, I_V) + np.kron(I_V, R_)
    Xs = Psym.T @ X @ Psym
    if a_ < 15:
        cas4 += Xs @ Xs
    else:
        cas2 += Xs @ Xs
cas4 = -0.5 * (cas4 + cas4.conj().T)
cas2 = -0.5 * (cas2 + cas2.conj().T)
log(f'    [cas4, cas2] = {np.max(np.abs(cas4 @ cas2 - cas2 @ cas4)):.1e}; dim S^2 V = {dS}')
Mix = cas4 + np.pi * cas2
ev, U = np.linalg.eigh(Mix)
e4 = np.real(np.einsum('ki,kl,li->i', U.conj(), cas4, U))
e2 = np.real(np.einsum('ki,kl,li->i', U.conj(), cas2, U))
keys = {}
for a4_, a2_ in zip(np.round(e4, 6), np.round(e2, 6)):
    keys[(a4_, a2_)] = keys.get((a4_, a2_), 0) + 1
# SU(4) irreps by Casimir (T = 1/2 normalisation): 1:0, 15:4, 20':6, 35:12 (?), 45:8 ... identify by dimension
cas_su4 = {1: 0.0, 15: 4.0, 20: 6.0, 35: 12.0, 45: 8.0, 10: 4.5, 6: 2.5}
cas_su2 = {1: 0.0, 3: 2.0, 5: 6.0}
total = 0
log('    (C_su4, C_su2): states -> irrep (dim) and multiplicity')
for (a4_, a2_), nst in sorted(keys.items()):
    d4 = [d for d, cv in cas_su4.items() if abs(cv - a4_) < 1e-4 and d not in (10, 6)]
    d2 = [d for d, cv in cas_su2.items() if abs(cv - a2_) < 1e-4]
    if len(d4) != 1 or len(d2) != 1:
        log(f'      ({a4_}, {a2_}): {nst} states -- unidentified')
        continue
    mult = nst / (d4[0] * d2[0])
    total += mult ** 2
    log(f'      ({a4_:.4f}, {a2_:.4f}): {nst:4d} states = {mult:.0f} x ({d4[0]},{d2[0]})')
log(f'    sum m_i^2 = {total:.0f}  (REPORT PSG-2: 13)')

with open(os.path.join(HERE, 'ref_psg_check_output.txt'), 'w') as fh:
    fh.write('\n'.join(OUT) + '\n')

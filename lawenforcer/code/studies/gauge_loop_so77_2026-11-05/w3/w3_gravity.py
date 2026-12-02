"""W3 C2(i), C2(ii) and C3: the linearised gravitational sector of class N (protocol working/W3_PROTOCOL.txt, frozen
17d2daec...4ae6). Unitary gauge: e^I_mu = 0, theta = theta0. Mostly-minus metric eta = diag(+,-,-,-).

Method. The second-order Lagrangian is a sum of terms, each a product of two first-order quantities, so it is exactly
quadratic in v = (fields, first derivatives). Each term's matrix Q_term is obtained by exact polarisation of a
vectorised evaluator; the coupling constants multiply these matrices linearly:
  Q = s_P M^2 Q_pal + M^2 (t1 Q_t1 + t2 Q_t2 + t3 Q_t3 + tV Q_tV) + f^2 Q_sig + kL Q_kL + kP Q_kP.
  Palatini  (1/2)[ (|e| e^mu_a e^nu_b)^(1) F1^{ab}_{mu nu} + delta^mu_a delta^nu_b F2^{ab}_{mu nu} ]
  torsion   T_lmn T^lmn, T_lmn T^mln, T^l_lm T_n^nm (plane part); G_II T^I_mn T^I^mn (internal part)
  sigma     -(1/16) tr([w_mu, theta0][w^mu, theta0])
  YM        -(1/4) tr(F1_mn F1^mn) restricted to the Lorentz block (kL) or to the mixed blocks (kP)
In momentum space M(k) = T(k)^dag Q T(k), with d -> -i k. A healthy scalar has M = k^2 - m^2: a pole is healthy iff
d lambda / d k^2 > 0 along its null vector, and a tachyon if it sits at k^2 < 0. The overall sign s_P of the Palatini
term is a convention fixed by requiring a healthy graviton (C2(ii)); everything else is evaluated with that s_P.
Run 1 of the first, unvectorised version was stopped after 10 min with no output read (performance only)."""
import sys, json, itertools
import numpy as np
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
eta = np.array([1, -1, -1, -1] + [1] * 6 + [-1] * 4, float); E14 = np.diag(eta); e4 = eta[:4]
def gen(A, B):
    X = np.zeros((14, 14)); X[A, B] = 1.0; X[B, A] = -eta[A] * eta[B]; return X
th0 = np.diag([0.] * 4 + [1.] * 6 + [-1.] * 4)
D4 = np.eye(4)

class Sector:
    def __init__(self, fields):
        self.f = fields; self.n = n = len(fields)
        self.Ph = np.zeros((n, 4, 4)); self.GW = np.zeros((n, 4, 14, 14))
        for i, fl in enumerate(fields):
            if fl[0] == 'h': self.Ph[i, fl[1], fl[2]] = 1.0
            else: self.GW[i, fl[3]] = gen(fl[1], fl[2])
    def lin(self, v):
        n = self.n; phi = v[:n]; d = v[n:].reshape(4, n)
        H = np.einsum('i,iam->am', phi, self.Ph); dH = np.einsum('ni,iam->nam', d, self.Ph)
        W = np.einsum('i,imAB->mAB', phi, self.GW); dW = np.einsum('ni,imAB->nmAB', d, self.GW)
        return H, dH, W, dW

def terms(sec, v):
    H, dH, W, dW = sec.lin(v)
    F1 = dW - dW.transpose(1, 0, 2, 3)                                   # F1[m,n] = d_m W_n - d_n W_m
    F2 = np.einsum('mAC,nCB->mnAB', W, W) - np.einsum('nAC,mCB->mnAB', W, W)
    F1u = F1 @ E14; F2u = F2 @ E14
    trH = np.trace(H); Hi = H                                             # e^mu_a = delta - H[mu, a] at first order
    F1p = F1u[:, :, :4, :4]
    pal = sum(F2u[m, n, m, n] for m in range(4) for n in range(4) if m != n)
    pal += trH * sum(F1p[m, n, m, n] for m in range(4) for n in range(4))
    pal -= np.einsum('ma,mnan->', Hi, F1p) + np.einsum('nb,mnmb->', Hi, F1p)
    pal *= 0.5
    T = W.transpose(1, 0, 2)[:, :, :4].copy()                             # T0[A, m, n] = W_m^A_n
    T = T - T.transpose(0, 2, 1)
    T[:4] += dH.transpose(1, 0, 2) - dH.transpose(1, 2, 0)                # + d_m h^A_n - d_n h^A_m
    Tp = T[:4]
    Tl = np.einsum('a,amn->amn', e4, Tp); Tu = np.einsum('m,n,amn->amn', e4, e4, Tp)
    I1 = np.einsum('amn,amn->', Tl, Tu)
    I2 = np.einsum('lmn,mln->', Tl, Tu)                                   # T_{lmn} T^{mln}
    Tvec = np.einsum('lln->n', Tp)
    I3 = np.sum(e4 * Tvec * Tvec)
    IV = np.einsum('A,Amn,m,n,Amn->', eta[4:], T[4:], e4, e4, T[4:])
    C = np.einsum('mAB,BC->mAC', W, th0) - np.einsum('AB,mBC->mAC', th0, W)
    sig = -(1 / 16) * np.einsum('m,mAB,mBA->', e4, C, C)
    PL = np.zeros_like(F1); PL[:, :, :4, :4] = F1[:, :, :4, :4]
    PM = F1.copy(); PM[:, :, :4, :4] = 0; PM[:, :, 4:, 4:] = 0
    kL = -0.25 * np.einsum('m,n,mnAB,mnBA->', e4, e4, PL, PL)
    kP = -0.25 * np.einsum('m,n,mnAB,mnBA->', e4, e4, PM, PM)
    return {'pal': pal, 't1': I1, 't2': I2, 't3': I3, 'tV': IV, 'sig': sig, 'kL': kL, 'kP': kP}

def quads(sec):
    N = sec.n * 5; I = np.eye(N)
    base = [terms(sec, I[i]) for i in range(N)]
    keys = base[0].keys(); Q = {k: np.zeros((N, N)) for k in keys}
    for i in range(N):
        t2 = terms(sec, 2 * I[i])
        for k in keys: Q[k][i, i] = t2[k] - 2 * base[i][k]
        for j in range(i + 1, N):
            tij = terms(sec, I[i] + I[j])
            for k in keys: Q[k][i, j] = Q[k][j, i] = tij[k] - base[i][k] - base[j][k]
    return Q

def combine(Q, p):
    return (p.get('sP', 1.0) * Q['pal'] + p.get('t1', 0) * Q['t1'] + p.get('t2', 0) * Q['t2'] + p.get('t3', 0) * Q['t3']
            + p.get('tV', 0) * Q['tV'] + p.get('f2', 0) * Q['sig'] + p.get('kL', 0) * Q['kL'] + p.get('kP', 0) * Q['kP'])

def Mk(n, Q, k):
    T = np.zeros((5 * n, n), complex); T[:n] = np.eye(n)
    for nu in range(4): T[n + nu * n: n + (nu + 1) * n] = -1j * k[nu] * np.eye(n)
    M = T.conj().T @ Q @ T
    return 0.5 * (M + M.conj().T)

def kvec(s):
    return np.array([np.sqrt(s), 0, 0, 0]) if s > 0 else np.array([0, 0, 0, np.sqrt(-s)])

def scan_poles(n, Q, smin, smax, npts=6001, tol=1e-9):
    """sign changes of eigenvalues of M(k(s)) in s = k^2 (rest frame s > 0, spacelike frame s < 0); returns brackets."""
    ss = np.concatenate([np.linspace(smin, -1e-4, npts // 2), np.linspace(1e-4, smax, npts // 2)])
    def counts(s):
        e = np.linalg.eigvalsh(Mk(n, Q, kvec(s))); sc = max(1.0, np.abs(e).max())
        return int((e > tol * sc).sum()), int((e < -tol * sc).sum())
    br = []; prev = None
    for s in ss:
        c = counts(s)
        if prev is not None and np.sign(prev[0]) == np.sign(s) and prev[1] != c:
            br.append((prev[0], s, prev[1], c))
        prev = (s, c)
    return br

def pole_sign(n, Q, a, b):
    def g(s):
        e = np.linalg.eigvalsh(Mk(n, Q, kvec(s))); sc = max(1.0, np.abs(e).max())
        e = e[np.abs(e) > 1e-11 * sc]
        return e[np.argmin(np.abs(e))] if len(e) else 0.0
    # follow the eigenvalue closest to zero; refine by brentq on it when it changes sign
    try:
        r = brentq(g, a, b, xtol=1e-13)
    except ValueError:
        r = 0.5 * (a + b)
    M = Mk(n, Q, kvec(r)); ev, vec = np.linalg.eigh(M); i = np.argmin(np.abs(ev)); v = vec[:, i]
    h = 1e-6 * max(1.0, abs(r))
    dM = (Mk(n, Q, kvec(r + h)) - Mk(n, Q, kvec(r - h))) / (2 * h)
    # multiplicity: how many eigenvalues vanish at r
    sc = max(1.0, np.abs(ev).max()); mult = int((np.abs(ev) < 1e-7 * sc).sum())
    return r, float(np.real(v.conj() @ dM @ v)), mult

out = {}
rng = np.random.default_rng(11)
# ---------------- C2(ii): h + Lorentz connection ----------------
fL = [('h', a, mu) for a in range(4) for mu in range(4)] + [('w', A, B, mu) for A in range(4) for B in range(A + 1, 4) for mu in range(4)]
secL = Sector(fL); nL = secL.n; nh = 16
QL = quads(secL)
def schur(Q, k):
    M = Mk(nL, Q, k); Mhh = M[:nh, :nh]; Mhw = M[:nh, nh:]; Mww = M[nh:, nh:]
    return Mhh - Mhw @ np.linalg.solve(Mww, Mhw.conj().T), Mww
def tt_form(Q):
    vals = []
    for k in (np.array([1.5, 0, 0, 0.5]), np.array([0.6, 0, 0, 1.4])):
        Me, _ = schur(Q, k); hTT = np.zeros(nh, complex); hTT[1 * 4 + 1] = 1.0; hTT[2 * 4 + 2] = -1.0
        val = float(np.real(hTT.conj() @ Me @ hTT)); k2 = k[0] ** 2 - k[3] ** 2
        vals.append((round(k2, 4), round(val, 8), round(val / k2, 8)))
    return vals
for sP in (1.0, -1.0):
    print(f'C2(ii) s_P = {sP:+.0f}: graviton TT form (k^2, value, value/k^2):', tt_form(combine(QL, {'sP': sP})))
sP = 1.0 if tt_form(combine(QL, {'sP': 1.0}))[0][2] > 0 else -1.0
print(f'   healthy graviton needs s_P = {sP:+.0f}; this sign is used below')
out['sP'] = sP
kgen = np.array([1.3, 0.2, -0.4, 0.7])
Q0 = combine(QL, {'sP': sP})
Meff0, Mww0 = schur(Q0, kgen)
print(f'C2(ii) Lorentz block invertible at generic k: min singular value {np.linalg.svd(Mww0, compute_uv=False).min():.3e}')
ev = np.linalg.eigvalsh(Meff0)
print(f'C2(ii) effective h form: null directions {int((np.abs(ev) < 1e-9 * np.abs(ev).max()).sum())} (4 diffeos + 6 local Lorentz = 10)')
def torsion_of(Q, h, k):
    M = Mk(nL, Q, k); w = -np.linalg.solve(M[nh:, nh:], M[nh:, :nh] @ h)
    H = h.reshape(4, 4); Wm = np.zeros((4, 4, 4), complex)
    for j, fl in enumerate(fL[nh:]):
        Wm[fl[3]] += w[j] * gen(fl[1], fl[2])[:4, :4]
    T = np.zeros((4, 4, 4), complex)
    for m, n in itertools.product(range(4), range(4)):
        T[:, m, n] = -1j * kgen[m] * H[:, n] + 1j * kgen[n] * H[:, m] + Wm[m][:, n] - Wm[n][:, m]
    return np.abs(T).max()
tm = max(torsion_of(Q0, rng.normal(size=16) + 1j * rng.normal(size=16), kgen) for _ in range(5))
print(f'C2(ii) torsion of the solved connection (random h): max |T| = {tm:.2e} (Levi-Civita gives 0)')
out['C2ii_torsion'] = tm
devs = []
for _ in range(8):
    t1, t2, t3 = rng.uniform(-2, 2, 3)
    Qt = combine(QL, {'sP': sP, 't1': t1, 't2': t2, 't3': t3})
    Me, Mw = schur(Qt, kgen)
    devs.append([round(t1, 3), round(t2, 3), round(t3, 3), float(np.abs(Me - Meff0).max() / np.abs(Meff0).max()),
                 float(np.linalg.svd(Mw, compute_uv=False).min())])
print('C2(ii) with Lorentz torsion-squared terms: (t1, t2, t3, relative change of the h form, min singular value of M_ww)')
for d in devs: print('   ', d)
out['C2ii_torsion_terms'] = devs
# ---------------- C2(i): mixed connection, one internal direction each sign ----------------
for I, lab in ((4, 'V+'), (10, 'V-')):
    fM = [('w', a, I, mu) for a in range(4) for mu in range(4)]
    secM = Sector(fM); QM = quads(secM)
    base = combine(QM, {'sP': sP})
    deriv = np.abs(base[16:, :]).max() + np.abs(QM['tV'][16:, :]).max() + np.abs(QM['sig'][16:, :]).max()
    A0 = base[:16, :16]; ev0 = np.linalg.eigvalsh(A0)
    print(f'C2(i) mixed I in {lab}: derivative entries (Palatini, torsion, sigma) {deriv:.1e}; algebraic form rank '
          f'{int((np.abs(ev0) > 1e-9).sum())}/16, signature (+{int((ev0 > 1e-9).sum())}, -{int((ev0 < -1e-9).sum())})')
    deg = []
    for tV in np.round(np.linspace(-2, 2, 401), 4):
        for f2 in (0.0, 0.5, 2.0):
            Ax = (base + tV * QM['tV'] + f2 * QM['sig'])[:16, :16]
            e = np.linalg.eigvalsh(Ax)
            if np.abs(e).min() < 1e-9 * np.abs(e).max(): deg.append((float(tV), f2))
    print(f'    degenerate points on the grid tV in [-2, 2] (step 0.01) x f^2/M^2 in {{0, 0.5, 2}}: {deg}')
    out[f'C2i_{lab}'] = {'deriv': float(deriv), 'rank0': int((np.abs(ev0) > 1e-9).sum()), 'degenerate': deg}
    # cross terms with h and with the Lorentz connection at quadratic order
    secX = Sector(fL + fM); QX = quads(secX)
    nX = secX.n
    def cols(r): return list(r) + [nX + nu * nX + i for nu in range(4) for i in r]
    iL = cols(range(len(fL))); iM = cols(range(len(fL), nX))
    QXc = combine(QX, {'sP': sP, 'tV': 0.3, 't1': 0.2, 't2': -0.4, 't3': 0.7, 'f2': 0.5})
    print(f'    cross terms (h, Lorentz) x mixed in the full quadratic form: max {np.abs(QXc[np.ix_(iL, iM)]).max():.1e}')
    out[f'C2i_{lab}']['cross'] = float(np.abs(QXc[np.ix_(iL, iM)]).max())
    # ---------------- C3 (mixed): Yang-Mills term for the mixed block ----------------
    rows = []
    for kP in (0.1, 0.3, 1.0, 3.0, 10.0, -0.1, -1.0, -10.0):
        for tV, f2 in ((0.0, 0.0), (0.5, 0.0), (-0.5, 0.0), (0.0, 1.0), (1.0, 0.5)):
            Q = base + tV * QM['tV'] + f2 * QM['sig'] + kP * QM['kP']
            br = scan_poles(16, Q, -60.0 / abs(kP), 60.0 / abs(kP))
            pls = []
            for (a, b, ca, cb) in br:
                r, slope, mult = pole_sign(16, Q, a, b)
                pls.append((round(r, 5), 'ghost' if slope < 0 else 'healthy', mult))
            tach = [p for p in pls if p[0] < 0]; gh = [p for p in pls if p[0] > 0 and p[1] == 'ghost']
            mmin_bad = min([abs(p[0]) for p in tach + gh], default=None)
            rows.append({'kP': kP, 'tV': tV, 'f2': f2, 'poles': pls, 'n_tachyon': len(tach), 'n_ghost': len(gh),
                         'min_bad_mass2': mmin_bad, 'bound_M2_over_kappa': 1.0 / abs(kP)})
    out[f'C3_mixed_{lab}'] = rows
    print(f'C3 mixed I in {lab}: poles (k^2 in units of M^2, type, multiplicity) for kP and (tV, f2):')
    for r in rows:
        print(f"   kP {r['kP']:+5.1f} tV {r['tV']:+.1f} f2 {r['f2']:.1f}: {r['poles']}  -> tachyons {r['n_tachyon']}, ghosts {r['n_ghost']};"
              f" smallest |m^2| of a bad pole {r['min_bad_mass2']} vs M^2/|kP| = {r['bound_M2_over_kappa']:.3g}")
# ---------------- C3 (Lorentz): Yang-Mills term for the Lorentz block, with h ----------------
rowsL = []
for kL in (0.1, 1.0, 10.0, -0.1, -1.0, -10.0):
    for (t1, t2, t3) in ((0.0, 0.0, 0.0), (0.5, -0.3, 0.2)):
        Q = combine(QL, {'sP': sP, 'kL': kL, 't1': t1, 't2': t2, 't3': t3})
        br = scan_poles(nL, Q, -60.0 / abs(kL), 60.0 / abs(kL))
        pls = []
        for (a, b, ca, cb) in br:
            r, slope, mult = pole_sign(nL, Q, a, b)
            pls.append((round(r, 5), 'ghost' if slope < 0 else 'healthy', mult))
        tach = [p for p in pls if p[0] < 0]; gh = [p for p in pls if p[0] > 0 and p[1] == 'ghost']
        rowsL.append({'kL': kL, 't': (t1, t2, t3), 'poles': pls, 'n_tachyon': len(tach), 'n_ghost': len(gh),
                      'min_bad_mass2': min([abs(p[0]) for p in tach + gh], default=None), 'bound': 1.0 / abs(kL)})
out['C3_Lorentz'] = rowsL
print('C3 Lorentz block with h (massive poles only; the graviton is at k^2 = 0):')
for r in rowsL:
    print(f"   kL {r['kL']:+5.1f} t {r['t']}: {r['poles']} -> tachyons {r['n_tachyon']}, ghosts {r['n_ghost']}; "
          f"smallest |m^2| of a bad pole {r['min_bad_mass2']} vs M^2/|kL| = {r['bound']:.3g}")
json.dump(out, open('w3_gravity_output.json', 'w'), indent=1, default=float)
print('done')

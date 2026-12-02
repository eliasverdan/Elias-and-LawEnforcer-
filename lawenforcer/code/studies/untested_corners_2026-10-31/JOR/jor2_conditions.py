"""jor2_conditions.py -- Test JOR part JOR-2 (and the JOR-0(b) reproduction): conditions on the record's D_F menu
(H in Sym^2(C^8), 72 real; colour-universal bidoublet phi in M2(C), 8 real; one family), explicit basis of RS l.1142-1158.

BF 1910.11888 states NO condition on D (no Jordan order-zero / first-order replacement for D). The conditions below are
natural candidates supplied here (labelled), plus the record's comparison conditions:
 K1  ordinary first order w.r.t. A_PS = H_L + H_R + M4(C):  [[D, pi(a)], J pi(b) J^-1] = 0          (record/CCvS)
 K2  Grothendieck order one w.r.t. the Jordan action:      [[D, Lj(a)], Lj(b)] = 0                 (candidate)
 K2s its symmetric part:                                  [[D,Lj a],Lj b] + [[D,Lj b],Lj a] = 0   (candidate)
 K3  Jordan commutant  dim_R{a in J : [D(H), Lj(a)] = 0}  -- the Jordan analogue of the maximal-equalizer datum
     (RS thm:commutant: dim_R C(H) <= 24, equality iff H = square of a product vector)              (candidate)
 K4  photon condition: kernel of H -> QH + HQ, Q = T3R + (B-L)/2                                     (record control)
 K5  quadratic BF-type conditions (residual / ||H||^4 at the reference points):
       QJ   sum_ab |[[D,Lj a],[D,Lj b]]|^2   (Jordan-symmetrised BF extra condition)                (candidate)
       QBF  sum_ab |[[D,pi a],[D,J pi b J^-1]]|^2 over A_PS, first order dropped                    (candidate)
 F   natural fluctuation images at the nu_R seed: (F1) span of the PS orbit; (F2) span of the Jordan inner
     fluctuations Lj(a)[D0, Lj(b)] (Hermitised, J-symmetrised), Majorana block.
 B   JOR-0(b) reproduction: first order w.r.t. A_SM = C + H + M3(C) leaves 16 real Majorana directions (RS l.2072-2075);
     BF's extra condition [[D,pi a],[D,J pi b J^-1]] = 0 (bf_1401.5083.txt l.200-216) with a generic colour-universal phi
     then leaves only nu_R nu_R; with phi = 0 it does not.
"""
import numpy as np
from jor_setup import (N, Jop, gF, P, pi_E, Lj_E, D_E, Jbasis, L_ops, APS_basis, PS_E, T, REF, P10, P6, sym_basis,
                       span_dim, mx, rand_sym, unit, vec8, e4, e1, up, dn, Z2, Z4, I2)

rng = np.random.default_rng(20261031)
Hb = sym_basis()
phib = []
for i in range(2):
    for j in range(2):
        E = np.zeros((2, 2), complex); E[i, j] = 1
        phib += [E, 1j * E]
Dmenu = np.array([D_E(np.zeros((2, 2), complex), h) for h in Hb] + [D_E(p, np.zeros((8, 8), complex)) for p in phib])
nH, nP = len(Hb), len(phib)
print(f'menu: {nH} Majorana + {nP} bidoublet real directions')


def gram_linear(pairs_fn):
    G = np.zeros((len(Dmenu), len(Dmenu)))
    for A, B, sgn_sym in pairs_fn():
        X = np.matmul(Dmenu, A) - np.matmul(A, Dmenu)
        R = np.matmul(X, B) - np.matmul(B, X)
        if sgn_sym is not None:
            Xs = np.matmul(Dmenu, B) - np.matmul(B, Dmenu)
            R = R + np.matmul(Xs, A) - np.matmul(A, Xs)
        Rf = R.reshape(len(Dmenu), -1)
        G += np.real(Rf.conj() @ Rf.T)
    return G


def nullity(G, rel=1e-10):
    e = np.linalg.eigvalsh(G)
    return int(np.sum(e < rel * max(e[-1], 1e-300)))


def report_linear(tag, G):
    nH0 = nullity(G[:nH, :nH])
    nP0 = nullity(G[nH:, nH:])
    nT = nullity(G)
    # decuplet / sextet content of the H-null space
    e, v = np.linalg.eigh(G[:nH, :nH])
    nullv = v[:, e < 1e-10 * max(e[-1], 1e-300)]
    d10 = d6 = 0
    if nullv.shape[1]:
        Hs = [sum(c * h for c, h in zip(nullv[:, k], Hb)) for k in range(nullv.shape[1])]
        d10 = span_dim([P10(h) for h in Hs]) if any(mx(P10(h)) > 1e-9 for h in Hs) else 0
        d6 = span_dim([P6(h) for h in Hs]) if any(mx(P6(h)) > 1e-9 for h in Hs) else 0
    print(f'{tag}: solution space on the menu: total {nT} real; Majorana part {nH0} of 72 '
          f'(decuplet-content {d10}, sextet-content {d6}); bidoublet part {nP0} of 8')
    return nT, nH0, nP0


piA = [pi_E(*a) for a in APS_basis]
JpiA = [Jop(p) for p in piA]
print('\n== K1, K2, K2s: linear conditions (Gram nullities over the 80 menu directions)')
K1 = report_linear('K1 first order wrt A_PS', gram_linear(lambda: ((A, B, None) for A in piA for B in JpiA)))
K2 = report_linear('K2 Grothendieck order one wrt Lj', gram_linear(lambda: ((A, B, None) for A in L_ops for B in L_ops)))
K2s = report_linear('K2s symmetric part', gram_linear(lambda: ((L_ops[a], L_ops[b], True) for a in range(24)
                                                               for b in range(a, 24))))


# ------------------------------------------------------------------ K3 commutants
def jordan_commutant(H, phi=None):
    D = D_E(np.zeros((2, 2), complex) if phi is None else phi, H)
    cols = [np.r_[np.real((D @ L - L @ D).ravel()), np.imag((D @ L - L @ D).ravel())] for L in L_ops]
    s = np.linalg.svd(np.array(cols).T, compute_uv=False)
    return 24 - int(np.sum(s > 1e-9 * s[0]))          # includes the kernel element (1,1,-1) of Lj


def assoc_commutant(H):
    D = D_E(np.zeros((2, 2), complex), H)
    cols = [np.r_[np.real((D @ p - p @ D).ravel()), np.imag((D @ p - p @ D).ravel())] for p in piA]
    s = np.linalg.svd(np.array(cols).T, compute_uv=False)
    return 40 - int(np.sum(s > 1e-9 * s[0]))


print('\n== K3 commutants at the reference points (dim_R; Jordan: of J (24, incl. the trivially acting (1,1,-1));'
      ' associative: of A_PS (40))')
pts = dict(REF)
for k in range(3):
    pts[f'random{k}'] = unit(rand_sym(rng))
    v = rng.normal(size=8) + 1j * rng.normal(size=8)
    pts[f'rank1_rand{k}'] = unit(np.outer(v, v))
    pts[f'dec_rand{k}'] = unit(P10(rand_sym(rng)))
for nm, H in pts.items():
    print(f'  {nm:12s} Jordan {jordan_commutant(H):2d} (effective {jordan_commutant(H) - 1:2d})   '
          f'associative C(H) {assoc_commutant(H):2d}')
# scan: products h_c (x) h_w and squares of random vectors, for the maximum of the Jordan commutant
cands = {}
colours = {'c1': np.outer(e4, e4), 'c2': np.diag([0, 0, 1, 1.]), 'c3': np.diag([0, 1, 1, 1.]), 'c4': np.eye(4),
           'c4gen': np.diag([1, 2, 3, 4.]), 'crand': None}
weaks = {'w1': np.outer(up, up), 'w2': np.eye(2), 'w2gen': np.diag([1, 3.]), 'wrand': None}
for cn, hc in colours.items():
    for wn, hw in weaks.items():
        hcc = hc if hc is not None else (lambda Xm: Xm + Xm.T)(rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)))
        hww = hw if hw is not None else (lambda Xm: Xm + Xm.T)(rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)))
        cands[f'{cn}x{wn}'] = unit(np.kron(hcc, hww).astype(complex))
jc = {nm: jordan_commutant(H) for nm, H in cands.items()}
mxv = max(list(jc.values()) + [jordan_commutant(H) for H in pts.values()])
print('  product scan h_c (x) h_w: ' + ', '.join(f'{k} {v}' for k, v in jc.items()))
print(f'  max Jordan commutant over all tested points: {mxv}; attained at: '
      + ', '.join([k for k, v in jc.items() if v == mxv] + [k for k, H in pts.items() if jordan_commutant(H) == mxv]))
print(f'  D5: Jordan {jordan_commutant(REF["D5"])}, S8: Jordan {jordan_commutant(REF["S8"])} '
      f'=> the Jordan maximality principle does NOT select D5' if jordan_commutant(REF['S8']) > jordan_commutant(REF['D5'])
      else '  D5 attains the max')
# with the bidoublet on (colour-universal phi = 1): does it change the comparison?
phi1 = np.eye(2, dtype=complex)
print(f'  with phi = 1_2: D5 Jordan {jordan_commutant(REF["D5"], phi1)}, S8 Jordan {jordan_commutant(REF["S8"], phi1)},'
      f' Sinv_dec {jordan_commutant(REF["Sinv_dec"], phi1)}, E {jordan_commutant(REF["E"], phi1)}')

# ------------------------------------------------------------------ K4 photon condition
Q = np.kron(np.diag([1 / 6, 1 / 6, 1 / 6, -1 / 2]), I2) + np.kron(np.eye(4), np.diag([0.5, -0.5]))
cols = [np.r_[np.real((Q @ h + h @ Q).ravel()), np.imag((Q @ h + h @ Q).ravel())] for h in Hb]
s = np.linalg.svd(np.array(cols).T, compute_uv=False)
kerQ = 72 - int(np.sum(s > 1e-9 * s[0]))
print(f'\n== K4 photon condition: real kernel of H -> QH + HQ on Sym^2(C^8): {kerQ} (= C e_nu e_nu^T, RS cor:equivalent(d))')


# ------------------------------------------------------------------ K5 quadratic residuals
def QJ(H, phi=None):
    D = D_E(np.zeros((2, 2), complex) if phi is None else phi, H)
    dL = [D @ L - L @ D for L in L_ops]
    tot = sum(np.linalg.norm(dL[a] @ dL[b] - dL[b] @ dL[a]) ** 2 for a in range(24) for b in range(a + 1, 24))
    return tot / np.real(np.trace(H @ H.conj().T)) ** 2


def QBF(H, alg, phi=None):
    D = D_E(np.zeros((2, 2), complex) if phi is None else phi, H)
    dl = [D @ p - p @ D for p in alg]
    dr = [D @ Jop(p) - Jop(p) @ D for p in alg]
    tot = sum(np.linalg.norm(x @ y - y @ x) ** 2 for x in dl for y in dr)
    return tot / np.real(np.trace(H @ H.conj().T)) ** 2


print('\n== K5 quadratic residuals / ||H||^4 (0 = condition satisfied)')
for nm in ['D5', 'E', 'S8', 'Sinv_dec', 'Trank2_col', 'ent_dec', 'sextet', 'random0', 'rank1_rand0', 'dec_rand0']:
    print(f'  {nm:12s} QJ {QJ(pts[nm]):9.4f}   QBF(A_PS) {QBF(pts[nm], piA):9.4f}')

# ------------------------------------------------------------------ F fluctuation images at the nu_R seed
H0 = REF['D5']
D0 = D_E(np.zeros((2, 2), complex), H0)
orb = []
for _ in range(150):
    Xg = sum(rng.normal() * t for t in PS_E)
    w, V = np.linalg.eig(Xg)
    g = V @ np.diag(np.exp(w)) @ np.linalg.inv(V)
    W = T.T @ g[:16, :16] @ T
    orb.append(W @ H0 @ W.T)
dF1 = span_dim(orb)
sext_F1 = max(mx(P6(h)) for h in orb)
fl = []
other = 0.0
for a in range(24):
    for b in range(24):
        A = L_ops[a] @ (D0 @ L_ops[b] - L_ops[b] @ D0)
        A = A + A.conj().T
        A = 0.5 * (A + Jop(A))
        Mblk = A[:16, 16:]
        fl.append(T.T @ Mblk @ T)
        rest = A.copy(); rest[:16, 16:] -= T @ fl[-1] @ T.T; rest[16:, :16] -= (T @ fl[-1] @ T.T).conj().T
        other = max(other, mx(rest))
symdev = max(mx(h - h.T) for h in fl)
dF2 = span_dim(fl)
d10F2 = span_dim([P10(h) for h in fl])
d6F2 = span_dim([P6(h) for h in fl]) if max(mx(P6(h)) for h in fl) > 1e-9 else 0
print(f'\n== F fluctuation images at the nu_R seed (Majorana block)')
print(f'  F1 PS-orbit span: {dF1} real (decuplet (10,1,3) = 60); max sextet component {sext_F1:.0e}')
print(f'  F2 Jordan inner fluctuations Lj(a)[D0,Lj(b)] (Hermitised, J-symmetrised): span {dF2} real of 72; decuplet part '
      f'{d10F2}, sextet part {d6F2}; Majorana block symmetric (dev {symdev:.0e}); off-menu remainder {other:.0e}')
# F3: gauge covariance (closure of the F2 span under the automorphism group PS, as any fluctuation space must be)
u_, s_, vt_ = np.linalg.svd(np.array([np.r_[np.real(h.ravel()), np.imag(h.ravel())] for h in fl]), full_matrices=False)
basisF2 = [(vt_[k, :64] + 1j * vt_[k, 64:]).reshape(8, 8) for k in range(int(np.sum(s_ > 1e-9 * s_[0])))]
clos = list(basisF2)
for _ in range(12):
    Xg = sum(rng.normal() * t for t in PS_E)
    w, V = np.linalg.eig(Xg)
    g = V @ np.diag(np.exp(w)) @ np.linalg.inv(V)
    W = T.T @ g[:16, :16] @ T
    clos += [W @ h @ W.T for h in basisF2]
print(f'  F3 PS-closure of the F2 span: {span_dim(clos)} real of 72 (the full linear field Sym^2(C^8) if 72)')

# ------------------------------------------------------------------ B  JOR-0(b): BF associativity on A_SM
# A_SM = C + H + M3(C) inside A_PS: (lam, qL, m3) -> (qL, qR = diag(lam, conj lam), m4 = diag(m3, lam))
SM_basis = []
for c in (1, 1j):
    lam = c
    SM_basis.append((Z2, np.diag([lam, np.conj(lam)]), np.diag([0, 0, 0, lam])))
for q in [I2, 1j * np.array([[0, 1], [1, 0]]), 1j * np.array([[0, -1j], [1j, 0]]), 1j * np.diag([1, -1])]:
    SM_basis.append((q, Z2, Z4))
for i in range(3):
    for j in range(3):
        for c in (1, 1j):
            E = np.zeros((4, 4), complex); E[i, j] = c
            SM_basis.append((Z2, Z2, E))
piS = [pi_E(*a) for a in SM_basis]
JpiS = [Jop(p) for p in piS]
Gs = gram_linear(lambda: ((A, B, None) for A in piS for B in JpiS))
fo_SM_H = nullity(Gs[:nH, :nH])
fo_SM_phi = nullity(Gs[nH:, nH:])
print(f'\n== B (JOR-0(b)) first order wrt A_SM: Majorana directions {fo_SM_H} real (RS l.2072-2075: 16), bidoublet {fo_SM_phi}')
nu, e_, uk = vec8(e4, up), vec8(e4, dn), [vec8(np.eye(4)[k], up) for k in range(3)]


def S(x, y):
    return np.outer(x, y) + np.outer(y, x)


Ha = np.outer(nu, nu)
Hb_ = S(nu, e_)
Hc = sum((rng.normal() + 1j * rng.normal()) * S(u, nu) for u in uk)
Hd = sum((rng.normal() + 1j * rng.normal()) * S(u, e_) for u in uk)
phig = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
phic = phig.copy(); phic[:, 0] = 0          # first column (the doublet coupled to nu_R / u_R) switched off
cases = {'a only (nu_R nu_R)': Ha, 'b only (nu_R e_R)': Hb_, 'c only (u_R nu_R)': Hc, 'd only (u_R e_R)': Hd,
         'a+b+c+d generic': Ha + Hb_ + Hc + Hd, 'b+c (both)': Hb_ + Hc}
print('  BF extra condition residual / ||H||^4 on A_SM:   phi generic | phi first column 0 | phi = 0')
for nm, H in cases.items():
    print(f'    {nm:22s} {QBF(H, piS, phig):10.4f} | {QBF(H, piS, phic):10.4f} | {QBF(H, piS, np.zeros((2, 2), complex)):10.4f}')
print('  => with a generic colour-universal phi only nu_R nu_R survives (BF branch (i)); the selection presupposes the SM '
      'algebra and nonzero Dirac entries.')
print(f'  same BF extra condition with A_PS instead of A_SM (first order dropped), phi generic: D5 {QBF(REF["D5"], piA, phig):.4f}, '
      f'E {QBF(REF["E"], piA, phig):.4f}, S8 {QBF(REF["S8"], piA, phig):.4f}')

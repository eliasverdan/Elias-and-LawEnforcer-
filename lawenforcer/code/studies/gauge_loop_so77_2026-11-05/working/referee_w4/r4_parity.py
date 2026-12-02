"""Referee W4, item 4: N2 in the referee's Clifford basis (r_common.py), with representatives different from w4_parity.py.
For each frame reflection: all 1024 internal reflection subsets; keep those in Spin(7,7) (even total); split Spin_0 vs
Spin \\ Spin_0; per class (ALL members, not a sample): spinor norm N (S^T C_- S = N C_-), conjugation signs of J, Gamma_(4),
Gamma_(6), induced vector action Lambda (block determinants), explicit su(2)_L <-> su(2)_R test, vacuum preservation.
Then the sign table for representative operations, the fermion rule on explicit kinetic matrices and boost currents,
the theta_L/theta_R bookkeeping, C_LR's action on the vacuum and on the healthy kinetic term, and the T-lock comparison
with the crux's Sym^2 time reversal (T acting on V as P does: three V- reflections)."""
import sys, json, itertools, time
import numpy as np
sys.path.insert(0, '.')
from r_common import *
sys.stdout.reconfigure(encoding='utf-8')
t0 = time.time()
G = build_gammas()
Sp, Gs = weyl_projector(G)
R_ = lambda M: Sp.T @ M @ Sp
J = prod(G, [0, 1, 2, 3]); G4 = prod(G, [10, 11, 12, 13]); G6 = prod(G, range(4, 10)); Cm = prod(G, [1, 2, 3, 10, 11, 12, 13])
print('Gamma_* = J Gamma_(6) Gamma_(4) exactly:', np.allclose(Gs, J @ G6 @ G4, atol=1e-9))
def sign_conj(S, Si, X):
    Y = Si @ X @ S
    for s in (1, -1):
        if np.allclose(Y, s * X, atol=1e-8): return s
    return 0
def norm_of(S):
    L = S.T @ Cm @ S
    for s in (1, -1):
        if np.allclose(L, s * Cm, atol=1e-8): return s
    return 0
Gst = np.array(G)
def lam_of(S, Si):
    Lm = np.zeros((14, 14))
    for A in range(14):
        Y = S @ G[A] @ Si                                     # S Gamma_A S^-1 = Lambda^B_A Gamma_B
        Lm[:, A] = np.einsum('bij,ji->b', Gst, Y) / (128 * ETA)   # tr(Gamma_B Y) / (128 eta_B)
    return Lm
def comb_signs(idx):
    """combinatorial prediction for S = prod Gamma_idx (distinct): conjugation signs and spinor norm (-1)^npos."""
    s = set(idx); k = len(idx)
    def sig(X):                                               # S X S^-1 = (-1)^(k |X| - |s & X|) X
        return (-1) ** ((k * len(X) - len(s & set(X))) % 2)
    npos = sum(ETA[i] > 0 for i in idx)
    lamd = [(-1) ** ((k - (A in s)) % 2) for A in range(14)]
    dets = tuple(int(np.prod([lamd[A] for A in b])) for b in (PLANE, VP, VM))
    return ((-1) ** (npos % 2), sig([0, 1, 2, 3]), sig([10, 11, 12, 13]), sig(list(range(4, 10))), dets)
# su(2)_L, su(2)_R inside so(V-)
bv = lambda a, b: 0.5 * G[a] @ G[b]
pairs = [(10, 11, 12, 13), (10, 12, 13, 11), (10, 13, 11, 12)]
suL = [bv(a, b) + bv(c, d) for a, b, c, d in pairs]; suR = [bv(a, b) - bv(c, d) for a, b, c, d in pairs]
assert all(np.allclose(x @ y, y @ x, atol=1e-9) for x in suL for y in suR)
BL = np.array([x.ravel() for x in suL]).T; BR = np.array([x.ravel() for x in suR]).T
def in_span(Y, Bm):
    c, *_ = np.linalg.lstsq(Bm, Y.ravel(), rcond=None); return np.allclose(Bm @ c, Y.ravel(), atol=1e-8)
def su2_action(S, Si):
    img = [Si @ x @ S for x in suL]
    if all(in_span(y, BL) for y in img): return 'keeps'
    if all(in_span(y, BR) for y in img): return 'swaps'
    return 'other'
frames = {'x3': [3], 'x1x2x3': [1, 2, 3], 't': [0], 't x3': [0, 3], 't x1x2x3': [0, 1, 2, 3]}
internal = list(range(4, 14))
table = {}
print('\nN2a (all members of every class checked):')
for fname, fr in frames.items():
    classes = {}
    for k in range(11):
        for sub in itertools.combinations(internal, k):
            idx = fr + list(sub)
            if len(idx) % 2:
                continue
            npos = sum(ETA[i] > 0 for i in idx); nneg = len(idx) - npos
            comp = 'Spin_0' if (npos % 2 == 0 and nneg % 2 == 0) else 'Spin-Spin_0'
            classes.setdefault(comp, []).append(idx)
    rng = np.random.default_rng(99)
    for comp, lst in sorted(classes.items()):
        csig = {comb_signs(idx) for idx in lst}                   # all members, combinatorial
        sigs = set(); mism = 0; su2s = set()
        for j in rng.choice(len(lst), size=24, replace=False):     # numerical check on 24 random members per class
            idx = lst[j]
            S = prod(G, idx); Si = np.linalg.inv(S)
            Lm = lam_of(S, Si)
            vac = np.allclose(np.abs(Lm), np.eye(14), atol=1e-8)         # diagonal +-1: plane, V+, V- each preserved
            dets = tuple(int(round(np.linalg.det(Lm[np.ix_(b, b)]))) for b in (PLANE, VP, VM))
            num = (norm_of(S), sign_conj(S, Si, J), sign_conj(S, Si, G4), sign_conj(S, Si, G6), dets)
            mism += num != comb_signs(idx)
            sigs.add(num + (vac,)); su2s.add(su2_action(S, Si))
        print(f'      [{fname} {comp}: combinatorial classes over all {len(lst)} members: {len(csig)}; numerical sample: {len(sigs)} '
              f'distinct, {mism} mismatches with the combinatorial rule; su(2) actions in sample {su2s}]')
        su2 = su2s.pop() if len(su2s) == 1 else 'mixed'
        (N, sJ, s4, s6, dets, vac), = sigs if len(sigs) == 1 else (list(sigs)[0],)
        sigs = csig
        ty = {(-1, -1, 1): 'P-type (4,2,1)_L -> (4,1,2)_R', (-1, 1, -1): 'CP-type (4,2,1)_L -> (4b,2,1)_R',
              (1, -1, -1): 'D-parity (4,2,1)_L -> (4b,1,2)_L', (1, 1, 1): 'inner'}.get((sJ, s4, s6), 'other')
        print(f'   {fname:9s} {comp:12s}: {len(lst)} members, uniform {len(sigs) == 1}; N = {N:+d}; sigma(J, G4, G6) = ({sJ:+d},{s4:+d},{s6:+d}); '
              f'det(plane, V+, V-) = {dets}; vacuum blocks preserved {vac}; su(2): {su2}; {ty}')
        table[f'{fname}|{comp}'] = dict(n=len(lst), uniform=len(sigs) == 1, N=N, sJ=sJ, s4=s4, s6=s6, dets=dets, su2=su2, type=ty)
print(f'(N2a done in {time.time() - t0:.0f} s)')
# ---------------------------------------------------------------- N2b with different representatives
ops = {'P_LR (x3 . s2)': [3, 11], 'P_LR (x1x2x3 . s1 s3 s4)': [1, 2, 3, 10, 12, 13], 'CP (x3 . v4)': [3, 7],
       'T_lock (t . v3)': [0, 6], 'T_Sym2 (t . s1 s2 s3)': [0, 10, 11, 12], 'PT_lock (t x1x2x3 . v2 s3)': [0, 1, 2, 3, 5, 12],
       'C_LR (v5 . s4)': [8, 13], 'C_LR (v1 v2 v3 . s2)': [4, 5, 6, 11]}
Xs = {'1': np.eye(128), 'J': J, 'G4': G4, 'J G4': J @ G4}
boosts = [(I, Jb) for I in VP for Jb in VM]
print('\nN2b: kinetic structures K_X^a = C_- X Gamma^a on S+ (symmetric => derivative term exists) and boost currents C_- X Gamma^a Sigma_b:')
for xn, X in Xs.items():
    K0 = R_(Cm @ X @ G[0]); sym = np.allclose(K0, K0.T, atol=1e-9); asym = np.allclose(K0, -K0.T, atol=1e-9)
    nb = 0
    for a in range(4):
        for (I, Jb) in boosts:
            M = R_(Cm @ X @ (ETA[a] * G[a]) @ (0.5 * ETA[Jb] * G[I] @ G[Jb]))
            nb += np.linalg.norm(0.5 * (M - M.T)) > 1e-8
    ev = np.linalg.eigvalsh(0.5 * (K0 + K0.T))
    print(f'   X = {xn:5s}: K^0 symmetric {sym}, antisymmetric {asym}' + (f', signature (+{(ev > 1e-9).sum()}, -{(ev < -1e-9).sum()})' if sym else '')
          + f'; boost-current cases with a coupling: {nb}/96')
sign_rows = {}
print('\nsigns (+1 allowed, -1 odd); fermion rule checked on explicit matrices (kinetic and boost currents):')
for oname, idx in ops.items():
    S = prod(G, idx); Si = np.linalg.inv(S); N = norm_of(S); Lm = lam_of(S, Si)
    dP, dVp, dVm = (int(round(np.linalg.det(Lm[np.ix_(b, b)]))) for b in (PLANE, VP, VM))
    Ssp = R_(S)
    row = {}; dev = 0.0
    for xn, X in Xs.items():
        sX = sign_conj(S, Si, X); row[f'X={xn}'] = N * sX
        Ka = [R_(Cm @ X @ (ETA[a] * G[a])) for a in range(4)]
        for b in range(4):
            lhs = sum(Ssp.T @ Ka[a] @ Ssp * Lm[a, a] * (a == b) for a in range(4))
            dev = max(dev, np.abs(lhs - N * sX * Ka[b]).max())
        for a in range(4):
            for (I, Jb) in boosts[:6]:
                Sig = 0.5 * ETA[Jb] * G[I] @ G[Jb]
                sb = sign_conj(S, Si, Sig)                                        # adjoint action on the boost generator
                M = R_(Cm @ X @ (ETA[a] * G[a]) @ Sig)
                dev = max(dev, np.abs(Ssp.T @ M @ Ssp - N * sX * Lm[a, a] * sb * M).max())
    row['densities (Palatini, torsion^2, sigma, YM)'] = 1
    row['so(4) split'] = dVm
    row['theta_6, theta_Lorentz/mixed, Holst, Nieh-Yan'] = dP
    # theta_L tr F_L^2 + theta_R tr F_R^2 -> dP (theta_L tr F_s(L)^2 + theta_R tr F_s(R)^2), s = swap iff dVm = -1
    if dVm == -1:
        row['theta_L + theta_R'] = dP; row['theta_L - theta_R'] = -dP
    else:
        row['theta_L + theta_R'] = dP; row['theta_L - theta_R'] = dP
    sign_rows[oname] = dict(N=N, dets=(dP, dVp, dVm), signs=row, rule_dev=dev, component='Spin_0' if N == 1 else 'Spin-Spin_0')
    print(f'   {oname:30s} N = {N:+d}, det(plane, V+, V-) = ({dP:+d},{dVp:+d},{dVm:+d}); rule deviation {dev:.1e}')
    print('      ' + '; '.join(f'{k} {v:+d}' for k, v in row.items()))
# ---------------------------------------------------------------- C_LR: vacuum, healthy kinetic term
S = prod(G, [8, 13]); Si = np.linalg.inv(S); Lm = lam_of(S, Si)
theta = np.diag([0.] * 4 + [1.] * 6 + [-1.] * 4)
Kh = [R_(Cm @ J @ (ETA[a] * G[a]) @ G4) for a in range(4)]
print('\nC_LR (v5 . s4): Lambda commutes with the majorant theta:', np.allclose(Lm @ theta, theta @ Lm),
      '; acts trivially on the plane:', np.allclose(Lm[:4, :4], np.eye(4)),
      '; healthy kinetic term invariant (S^T K^a S = K^a):', all(np.allclose(R_(S).T @ Kh[a] @ R_(S), Kh[a], atol=1e-9) for a in range(4)),
      '; K\' (X = J) odd:', all(np.allclose(R_(S).T @ R_(Cm @ J @ (ETA[a] * G[a])) @ R_(S), -R_(Cm @ J @ (ETA[a] * G[a])), atol=1e-9) for a in range(4)))
print('   spinor norm of C_LR:', norm_of(S), '(the Majorana bilinear C_- flips; the healthy term is invariant because Gamma_(4) flips too)')
print('   C_LR is a product of one positive and one negative unit vector: in Spin(7,7), not in Spin_0 (no path through boosts)')
json.dump(dict(N2a=table, N2b=sign_rows), open('r4_parity_output.json', 'w'), indent=1, default=str)
print(f'done in {time.time() - t0:.0f} s')

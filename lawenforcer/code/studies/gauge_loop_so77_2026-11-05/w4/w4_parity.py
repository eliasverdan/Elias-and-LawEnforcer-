"""W4 N2: parity from covariance and the global form (protocol working/W4_PROTOCOL.txt, frozen 41f50c81...648f).

N2a. For each frame reflection, every internal compensator (a product of basis reflections of V+ and V-) that keeps the
     operation in Spin_0(7,7), resp. Spin(7,7); spinor norm N(S) (S^T C_- S = N C_-); action on su(4), su(2)_L,
     su(2)_R and on the PS components of the 64.
N2b. Sign of every class-N term under each operation and under C_LR alone.
     Fermions: psi(x) -> S psi(phi^-1 x); psi^T C_- X Gamma^a d_a psi -> N(S) sigma_X(S) times itself, with
     S^-1 X S = sigma_X X and S^-1 Gamma^a S = Lambda^a_b Gamma^b compensating the coordinate reflection (checked).
     Bosons: the transformation of each structure under Lambda = Lambda_S (diagonal +-1) and the coordinate reflection:
     densities are invariant; an internal Levi-Civita tensor of a block gives det(Lambda | block); the spacetime
     epsilon gives det(Lambda | plane).
Clifford algebra as in w3/ (real Cl(7,7) = M_128(R); plane e0 (+), e1..e3 (-); V+ (+); V- (-))."""
import sys, json, itertools
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
s1 = np.array([[0., 1.], [1., 0.]]); ep = np.array([[0., 1.], [-1., 0.]]); s3 = np.diag([1., -1.]); I2 = np.eye(2)
def kron(ms):
    r = np.array([[1.]])
    for m in ms: r = np.kron(r, m)
    return r
pos = [kron([s3] * k + [s1] + [I2] * (6 - k)) for k in range(7)]
neg = [kron([s3] * k + [ep] + [I2] * (6 - k)) for k in range(7)]
G = [pos[0], neg[0], neg[1], neg[2]] + pos[1:7] + neg[3:7]
eta = np.array([1, -1, -1, -1] + [1] * 6 + [-1] * 4, float)
Gstar = np.eye(128)
for g in G: Gstar = Gstar @ g
w, U = np.linalg.eig(Gstar); Sp = np.real(U[:, np.abs(w - 1) < 1e-8]); Sp, _ = np.linalg.qr(Sp)
def R(M): return Sp.T @ M @ Sp
J = G[0] @ G[1] @ G[2] @ G[3]; G4 = G[10] @ G[11] @ G[12] @ G[13]; GVp = G[4] @ G[5] @ G[6] @ G[7] @ G[8] @ G[9]
Cm = G[1] @ G[2] @ G[3] @ G[10] @ G[11] @ G[12] @ G[13]
out = {}
def prod(idx):
    M = np.eye(128)
    for i in idx: M = M @ G[i]
    return M
def spin_norm(S):
    L = S.T @ Cm @ S
    for sgn in (1, -1):
        if np.allclose(L, sgn * Cm, atol=1e-10): return sgn
    return 0
def conj_sign(S, X):
    Y = np.linalg.inv(S) @ X @ S
    for sgn in (1, -1):
        if np.allclose(Y, sgn * X, atol=1e-10): return sgn
    return 0
def vector_action(S):
    """Lambda with S^-1 Gamma_A S = sum_B Lambda[B, A] Gamma_B (for even S)."""
    Si = np.linalg.inv(S); Lam = np.zeros((14, 14))
    for A in range(14):
        Y = Si @ G[A] @ S
        for B in range(14):
            Lam[B, A] = np.trace(G[B] @ Y) / (128 * eta[B])
    return Lam
# su(2)_L / su(2)_R inside so(4) = so(V-): self-dual and anti-self-dual bivectors, with eps_{V-} of the fixed basis
def bivec(A, B): return 0.5 * G[A] @ G[B]
pairs = [(10, 11, 12, 13), (10, 12, 13, 11), (10, 13, 11, 12)]
suL = [bivec(a, b) + bivec(c, d) for (a, b, c, d) in pairs]; suR = [bivec(a, b) - bivec(c, d) for (a, b, c, d) in pairs]
def comm_ok(X, Y): return np.allclose(X @ Y - Y @ X, 0, atol=1e-10)
assert all(comm_ok(x, y) for x in suL for y in suR)
def which_su2(S):
    Si = np.linalg.inv(S)
    def inspan(Y, basis):
        Bm = np.array([b.ravel() for b in basis]).T
        c, *_ = np.linalg.lstsq(Bm, Y.ravel(), rcond=None); return np.allclose(Bm @ c, Y.ravel(), atol=1e-9)
    imgL = [Si @ x @ S for x in suL]
    if all(inspan(y, suL) for y in imgL): return 'keeps L,R'
    if all(inspan(y, suR) for y in imgL): return 'swaps L,R'
    return 'other'
def su4_auto(S):
    """det of the induced map on V+ = +1 (inner on su(4)) or -1 (outer: 4 <-> 4bar)."""
    Lam = vector_action(S); return int(round(np.linalg.det(Lam[4:10, 4:10])))
frames = {'x3': [3], 'x1x2x3': [1, 2, 3], 't': [0], 't x3': [0, 3], 't x1x2x3': [0, 1, 2, 3]}
Vp_idx, Vm_idx = list(range(4, 10)), list(range(10, 14))
print('N2a: compensators of each frame reflection (all subsets of V+ and V- reflections, classified):')
tab = {}
for fname, fr in frames.items():
    classes = {}
    for kp in range(7):
        for sub_p in itertools.combinations(Vp_idx, kp):
            for km in range(5):
                for sub_m in itertools.combinations(Vm_idx, km):
                    idx = fr + list(sub_p) + list(sub_m)
                    if len(idx) % 2: continue                                    # not in Spin(7,7)
                    npos = sum(eta[i] > 0 for i in idx); nneg = len(idx) - npos
                    comp = 'Spin_0' if (npos % 2 == 0 and nneg % 2 == 0) else 'Spin minus Spin_0'
                    key = (comp, kp % 2, km % 2)
                    classes.setdefault(key, []).append(idx)
    rows = []
    for key, lst in sorted(classes.items()):
        S = prod(lst[0])
        N = spin_norm(S); su2 = which_su2(S); d6 = su4_auto(S)
        sJ = conj_sign(S, J); sG4 = conj_sign(S, G4)
        # consistency over the whole class: same N, su2 action, su4 class, J and G4 signs
        same = all((spin_norm(prod(i)), which_su2(prod(i)), su4_auto(prod(i)), conj_sign(prod(i), J), conj_sign(prod(i), G4))
                   == (N, su2, d6, sJ, sG4) for i in lst[:: max(1, len(lst) // 12)])
        lam = vector_action(S); preserves = np.allclose(np.abs(lam), np.eye(14), atol=1e-10)
        # PS type, read from the action on chiral Lorentz spinors (J) and on the PS labels
        frame_odd = sJ == -1
        if frame_odd and su2 == 'swaps L,R' and d6 == 1: ty = 'P-type (4,2,1)_L -> (4,1,2)_R'
        elif frame_odd and su2 == 'keeps L,R' and d6 == -1: ty = 'CP-type (4,2,1)_L -> (4bar,2,1)_R'
        elif (not frame_odd) and su2 == 'swaps L,R' and d6 == -1: ty = 'C-type / D-parity (4,2,1)_L -> (4bar,1,2)_L'
        elif (not frame_odd) and su2 == 'keeps L,R' and d6 == 1: ty = 'inner (no internal discrete action)'
        else: ty = f'other (frame_odd={frame_odd}, {su2}, det V+ {d6})'
        rows.append({'component': key[0], 'V+ parity': key[1], 'V- parity': key[2], 'count': len(lst), 'example': lst[0],
                     'N': N, 'su2': su2, 'detVp': d6, 'J_sign': sJ, 'G4_sign': sG4, 'class_uniform': bool(same),
                     'preserves_decomposition': bool(preserves), 'type': ty})
        print(f'   {fname:9s} {key[0]:18s} (V+ odd {key[1]}, V- odd {key[2]}): {len(lst):3d} compensators, e.g. {lst[0]}; '
              f'N = {N:+d}; {su2}; det(V+) {d6:+d}; S^-1 J S = {sJ:+d} J, S^-1 G4 S = {sG4:+d} G4; uniform {same}; {ty}')
    tab[fname] = rows
out['N2a'] = tab
# ---------------------------------------------------------------- N2b: signs of the class-N terms
ops = {'P_LR (x3, Spin_0)': [3, 13], 'P with V+ (x3, Spin only)': [3, 4], 'P_LR (x1x2x3, Spin_0)': [1, 2, 3, 13],
       'T_lock (t, Spin_0)': [0, 4], 'T with V- (t, Spin only)': [0, 13], 'PT_lock (t x1x2x3, Spin_0)': [0, 1, 2, 3, 4, 13],
       'C_LR (internal, Spin only)': [4, 13], 'internal V+ pair (inner)': [4, 5], 'internal V- pair (inner)': [12, 13]}
Xs = {'1': np.eye(128), 'J': J, 'Gamma_(4)': G4, 'J Gamma_(4)': J @ G4}
# derivative-structure compensation check: S^-1 Gamma^a S = Lambda^a_b Gamma^b with Lambda the diagonal reflection
terms = {}
print('\nN2b: signs of the class-N terms under each operation (+1 allowed, -1 odd):')
for oname, idx in ops.items():
    S = prod(idx); N = spin_norm(S); lam = vector_action(S)
    assert np.allclose(np.abs(lam), np.eye(14), atol=1e-10)
    dT, dVp, dVm = (int(round(np.linalg.det(lam[sl, sl]))) for sl in (slice(0, 4), slice(4, 10), slice(10, 14)))
    row = {}
    for xn, X in Xs.items():
        row[f'fermion kinetic X={xn}'] = N * conj_sign(S, X)
        row[f'boost current X={xn}'] = N * conj_sign(S, X)                      # same rule (the boost index is covariant)
    row['Palatini density'] = +1; row['torsion^2 densities'] = +1; row['sigma-model term'] = +1
    row['internal YM per block'] = +1
    row['so(4) split (gL != gR)'] = dVm
    row['theta so(6)'] = dT; row['theta so(4) total (thL + thR)'] = dT; row['theta so(4) split (thL - thR)'] = dT * dVm
    row['theta Lorentz / mixed'] = dT; row['Holst'] = dT; row['Nieh-Yan'] = dT
    terms[oname] = {'N': N, 'det_plane': dT, 'det_V+': dVp, 'det_V-': dVm, 'signs': row}
    print(f'   {oname:28s} N = {N:+d}, det(plane, V+, V-) = ({dT:+d}, {dVp:+d}, {dVm:+d}):')
    print('      ' + '; '.join(f'{k} {v:+d}' for k, v in row.items()))
out['N2b'] = terms
# direct check of the fermion rule on the explicit kinetic matrices restricted to S+ (K = R(C_- X Gamma^a))
chk = 0.0
for oname, idx in ops.items():
    S = prod(idx); lam = vector_action(S); N = spin_norm(S); Ssp = R(S)
    for xn, X in Xs.items():
        Ka = [R(Cm @ X @ (eta[a] * G[a])) for a in range(4)]
        # transformed: sum_a S^T K^a S Lambda_a^b d_b  (coordinate reflection d_a -> Lambda_a^b d_b)
        for b in range(4):
            lhs = sum(Ssp.T @ Ka[a] @ Ssp * lam[a, b] * 1.0 for a in range(4))
            rhs = N * conj_sign(S, X) * Ka[b]
            chk = max(chk, np.abs(lhs - rhs).max())
print(f'\nN2b check: transformed kinetic structures equal N(S) sigma_X(S) times the original, max deviation {chk:.1e}')
out['N2b_check'] = float(chk)
# symmetry of each kinetic structure on S+ (whether it is a non-zero derivative term)
for xn, X in Xs.items():
    K0 = R(Cm @ X @ G[0]); sym = np.allclose(K0, K0.T, atol=1e-10); asym = np.allclose(K0, -K0.T, atol=1e-10)
    ev = np.linalg.eigvalsh(0.5 * (K0 + K0.T)) if sym else None
    print(f'   kinetic structure X = {xn:12s}: K^0 symmetric on S+ {sym}, antisymmetric {asym}'
          + (f', signature (+{int((ev > 1e-9).sum())}, -{int((ev < -1e-9).sum())})' if sym else ' (no derivative term)'))
# ---------------------------------------------------------------- N2c: consequences
P = terms['P_LR (x3, Spin_0)']['signs']; C = terms['C_LR (internal, Spin only)']['signs']
w3_frozen_action = ['Palatini density', 'torsion^2 densities', 'sigma-model term', 'internal YM per block', 'fermion kinetic X=J Gamma_(4)']
w3_parity_odd = ['fermion kinetic X=J', 'boost current X=J', 'boost current X=Gamma_(4)', 'so(4) split (gL != gR)', 'theta so(6)',
                 'theta so(4) total (thL + thR)', 'theta Lorentz / mixed', 'Holst', 'Nieh-Yan']
allowed_ok = all(P[k] == 1 for k in w3_frozen_action); odd_ok = all(P[k] == -1 for k in w3_parity_odd)
spatial_rows = tab['x3'] + tab['x1x2x3']
spin0_types = sorted({r['type'] for r in spatial_rows if r['component'] == 'Spin_0'})
spin_types = sorted({r['type'] for r in spatial_rows})
print('\nN2c (i): under (O0) with G = Spin_0, every term of W3 frozen action allowed:', allowed_ok,
      '; every W3 parity-odd term excluded:', odd_ok)
print('   P_LR-even terms not in W3 action (allowed under (O0)):', [k for k, v in P.items() if v == 1 and k not in w3_frozen_action])
print('   note: W3 R6 says exact parity removes "theta_L != theta_R"; here P_LR sends theta_L -> -theta_R, so it forces '
      'theta_L + theta_R = 0 and allows theta_L - theta_R (sign above: split', P['theta so(4) split (thL - thR)'], ')')
print('N2c (ii): classes of spatial-reflection compensators: G = Spin_0:', spin0_types, '; G = Spin:', spin_types)
excl_C = [k for k, v in C.items() if v == -1]
print('N2c (iii): with G = Spin(7,7), C_LR is a gauge element and excludes:', excl_C)
print('   g_L = g_R from gauge invariance alone (so(4) split C_LR-odd):', C['so(4) split (gL != gR)'] == -1)
print('   P-odd terms that C_LR allows:', [k for k in w3_parity_odd if C[k] == 1])
tl = [r for r in tab['t'] if r['component'] == 'Spin_0'][0]
print(f'N2c (iv): the Spin_0 time-reflection compensator has det(V+) = {tl["detVp"]:+d}: '
      + ('odd on V+, the charge-preserving class of Prop. type:time (iii)' if tl['detVp'] == -1 else 'even on V+, the charge-conjugating class')
      + '; the Sym^2 realisation (Prop. type:time) has det(V+) = +1')
verdict = 'LOCKED' if (allowed_ok and odd_ok and all('P-type' in t for t in spin0_types)) else (
    'PARTIAL' if len(spin0_types) == 1 else 'NOT-LOCKED')
print('N2 verdict (protocol words):', verdict)
out['N2c'] = {'allowed_ok': allowed_ok, 'odd_ok': odd_ok, 'spin0_types': spin0_types, 'spin_types': spin_types,
              'C_LR_excludes': excl_C, 'time_lock_detVp': tl['detVp'], 'verdict': verdict}
json.dump(out, open('w4_parity_output.json', 'w'), indent=1, default=str)
print('done')

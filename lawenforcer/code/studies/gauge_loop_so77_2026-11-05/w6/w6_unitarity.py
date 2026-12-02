"""W6: tree-level partial-wave unitarity of the 24 longitudinal boosts of scenario A (= the Goldstones of
SO(6,4)/(SO(6) x SO(4)) above M_b), against Workstream 5's window (protocol working/W6_PROTOCOL.txt, frozen
781fa9b1...0690).

Method.
  L = -kappa f^2 tr(d theta d theta), theta = g(Pi) theta0 g(Pi)^-1, Pi = sum_a pi^a X_a (coset generators).
  Exponential map g = e^Pi (theta = theta0 + [Pi,theta0] + 1/2 [Pi,[Pi,theta0]] + 1/6 [Pi,[Pi,[Pi,theta0]]] + ...);
  Cayley map g = (1 + Pi/2)(1 - Pi/2)^-1 as the second parametrisation (same on-shell amplitudes).
  L_2 = (f^2/2) G_cd dpi^c dpi^d; generators are normalised so that G = 1, and amplitudes are in units of s/f^2.
  L_4 = f^2 sum T[a,b,c,d] pi^a pi^b (dpi^c . dpi^d); with canonical fields the Feynman rule for all-incoming momenta
  q_1..q_4 is M = - sum_{sigma in S4} T[a_s1, a_s2, a_s3, a_s4] (q_s3 . q_s4).
  2 -> 2 (ab -> cd): q = (p1, p2, -p3, -p4); q1.q2 = q3.q4 = s/2, q1.q3 = q2.q4 = t/2, q1.q4 = q2.q3 = u/2, so
  M = alpha s + beta t + gamma u. With t = -(s/2)(1 - x), u = -(s/2)(1 + x):
  a_0 = (1/64 pi) int M dx = (s/32 pi)(alpha - (beta + gamma)/2);  a_1 = (1/64 pi) int x M dx = (s/192 pi)(beta - gamma);
  a_2 = 0 at this order. Coupled channels: ordered pairs, symmetric (J even) / antisymmetric (J odd) pair states.
  Unitarity: |Re a_J| <= 1/2 -> Lambda_U = f/sqrt(2 c_max), c_max = max |eigenvalue of a_J/(s/f^2)|; soft |a_J| <= 1.
"""
import sys, json, math, itertools
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
PI = math.pi
out = {}

def gen(eta, A, B):
    n = len(eta); X = np.zeros((n, n)); X[A, B] = 1.0; X[B, A] = -eta[A] * eta[B]; return X
def comm(A, B): return A @ B - B @ A

class Coset:
    def __init__(self, name, eta, th0, pairs, kappa):
        self.name = name; self.eta = np.array(eta, float); self.th0 = np.array(th0, float)
        X = np.array([gen(self.eta, A, B) for (A, B) in pairs])
        # quadratic form: L_2 = (f^2/2) G_cd dpi dpi with G_cd = -2 kappa tr([X_c, th0][X_d, th0])
        C = np.array([comm(x, self.th0) for x in X])
        G = -2 * kappa * np.einsum('cij,dji->cd', C, C)
        self.G_raw = G
        g0 = np.diag(G)
        assert np.allclose(G, np.diag(g0), atol=1e-12) and np.allclose(g0, g0[0]), f'{name}: G not proportional to 1'
        assert g0[0] > 0, f'{name}: wrong-sign kinetic term, flip kappa'
        self.g0 = g0[0]; self.X = X / math.sqrt(g0[0]); self.kappa = kappa; self.n = len(pairs)
    def quartic(self, param='exp'):
        X, th0, k = self.X, self.th0, self.kappa
        C = np.array([comm(x, th0) for x in X])                                   # [X_a, th0]
        if param == 'exp':
            CC = np.einsum('aij,bjk->abik', X, C) - np.einsum('bij,ajk->abik', C, X)   # [X_a, C_b] = [X_a,[X_b,th0]]
            # E2_{bd} (coefficient of pi^b dpi^d in d theta_2) = 1/2([X_d,[X_b,th0]] + [X_b,[X_d,th0]])
            E2 = 0.5 * (CC.transpose(1, 0, 2, 3) + CC)
            CCC = np.einsum('aij,bcjk->abcik', X, CC) - np.einsum('bcij,ajk->abcik', CC, X)  # [X_a, CC_bc]
            # E3_{abd} = 1/6 ([X_d,[X_a,[X_b,th0]]] + [X_a,[X_d,[X_b,th0]]] + [X_a,[X_b,[X_d,th0]]])
            # index order of E3[a,b,d]: term1 = CCC[d,a,b], term2 = CCC[a,d,b], term3 = CCC[a,b,d]
            E3 = (np.transpose(CCC, (1, 2, 0, 3, 4)) + np.transpose(CCC, (0, 2, 1, 3, 4)) + CCC) / 6.0
        else:                                                                     # Cayley map, theta to O(Pi^3)
            # theta1 = [Pi,th0]; theta2 = 1/2 Pi^2 th0 - Pi th0 Pi + 1/2 th0 Pi^2;
            # theta3 = 1/4 Pi^3 th0 - 1/2 Pi^2 th0 Pi + 1/2 Pi th0 Pi^2 - 1/4 th0 Pi^3
            XX = np.einsum('aij,bjk->abik', X, X)
            # d theta2, coefficient of pi^b dpi^d: from Pi Pi th0 -> (X_d X_b + X_b X_d) th0 / 2, etc.
            P2th = np.einsum('bdik,kl->bdil', XX, th0)                             # X_b X_d th0
            thP2 = np.einsum('ij,bdjk->bdik', th0, XX)                             # th0 X_b X_d
            PthP = np.einsum('bij,jk,dkl->bdil', X, th0, X)                        # X_b th0 X_d
            # coefficient of pi^b dpi^d in d(1/2 Pi^2 th0 - Pi th0 Pi + 1/2 th0 Pi^2):
            E2 = 0.5 * (P2th + P2th.transpose(1, 0, 2, 3)) - (PthP + PthP.transpose(1, 0, 2, 3)) \
                + 0.5 * (thP2 + thP2.transpose(1, 0, 2, 3))
            # theta3 words, d acting on each of the three Pi positions; coefficient of pi^a pi^b dpi^d
            XXX = np.einsum('aij,bjk,ckl->abcil', X, X, X)                         # X_a X_b X_c
            w1 = np.einsum('abcik,kl->abcil', XXX, th0)                            # P P P th0
            w2 = np.einsum('abik,kl,clm->abcim', XX, th0, X)                       # P P th0 P
            w3 = np.einsum('aij,jk,bckl->abcil', X, th0, XX)                       # P th0 P P
            w4 = np.einsum('ij,abcjk->abcik', th0, XXX)                            # th0 P P P
            W = 0.25 * w1 - 0.5 * w2 + 0.5 * w3 - 0.25 * w4                       # theta3 multilinear in (a,b,c) slots
            # d replaces one slot by D: E3[a,b,d] = W[d,a,b] + W[a,d,b] + W[a,b,d]
            E3 = np.transpose(W, (1, 2, 0, 3, 4)) + np.transpose(W, (0, 2, 1, 3, 4)) + W
        T1 = 2 * np.einsum('cij,abdji->abcd', C, E3)                               # 2 tr(dtheta1 dtheta3)
        T2 = np.einsum('acij,bdji->abcd', E2, E2)                                  # tr(dtheta2 dtheta2)
        return -k * (T1 + T2)                                                      # L_4 = f^2 sum T pi pi dpi.dpi

    def amplitude(self, T):
        """alpha, beta, gamma with M(ab -> cd) = alpha s + beta t + gamma u (units of 1/f^2)."""
        n = self.n
        alpha = np.zeros((n,) * 4); beta = np.zeros((n,) * 4); gamma = np.zeros((n,) * 4)
        pair_type = {frozenset({0, 1}): 's', frozenset({2, 3}): 's', frozenset({0, 2}): 't', frozenset({1, 3}): 't',
                     frozenset({0, 3}): 'u', frozenset({1, 2}): 'u'}
        for sig in itertools.permutations(range(4)):
            inv = [0] * 4
            for slot, line in enumerate(sig): inv[line] = slot
            P = np.transpose(T, axes=inv)                                          # P[a1,a2,a3,a4] = T[a_s1,...]
            typ = pair_type[frozenset({sig[2], sig[3]})]
            term = -0.5 * P
            if typ == 's': alpha += term
            elif typ == 't': beta += term
            else: gamma += term
        return alpha, beta, gamma

    def partial_waves(self, alpha, beta, gamma):
        n = self.n; N2 = n * n
        A0 = (alpha - 0.5 * (beta + gamma)).reshape(N2, N2) / (32 * PI)
        A1 = (beta - gamma).reshape(N2, N2) / (192 * PI)
        A0 = 0.5 * (A0 + A0.T); A1 = 0.5 * (A1 + A1.T)
        swap = np.zeros((N2, N2))
        for a in range(n):
            for b in range(n): swap[a * n + b, b * n + a] = 1.0
        PS = 0.5 * (np.eye(N2) + swap); PA = 0.5 * (np.eye(N2) - swap)
        def spec(A, Pr):
            ev, vec = np.linalg.eigh(Pr)
            B = vec[:, ev > 0.5]                                                   # orthonormal basis of the subspace
            return np.linalg.eigvalsh(B.T @ A @ B)
        return spec(A0, PS), spec(A1, PA)

def make_coset(name, eta, th0, pairs, kappa_abs):
    """the sign of kappa that gives a healthy kinetic term (G > 0)"""
    Xt = gen(np.array(eta, float), *pairs[0]); Ct = comm(Xt, np.array(th0, float))
    sgn = -np.sign(np.trace(Ct @ Ct))
    return Coset(name, eta, th0, pairs, kappa=float(sgn) * kappa_abs)

def summarise(ev, tol=1e-9):
    vals = []
    for v in sorted(ev):
        if vals and abs(vals[-1][0] - v) < tol * max(1, abs(v)): vals[-1][1] += 1
        else: vals.append([v, 1])
    return [(float(v), m) for v, m in vals]

def sectional(cos):
    """sectional curvature K(X_0, X_1) of the G = 1 metric, R(X,Y)Z = -[[X,Y],Z], <A,B> = -2 kappa tr([A,th0][B,th0])"""
    X0, X1 = cos.X[0], cos.X[1]
    def ip(A, B): return -2 * cos.kappa * np.trace(comm(A, cos.th0) @ comm(B, cos.th0))
    RXY_Y = -comm(comm(X0, X1), X1)
    return ip(RXY_Y, X0) / (ip(X0, X0) * ip(X1, X1) - ip(X0, X1) ** 2)

def analyse(cos, label, param='exp'):
    T = cos.quartic(param); al, be, ga = cos.amplitude(T)
    e0, e1 = cos.partial_waves(al, be, ga)
    return T, (al, be, ga), e0, e1

# ---------------------------------------------------------------- U0: O(N+1)/O(N) and SO(N,1)/SO(N)
print('U0 controls (eigenvalues of a_J in units of s/f^2; textbook x K, K = sectional curvature of the G = 1 metric):')
ctrl = {}
for N in (3, 6, 10):
    for kind in ('compact', 'noncompact'):
        eta = [1.0] * N + ([1.0] if kind == 'compact' else [-1.0])
        th0 = [1.0] * N + [-1.0]
        pairs = [(i, N) for i in range(N)]
        cos = make_coset(f'{kind} N={N}', eta, np.diag(th0), pairs, 1.0)
        K = sectional(cos)
        T, amp, e0, e1 = analyse(cos, kind)
        s0, s1 = summarise(e0), summarise(e1)
        sing = (N - 1) / (32 * PI) * K; symt = -1 / (32 * PI) * K; anti = 1 / (96 * PI) * K
        # identify the singlet: the largest-|.| J = 0 eigenvalue with multiplicity 1
        got_sing = [v for v, m in s0 if m == 1]
        got_symt = [v for v, m in s0 if m == N * (N + 1) // 2 - 1]
        got_anti = [v for v, m in s1 if m == N * (N - 1) // 2]
        ok = (len(got_sing) == 1 and abs(got_sing[0] - sing) < 1e-10 and len(got_symt) == 1 and abs(got_symt[0] - symt) < 1e-10
              and len(got_anti) == 1 and abs(got_anti[0] - anti) < 1e-10)
        ctrl[f'{kind}|{N}'] = {'K': K, 'J0': s0, 'J1': s1, 'textbook_xK': [sing, symt, anti], 'match': bool(ok)}
        print(f'   {kind:10s} N = {N:2d}: K = {K:+.4f}; J=0 {[(round(v, 6), m) for v, m in s0]}; J=1 {[(round(v, 6), m) for v, m in s1]}; '
              f'textbook x K: singlet {sing:+.6f}, sym-traceless {symt:+.6f}, antisym {anti:+.6f} -> match {ok}')
out['U0'] = ctrl
# ---------------------------------------------------------------- U1: class N, SO(6,4)/(SO(6) x SO(4)), W3 normalisation
etaV = [1.0] * 6 + [-1.0] * 4
th0V = np.diag([1.0] * 6 + [-1.0] * 4)
boosts = [(i, j) for i in range(6) for j in range(6, 10)]
cosN = Coset('class N  SO(6,4)/(SO(6)xSO(4))', etaV, th0V, boosts, kappa=1.0 / 16.0)
print(f'\nU1: class N coset, W3 normalisation L = -(f^2/16) tr(d theta d theta): G = {cosN.g0:.6f} x 1 '
      f'(1 means L_2 = (f^2/2) delta dpi dpi, F = f); sectional curvature K(X_0,X_1) = {sectional(cosN):+.4f}')
out['U1_G'] = cosN.g0
T_e, amp_e, e0, e1 = analyse(cosN, 'N', 'exp')
T_c, amp_c, e0c, e1c = analyse(cosN, 'N', 'cayley')
s0, s1 = summarise(e0), summarise(e1)
print('   J = 0 eigenvalues (units of s/f^2) and multiplicities:', [(round(v, 6), m) for v, m in s0])
print('   J = 1 eigenvalues (units of s/f^2) and multiplicities:', [(round(v, 6), m) for v, m in s1])
# second method: Cayley parametrisation, on-shell comparison (M = (alpha - gamma) s + (beta - gamma) t)
al, be, ga = amp_e; alc, bec, gac = amp_c
dev_os = max(np.abs((al - ga) - (alc - gac)).max(), np.abs((be - ga) - (bec - gac)).max())
dev_off = max(np.abs(al - alc).max(), np.abs(be - bec).max(), np.abs(ga - gac).max())
dev_pw = max(np.abs(np.sort(e0) - np.sort(e0c)).max(), np.abs(np.sort(e1) - np.sort(e1c)).max())
print(f'   second method (Cayley map): on-shell amplitudes differ by {dev_os:.1e} (off-shell coefficients by {dev_off:.1e}); '
      f'partial-wave spectra differ by {dev_pw:.1e}')
# third check: compact dual SO(10)/(SO(6) x SO(4))
cosD = make_coset('compact dual SO(10)/(SO(6)xSO(4))', [1.0] * 10, th0V, boosts, 1.0 / 16.0)
TD, ampD, e0D, e1D = analyse(cosD, 'dual')
dev_dual = max(np.abs(np.sort(e0) - np.sort(-e0D)).max(), np.abs(np.sort(e1) - np.sort(-e1D)).max())
print(f'   compact dual: G = {cosD.g0:.6f}; its spectra equal minus class N\'s to {dev_dual:.1e} '
      f'(J=0 {[(round(v, 6), m) for v, m in summarise(e0D)]})')
cmax = max(np.abs(e0).max(), np.abs(e1).max())
which = 'J=0' if np.abs(e0).max() >= np.abs(e1).max() else 'J=1'
sing_vec = None
LU_over_f = 1 / math.sqrt(2 * cmax)
print(f'   c_max = {cmax:.6f} ({which}); Lambda_U = f/sqrt(2 c_max) = {LU_over_f:.4f} f (primary, |Re a| <= 1/2); '
      f'{math.sqrt(2) * LU_over_f:.4f} f (soft, |a| <= 1). For comparison 4 pi f = {4 * PI:.3f} f, 4 pi f/sqrt24 = {4 * PI / math.sqrt(24):.3f} f')
out['U1'] = {'J0': s0, 'J1': s1, 'cayley_onshell_dev': float(dev_os), 'cayley_pw_dev': float(dev_pw), 'dual_dev': float(dev_dual),
             'c_max': float(cmax), 'channel': which, 'LambdaU_over_f': LU_over_f, 'LambdaU_soft_over_f': math.sqrt(2) * LU_over_f}
# the strongest channel: is it the SO(6) x SO(4) singlet? (overlap with delta_ab / sqrt 24)
n = cosN.n; A0 = ((al - 0.5 * (be + ga)).reshape(n * n, n * n)) / (32 * PI); A0 = 0.5 * (A0 + A0.T)
v = np.eye(n).reshape(-1) / math.sqrt(n)
print(f'   singlet state delta_ab/sqrt24: <a_0> = {v @ A0 @ v:+.6f} s/f^2, |A0 v - <a_0> v| = {np.linalg.norm(A0 @ v - (v @ A0 @ v) * v):.1e}')
out['U1']['singlet_a0'] = float(v @ A0 @ v)
# ---------------------------------------------------------------- U2: GeV at S3 and S1, neglected terms
pts = {'S3 (W4 N3 / W5)': dict(f=1.2840e15, Mb=5.0417e14, g=0.5555), 'S1 (W3)': dict(f=2.197e15, Mb=8.6312e14, g=0.5555)}
window = (1.0e16, 2.4e16)
print('\nU2: unitarity scale in GeV (W5 window 1.0e16 - 2.4e16 GeV):')
res = {}
for k, p in pts.items():
    LU = LU_over_f * p['f']; LUs = math.sqrt(2) * LU
    corr_m = (p['Mb'] / LU) ** 2
    corr_g = p['g'] ** 2 / (16 * PI) / 0.5          # a gauge-exchange partial wave ~ g^2/(16 pi), relative to the limit 1/2
    res[k] = dict(LambdaU=LU, LambdaU_soft=LUs, four_pi_f=4 * PI * p['f'], Mb2_over_s=corr_m, g2_rel=corr_g,
                  gap=2.435e18 / LU)
    print(f'   {k:16s}: f = {p["f"]:.4e}; Lambda_U = {LU:.3e} (soft {LUs:.3e}); 4 pi f = {4 * PI * p["f"]:.3e}; '
          f'Lambda_U / window lower edge = {LU / window[0]:.3f} (soft {LUs / window[0]:.3f}); neglected: M_b^2/s = {corr_m:.3f}, '
          f'g^2/(16 pi) / (1/2) = {corr_g:.4f}; Mbar/Lambda_U = {2.435e18 / LU:.0f}')
out['U2'] = res
LU3, LU3s = res['S3 (W4 N3 / W5)']['LambdaU'], res['S3 (W4 N3 / W5)']['LambdaU_soft']
if LU3 < window[0] and LU3s < window[0]: verdict = 'W5-EXCLUDED'
elif LU3 < window[0]: verdict = 'W5-MARGINAL'
else: verdict = 'W5-ALLOWED'
print(f'\nW6 verdict (protocol words): {verdict}')
out['verdict'] = verdict
json.dump(out, open('w6_unitarity_output.json', 'w'), indent=1, default=float)
print('done')

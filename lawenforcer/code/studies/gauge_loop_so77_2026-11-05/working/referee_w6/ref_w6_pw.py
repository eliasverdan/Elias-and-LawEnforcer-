"""Referee of Workstream 6 (independent code; w6/w6_unitarity.py is read but neither imported nor run).

What is recomputed here, by routes different from W6's (exponential map + Cayley map + ordered-pair 1/(64 pi) bookkeeping):

  Route B (direct Feynman rule in a third parametrisation). The positive 6-plane V+ of R^{6,4} is the graph of a 4x6
    matrix Z: V+ = span of the columns of B = [1_6; Z], and theta = 2 B (B^T eta B)^-1 B^T eta - 1 (the eta-orthogonal
    involution with +1 eigenspace V+; rational in Z; neither e^Pi nor Cayley). W3's Lagrangian
    L = -(f^2/16) tr(d theta d theta) is evaluated EXACTLY in these coordinates (exact derivative of the inverse); its
    metric g(Z) and the quartic coefficients are taken (i) from a closed form verified at random finite Z and (ii) by
    Richardson finite differences of the exact metric. The 2 -> 2 amplitude is evaluated numerically at explicit massless
    CM four-momenta, projected on Legendre polynomials by Gauss-Legendre quadrature, and the coupled-channel matrices
    are built on physical channel states {ab} (a <= b for even J, a < b for odd J) with the textbook
    distinguishable-particle factor 1/(32 pi) and 1/sqrt2 per identical pair.
  Route A (curvature). With L_4 = -(1/6) R_acbd phi^c phi^d dphi^a.dphi^b (Riemann normal coordinates; sign fixed by the
    sphere, where R_abab = +1/F^2) the on-shell amplitude gives, in the channel normalisation above,
      T_0({ab},{cd}) = N_ab N_cd (R_acbd + R_adbc)/(32 pi),   T_1({ab},{cd}) = R_abcd/(96 pi)   (units s/F^2).
    R is computed (A1) from Lie brackets, R(X,Y)Z = -[[X,Y],Z], with W3's metric <A,B> = -(1/8) tr([A,th0][B,th0]);
    (A2) from second derivatives of the graph-coordinate metric at Z = 0 (where dg = 0), no Lie algebra at all.
  Controls with ABSOLUTE normalisation: O(N+1)/O(N) and SO(N,1)/SO(N) for N = 3, 6, 10, in the textbook n-field form
    L = (F^2/2) dn.dn (resp. the hyperboloid), and as the q = 1 case of the same graph-coordinate code in W3's
    normalisation (which must then be the textbook model with F = f).
  Group theory: SO(6) and SO(4) (= SU(2)_L x SU(2)_R) Casimirs on every eigenspace, and the check of the closed form
    a_J(R) = -/+ c_J [C2(V) - C2(R)/2] s/f^2, c_0 = 1/(16 pi), c_1 = 1/(48 pi), C2 in canonical normalisation (gen/sqrt2).
  Normalisation chain: the canonical gauge normalisation (kappa = 2/g^2 along gen(A,B), checked on the spinor 4 of
    so(6) = su(4) built from Cl(6)) and the boost mass from the same L; Lambda_U in physical units, sqrt(4 pi) M_b / g.
"""
import sys, math, json, itertools, time
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
PI = math.pi
T0 = time.time()
OUT = {}
def log(*a):
    print(*a, flush=True)

# =================================================================== route B machinery: amplitude and partial waves
GLX, GLW = np.polynomial.legendre.leggauss(8)          # exact for polynomials of degree <= 15 in cos(theta)
def mdot(p, q):
    return p[0] * q[0] - p[1] * q[1] - p[2] * q[2] - p[3] * q[3]
def incoming(cth, rs=1.0):
    """massless CM kinematics, metric (+,-,-,-); returns the four momenta as all-incoming (p1, p2, -p3, -p4)"""
    E = 0.5 * rs; sth = math.sqrt(max(0.0, 1.0 - cth * cth))
    p1 = np.array([E, 0.0, 0.0, E]); p2 = np.array([E, 0.0, 0.0, -E])
    p3 = np.array([E, E * sth, 0.0, E * cth]); p4 = np.array([E, -E * sth, 0.0, -E * cth])
    return [p1, p2, -p3, -p4]
def amplitude(W, cth):
    """L_4 = sum W[A,B,C,D] phi^A phi^B (dphi^C . dphi^D) (canonical fields, units 1/F^2).
    i M = i sum_{assignments} W (-i k_C).(-i k_D)  =>  M = - sum_{sigma} W[a_sigma(0..3)] k_sigma(2).k_sigma(3).
    Returns M[a1,a2,a3,a4] for a1(p1) a2(p2) -> a3(p3) a4(p4) at s = 1."""
    k = incoming(cth)
    KK = np.array([[mdot(k[i], k[j]) for j in range(4)] for i in range(4)])
    M = np.zeros(W.shape)
    for sig in itertools.permutations(range(4)):           # sig[slot] = external leg put in that slot of W
        axes = [0] * 4
        for slot, leg in enumerate(sig):
            axes[leg] = slot                                   # result axis 'leg' <- W axis 'slot'
        M -= np.transpose(W, axes) * KK[sig[2], sig[3]]
    return M
def legendre_moments(W):
    n = W.shape[0]; mom = {J: np.zeros((n,) * 4) for J in (0, 1, 2)}
    for x, w in zip(GLX, GLW):
        M = amplitude(W, x)
        for J in (0, 1, 2):
            mom[J] += w * np.polynomial.legendre.Legendre.basis(J)(x) * M
    return mom
def channels(n, J):
    return [(a, b) for a in range(n) for b in range(a if J % 2 == 0 else a + 1, n)]
def channel_matrix(mom_J, n, J):
    ch = channels(n, J)
    ia = np.array([c[0] for c in ch]); ib = np.array([c[1] for c in ch])
    N = np.array([1 / math.sqrt(2) if a == b else 1.0 for a, b in ch])
    T = mom_J[ia[:, None], ib[:, None], ia[None, :], ib[None, :]] * np.outer(N, N) / (32 * PI)
    return T, ch
def pw_from_W(W):
    n = W.shape[0]; mom = legendre_moments(W); res = {}
    for J in (0, 1, 2):
        T, ch = channel_matrix(mom[J], n, J)
        res[J] = dict(T=T, ch=ch, herm=float(np.abs(T - T.T).max()), ev=np.linalg.eigvalsh(0.5 * (T + T.T)))
    return res
def pw_from_R(R):
    """route A: channel matrices from the Riemann tensor R_abcd = <R(X_a,X_b)X_d, X_c> (units 1/F^2)"""
    n = R.shape[0]; res = {}
    ch0 = channels(n, 0); ch1 = channels(n, 1)
    S = np.einsum('acbd->abcd', R) + np.einsum('adbc->abcd', R)    # S[a,b,c,d] = R_acbd + R_adbc
    ia = np.array([c[0] for c in ch0]); ib = np.array([c[1] for c in ch0])
    N = np.array([1 / math.sqrt(2) if a == b else 1.0 for a, b in ch0])
    T0m = S[ia[:, None], ib[:, None], ia[None, :], ib[None, :]] * np.outer(N, N) / (32 * PI)
    ja = np.array([c[0] for c in ch1]); jb = np.array([c[1] for c in ch1])
    T1m = R[ja[:, None], jb[:, None], ja[None, :], jb[None, :]] / (96 * PI)
    for J, T, ch in ((0, T0m, ch0), (1, T1m, ch1)):
        res[J] = dict(T=T, ch=ch, herm=float(np.abs(T - T.T).max()), ev=np.linalg.eigvalsh(0.5 * (T + T.T)))
    return res
def multiplets(ev, tol=1e-9):
    out = []
    for v in np.sort(ev):
        if out and abs(out[-1][0] - v) < tol:
            out[-1][1] += 1
        else:
            out.append([float(v), 1])
    return [(round(v, 12), m) for v, m in out]
def spec_str(ev, unit, uname):
    return ', '.join(f'{v / unit:+.6f} {uname} (x{m})' for v, m in multiplets(ev))
def spec_diff(e1, e2):
    return float(np.abs(np.sort(e1) - np.sort(e2)).max())

# =================================================================== Lagrangians
def W_textbook(N, sign):
    """O(N+1)/O(N) (sign +1) or SO(N,1)/SO(N) (sign -1): n = (pi, sqrt(1 -/+ pi^2)), L = (F^2/2)(dpi^2 +/- (pi.dpi)^2/(1 -/+ pi^2));
    quartic, canonical phi = F pi: L_4 = sign (1/2F^2) (phi.dphi)^2"""
    W = np.zeros((N,) * 4)
    for a in range(N):
        for b in range(N):
            W[a, b, a, b] += 0.5 * sign
    return W

class Graph:
    """Grassmannian of positive p-planes in R^{p, q} (eps = -1, non-compact) or of p-planes in R^{p+q} (eps = +1, compact),
    in graph coordinates Z (q x p); index k = alpha*p + i for Z[alpha, i]. sigma = sign making the kinetic term healthy
    with L = -sigma (f^2/16) tr(d theta d theta) (sigma = +1 for W3's non-compact case)."""
    def __init__(self, p, q, eps):
        self.p, self.q, self.eps = p, q, eps; self.n = p * q; self.dim = p + q
        self.eta = np.diag([1.0] * p + [float(eps)] * q)
        self.E = []
        for al in range(q):
            for i in range(p):
                E = np.zeros((p + q, p)); E[p + al, i] = 1.0; self.E.append(E)
        self.sigma = 1.0
        g0 = self.metric(np.zeros((q, p)))
        self.sigma = 1.0 if g0[0, 0] > 0 else -1.0
    def theta(self, Z):
        B = np.vstack([np.eye(self.p), Z]); S = B.T @ self.eta @ B
        return 2 * B @ np.linalg.inv(S) @ B.T @ self.eta - np.eye(self.dim)
    def dtheta(self, Z):
        B = np.vstack([np.eye(self.p), Z]); S = B.T @ self.eta @ B; Si = np.linalg.inv(S)
        BtE = B.T @ self.eta
        out = []
        for E in self.E:
            dS = E.T @ self.eta @ B + BtE @ E
            dP = E @ Si @ BtE + B @ (-Si @ dS @ Si) @ BtE + B @ Si @ E.T @ self.eta
            out.append(2 * dP)
        return np.array(out)
    def metric(self, Z):
        d = self.dtheta(Z)
        return -(self.sigma / 8.0) * np.einsum('kij,lji->kl', d, d)
    def metric_closed(self, Z):
        """closed form to be verified: g(V,V) = tr[(1 + eps Z^T Z)^-1 V^T (1 + eps Z Z^T)^-1 V]"""
        A = np.linalg.inv(np.eye(self.p) + self.eps * Z.T @ Z); C = np.linalg.inv(np.eye(self.q) + self.eps * Z @ Z.T)
        G = np.zeros((self.n, self.n))
        for k, Ek in enumerate(self.E):
            Vk = Ek[self.p:, :]
            for l, El in enumerate(self.E):
                Vl = El[self.p:, :]
                G[k, l] = np.trace(A @ Vk.T @ C @ Vl)
        return 0.5 * (G + G.T)
    def W_closed(self):
        """quartic of the closed form: L_4 = (f^2/2)(-eps)(tr[Z^T Z dZ^T dZ] + tr[dZ^T Z Z^T dZ]); canonical phi = f Z"""
        p, q, n = self.p, self.q, self.n
        W = np.zeros((n,) * 4); ix = lambda al, i: al * p + i
        c = -0.5 * self.eps
        for al in range(q):
            for be in range(q):
                for i in range(p):
                    for j in range(p):
                        W[ix(al, i), ix(al, j), ix(be, j), ix(be, i)] += c      # Z_ai Z_aj dZ_bj dZ_bi
                        W[ix(al, j), ix(be, j), ix(al, i), ix(be, i)] += c      # dZ_ai Z_aj Z_bj dZ_bi
        return W
    def d2metric(self, h=0.02):
        """D[m,n,k,l] = d_m d_n g_kl at Z = 0 (Richardson-extrapolated central differences of the exact metric; g is even)"""
        n = self.n; g0 = self.metric(np.zeros((self.q, self.p)))
        def est(hh):
            D = np.zeros((n,) * 4)
            for m in range(n):
                for k in range(m, n):
                    if m == k:
                        Z = np.zeros(n); Z[m] = hh
                        val = 2 * (self.metric(Z.reshape(self.q, self.p)) - g0) / hh ** 2
                    else:
                        Zp = np.zeros(n); Zp[m] = hh; Zp[k] = hh
                        Zm = np.zeros(n); Zm[m] = hh; Zm[k] = -hh
                        val = (self.metric(Zp.reshape(self.q, self.p)) - self.metric(Zm.reshape(self.q, self.p))) / (2 * hh ** 2)
                    D[m, k] = val; D[k, m] = val
            return D
        D1 = est(h); D2 = est(h / 2)
        return (4 * D2 - D1) / 3, float(np.abs(D2 - D1).max())

def W_from_D(D):
    return 0.25 * D                      # L = (f^2/2) g_kl dZ dZ -> L_4 = (f^2/4) d_m d_n g_kl Z^m Z^n dZ^k dZ^l
def R_from_D(D):
    # R_abcd = 1/2 (g_ad,bc + g_bc,ad - g_ac,bd - g_bd,ac), g_xy,zw = D[z,w,x,y]
    return 0.5 * (np.einsum('bcad->abcd', D) + np.einsum('adbc->abcd', D) - np.einsum('bdac->abcd', D) - np.einsum('acbd->abcd', D))

def lie_curvature(eta, th0, pairs, sigma=1.0):
    """A1: X = gen(A,B) (X[A,B] = 1, X[B,A] = -eta_A eta_B), metric <A,B> = -(sigma/8) tr([A,th0][B,th0]) normalised to 1,
    R_abcd = <R(X_a,X_b)X_d, X_c> = -<[[X_a,X_b],X_d], X_c>"""
    n = len(eta); X = []
    for (A, B) in pairs:
        M = np.zeros((n, n)); M[A, B] = 1.0; M[B, A] = -eta[A] * eta[B]; X.append(M)
    X = np.array(X)
    cm = lambda P, Q: P @ Q - Q @ P
    ip = lambda P, Q: -(sigma / 8.0) * np.trace(cm(P, th0) @ cm(Q, th0))
    G = np.array([[ip(P, Q) for Q in X] for P in X])
    assert np.allclose(G, G[0, 0] * np.eye(len(X))) and G[0, 0] > 0
    X = X / math.sqrt(G[0, 0])
    XX = np.einsum('aij,bjk->abik', X, X) - np.einsum('bij,ajk->abik', X, X)          # [X_a, X_b]
    Y = np.einsum('abij,djk->abdik', XX, X) - np.einsum('dij,abjk->abdik', X, XX)    # [[X_a, X_b], X_d]
    Ct = np.array([cm(x, th0) for x in X])                                           # [X_c, th0]
    YC = np.einsum('abdij,jk->abdik', Y, th0) - np.einsum('ij,abdjk->abdik', th0, Y)  # [Y, th0]
    ipYX = -(sigma / 8.0) * np.einsum('abdij,cji->abdc', YC, Ct)                      # <Y_abd, X_c>
    R = -np.transpose(ipYX, (0, 1, 3, 2))                                             # R[a,b,c,d] = -<Y_abd, X_c>
    return R, G[0, 0]

# =================================================================== C0: controls with absolute normalisation
log('C0  CONTROLS (absolute: textbook O(N) chiral partial waves, units s/F^2)')
ctrl = {}
for N in (3, 6, 10):
    tb = dict(singlet=(N - 1) / (32 * PI), symtr=-1 / (32 * PI), anti=1 / (96 * PI))
    for sign, nm in ((+1, 'compact O(N+1)/O(N)'), (-1, 'non-compact SO(N,1)/SO(N)')):
        r = pw_from_W(W_textbook(N, sign))
        e0, e1, e2 = r[0]['ev'], r[1]['ev'], r[2]['ev']
        want0 = np.sort([sign * tb['singlet']] + [sign * tb['symtr']] * (N * (N + 1) // 2 - 1))
        want1 = np.array([sign * tb['anti']] * (N * (N - 1) // 2))
        d0, d1 = spec_diff(e0, want0), spec_diff(e1, want1)
        # same model as the q = 1 case of the graph code in W3's normalisation (F must equal f)
        gr = Graph(N, 1, -1 if sign < 0 else +1)
        rg = pw_from_W(gr.W_closed())
        dg = max(spec_diff(rg[0]['ev'], want0), spec_diff(rg[1]['ev'], want1))
        Dq, rich = gr.d2metric()
        rA2 = pw_from_R(R_from_D(Dq))
        dA2 = max(spec_diff(rA2[0]['ev'], want0), spec_diff(rA2[1]['ev'], want1))
        # Lie-bracket curvature in W3's normalisation, theta0 = diag(1_N, -1), generators gen(i, N)
        etaq = [1.0] * N + [1.0 if sign > 0 else -1.0]
        Rl, _ = lie_curvature(etaq, np.diag([1.0] * N + [-1.0]), [(i, N) for i in range(N)], sigma=(-1.0 if sign > 0 else 1.0))
        rA1 = pw_from_R(Rl)
        dA1 = max(spec_diff(rA1[0]['ev'], want0), spec_diff(rA1[1]['ev'], want1))
        # tolerances: exact routes 1e-12; the finite-difference route (Richardson, h = 0.02/0.01) 1e-6
        # (run 1 used 1e-8 for all and stopped here: the finite-difference route sits at 1e-8 - 4e-8; no number changed)
        ok = max(d0, d1, dg, dA1, float(np.abs(e2).max())) < 1e-12 and dA2 < 1e-6
        ctrl[f'{nm}|N={N}'] = dict(textbook_dev=max(d0, d1), graph_W3norm_dev=dg, curvature_fd_dev=dA2, curvature_lie_W3norm_dev=dA1,
                                   J2_max=float(np.abs(e2).max()), ok=ok)
        log(f'   {nm:26s} N = {N:2d}: textbook form dev {max(d0, d1):.1e}; graph coords in W3 normalisation (q = 1, F = f) dev {dg:.1e}; '
            f'curvature route: R by finite differences {dA2:.1e}, R by Lie brackets (W3 norm) {dA1:.1e}; |a_2| <= {np.abs(e2).max():.1e} '
            f'-> {"PASS" if ok else "FAIL"}')
        log(f'        J = 0: {spec_str(e0, 1 / (32 * PI), "s/(32 pi F^2)")};  J = 1: {spec_str(e1, 1 / (96 * PI), "s/(96 pi F^2)")}')
OUT['C0'] = ctrl
assert all(v['ok'] for v in ctrl.values()), 'control failed'

# =================================================================== C1: class N in graph coordinates
log('\nC1  CLASS N: SO(6,4)/(SO(6) x SO(4)), W3 normalisation L = -(f^2/16) tr(d theta d theta), graph coordinates Z (4 x 6)')
grN = Graph(6, 4, -1)
rng = np.random.default_rng(20261106)
dev_closed = 0.0
for _ in range(5):
    Z = 0.3 * rng.normal(size=(4, 6))
    while np.linalg.eigvalsh(np.eye(6) - Z.T @ Z).min() <= 0.05:
        Z *= 0.8
    dev_closed = max(dev_closed, float(np.abs(grN.metric(Z) - grN.metric_closed(Z)).max()))
g0 = grN.metric(np.zeros((4, 6)))
th = grN.theta(np.zeros((4, 6)))
log(f'   theta(0) = diag(1_6, -1_4): {np.allclose(th, np.diag([1.0] * 6 + [-1.0] * 4))}')
Zt = 0.25 * rng.normal(size=(4, 6)); tht = grN.theta(Zt)
log(f'   checks at random Z: |theta^2 - 1| = {np.abs(tht @ tht - np.eye(10)).max():.1e}; |(eta theta)^T - eta theta| = '
    f'{np.abs((grN.eta @ tht).T - grN.eta @ tht).max():.1e}; signature of eta on V+: {np.linalg.eigvalsh(np.eye(6) - Zt.T @ Zt).min() > 0}')
log(f'   kinetic term: g(0) = {g0[0, 0]:.6f} x 1 (dev {np.abs(g0 - np.eye(24)).max():.1e}), i.e. L_2 = (f^2/2) dZ.dZ: canonical phi = f Z, F = f')
log(f'   closed form g(V,V) = tr[(1 - Z^T Z)^-1 V^T (1 - Z Z^T)^-1 V] verified at 5 random finite Z: max dev {dev_closed:.1e}')
OUT['C1_g0'] = float(g0[0, 0]); OUT['C1_closed_form_dev'] = dev_closed
t1 = time.time()
DN, richN = grN.d2metric()
WN_fd = W_from_D(DN); WN_cl = grN.W_closed()
sym = lambda W: 0.25 * (W + W.transpose(1, 0, 2, 3) + W.transpose(0, 1, 3, 2) + W.transpose(1, 0, 3, 2))
log(f'   quartic tensor: finite differences (Richardson step change {richN:.1e}) vs closed form: max dev {np.abs(sym(WN_fd) - sym(WN_cl)).max():.1e} '
    f'({time.time() - t1:.1f} s)')
rB = pw_from_W(WN_cl); rBfd = pw_from_W(WN_fd)
RN_fd = R_from_D(DN)
etaV = [1.0] * 6 + [-1.0] * 4; th0V = np.diag(etaV)
boosts = [(i, j) for i in range(6) for j in range(6, 10)]
RN_lie, gnorm = lie_curvature(etaV, th0V, boosts)
rA1 = pw_from_R(RN_lie); rA2 = pw_from_R(RN_fd)
u0, u1 = 1 / (32 * PI), 1 / (96 * PI)
log(f'   route B (Feynman rule, graph coordinates): J = 0 hermiticity {rB[0]["herm"]:.1e}, J = 1 {rB[1]["herm"]:.1e}, |a_2| max {np.abs(rB[2]["ev"]).max():.1e}')
log(f'     J = 0 (300 channels): {spec_str(rB[0]["ev"], u0, "s/(32 pi f^2)")}')
log(f'     J = 1 (276 channels): {spec_str(rB[1]["ev"], u1, "s/(96 pi f^2)")}')
log(f'     in W6 units of s/f^2: J = 0 {spec_str(rB[0]["ev"], 1.0, "")}; J = 1 {spec_str(rB[1]["ev"], 1.0, "")}')
dd = dict(B_fd=max(spec_diff(rB[0]['ev'], rBfd[0]['ev']), spec_diff(rB[1]['ev'], rBfd[1]['ev'])),
          A1_lie=max(spec_diff(rB[0]['ev'], rA1[0]['ev']), spec_diff(rB[1]['ev'], rA1[1]['ev'])),
          A2_fdR=max(spec_diff(rB[0]['ev'], rA2[0]['ev']), spec_diff(rB[1]['ev'], rA2[1]['ev'])))
log(f'   agreement of the spectra: B(closed W) vs B(finite-difference W) {dd["B_fd"]:.1e}; vs A1 (Lie-bracket R, W3 metric) {dd["A1_lie"]:.1e}; '
    f'vs A2 (R from the graph metric) {dd["A2_fdR"]:.1e}')
# W6's claimed spectra (R2), in units of s/f^2
claim0 = np.sort([-1 / (4 * PI)] + [-1 / (8 * PI)] * 9 + [-1 / (16 * PI)] * 110 + [1 / (16 * PI)] * 180)
claim1 = np.sort([-1 / (16 * PI)] * 6 + [-1 / (24 * PI)] * 15 + [0.0] * 255)
dc = max(spec_diff(rB[0]['ev'], claim0), spec_diff(rB[1]['ev'], claim1))
log(f'   W6 R2 claimed spectra (J = 0: -1/4pi x1, -1/8pi x9, -1/16pi x110, +1/16pi x180; J = 1: -1/16pi x6, -1/24pi x15, 0 x255): max dev {dc:.1e}')
OUT['C1'] = dict(J0=multiplets(rB[0]['ev']), J1=multiplets(rB[1]['ev']), J2max=float(np.abs(rB[2]['ev']).max()), agreement=dd, dev_vs_W6=dc)
# sectional curvatures and Ricci; the Lie basis X_(i, 6+alpha) corresponds to the graph coordinate Z[alpha, i]
# (theta = theta0 + [Pi, theta0] + ... = [[1, -2 Z^T], [2 Z, -1]] + ... gives Z = P^T for Pi = [[0, P], [P^T, 0]])
perm = [i * 4 + al for al in range(4) for i in range(6)]          # graph index k = alpha*6 + i  ->  Lie index i*4 + alpha
RN_lie_g = RN_lie[np.ix_(perm, perm, perm, perm)]
Ric = np.einsum('acbc->ab', RN_lie)
secs = sorted({round(float(RN_lie[a, b, a, b]), 10) for a in range(24) for b in range(24) if a != b})
log(f'   curvature: Lie-bracket R (W3 metric) vs R from the graph metric, same basis: max |difference| {np.abs(RN_lie_g - RN_fd).max():.1e}')
log(f'   sectional K over basis planes {secs} (-1 iff the two planes share an index); Ricci = {Ric[0, 0]:+.6f} x 1 (dev {np.abs(Ric - Ric[0, 0] * np.eye(24)).max():.1e})')
def Kplane(R, u, v):
    return float(np.einsum('abcd,a,b,c,d->', R, u, v, u, v) / (u @ u * (v @ v) - (u @ v) ** 2))
e = np.eye(24)
u_ = (e[0] + e[7]) / math.sqrt(2); v_ = (e[1] - e[6]) / math.sqrt(2)          # (Z_11 + Z_22)/sqrt2, (Z_12 - Z_21)/sqrt2
Kmin, Kmax = 0.0, -10.0
for _ in range(1000):
    u = rng.normal(size=24); v = rng.normal(size=24)
    k = Kplane(RN_fd, u, v); Kmin = min(Kmin, k); Kmax = max(Kmax, k)
log(f'   sectional curvature: random planes in [{Kmin:+.3f}, {Kmax:+.3f}]; the plane ((Z11+Z22), (Z12-Z21)) has K = {Kplane(RN_fd, u_, v_):+.4f} '
    f'(the most negative; range of the non-compact rank-4 Grassmannian [-2, 0] in this normalisation)')
OUT['C1_Ricci'] = float(Ric[0, 0]); OUT['C1_sectional_basis'] = secs
singlet = np.zeros(300); ch0 = rB[0]['ch']
for k_, (a, b) in enumerate(ch0):
    if a == b: singlet[k_] = 1 / math.sqrt(24)
a0s = singlet @ rB[0]['T'] @ singlet
log(f'   singlet state sum_a |aa>/sqrt24: <a_0> = {a0s:+.6f} s/f^2 = {a0s * 32 * PI:+.6f} s/(32 pi f^2) (Ric/(32 pi) = {Ric[0, 0] / (32 * PI):+.6f}); '
    f'eigenvector residual {np.linalg.norm(rB[0]["T"] @ singlet - a0s * singlet):.1e}')
OUT['C1_singlet_a0'] = float(a0s)

# =================================================================== C2: compact dual (graph coordinates, eps = +1, sigma = -1)
grD = Graph(6, 4, +1)
rD = pw_from_W(grD.W_closed())
dD = max(spec_diff(rB[0]['ev'], -rD[0]['ev']), spec_diff(rB[1]['ev'], -rD[1]['ev']))
log(f'\nC2  COMPACT DUAL SO(10)/(SO(6) x SO(4)) (healthy sign sigma = {grD.sigma:+.0f}, g(0) = {grD.metric(np.zeros((4, 6)))[0, 0]:.3f}): '
    f'spectra = minus class N to {dD:.1e}')
OUT['C2_dual_dev'] = dD

# =================================================================== C3: group theory of the eigenspaces
log('\nC3  GROUP THEORY: SO(6), SU(2)_L, SU(2)_R Casimirs (canonical normalisation, C2(6) = 5/2, C2(2) = 3/4) on each eigenspace')
def so_gen(n, i, j):
    M = np.zeros((n, n)); M[i, j] = 1.0; M[j, i] = -1.0; return M / math.sqrt(2)
p, q = 6, 4
def action_left(Bq):        # dZ = Bq Z  (so(4) acting on the V- index)
    t = np.zeros((24, 24))
    for k, E in enumerate(grN.E):
        dZ = Bq @ E[p:, :]; t[:, k] = dZ.reshape(-1)
    return t
def action_right(Ap):       # dZ = -Z Ap (so(6) acting on the V+ index)
    t = np.zeros((24, 24))
    for k, E in enumerate(grN.E):
        dZ = -E[p:, :] @ Ap; t[:, k] = dZ.reshape(-1)
    return t
t6 = [action_right(so_gen(6, i, j)) for i in range(6) for j in range(i + 1, 6)]
t4 = [action_left(so_gen(4, i, j)) for i in range(4) for j in range(i + 1, 4)]
# su(2)_L x su(2)_R from so(4): (anti-)self-dual combinations, normalised so that the doublet Casimir is 3/4
def L4(i, j):
    M = np.zeros((4, 4)); M[i, j] = 1.0; M[j, i] = -1.0; return M
JL = [0.5 * (L4(1, 2) + L4(0, 3)), 0.5 * (L4(2, 0) + L4(1, 3)), 0.5 * (L4(0, 1) + L4(2, 3))]
JR = [0.5 * (L4(1, 2) - L4(0, 3)), 0.5 * (L4(2, 0) - L4(1, 3)), 0.5 * (L4(0, 1) - L4(2, 3))]
tL = [action_left(M) for M in JL]; tR = [action_left(M) for M in JR]
I24 = np.eye(24)
def cas_single(ts):
    return -sum(t @ t for t in ts)
def cas_pair(ts):
    return -sum((np.kron(t, I24) + np.kron(I24, t)) @ (np.kron(t, I24) + np.kron(I24, t)) for t in ts)
C6s, C4s, CLs, CRs = cas_single(t6), cas_single(t4), cas_single(tL), cas_single(tR)
log(f'   one Goldstone: C2(SO6) = {C6s[0, 0]:.4f}, C2(SO4) = {C4s[0, 0]:.4f}, C2(L) = {CLs[0, 0]:.4f}, C2(R) = {CRs[0, 0]:.4f} '
    f'(expect 5/2, 3/2, 3/4, 3/4; proportional to 1: {all(np.allclose(C, C[0, 0] * I24) for C in (C6s, C4s, CLs, CRs))})')
assert np.allclose(CLs, 0.75 * I24) and np.allclose(CRs, 0.75 * I24) and np.allclose(C6s, 2.5 * I24)
C6p, CLp, CRp = cas_pair(t6), cas_pair(tL), cas_pair(tR)
def to_ordered(vecs, ch, J):
    out = np.zeros((576, vecs.shape[1]))
    for k_, (a, b) in enumerate(ch):
        if a == b:
            out[a * 24 + a] += vecs[k_]
        else:
            out[a * 24 + b] += vecs[k_] / math.sqrt(2)
            out[b * 24 + a] += (1 if J % 2 == 0 else -1) * vecs[k_] / math.sqrt(2)
    return out
QV = 4.0                                  # C2(V) = 5/2 + 3/2
gt = {}
for J in (0, 1):
    T = 0.5 * (rB[J]['T'] + rB[J]['T'].T); ev, vec = np.linalg.eigh(T)
    rows = []
    for v, m in multiplets(ev):
        sel = np.abs(ev - v) < 1e-9; P = to_ordered(vec[:, sel], rB[J]['ch'], J)
        # Casimirs restricted to the eigenspace: eigenvalues of P^T C P
        c6 = np.round(np.linalg.eigvalsh(P.T @ C6p @ P), 6); cl = np.round(np.linalg.eigvalsh(P.T @ CLp @ P), 6); cr = np.round(np.linalg.eigvalsh(P.T @ CRp @ P), 6)
        # joint labels: diagonalise a generic combination
        Mix = P.T @ (C6p + 0.1234 * CLp + 0.0567 * CRp) @ P
        w_, U = np.linalg.eigh(Mix); lab = {}
        for col in range(U.shape[1]):
            u = P @ U[:, col]
            key = (round(float(u @ C6p @ u), 4), round(float(u @ CLp @ u), 4), round(float(u @ CRp @ u), 4))
            lab[key] = lab.get(key, 0) + 1
        cJ = 1 / (16 * PI) if J == 0 else 1 / (48 * PI)
        pred = sorted({round(-cJ * (QV - (k[0] + k[1] + k[2]) / 2), 12) for k in lab})
        rows.append(dict(value=v, mult=m, labels={str(k): c for k, c in lab.items()}, closed_form=pred))
        unitname = 's/(32 pi f^2)' if J == 0 else 's/(96 pi f^2)'
        uu = 1 / (32 * PI) if J == 0 else 1 / (96 * PI)
        log(f'   J = {J}: {v / uu:+.4f} {unitname} (x{m}): (C2 SO6, C2 L, C2 R) -> multiplicity {lab}; closed form -c_J[C2(V) - C2(R)/2] = '
            f'{[round(x / uu, 6) for x in pred]}')
    gt[J] = rows
OUT['C3'] = gt
log('   irreps: (C2 SO6, jL(jL+1), jR(jR+1)) = (0,0,0) singlet; (0,2,2) = (1;3,3); (6,0,0) = (20\';1,1); (4,2,0)+(4,0,2) = (15;3,1)+(15;1,3);'
    ' (6,2,2) = (20\';3,3); J = 1: (0,2,0)+(0,0,2) = (1;3,1)+(1;1,3); (4,0,0) = (15;1,1); (6,..) and (4,2,2) zero')

# =================================================================== C4: normalisation chain (gauge field, boost mass)
log('\nC4  NORMALISATION CHAIN')
# (a) canonical generator normalisation from the spinor 4 of so(6) = su(4)
def cl_gammas(n):
    s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.array([[1, 0], [0, -1]], complex); I2 = np.eye(2)
    gs = []
    for k in range(n // 2):
        for s in (s1, s2):
            mats = [s3] * k + [s] + [I2] * (n // 2 - k - 1)
            M = mats[0]
            for X in mats[1:]: M = np.kron(M, X)
            gs.append(M)
    return gs
G6 = cl_gammas(6)
chir = np.eye(8, dtype=complex)
for g_ in G6: chir = chir @ g_
chir = chir * (1j) ** 3                             # (i)^3 g1...g6, squares to +1
Pp = 0.5 * (np.eye(8) + chir)
evc = np.linalg.eigvalsh(0.5 * (chir + chir.conj().T))
U = np.linalg.eigh(Pp)[1][:, -4:]                    # the 4 (one chirality)
spin = lambda i, j: 0.5 * G6[i] @ G6[j]             # represents gen(i,j) = E_ij - E_ji on spinors (up to sign)
# check the representation property on one pair of generators
def genv(i, j, n=6):
    M = np.zeros((n, n)); M[i, j] = 1.0; M[j, i] = -1.0; return M
c1 = genv(0, 1) @ genv(1, 2) - genv(1, 2) @ genv(0, 1)
s_c = spin(0, 1) @ spin(1, 2) - spin(1, 2) @ spin(0, 1)
rep_ok = np.allclose(s_c, -spin(0, 2)) or np.allclose(s_c, spin(0, 2))
T4 = float(np.real(np.trace(U.conj().T @ spin(0, 1) @ U @ (U.conj().T @ spin(0, 1) @ U).conj().T)))
T6 = float(np.trace(genv(0, 1) @ genv(0, 1).T))
log(f'   spinor check (Cl(6), chirality eigenvalues {sorted(set(np.round(evc, 6)))}): gen(A,B) has tr_6 = {T6:.3f}, tr_4 = {T4:.3f} (ratio {T6 / T4:.3f}; rep property {rep_ok})')
log(f'   -> the canonical su(4) generator (T(4) = 1/2) is gen(A,B)/sqrt2 (T(6) = 1), so A = (g/sqrt2) A_can^X gen_X and kappa = 2/g^2 along gen(A,B) (W4 referee M1)')
# (b) boost mass from the same L with the gauge field: L_mass = -(f^2/16) tr([A, th0][A, th0]), A = (g/sqrt2) sum W^X X_X
Xb = []
for (i, j) in boosts:
    M = np.zeros((10, 10)); M[i, j] = 1.0; M[j, i] = 1.0; Xb.append(M)
Xb = np.array(Xb)
cm = lambda P, Q: P @ Q - Q @ P
Mass = np.array([[-(1 / 16) * np.trace(cm(P, th0V) @ cm(Q, th0V)) for Q in Xb] for P in Xb])   # L_mass = f^2 Mass_XY A^X A^Y
# A^X = (g/sqrt2) W^X (canonical W):  L_mass = f^2 (g^2/2) Mass_XY W^X W^Y = (1/2) m^2_XY W^X W^Y  ->  m^2 = g^2 f^2 Mass
f_, g_ = 1.0, 1.0
m2 = g_ ** 2 * f_ ** 2 * Mass
evm = np.linalg.eigvalsh(m2)
log(f'   boost mass: m_b^2 = {evm.min():.4f}..{evm.max():.4f} x g^2 f^2  ->  m_b = g f/sqrt2 = {math.sqrt(evm[0]):.4f} g f  (W3 m1 confirmed)')
# (c) Goldstone-vector mixing with canonical phi = f pi: (1/2)(d phi + m_b W)^2 requires the same factor
log('   Goldstone-vector mixing: (f^2/2)(d pi + (g/sqrt2) W)^2 = (1/2)(d phi + m_b W)^2 with phi = f pi: the eaten field is the canonical phi of C1')
OUT['C4'] = dict(T6_over_T4=T6 / T4, mb_over_gf=math.sqrt(evm[0]))
# (d) unitarity scale in physical units
cmax = max(np.abs(rB[0]['ev']).max(), np.abs(rB[1]['ev']).max())
LU = 1 / math.sqrt(2 * cmax)
log(f'   c_max = {cmax:.6f} = 1/(4 pi) x {cmax * 4 * PI:.6f}; Lambda_U = f/sqrt(2 c_max) = {LU:.4f} f = sqrt(2 pi) f; soft {math.sqrt(2) * LU:.4f} f;'
    f' in physical units Lambda_U = sqrt(4 pi) M_b/g = {math.sqrt(4 * PI):.4f} M_b/g (soft {math.sqrt(8 * PI):.4f} M_b/g)')
# attractive channel only (the largest positive eigenvalue)
cpos = max(rB[0]['ev'].max(), rB[1]['ev'].max())
log(f'   strongest ATTRACTIVE channel: a = {cpos:+.6f} s/f^2 = +s/(16 pi f^2) (J = 0, (20\';3,3)); its scale {1 / math.sqrt(2 * cpos):.4f} f (soft {1 / math.sqrt(cpos):.4f} f)')
OUT['C4']['cmax'] = float(cmax); OUT['C4']['LU_over_f'] = LU; OUT['C4']['cpos'] = float(cpos)

# =================================================================== C5: scales in GeV and the neglected O(g^2) terms
log('\nC5  SCALES (GeV) AND NEGLECTED TERMS')
mR = 4.518e13; Mbar = 2.435e18
pts = {'S3 (W4 N3, relation at 4 pi f)': dict(Mb=5.0417e14, f=1.284e15),
       'S1 (W3, relation at M_b)': dict(Mb=8.6312e14, f=2.197e15),
       'S4 (W4 N3, relation at 4 pi f/sqrt24 = 2.565 f)': dict(Mb=6.4512e14, f=1.643e15)}
sc = {}
for k, pnt in pts.items():
    f = pnt['f']; Mb = pnt['Mb']; g = math.sqrt(2) * Mb / f
    row = dict(g=g, LU=LU * f, LU_soft=math.sqrt(2) * LU * f, LU_phys=math.sqrt(4 * PI) * Mb / g, attr=f / math.sqrt(2 * cpos), attr_soft=f / math.sqrt(cpos),
               gap=Mbar / (LU * f), Mb2_over_s=(Mb / (LU * f)) ** 2)
    sc[k] = row
    log(f'   {k:46s}: f = {f:.4e}, g = sqrt2 M_b/f = {g:.4f}; Lambda_U = {row["LU"]:.3e} (soft {row["LU_soft"]:.3e}); check sqrt(4 pi) M_b/g = {row["LU_phys"]:.3e};'
        f' attractive channel {row["attr"]:.3e} (soft {row["attr_soft"]:.3e}); M_b^2/s = {row["Mb2_over_s"]:.4f}; Mbar/Lambda_U = {row["gap"]:.0f}')
OUT['C5_scales'] = sc
# O(g^2): t- and u-channel exchange of the 21 compact gauge bosons (mass m_V), group factor = the same operator as the contact term
# check that the gauge 'charge' operator Q = sum_i t_i (x) t_i reproduces the contact J = 0 matrix: T_0 = -(1/16 pi) Q_sym
tc = [t / 1.0 for t in t6 + t4]                       # canonical generators acting on the Goldstones (t = isotropy action of gen/sqrt2)
Qop = sum(np.kron(t, t) for t in tc)                  # <ab|Q|cd> = sum_i (t_i)_ac (t_i)_bd
ch0 = rB[0]['ch']
Pord = to_ordered(np.eye(300), ch0, 0)
Qsym = Pord.T @ Qop @ Pord
dQ = np.abs(rB[0]['T'] - (-(1 / (16 * PI)) * Qsym)).max()
log(f'   contact J = 0 matrix vs -(1/16 pi) x [sum_i t_i (x) t_i] on symmetric channels: max dev {dQ:.1e}  '
    f'(the contact term of a symmetric space is the isotropy "charge" operator; gauge exchange has the same operator)')
OUT['C5_contact_equals_charge_operator_dev'] = float(dQ)
def I_tu(eps):          # int_{-1}^{1} dx (s - u)/(m^2 - t) for massless external lines, eps = 2 m^2/s
    return (4 + eps) * math.log((2 + eps) / eps) - 2
# For m_V -> 0: (s - u)/(-t) = -1 - 2 s/t: the '-1' is the hard part (J = 0 projection -2), the '-2s/t' the Coulomb pole
# (log(s/m_V^2)). In channel R (charge factor Q(R) = C2(V) - C2(R)/2, the same operator as the contact term):
#   a_0^gauge(R) = (g^2 Q(R)/(32 pi)) I(2 m_V^2/s) = (g^2 Q(R)/(8 pi)) [log(s/m_V^2) - 1/2] + O(m_V^2/s)
#   hard part alone: -g^2 Q(R)/(16 pi) (same sign as the non-compact contact term); Coulomb part +g^2 Q(R) log(s/m_V^2)/(8 pi).
def a0_singlet(s_over_f2, f, g, mV, hard_only=False):
    s = s_over_f2 * f * f
    contact = -4 * s_over_f2 / (16 * PI)
    gauge = (-g * g * 4 / (16 * PI)) if hard_only else g * g * 4 / (32 * PI) * I_tu(2 * mV * mV / s)
    return contact, gauge
from math import sqrt
gtab = {}
for k, pnt in pts.items():
    f = pnt['f']; g = math.sqrt(2) * pnt['Mb'] / f
    c_, gg = a0_singlet(2 * PI, f, g, mR)
    _, gh = a0_singlet(2 * PI, f, g, mR, hard_only=True)
    def solve(target, hard_only):
        lo, hi = 0.5, 400.0
        for _ in range(200):
            mid = 0.5 * (lo + hi); c1_, g1_ = a0_singlet(mid, f, g, mR, hard_only)
            if (c1_ + g1_) > -target: lo = mid
            else: hi = mid
        return sqrt(lo)
    r1, r2 = solve(0.5, False), solve(1.0, False)
    h1, h2 = solve(0.5, True), solve(1.0, True)
    gtab[k] = dict(contact_at_LU=c_, gauge_full_mV_eq_mR_at_LU=gg, ratio_full=gg / abs(c_), gauge_hard=gh, ratio_hard=gh / abs(c_),
                   W6_estimate_rel=g * g / (16 * PI) / 0.5, LU_full=r1 * f, LU_soft_full=r2 * f, LU_hard=h1 * f, LU_soft_hard=h2 * f,
                   LU_full_over_f=r1, LU_soft_full_over_f=r2, LU_hard_over_f=h1, LU_soft_hard_over_f=h2)
    log(f'   {k:46s}: at s = Lambda_U^2, singlet contact a_0 = {c_:+.3f}; O(g^2) t+u exchange of the 21 compact vectors: hard part {gh:+.4f} '
        f'({abs(gh) * 2 * 100:.1f} % of the limit, same sign); with the Coulomb log at m_V = m_R {gg:+.3f} ({gg / abs(c_) * 100:.0f} % of the contact, '
        f'opposite sign). W6 quotes g^2/(16 pi)/(1/2) = {g * g / (16 * PI) / 0.5 * 100:.2f} %')
    log(f'        Lambda_U with the hard O(g^2) part: {h1:.3f} f = {h1 * f:.3e} GeV (soft {h2:.3f} f = {h2 * f:.3e}); '
        f'with the full Coulomb log (m_V = m_R): {r1:.3f} f = {r1 * f:.3e} GeV (soft {r2:.3f} f = {r2 * f:.3e})')
OUT['C5_gauge'] = gtab
# verify the gauge-exchange formula numerically on the singlet with an explicit amplitude (one point, m_V = 0.3 sqrt(s))
mV = 0.3
def gauge_amp(cth):
    k = incoming(cth); p1, p2, p3, p4 = k[0], k[1], -k[2], -k[3]
    s_ = mdot(p1 + p2, p1 + p2); t_ = mdot(p1 - p3, p1 - p3); u_ = mdot(p1 - p4, p1 - p4)
    return s_, t_, u_
xs, ws = np.polynomial.legendre.leggauss(64)
val = 0.0
for x, w in zip(xs, ws):
    s_, t_, u_ = gauge_amp(x)
    val += w * ((s_ - u_) / (mV ** 2 - t_) + (s_ - t_) / (mV ** 2 - u_))
log(f'   check of the t+u integral at m_V = 0.3 sqrt(s): quadrature {val:.8f} vs 2 I(2 m^2/s) = {2 * I_tu(2 * mV ** 2):.8f}')

# =================================================================== C6: W5 comparison (numbers read from w5/ outputs)
log('\nC6  COMPARISON WITH W5 (read from w5/w5_window_output.json, C3 grid at M_b = 5.0417e14 = S3\'s M_b)')
try:
    d5 = json.load(open('../../w5/w5_window_output.json'))
    grid = d5['C3']['grid']
    for key in [k for k in grid if k.startswith('M_b 5.0417e14')]:
        row = [(r['Lb'], r['MWR']) for r in grid[key]['row']]
        nocross = [Lb for Lb, M in row if M is None]; first = min(Lb for Lb, M in row if M is not None)
        log(f'   {key:28s}: no D5 crossing above m_R at Lambda_b = {", ".join(f"{x:.2e}" for x in nocross)}; first crossing at {first:.3e} '
            f'(M_WR/m_R = {[M for Lb, M in row if Lb == first][0] / mR:.3f})')
    OUT['C6'] = 'read'
except Exception as e:
    log('   could not read W5 output:', e)
LU3, LU3s = sc['S3 (W4 N3, relation at 4 pi f)']['LU'], sc['S3 (W4 N3, relation at 4 pi f)']['LU_soft']
verdict = 'W5-EXCLUDED' if (LU3 < 1.0e16 and LU3s < 1.0e16) else ('W5-MARGINAL' if LU3 < 1.0e16 else 'W5-ALLOWED')
log(f'   frozen rule at S3: Lambda_U = {LU3:.3e}, soft {LU3s:.3e} vs 1.0e16 -> {verdict}')
OUT['verdict_recomputed'] = verdict
json.dump(OUT, open('ref_w6_pw_output.json', 'w'), indent=1, default=float)
log(f'\ndone in {time.time() - T0:.1f} s')

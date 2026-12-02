"""Test GL-H library (machinery; no decisive output of its own). Protocol: ../working/GLH_PROTOCOL.txt.

Builds on GL-S (gls/gls_rg.py, imported read-only) and copies GL-W's two-loop SM and plane fit (scope_w/glw_scan.py).
Content: Delta_R, Delta_L, Phi, Sigma (15,2,2), three families, exact parity, PQ-neutral 83-element quartic basis.

Boundary at Lambda_b:  c0 = lambda_N A^2 + lambda_P P^2 + 2 kappa A P,  kappa = s sqrt(lambda_N lambda_P),
  A = |Delta_R|^2 + |Delta_L|^2,  P = |Phi|^2 + |Sigma|^2  (Sigma is part of the light-Higgs sector and sits with Phi).
  lambda_P = lambda_N, s = 1 is GL-S X1 (Sigma inside the full norm, B1 literal).

Light Higgs (computed, not assumed). Neutral components: up = (al 0, a 0) entries z_P[0], z_S[14,0] (complex index 0, 60);
down = (al 1, a 1) entries z_P[3], z_S[14,3] (index 3, 63) - the diagonal bidoublet pattern that keeps U(1)_em.
M_u, M_d: the 2x2 Hermitian blocks of V_4''(n_D5) per unit v^2 on these. Declared PQ breaking (iii): a holomorphic
up-down mixing E, rank one, E = u0 x^dag (u0 = lowest up state). Given a target light state h = (cb u0, sb d) the
x that makes h an eigenvector is closed-form (see light_state). Primary model P: d = d0 (lowest down state).
Variant G: d free (general (iii)), tan beta fixed.
Yukawa fit on h: y_t = cb (y cu + kq s su), y_b = sb (y cd + kq s sd), y_tau = sb (y cd + kl s sd)."""
import sys, math, json, pathlib, hashlib, time
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'gls'))
import gls_rg as gr          # GL-S (read-only)
import gls_model as gm

PI = math.pi; K64 = 1 / (64 * PI * PI)
MR = gr.MR; YT, YB, YTAU, KQ, KL = gr.YT, gr.YB, gr.YTAU, gr.KQ, gr.KL
XD = (YB - YTAU) / (KQ - KL); YD = YB - KQ * XD
IU = (0, 60); ID = (3, 63)          # complex 64-coordinates of the neutral up / down components (P, Sigma_15)
TAU_U = 13.8e9 * 3.156e7 / 6.582e-25   # age of the Universe in GeV^-1

def proto_hash(path):
    b = pathlib.Path(path).read_bytes(); mk = b'----- marker: everything above this line is frozen -----'
    return hashlib.sha256(b[:b.index(mk) + len(mk)]).hexdigest()

class GLH:
    def __init__(self, tag='sigma'):
        self.S = gr.GLS(tag); S = self.S; C = S.C; self.C = C; self.tag = tag
        rng = np.random.default_rng(11)
        pts = [rng.normal(size=C.n) for _ in range(2 * S.K + 20)]
        V = np.array([S.M.B.val(p) for p in pts])
        maskA = np.zeros(C.n, bool); maskP = np.zeros(C.n, bool)
        for nm in ('R', 'L'):
            maskA[C.off[nm]:C.off[nm] + 2 * C.nc[nm]] = True
        for nm in ([('P')] + (['S'] if tag == 'sigma' else [])):
            maskP[C.off[nm]:C.off[nm] + 2 * C.nc[nm]] = True
        def ex(fn):
            y = np.array([fn(p) for p in pts]); c, *_ = np.linalg.lstsq(V, y, rcond=None)
            return c, float(np.linalg.norm(V @ c - y) / np.linalg.norm(y))
        self.A2, r1 = ex(lambda p: (p[maskA] @ p[maskA])**2 / 4)
        self.P2, r2 = ex(lambda p: (p[maskP] @ p[maskP])**2 / 4)
        self.AP, r3 = ex(lambda p: (p[maskA] @ p[maskA]) * (p[maskP] @ p[maskP]) / 4)
        self.exp_res = max(r1, r2, r3)
        self.exp_vs_norm = float(np.abs(self.A2 + 2 * self.AP + self.P2 - S.cN).max())
        self.n = S.nD5
        self.Tn = (C.t @ self.n)                  # Goldstone directions
        oP = C.off['P']
        self.DOUB = list(range(oP, oP + 8))
        if tag == 'sigma':
            oS = C.off['S']; self.DOUB += [oS + 56 + k for k in range(4)] + [oS + 60 + 56 + k for k in range(4)]

    def c0(self, lN, lP, s):
        return lN * self.A2 + lP * self.P2 + 2 * s * math.sqrt(lN * lP) * self.AP

    def fam(self, fm, pat, y, s):
        out = []
        for i in range(3):
            d = {'f': fm * gr.PATS[pat][i], 'y': (y if i == 2 else 0.0)}
            if self.tag == 'sigma':
                d['s'] = s if i == 2 else 0.0
            out.append(d)
        return out

    def run(self, Lb, lN, lP, s, fm, pat, y, ys):
        S = self.S
        su = S.run_up(gr.G0, self.fam(fm, pat, y, ys), Lb)
        adm = bool(su.admissible and S.maxres < 1e-8)
        if not adm:
            return dict(admissible=False, maxcoupling=su.maxcoupling), None, None, None
        sd = S.run_down(su, self.c0(lN, lP, s), Lb)
        G = S.gw(sd, su)
        return dict(admissible=True, maxcoupling=su.maxcoupling), su, sd, G

    # ---------- blocks and light state ----------
    def Mh(self, c):
        S = self.S
        Vpp = np.tensordot(c, S.H_D5, axes=1); xi, yi = S.xi, S.yi
        Vxx = Vpp[np.ix_(xi, xi)]; Vyy = Vpp[np.ix_(yi, yi)]; Vxy = Vpp[np.ix_(xi, yi)]; Vyx = Vpp[np.ix_(yi, xi)]
        return 0.5 * (Vxx + Vyy + 1j * (Vyx - Vxy)), Vpp

    def blocks(self, c):
        Mh, _ = self.Mh(c)
        Mu = Mh[np.ix_(IU, IU)]; Md = Mh[np.ix_(ID, ID)]
        cross = float(np.abs(Mh[np.ix_(IU, ID)]).max())
        def low(M):
            w, U = np.linalg.eigh(M); u = U[:, 0]
            k = 0 if abs(u[0]) > 1e-12 else 1
            u = u * np.exp(-1j * np.angle(u[k]))
            return w, u
        wu, u0 = low(Mu); wd, d0 = low(Md)
        return dict(Mu=Mu, Md=Md, wu=wu, wd=wd, u0=u0, d0=d0, cross=cross,
                    imag=float(max(np.abs(u0.imag).max(), np.abs(d0.imag).max(), np.abs(Mu.imag).max(), np.abs(Md.imag).max())))

    @staticmethod
    def light_state(Mu, Md, u0, d, beta):
        """rank-one holomorphic E = u0 x^dag making h = (cb u0, sb d) an eigenvector of [[Mu, E],[E^dag, Md*]]
        (down block in the conjugate basis; real here). Returns lambda_h, |E|, all eigenvalues, h-is-lowest."""
        cb, sb = math.cos(beta), math.sin(beta)
        lu = float(np.real(u0.conj() @ Mu @ u0)); dM = float(np.real(d.conj() @ Md @ d))
        lam = (sb * sb * dM - cb * cb * lu) / (sb * sb - cb * cb)
        x = (sb / cb) * ((lam * np.eye(2) - Md) @ d)
        E = np.outer(u0, x.conj())
        M4 = np.block([[Mu, E], [E.conj().T, Md]])
        w, U = np.linalg.eigh(M4)
        h = np.concatenate([cb * u0, sb * d])
        resid = float(np.linalg.norm(M4 @ h - lam * h))
        return dict(lam=float(lam), Enorm=float(np.linalg.norm(E)), eig=w.tolist(), lowest=bool(lam <= w[0] + 1e-12),
                    resid=resid, M4=M4, h=h)

    @staticmethod
    def fit_primary(u0, d0):
        cu, su = float(u0[0].real), float(u0[1].real); cd, sd = float(d0[0].real), float(d0[1].real)
        if abs(cd) < 1e-14 or abs(sd) < 1e-14:
            return None
        T = YD * cu / cd + KQ * XD * su / sd
        sign = 1.0
        if T < 0:
            sign = -1.0; T = -T; cd, sd = -cd, -sd
        beta = math.atan(T / YT); sb = math.sin(beta)
        return dict(beta=beta, tanb=T / YT, y=YD / (sb * cd), s=XD / (sb * sd), dsign=sign, d=np.array([cd, sd]))

    @staticmethod
    def fit_variant(u0, tanb):
        cu, su = float(u0[0].real), float(u0[1].real); T0 = tanb * YT
        f = lambda th: YD * cu / math.cos(th) + KQ * XD * su / math.sin(th) - T0
        ths = np.linspace(1e-6, PI - 1e-6, 20001)
        vals = np.array([f(t) if abs(math.cos(t)) > 1e-9 else np.nan for t in ths])
        roots = []
        for i in range(len(ths) - 1):
            a, b = vals[i], vals[i + 1]
            if np.isfinite(a) and np.isfinite(b) and a * b < 0 and abs(a - b) < 10 * T0 + 1:
                roots.append(brentq(f, ths[i], ths[i + 1], xtol=1e-15))
        beta = math.atan(tanb); sb = math.sin(beta)
        best = None
        for th in roots:
            y = YD / (sb * math.cos(th)); s = XD / (sb * math.sin(th))
            sc = max(abs(y), abs(s))
            if best is None or sc < best[0]:
                best = (sc, dict(beta=beta, tanb=tanb, y=y, s=s, theta_d=th, d=np.array([math.cos(th), math.sin(th)]),
                                 nroots=len(roots)))
        return None if best is None else best[1]

    def real_dir(self, h):
        """unit real 248-vector of the light direction: up part z = cb u0, down part entering conjugated."""
        S = self.S; r = np.zeros(self.C.n)
        z = np.zeros(64, complex)
        z[IU[0]], z[IU[1]] = h[0], h[1]; z[ID[0]], z[ID[1]] = np.conj(h[2]), np.conj(h[3])
        for k in range(64):
            r[S.xi[k]] = z[k].real; r[S.yi[k]] = z[k].imag
        return r / np.linalg.norm(r)

    def zdir(self, z):
        S = self.S; r = np.zeros(self.C.n)
        for k in range(64):
            r[S.xi[k]] = z[k].real; r[S.yi[k]] = z[k].imag
        return r / np.linalg.norm(r)

    def plane(self, c, r):
        B = self.S.M.B; n = self.n
        pts = [(1, 0), (0, 1), (1, 1), (1, -1), (1, 2), (2, 1)]
        M = np.array([[a**4, a * a * b * b, b**4] for a, b in pts], float)
        y = np.array([c @ B.val(a * n + b * r) for a, b in pts])
        s_, *_ = np.linalg.lstsq(M, y, rcond=None)
        return s_, float(np.linalg.norm(M @ s_ - y))

    # ---------- matching ----------
    def tree_multifield(self, c, r, lam_h):
        """-1/2 J^T H^-1 J over the heavy scalars other than the radial mode (Goldstones, h excluded); J_i = V_4'''(n)[r,r,i];
        H = V_4''(n) with the doublet tuning shift -lam_h. Per unit v; SM normalisation (x4 included)."""
        B = self.S.M.B; n = self.n; eps = 1e-4
        Hp = np.tensordot(c, np.array(B.hess(n + eps * r)), axes=1); Hm = np.tensordot(c, np.array(B.hess(n - eps * r)), axes=1)
        J = ((Hp - Hm) / (2 * eps)) @ r
        H = np.tensordot(c, self.S.H_D5, axes=1).copy()
        for i in self.DOUB: H[i, i] -= lam_h
        Q = self.heavy_basis(H, r)
        Hh = Q.T @ H @ Q; Jh = Q.T @ J
        w = np.linalg.eigvalsh(Hh)
        return float(-0.5 * Jh @ np.linalg.solve(Hh, Jh)), float(w.min()), float(np.abs(J @ n))

    def heavy_basis(self, H, r, tol=1e-6):
        Gs = np.concatenate([self.Tn.T, self.n[:, None], r[:, None]], axis=1)
        U, sv, _ = np.linalg.svd(Gs, full_matrices=False); U = U[:, sv > 1e-9 * sv.max()]
        P = np.eye(self.C.n) - U @ U.T
        w, V = np.linalg.eigh(P @ H @ P)
        return V[:, np.abs(w) > tol]

    def V1_heavy_fn(self, c, g, fam, v, r, lam_h, mu):
        """returns V1_heavy(p) (GeV^4) at phi = v n + p r, heavy subspaces fixed at p = 0 (scalars: complement of radial,
        Goldstones and h; vectors: massive at p = 0; fermions: massive at p = 0)."""
        S = self.S; C = self.C; B = S.M.B; n = self.n; gg = {0: g['4'], 1: g['L'], 2: g['R']}
        def Hs(phi):
            H = np.tensordot(c, np.array(B.hess(phi)), axes=1).copy()
            for i in self.DOUB: H[i, i] -= lam_h * v * v
            return H
        Q = self.heavy_basis(Hs(v * n) / v**2, r)
        MV0 = C.mass2(v * n, gg); wv, Vv = np.linalg.eigh(MV0); Qv = Vv[:, wv > 1e-8 * v * v]
        Qf = []
        for cp in fam:
            MF = sum(cp[k] * S.M.ys[k](v * n) for k in S.names); A = MF @ MF.conj().T
            w, U = np.linalg.eigh(A); Qf.append(U[:, w > 1e-8 * v * v])
        def part(m2, cst, mult):
            m2 = m2[np.abs(m2) > 1e-30]
            return mult * np.sum(m2**2 * (np.log(np.abs(m2) / mu**2) - cst))
        def V1(p):
            phi = v * n + p * r
            ms = np.linalg.eigvalsh(Q.T @ Hs(phi) @ Q)
            mv = np.linalg.eigvalsh(Qv.T @ C.mass2(phi, gg) @ Qv)
            mf = []
            for cp, Qk in zip(fam, Qf):
                MF = sum(cp[k] * S.M.ys[k](phi) for k in S.names); A = MF @ MF.conj().T
                mf += list(np.linalg.eigvalsh(Qk.conj().T @ A @ Qk))
            return K64 * (part(ms, 1.5, 1) + part(mv, 5 / 6, 3) + part(np.array(mf), 1.5, -2))
        return V1, float(np.linalg.eigvalsh(Q.T @ Hs(v * n) @ Q).min() / v**2)

    @staticmethod
    def quartic_coef(V1, v, ts=(0.01, 0.015, 0.02, 0.025, 0.03, 0.035, 0.04)):
        """a4 with V1(t v) = a0 + a2 t^2 + a4' t^4 + a6 t^6 ; returns a4'/v^4 and the fit spread from dropping the
        largest t."""
        vals = {t: V1(t * v) for t in ts}
        def fit(tt):
            X = np.array([[1, t**2, t**4, t**6] for t in tt]); yv = np.array([vals[t] for t in tt])
            co, *_ = np.linalg.lstsq(X, yv, rcond=None)
            return co[2] / v**4
        a = fit(ts); b = fit(ts[:-1])
        return a, abs(a - b)

# ---------------- SM side: GL-W's two-loop SM (copied from scope_w/glw_scan.py) ----------------
k1 = 1 / (16 * PI * PI)
def beta_sm(t, y):
    g1, g2, g3, yt, lam = y
    g12, g22, g32, yt2 = g1 * g1, g2 * g2, g3 * g3, yt * yt; gp2 = 0.6 * g12; k2 = k1 * k1
    b1 = k1 * 41 / 10 * g1 ** 3 + k2 * g1 ** 3 * (199 / 50 * g12 + 27 / 10 * g22 + 44 / 5 * g32 - 17 / 10 * yt2)
    b2 = -k1 * 19 / 6 * g2 ** 3 + k2 * g2 ** 3 * (9 / 10 * g12 + 35 / 6 * g22 + 12 * g32 - 3 / 2 * yt2)
    b3 = -k1 * 7 * g3 ** 3 + k2 * g3 ** 3 * (11 / 10 * g12 + 9 / 2 * g22 - 26 * g32 - 2 * yt2)
    byt = k1 * yt * (4.5 * yt2 - 8 * g32 - 2.25 * g22 - 17 / 12 * gp2) + k2 * yt * (
        -12 * yt2 ** 2 + yt2 * (131 / 16 * gp2 + 225 / 16 * g22 + 36 * g32 - 12 * lam) + 6 * lam ** 2 + 1187 / 216 * gp2 ** 2
        - 3 / 4 * gp2 * g22 + 19 / 9 * gp2 * g32 - 23 / 4 * g22 ** 2 + 9 * g22 * g32 - 108 * g32 ** 2)
    bl = k1 * (24 * lam ** 2 - 6 * yt2 ** 2 + 12 * lam * yt2 - 9 * lam * g22 - 3 * lam * gp2 + 3 / 8 * (2 * g22 ** 2 + (g22 + gp2) ** 2)) \
        + k2 * (-312 * lam ** 3 - 144 * lam ** 2 * yt2 + 36 * lam ** 2 * (3 * g22 + gp2) - 3 * lam * yt2 ** 2 + 80 * lam * g32 * yt2
                + lam * yt2 * (45 / 2 * g22 + 85 / 6 * gp2) + lam * (-73 / 8 * g22 ** 2 + 39 / 4 * g22 * gp2 + 629 / 24 * gp2 ** 2)
                + 30 * yt2 ** 3 - 32 * g32 * yt2 ** 2 - 8 / 3 * gp2 * yt2 ** 2 + yt2 * (-9 / 4 * g22 ** 2 + 21 / 2 * g22 * gp2 - 19 / 4 * gp2 ** 2)
                + 305 / 16 * g22 ** 3 - 289 / 48 * g22 ** 2 * gp2 - 559 / 48 * g22 * gp2 ** 2 - 379 / 48 * gp2 ** 3)
    return [b1, b2, b3, byt, bl]

def sm_init(lam, Mt=172.57, als=0.1180, MW=80.3692):
    yt = 0.93690 + 0.00556 * (Mt - 173.34) - 0.00042 * (als - 0.1184) / 0.0007
    g2 = 0.64779 + 0.00004 * (Mt - 173.34) + 0.00011 * (MW - 80.384) / 0.014
    gY = 0.35830 + 0.00011 * (Mt - 173.34) - 0.00020 * (MW - 80.384) / 0.014
    g3 = 1.1666 + 0.00314 * (als - 0.1184) / 0.0007 - 0.00046 * (Mt - 173.34)
    return [math.sqrt(5 / 3) * gY, g2, g3, yt, lam]

def sm_run(lMt, mu1=MR, dense=False):
    return solve_ivp(beta_sm, (math.log(172.57), math.log(mu1)), sm_init(lMt), method='DOP853', rtol=1e-11, atol=1e-14,
                     dense_output=dense)

def lam_mR(lMt): return sm_run(lMt).y[4, -1]

def Mh_of(lm):
    """M_h from lambda(m_R) (GL-W's conversion); None if no electroweak vacuum (lambda(M_t) <= 1e-4)."""
    if lam_mR(1e-4) > lm:
        return None, None
    l = brentq(lambda x: lam_mR(x) - lm, 1e-4, 0.4, xtol=1e-12)
    return 125.15 + (l - 0.12604 + 0.00004 * (172.57 - 173.34)) / 0.00206, l

def lam_crit(mu):
    """tree-level tunnelling bound (Isidori-Ridolfi-Strumia hep-ph/0104016): lifetime > age iff
    lambda(mu) > -2 pi^2 / (3 ln(tau_U mu))."""
    return -2 * PI * PI / (3 * math.log(TAU_U * mu))

def stability(lMt):
    s = sm_run(lMt, dense=True)
    ts = np.linspace(math.log(172.57), math.log(MR), 600)
    lam = s.sol(ts)[4]
    margin = lam - np.array([lam_crit(math.exp(t)) for t in ts])
    k = int(np.argmin(margin))
    return dict(lam_min=float(lam.min()), mu_lam_min=float(math.exp(ts[int(np.argmin(lam))])),
                margin_min=float(margin[k]), stable=bool(lam.min() >= 0), long_lived=bool(margin[k] >= 0))

def clean(x):
    if isinstance(x, dict): return {k: clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)): return [clean(v) for v in x]
    if isinstance(x, np.ndarray): return clean(x.tolist())
    if isinstance(x, complex): return [x.real, x.imag]
    if isinstance(x, (np.floating, np.integer)): return x.item()
    if isinstance(x, np.complexfloating): return [float(x.real), float(x.imag)]
    return x

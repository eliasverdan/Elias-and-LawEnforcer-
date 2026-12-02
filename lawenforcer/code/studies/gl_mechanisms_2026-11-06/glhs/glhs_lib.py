"""Test GL-HS library (machinery only; no decisive output of its own). Protocol: ../working/GLHS_PROTOCOL.txt.

GL-H's light-Higgs method (glh/glh_lib.py, glh/glh_run.py) at the strong limit lambda_N = 1e4, at GL-W's windows
(glw/glw_windows.json) and at GL-W's three F(0.8) Lambda_b^sc points, with GL-H's referee corrections:
  - a complete fixed-point search: the 2x2 neutral up / down blocks M_u, M_d at the matching scale are computed on a
    (y, s) grid and interpolated (their entries are smooth in (y, s); the phi-sigma entry is odd in y and in s), the
    self-consistency conditions of model G (any tan b) and model P are solved on the interpolant, and every candidate
    is refined and checked with exact evaluations;
  - K along h includes E's first-order part (K = lam_h / 2, lam_h = h^dag M4 h), and E enters the tuned scalar mass
    matrix used by the tree exchange, the one-loop thresholds and the CW (iv) correction;
  - both signs of the m_b/m_tau branch; general tan b.
Imported read-only (sys.dont_write_bytecode; nothing is written in those folders): GL-H glh_lib (and through it GL-S
gls_rg, gls_model and W1's modules), GL-W glw_lib (FastBeta, two_field, the window json).
New here: PolyYukawa, an exact polynomial form of W1's one-loop Yukawa beta function (betacore.yukawa_beta_matrices
with GL-S's structures f, y, s), checked against the original (controls)."""
import sys, math, json, pathlib, hashlib, time
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent
GLMF = HERE.parent                                   # N/gl_mechanisms_2026-11-06
for sub in ('glh', 'glw'):
    p = str(GLMF / sub)
    if p not in sys.path:
        sys.path.insert(0, p)
import glh_lib as L                                  # noqa: E402  (GL-H, read-only)
import glw_lib as W                                  # noqa: E402  (GL-W, read-only)
gr = L.gr; gm = L.gm
from betacore import yukawa_beta_matrices            # noqa: E402  (W1, read-only)

PI = math.pi; K16 = 16 * PI * PI; K64 = 1 / (64 * PI * PI)
MR = gr.MR; BAND = gr.BAND; PATS = gr.PATS
YT, YB, YTAU, KQ, KL = gr.YT, gr.YB, gr.YTAU, gr.KQ, gr.KL
IU = L.IU; ID = L.ID
MARKER = b'----- marker: everything above this line is frozen -----'
PROTO = GLMF / 'working' / 'GLHS_PROTOCOL.txt'
WITNESS = GLMF / 'working' / 'GLHS_FREEZE_WITNESS.txt'


def proto_hash(path=PROTO):
    b = pathlib.Path(path).read_bytes()
    return hashlib.sha256(b[:b.index(MARKER) + len(MARKER)]).hexdigest()


def assert_frozen():
    """decisive scripts call this: the protocol prefix must hash to the value in the witness."""
    w = WITNESS.read_text(encoding='utf-8')
    frozen = w.split('sha256 ')[1].split()[0]
    h = proto_hash()
    assert h == frozen, 'GLHS protocol prefix changed'
    return h


# ----------------------------------------------------------------------------------------------- branch data
def branch_data(sig, yb=YB, ytau=YTAU):
    """m_b/m_tau branch sig = +1 (GL-H's: y_b, y_tau same sign) or -1 (y_tau -> -y_tau). Returns (XD, YD):
    sin b * s * sin(theta_d) = XD, sin b * y * cos(theta_d) = YD."""
    XD = (yb - sig * ytau) / (KQ - KL)
    YD = yb - KQ * XD
    return XD, YD


# ----------------------------------------------------------------------------------------------- polynomial Yukawa beta
MONO3 = [(a, b, c) for a in range(3) for b in range(a, 3) for c in range(b, 3)]
MONO2 = [(a, b) for a in range(3) for b in range(a, 3)]


class PolyYukawa:
    """W1's one-loop Yukawa beta (betacore.yukawa_beta_matrices; GL-S's structures f, y, s; fermion C2 =
    sum_f g_f^2 C2_f) written exactly as a polynomial. For family i with couplings c_i = (f_i, y_i, s_i):
      16 pi^2 beta(c_i) = A . mono3(c_i) + B . [sum_j mono2(c_j) (x) c_i] + sum_f g_f^2 G_f . c_i.
    A (terms 1+2 of the general formula), B (term 3, the fermion-loop wave function, summed over all families) and
    G (term 4) are extracted from the original routine by least squares on random points; the fit residual and an
    independent comparison are reported by the controls."""

    def __init__(self, S, seed=5, npts=60):
        self.names = list(S.names); assert self.names == ['f', 'y', 's']
        Ya = S.M.Ya; zero = np.zeros((16, 16), complex)
        rng = np.random.default_rng(seed)
        nm = self.names

        def beta(fams, C2):
            out, res = yukawa_beta_matrices(Ya, [dict(zip(nm, f)) for f in fams], C2)
            return np.array([[o[s] for s in nm] for o in out]), res
        self._beta_orig = beta
        X, Y, R = [], [], []
        for _ in range(npts):
            c = rng.normal(size=3)
            b, r = beta([c], zero)
            X.append([c[a] * c[b_] * c[cc] for a, b_, cc in MONO3]); Y.append(b[0]); R.append(r)
        X = np.array(X); Y = np.array(Y)
        self.A, *_ = np.linalg.lstsq(X, Y, rcond=None)
        self.fitres_A = float(np.abs(X @ self.A - Y).max() / np.abs(Y).max())
        # term 3 is additive over families; with two families the difference isolates the cross part
        X, Y = [], []
        for _ in range(npts):
            ci = rng.normal(size=3); cj = rng.normal(size=3)
            b2, r2 = beta([ci, cj], zero); b1, _ = beta([ci], zero); R.append(r2)
            X.append([cj[a] * cj[b_] * ci[k] for a, b_ in MONO2 for k in range(3)]); Y.append(b2[0] - b1[0])
        X = np.array(X); Y = np.array(Y)
        self.B, *_ = np.linalg.lstsq(X, Y, rcond=None)
        self.fitres_B = float(np.abs(X @ self.B - Y).max() / max(np.abs(Y).max(), 1e-300))
        self.G = np.zeros((3, 3, 3))
        for fi, f in enumerate(('4', 'L', 'R')):
            gg = {'4': 0.0, 'L': 0.0, 'R': 0.0}; gg[f] = 1.0
            C2 = gm.fermion_C2(S.M, gg)
            for k in range(3):
                c = np.zeros(3); c[k] = 1.0
                b, _ = beta([c], C2); b0, _ = beta([c], zero)
                self.G[fi, k] = b[0] - b0[0]
        self.proj_res_max = float(max(R))
        self.Bm = self.B.reshape(len(MONO2), 3, 3)       # [pair, k, out]

    def beta16(self, fams, g2):
        """16 pi^2 beta for every family. fams: (nf, 3) array of (f, y, s); g2: (g4^2, gL^2, gR^2).
        A (fitted on one family) already holds the family's own term-3 part, so B sums over the other families."""
        fams = np.asarray(fams, float)
        m3 = np.array([[c[a] * c[b] * c[cc] for a, b, cc in MONO3] for c in fams])        # (nf, 10)
        m2f = np.array([[c[a] * c[b] for a, b in MONO2] for c in fams])                  # (nf, 6)
        m2o = m2f.sum(axis=0)[None, :] - m2f                                             # other families
        out = m3 @ self.A                                                               # (nf, 3)
        out += np.einsum('ip,pko,ik->io', m2o, self.Bm, fams)
        out += np.einsum('f,fko,ik->io', np.asarray(g2, float), self.G, fams)
        return out

    def check(self, S, ntest=20, seed=9, physical=True):
        """max relative difference against the original routine at random 3-family points with gauge couplings, and
        the original's projection residual there. physical = True: Dirac couplings y, s on family 3 only (the model's
        configuration, where the structures close); False: on every family (the polynomial still agrees, the
        projection does not close)."""
        rng = np.random.default_rng(seed); worst = 0.0; resmax = 0.0
        for _ in range(ntest):
            fams = rng.normal(size=(3, 3)) * rng.uniform(0.1, 2.0)
            if physical:
                fams[:2, 1:] = 0.0
            g = {'4': rng.uniform(0.3, 1.2), 'L': rng.uniform(0.3, 1.2), 'R': rng.uniform(0.3, 1.2)}
            C2 = gm.fermion_C2(S.M, g)
            b0, r = self._beta_orig(list(fams), C2)
            b1 = self.beta16(fams, (g['4'] ** 2, g['L'] ** 2, g['R'] ** 2))
            worst = max(worst, float(np.abs(b1 - b0).max() / np.abs(b0).max())); resmax = max(resmax, r)
        return worst, resmax


# ----------------------------------------------------------------------------------------------- the model
class HS:
    """GL-S's model with Sigma (one GLS instance), GL-H's helpers (A^2, P^2, AP expansions, blocks, light_state,
    plane fit, tree exchange, thresholds) and GL-W's FastBeta and two-field test, sharing that instance."""

    def __init__(self):
        self.H = L.GLH('sigma'); H = self.H
        self.S = H.S; S = self.S; self.C = S.C; C = self.C
        self.FB = W.FastBeta(S)
        self.PY = PolyYukawa(S)
        # GL-W helper without a second GLS instance (attributes as glw_lib.GLW.__init__)
        G = object.__new__(W.GLW)
        G.S = S; G.C = C; G.with_sigma = True; G.n = C.n; G.nD5 = S.nD5; G.vD5 = S.vD5; G.H_D5 = S.H_D5; G.gD5 = S.gD5
        oP = C.off['P']; oS = C.off['S']
        G.DOUBLET = list(range(oP, oP + 8)) + [oS + 56 + k for k in range(4)] + [oS + 60 + 56 + k for k in range(4)]
        SING = [oS + 56 + k for k in range(4)] + [oS + 60 + 56 + k for k in range(4)]
        G.SCOL = [i for i in range(oS, oS + 120) if i not in set(SING)]
        G.PSblock = list(range(oP, oP + 8)) + list(range(oS, oS + 120))
        G.COMP = [i for i in range(C.n) if i not in set(G.DOUBLET)]
        G.FB = self.FB
        self.GW = G
        self.n = S.nD5
        self.Rblock = list(range(C.off['R'], C.off['R'] + 2 * C.nc['R']))
        self.b = dict(S.b)
        nm = S.names; nf = 3

        def unpack(v):
            g = {'4': v[0], 'L': v[1], 'R': v[2]}
            fam = [{s: v[3 + len(nm) * i + j] for j, s in enumerate(nm)} for i in range(nf)]
            return g, fam
        self.unpack = unpack
        S.unpack = unpack                                 # GLS.gw uses S.unpack (same packing as GLS.run_up)

    # ---------------- boundary ----------------
    def c0(self, lN, rho, sb):
        return self.H.c0(lN, rho * lN, sb)

    # ---------------- running ----------------
    def run_up(self, fm, pat, y, s, Ltop, g0=None, mR=MR):
        """one-loop gauge + Yukawa up-run from mR (GL-S's run_up: RK45 rtol 1e-9 atol 1e-12, stop when any coupling
        reaches sqrt(4 pi)) with the polynomial Yukawa beta. Returns the solution with .t_ok (largest admissible
        ln mu), .admissible_to(Lb)."""
        g0 = g0 or gr.G0
        fams0 = np.array([[fm * PATS[pat][i], (y if i == 2 else 0.0), (s if i == 2 else 0.0)] for i in range(3)])
        v0 = np.concatenate([[g0['4'], g0['L'], g0['R']], fams0.reshape(-1)])
        bv = np.array([self.b['4'], self.b['L'], self.b['R']]); PY = self.PY

        def rhs(t, v):
            g = v[:3]
            dg = -bv * g ** 3 / K16
            fams = v[3:].reshape(3, 3)
            return np.concatenate([dg, (PY.beta16(fams, g * g) / K16).reshape(-1)])

        def blow(t, v):
            return math.sqrt(4 * PI) - np.abs(v).max()
        blow.terminal = True
        sol = solve_ivp(rhs, (math.log(mR), math.log(Ltop)), v0, method='RK45', rtol=1e-9, atol=1e-12,
                        dense_output=True, events=blow)
        sol.blew = bool(len(sol.t_events[0]))
        if sol.blew:
            sol.t_ok = float(sol.t_events[0][0])
        elif sol.status == 0:
            sol.t_ok = math.log(Ltop)
        else:                                            # integration failure: admissible only below the last step
            sol.t_ok = float(sol.t[-1]) - 1e-9
        sol.maxcoupling = float(np.abs(sol.y).max())
        sol.mR = mR
        return sol

    @staticmethod
    def admissible(su, Lb):
        """GL-S admissibility at Lb: no gauge or Yukawa coupling reaches sqrt(4 pi) in the up-run below Lb (the
        projection residual of the original routine is checked once, in the controls: the structures close)."""
        return bool(math.log(Lb) < su.t_ok)

    def run_down(self, su, c0, Lb, mend, nsave=200):
        """GL-S's run_down (RK45 rtol 1e-9 atol 1e-13, nsave points) with GL-W's FastBeta (= GLS.beta_c)."""
        FB = self.FB
        ts = np.linspace(math.log(Lb), math.log(mend), nsave)
        cap = 1e8 * max(1.0, float(np.abs(c0).max()))

        def runaway(t, c):                               # terminal: the quartics diverge below Lambda_b (no vacuum)
            return cap - np.abs(c).max()
        runaway.terminal = True
        return solve_ivp(lambda t, c: FB.beta(c, su.sol(t)), (math.log(Lb), math.log(mend)), c0, method='RK45',
                         rtol=1e-9, atol=1e-13, t_eval=ts, dense_output=True, events=runaway)

    # ---------------- GW point: W1's convention, else the extended convention (GL-W's GLW.point) ----------------
    def gw_point(self, sd, su, mend):
        S = self.S
        G = S.gw(sd, su)
        if G is not None and G['B'] > 0 and 'MWR' in G:
            g, fam = self.unpack(su.sol(G['tstar']))
            return dict(conv='M1', mu_e=G['mustar'], t_e=G['tstar'], c_e=G['cs'], A=G['A'], B=G['B'], v=G['v'],
                        MWR=G['MWR'], mustar=G['mustar'], g=g, fam=fam)
        tm = math.log(mend)
        c = sd.sol(tm); g, fam = self.unpack(su.sol(tm))
        lam = float(c @ S.vD5); A, B, parts = S.cw_AB(c, g, fam)
        out = dict(conv='EXT', mu_e=mend, t_e=tm, c_e=c, A=A, B=B, v=None, MWR=None, mustar=None, g=g, fam=fam,
                   lam_D5=lam, crossing_noB=(G is not None))
        if B > 0:
            v = math.exp(tm - (lam + A) / (2 * B) - 0.25)
            M2 = self.C.mass2(v * S.nD5, {0: g['4'], 1: g['L'], 2: g['R']})
            out.update(v=v, MWR=math.sqrt(M2[18, 18]))
        return out

    # ---------------- blocks ----------------
    def blocks(self, c):
        return self.H.blocks(c)

    # ---------------- E in real coordinates ----------------
    def E_hess(self, E, phi=None):
        """real 248 x 248 Hessian of the declared mixing term 2 Re(z_u^dag E conj(z_d)) (z in GL-H's real_dir
        convention), scaled by |Delta_R(phi)|^2 (the term is modelled as |Delta_R|^2 times the bilinear; = 1 at the
        unit D5 vector)."""
        S = self.S; n = self.C.n
        Hm = np.zeros((n, n))
        for a in range(2):
            for b in range(2):
                e = float(np.real(E[a, b]))
                xu, xd = S.xi[IU[a]], S.xi[ID[b]]
                yu, yd = S.yi[IU[a]], S.yi[ID[b]]
                Hm[xu, xd] += e; Hm[xd, xu] += e
                Hm[yu, yd] -= e; Hm[yd, yu] -= e
        if phi is not None:
            Hm *= float(phi[self.Rblock] @ phi[self.Rblock])
        return Hm


# ----------------------------------------------------------------------------------------------- 2x2 tools
def eig2(a, b, c):
    """eigen-decomposition of the real symmetric [[a, c], [c, b]] (arrays): w0 <= w1 and the lowest eigenvector
    (vx, vy), oriented with vx >= 0 (the sign is irrelevant to every condition used)."""
    a = np.asarray(a, float); b = np.asarray(b, float); c = np.asarray(c, float)
    tr = 0.5 * (a + b); dd = 0.5 * (a - b); rt = np.sqrt(dd * dd + c * c)
    w0 = tr - rt; w1 = tr + rt
    # lowest eigenvector: angle phi with tan(2 phi) = 2c/(a - b), taken on the branch of the lower eigenvalue
    phi = 0.5 * np.arctan2(-2 * c, b - a)          # eigenvector (cos phi, sin phi) of w0
    vx = np.cos(phi); vy = np.sin(phi)
    flip = vx < 0
    vx = np.where(flip, -vx, vx); vy = np.where(flip, -vy, vy)
    return w0, w1, vx, vy


def line_angle(vx, vy):
    """angle of the line through (vx, vy), in (-pi/2, pi/2]."""
    t = np.arctan2(vy, vx)
    return (t + PI / 2) % PI - PI / 2


def wrap_pi(a):
    return (a + PI / 2) % PI - PI / 2


def conditions(Mu, Md, y, s, sig, yt=YT, yb=YB, ytau=YTAU):
    """model G at (y, s) (y, s > 0; the signs are covered by Phi -> -Phi, Sigma -> -Sigma) for branch sig (arrays
    broadcast): sin b and d = (cd, sd) from the b, tau equations (sb cd = YD/y, sb sd = XD/s); the y_t residual
    R_G = cb |y cu + kq s su| - y_t on the computed lowest up state u0 = (cu, su); lam_h, S1 (lam_h < wd0 and
    lam_h <= wu1, exact for the rank-one E: interlacing), |E| = tan b |(lam_h - M_d) d|; model P's residual R_P =
    the angle between the lines of d and of the lowest down state d0 (wrapped to (-pi/2, pi/2]).
    Mu, Md: tuples (pp, ss, ps) of arrays (real symmetric blocks; pp = phi-phi, ss = sigma-sigma, ps = phi-sigma)."""
    XD, YD = branch_data(sig, yb, ytau)
    wu0, wu1, cu, su = eig2(*Mu); wd0, wd1, cd0, sd0 = eig2(*Md)
    with np.errstate(divide='ignore', invalid='ignore'):
        A_ = YD / y; B_ = XD / s
        sb2 = A_ * A_ + B_ * B_
        ok = sb2 < 1.0
        sb = np.sqrt(np.where(ok, sb2, 0.5)); cb = np.sqrt(1 - sb * sb)
        cd = A_ / sb; sd = B_ / sb
        RG = cb * np.abs(y * cu + KQ * s * su) - yt
        dM = cd * cd * Md[0] + sd * sd * Md[1] + 2 * cd * sd * Md[2]
        lam = (sb * sb * dM - cb * cb * wu0) / (sb * sb - cb * cb)
        tb = sb / cb
        xx = tb * ((lam - Md[0]) * cd - Md[2] * sd); xy = tb * (-Md[2] * cd + (lam - Md[1]) * sd)
        Enorm = np.hypot(xx, xy)
        S1 = (lam < wd0) & (lam <= wu1 + 1e-12)
        RP = wrap_pi(line_angle(cd, sd) - line_angle(cd0, sd0))
    return dict(ok=ok, sb=sb, cb=cb, tb=tb, cd=cd, sd=sd, RG=RG, lam=lam, Enorm=Enorm, S1=S1, RP=RP, wu0=wu0, wu1=wu1,
                wd0=wd0, wd1=wd1, cu=cu, su=su, cd0=cd0, sd0=sd0, S1_margin=np.minimum(wd0, wu1) - lam)


# ----------------------------------------------------------------------------------------------- exact evaluation
RUNAWAY_C = 1e6          # a down-run with |c| > 1e6 below Lambda_b (or a failed integration) has no vacuum: RUNAWAY


class Setting:
    """one (case, matching) setting: Majorana case (fm, pat); matching scale mend with gauge couplings g0 and the
    third-family data (yt, yb, ytau) there (W1's m_R values, or GL-W's rematch at mu_m = m_R(own))."""

    def __init__(self, fm, pat, mend=MR, g0=None, yt=YT, yb=YB, ytau=YTAU, label=''):
        self.fm, self.pat, self.mend = fm, pat, mend
        self.g0 = dict(g0) if g0 else dict(gr.G0)
        self.yt, self.yb, self.ytau = yt, yb, ytau
        self.label = label

    def key(self):
        return (self.fm, self.pat, round(self.mend, 3), self.g0['4'], self.g0['L'])


class Evaluator:
    """exact evaluation at (y, s): up-run (polynomial Yukawa beta, to Ltop), down-run from (Lb, boundary) to the
    matching scale, the blocks there and the GW point. Keeps the last up-runs in a small cache."""

    def __init__(self, hs, Ltop=3e16):
        self.hs = hs; self.Ltop = Ltop; self.cache = {}; self.order = []

    def up(self, st, y, s):
        k = (st.key(), round(y, 14), round(s, 14))
        if k in self.cache:
            return self.cache[k]
        su = self.hs.run_up(st.fm, st.pat, y, s, self.Ltop, g0=st.g0, mR=st.mend)
        self.cache[k] = su; self.order.append(k)
        if len(self.order) > 64:
            self.cache.pop(self.order.pop(0), None)
        return su

    def at(self, st, Lb, cfg, y, s, want_gw=True, lN=1e4):
        """cfg = (rho, s_b). Returns dict(adm, Mu=(pp, ss, ps), Md=..., imag, c_m, gw, su, sd)."""
        hs = self.hs
        su = self.up(st, y, s)
        if not hs.admissible(su, Lb):
            return dict(adm=False, t_ok=su.t_ok, maxcoupling=su.maxcoupling)
        c0 = hs.c0(lN, cfg[0], cfg[1])
        sd = hs.run_down(su, c0, Lb, st.mend)
        if sd.status != 0 or not np.isfinite(sd.y).all() or np.abs(sd.y[:, 1:]).max() > RUNAWAY_C:
            return dict(adm=False, runaway=True, t_ok=su.t_ok, maxcoupling=su.maxcoupling,
                        cmax=float(np.nanmax(np.abs(sd.y[:, 1:]))) if sd.y.shape[1] > 1 else None)
        c_m = sd.sol(math.log(st.mend))
        bl = hs.blocks(c_m)
        Mu, Md = bl['Mu'], bl['Md']
        imag = float(max(np.abs(Mu.imag).max(), np.abs(Md.imag).max()) / max(np.abs(Mu).max(), np.abs(Md).max()))
        out = dict(adm=True, t_ok=su.t_ok, Mu=(float(Mu[0, 0].real), float(Mu[1, 1].real), float(Mu[0, 1].real)),
                   Md=(float(Md[0, 0].real), float(Md[1, 1].real), float(Md[0, 1].real)), imag=imag,
                   imag_vec_glh=bl['imag'], cross=bl['cross'], c_m=c_m, su=su, sd=sd, bl=bl, down_ok=bool(sd.status == 0))
        if want_gw:
            out['gw'] = hs.gw_point(sd, su, st.mend)
        return out


# ----------------------------------------------------------------------------------------------- the (y, s) map
YGRID = (0.05, 0.2, 0.35, 0.5, 0.65, 0.8, 0.95, 1.1, 1.25, 1.4, 1.55, 1.7, 1.85, 2.0)
SGRID = (0.003, 0.006, 0.012, 0.025, 0.05, 0.1, 0.2, 0.35, 0.5, 0.7, 0.9, 1.1, 1.35, 1.6, 1.85, 2.1)


def build_map(ev, st, combos, yg=YGRID, sg=SGRID, lN=1e4, log=None):
    """combos: list of (Lb, cfg). Returns arrays over (iy, js, k): Mu, Md (3 entries), adm, t_ok, GW summary."""
    ny, ns, nk = len(yg), len(sg), len(combos)
    Mu = np.full((ny, ns, nk, 3), np.nan); Md = np.full((ny, ns, nk, 3), np.nan)
    adm = np.zeros((ny, ns, nk), bool); tok = np.full((ny, ns), np.nan)
    conv = np.zeros((ny, ns, nk), int); MWR = np.full((ny, ns, nk), np.nan); B = np.full((ny, ns, nk), np.nan)
    mue = np.full((ny, ns, nk), np.nan); imag = np.zeros((ny, ns, nk)); downok = np.zeros((ny, ns, nk), bool)
    t0 = time.time()
    for i, y in enumerate(yg):
        for j, s in enumerate(sg):
            for k, (Lb, cfg) in enumerate(combos):
                r = ev.at(st, Lb, cfg, y, s, want_gw=True, lN=lN)
                tok[i, j] = r['t_ok']
                if not r['adm']:
                    continue
                adm[i, j, k] = True; downok[i, j, k] = r['down_ok']
                Mu[i, j, k] = r['Mu']; Md[i, j, k] = r['Md']; imag[i, j, k] = r['imag']
                g = r['gw']; conv[i, j, k] = 1 if g['conv'] == 'M1' else 2
                MWR[i, j, k] = g['MWR'] if g['MWR'] else np.nan; B[i, j, k] = g['B']; mue[i, j, k] = g['mu_e']
        if log:
            log(f'  map row y {y:.3f} done ({time.time() - t0:.0f} s)')
    return dict(yg=np.array(yg), sg=np.array(sg), Mu=Mu, Md=Md, adm=adm, t_ok=tok, conv=conv, MWR=MWR, B=B,
                mu_e=mue, imag=imag, down_ok=downok)


# ----------------------------------------------------------------------------------------------- interpolation
def _fill_columns(F, mask, yg):
    """fill F (ny, ns) where mask is False by quadratic extrapolation along y (in y^2) from the admissible part of
    each column; columns with fewer than 3 admissible rows copy the previous column (only used near the excluded
    corner; the search masks the inadmissible region)."""
    F = F.copy(); ny, ns = F.shape
    for j in range(ns):
        ok = np.where(mask[:, j])[0]
        if len(ok) == ny:
            continue
        if len(ok) >= 3:
            i3 = ok[-3:]
            X = np.array([yg[i] ** 2 for i in i3]); co = np.polyfit(X, F[i3, j], 2)
            for i in range(ny):
                if not mask[i, j]:
                    F[i, j] = np.polyval(co, yg[i] ** 2)
        elif j > 0:
            for i in range(ny):
                if not mask[i, j]:
                    F[i, j] = F[i, j - 1]
        else:
            F[~mask[:, j], j] = np.nanmean(F[mask[:, j], j]) if mask[:, j].any() else 0.0
    return F


class Interp:
    """cubic tensor splines of the six block entries of one combo in (Y, Z) = (y^2, s^2): pp and ss directly, the
    phi-sigma entry as ps / (y s) (odd in y and in s; Phi -> -Phi, Sigma -> -Sigma); t_ok (linear) in (Y, Z)."""

    def __init__(self, mp, k):
        from scipy.interpolate import RectBivariateSpline as RBS
        yg, sg = np.asarray(mp['yg']), np.asarray(mp['sg']); Y, Z = yg ** 2, sg ** 2
        self.mask = np.asarray(mp['adm'])[:, :, k]
        self.yg, self.sg = yg, sg
        YY, SS = np.meshgrid(yg, sg, indexing='ij')
        self.sp = {}
        for blk in ('Mu', 'Md'):
            A = np.asarray(mp[blk])[:, :, k, :]
            for e, nm in enumerate(('pp', 'ss', 'ps')):
                F = A[:, :, e] if nm != 'ps' else A[:, :, e] / (YY * SS)
                F = _fill_columns(F, self.mask, yg)
                self.sp[(blk, nm)] = RBS(Y, Z, F, kx=3, ky=3)
        T = np.asarray(mp['t_ok']).copy()
        self.sp_t = RBS(Y, Z, T, kx=1, ky=1)

    def blocks(self, y, s, grid=False):
        y = np.asarray(y, float); s = np.asarray(s, float)
        Y, Z = y ** 2, s ** 2
        f = lambda blk, nm: self.sp[(blk, nm)](Y, Z, grid=grid)
        if grid:
            yy, ss = np.meshgrid(y, s, indexing='ij')
        else:
            yy, ss = y, s
        Mu = (f('Mu', 'pp'), f('Mu', 'ss'), f('Mu', 'ps') * yy * ss)
        Md = (f('Md', 'pp'), f('Md', 'ss'), f('Md', 'ps') * yy * ss)
        return Mu, Md

    def t_ok(self, y, s, grid=False):
        return self.sp_t(np.asarray(y, float) ** 2, np.asarray(s, float) ** 2, grid=grid)


def _lagrange4(x, X):
    """4-point Lagrange weights at x (n,) for nodes X (n, 4)."""
    W = np.ones_like(X)
    for k in range(4):
        for m in range(4):
            if m != k:
                W[:, k] *= (x - X[:, m]) / (X[:, k] - X[:, m])
    return W


class InterpLocal:
    """local interpolation that uses admissible grid nodes only: in each grid cell (in (Y, Z) = (y^2, s^2)) a bicubic
    Lagrange interpolant on a 4 x 4 stencil of admissible nodes containing the cell (shifted away from inadmissible
    nodes where possible), else bilinear on the cell's four corners if they are admissible, else undefined (NaN).
    The same six entries as Interp (the phi-sigma entry divided by y s); t_ok bilinear in (Y, Z)."""

    def __init__(self, mp, k):
        yg, sg = np.asarray(mp['yg']), np.asarray(mp['sg'])
        self.Y, self.Z = yg ** 2, sg ** 2; self.yg, self.sg = yg, sg
        ny, ns = len(yg), len(sg)
        M = np.asarray(mp['adm'])[:, :, k]; self.mask = M
        YY, SS = np.meshgrid(yg, sg, indexing='ij')
        self.F = {}
        for blk in ('Mu', 'Md'):
            A = np.asarray(mp[blk])[:, :, k, :]
            for e, nm in enumerate(('pp', 'ss', 'ps')):
                F = A[:, :, e] if nm != 'ps' else A[:, :, e] / (YY * SS)
                self.F[(blk, nm)] = np.where(M, F, np.nan)
        self.T = np.asarray(mp['t_ok'])
        # stencil per cell: (iy0, jz0, kind) kind 3 = bicubic, 1 = bilinear, 0 = none
        self.st = np.zeros((ny - 1, ns - 1, 3), int)
        for i in range(ny - 1):
            for j in range(ns - 1):
                best = None
                for di in (1, 0, 2):
                    for dj in (1, 0, 2):
                        i0, j0 = i - di, j - dj
                        if i0 < 0 or j0 < 0 or i0 + 4 > ny or j0 + 4 > ns:
                            continue
                        if M[i0:i0 + 4, j0:j0 + 4].all():
                            best = (i0, j0, 3); break
                    if best:
                        break
                if best is None:
                    best = (i, j, 1) if M[i:i + 2, j:j + 2].all() else (i, j, 0)
                self.st[i, j] = best

    def _eval(self, F, y, s):
        y = np.atleast_1d(np.asarray(y, float)); s = np.atleast_1d(np.asarray(s, float))
        Yq, Zq = y ** 2, s ** 2
        ny, ns = len(self.Y), len(self.Z)
        i = np.clip(np.searchsorted(self.Y, Yq) - 1, 0, ny - 2); j = np.clip(np.searchsorted(self.Z, Zq) - 1, 0, ns - 2)
        out = np.full(Yq.shape, np.nan)
        st = self.st[i, j]
        c3 = st[:, 2] == 3
        if c3.any():
            i0, j0 = st[c3, 0], st[c3, 1]
            Xi = self.Y[i0[:, None] + np.arange(4)[None, :]]; Xj = self.Z[j0[:, None] + np.arange(4)[None, :]]
            Wi = _lagrange4(Yq[c3], Xi); Wj = _lagrange4(Zq[c3], Xj)
            vals = F[(i0[:, None, None] + np.arange(4)[None, :, None]), (j0[:, None, None] + np.arange(4)[None, None, :])]
            out[c3] = np.einsum('na,nb,nab->n', Wi, Wj, vals)
        c1 = st[:, 2] == 1
        if c1.any():
            ii, jj = st[c1, 0], st[c1, 1]
            ty = (Yq[c1] - self.Y[ii]) / (self.Y[ii + 1] - self.Y[ii]); tz = (Zq[c1] - self.Z[jj]) / (self.Z[jj + 1] - self.Z[jj])
            out[c1] = ((1 - ty) * (1 - tz) * F[ii, jj] + ty * (1 - tz) * F[ii + 1, jj] + (1 - ty) * tz * F[ii, jj + 1]
                       + ty * tz * F[ii + 1, jj + 1])
        return out

    def blocks(self, y, s, grid=False):
        if grid:
            yy, ss = np.meshgrid(np.asarray(y, float), np.asarray(s, float), indexing='ij')
            shp = yy.shape; yq, sq = yy.ravel(), ss.ravel()
        else:
            yq, sq = np.atleast_1d(np.asarray(y, float)), np.atleast_1d(np.asarray(s, float)); shp = yq.shape
        f = lambda blk, nm: self._eval(self.F[(blk, nm)], yq, sq)
        Mu = (f('Mu', 'pp'), f('Mu', 'ss'), f('Mu', 'ps') * yq * sq)
        Md = (f('Md', 'pp'), f('Md', 'ss'), f('Md', 'ps') * yq * sq)
        Mu = tuple(x.reshape(shp) for x in Mu); Md = tuple(x.reshape(shp) for x in Md)
        return Mu, Md

    def t_ok(self, y, s, grid=False):
        if grid:
            yy, ss = np.meshgrid(np.asarray(y, float), np.asarray(s, float), indexing='ij')
            shp = yy.shape; yq, sq = yy.ravel(), ss.ravel()
        else:
            yq, sq = np.atleast_1d(np.asarray(y, float)), np.atleast_1d(np.asarray(s, float)); shp = yq.shape
        Yq, Zq = yq ** 2, sq ** 2; ny, ns = len(self.Y), len(self.Z)
        i = np.clip(np.searchsorted(self.Y, Yq) - 1, 0, ny - 2); j = np.clip(np.searchsorted(self.Z, Zq) - 1, 0, ns - 2)
        ty = np.clip((Yq - self.Y[i]) / (self.Y[i + 1] - self.Y[i]), 0, 1)
        tz = np.clip((Zq - self.Z[j]) / (self.Z[j + 1] - self.Z[j]), 0, 1)
        T = self.T
        v = (1 - ty) * (1 - tz) * T[i, j] + ty * (1 - tz) * T[i + 1, j] + (1 - ty) * tz * T[i, j + 1] + ty * tz * T[i + 1, j + 1]
        # undefined blocks count as inadmissible
        defined = self.st[i, j, 2] > 0
        return np.where(defined, v, -np.inf).reshape(shp)


# ----------------------------------------------------------------------------------------------- the search
TB_GRID = (0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.8, 1.2, 1.5, 2.0, 3.0, 5.0, 10.0)
YMIN, YMAX, SMIN, SMAX = 0.05, 2.0, 0.003, 2.1


def yt_s_of_u(sig, tb, u, yb=YB, ytau=YTAU):
    """model G's curve at fixed tan b: (y, s) = (YD sqrt(1 + u^2)/sb, |XD| sqrt(1 + u^2)/(sb u)), u = |tan theta_d|."""
    XD, YD = branch_data(sig, yb, ytau)
    sb = tb / math.sqrt(1 + tb * tb)
    q = np.sqrt(1 + np.asarray(u, float) ** 2)
    return YD * q / sb, abs(XD) * q / (sb * np.asarray(u, float))


def curve_G(sig, tb, n=6000, yb=YB, ytau=YTAU):
    u = np.geomspace(1e-5, 1e5, n)
    y, s = yt_s_of_u(sig, tb, u, yb, ytau)
    inside = (y >= YMIN) & (y <= YMAX) & (s >= SMIN) & (s <= SMAX)
    return u[inside], y[inside], s[inside]


def validate_interp(ip, ev, st, Lb, cfg, n=12, seed=0, lN=1e4):
    """exact evaluations at n random admissible off-grid points (y uniform in [0.1, 1.95], s log-uniform in
    [0.004, 2]): the largest absolute errors of the interpolant in the block entries and, over both branches where
    defined, in R_G, the S1 margin, |E| and R_P."""
    rng = np.random.default_rng(seed)
    err = dict(entry=0.0, RG=0.0, S1m=0.0, E=0.0, RP=0.0, n=0)
    tries = 0
    while err['n'] < n and tries < 6 * n:
        tries += 1
        y = float(rng.uniform(0.1, 1.95)); s = float(10 ** rng.uniform(math.log10(0.004), math.log10(2.0)))
        if float(ip.t_ok(np.array([y]), np.array([s]))[0]) < math.log(Lb) + 0.02:
            continue
        Mu_i, Md_i = ip.blocks(np.array([y]), np.array([s]))
        if not np.isfinite(np.array([x[0] for x in Mu_i + Md_i])).all():
            continue
        r = ev.at(st, Lb, cfg, y, s, want_gw=False, lN=lN)
        if not r['adm']:
            continue
        err['n'] += 1
        ex = np.array(list(r['Mu']) + list(r['Md'])); iv = np.array([x[0] for x in Mu_i + Md_i])
        err['entry'] = max(err['entry'], float(np.abs(iv - ex).max()))
        Mu_e = tuple(np.array([x]) for x in r['Mu']); Md_e = tuple(np.array([x]) for x in r['Md'])
        for sig in (1, -1):
            ci = conditions(Mu_i, Md_i, np.array([y]), np.array([s]), sig, st.yt, st.yb, st.ytau)
            ce = conditions(Mu_e, Md_e, np.array([y]), np.array([s]), sig, st.yt, st.yb, st.ytau)
            if not (ci['ok'][0] and ce['ok'][0]):
                continue
            err['RG'] = max(err['RG'], abs(float(ci['RG'][0] - ce['RG'][0])))
            err['S1m'] = max(err['S1m'], abs(float(ci['S1_margin'][0] - ce['S1_margin'][0])))
            err['E'] = max(err['E'], abs(float(ci['Enorm'][0] - ce['Enorm'][0])))
            err['RP'] = max(err['RP'], abs(float(wrap_pi(ci['RP'][0] - ce['RP'][0]))))
    return err


def roots_G(ip, sig, tb, Lb, yt=YT, yb=YB, ytau=YTAU, maxdepth=40, dang=3.0, near=0.0):
    """sign changes of R_G along model G's curve at fixed tan b on the interpolant. Where the lowest up state rotates
    by more than dang degrees between samples (a level crossing), the step is bisected until it does not, so no root
    is lost there; sign changes across an unresolved jump are returned flagged 'jump'. With near > 0, local minima of
    |R_G| below near without a sign change are returned flagged 'near' (roots the interpolant may have missed).
    Returns brackets (u_a, u_b, flag)."""
    u, y, s = curve_G(sig, tb, yb=yb, ytau=ytau)
    if len(u) < 2:
        return []
    lnLb = math.log(Lb); thr = math.radians(dang)

    def cond(uu):
        yy, ss = yt_s_of_u(sig, tb, np.array([uu]), yb, ytau)
        Mu, Md = ip.blocks(yy, ss)
        return conditions(Mu, Md, yy, ss, sig, yt, yb, ytau)
    out = []
    Mu, Md = ip.blocks(y, s)
    C = conditions(Mu, Md, y, s, sig, yt, yb, ytau)
    adm = ip.t_ok(y, s) > lnLb
    ang = line_angle(C['cu'], C['su'])
    for i in range(len(u) - 1):
        if not (adm[i] and adm[i + 1]):
            continue
        r1, r2 = C['RG'][i], C['RG'][i + 1]
        if abs(wrap_pi(ang[i + 1] - ang[i])) < thr:
            if r1 * r2 < 0:
                out.append((float(u[i]), float(u[i + 1]), 'ok'))
            continue
        stack = [(u[i], u[i + 1], r1, r2, ang[i], ang[i + 1], 0)]
        while stack:
            a, b, ra, rb, aa, ab, dpt = stack.pop()
            smooth = abs(wrap_pi(ab - aa)) < thr
            if smooth or dpt >= maxdepth:
                if ra * rb < 0:
                    out.append((float(a), float(b), 'ok' if smooth else 'jump'))
                continue
            m = math.sqrt(a * b)
            cm = cond(m)
            rm = float(cm['RG'][0]); am = float(line_angle(cm['cu'], cm['su'])[0])
            stack.append((a, m, ra, rm, aa, am, dpt + 1)); stack.append((m, b, rm, rb, am, ab, dpt + 1))
    if near > 0:
        RG = C['RG']; ar = np.abs(RG)
        for i in range(1, len(u) - 1):
            if not (adm[i - 1] and adm[i] and adm[i + 1]) or not np.isfinite(ar[i - 1:i + 2]).all():
                continue
            if ar[i] <= ar[i - 1] and ar[i] <= ar[i + 1] and ar[i] < near and RG[i - 1] * RG[i] > 0 and RG[i] * RG[i + 1] > 0:
                out.append((float(u[i - 1]), float(u[i + 1]), 'near'))
    return out


def mesh_eval(ip, sig, Lb, ny=420, ns=560, yt=YT, yb=YB, ytau=YTAU):
    yf = np.linspace(YMIN, YMAX, ny); sf = np.geomspace(SMIN, SMAX, ns)
    Mu, Md = ip.blocks(yf, sf, grid=True)
    yy, ss = np.meshgrid(yf, sf, indexing='ij')
    C = conditions(Mu, Md, yy, ss, sig, yt, yb, ytau)
    C['adm'] = ip.t_ok(yf, sf, grid=True) > math.log(Lb)
    C['yy'] = yy; C['ss'] = ss
    return C


def cands_P(ip, sig, Lb, ny=420, ns=560, yt=YT, yb=YB, ytau=YTAU, M=None):
    """model P candidates: mesh cells where both R_G and R_P change sign with u0 and d0 continuous across the cell,
    then a root of (R_G, R_P) on the interpolant from the cell centre (hybr in ln y, ln s)."""
    from scipy.optimize import root
    C = M if M is not None else mesh_eval(ip, sig, Lb, ny, ns, yt, yb, ytau)
    yy, ss = C['yy'], C['ss']; ny, ns = yy.shape
    RG, RP, ok = C['RG'], C['RP'], C['ok'] & C['adm']
    au = line_angle(C['cu'], C['su']); ad = line_angle(C['cd0'], C['sd0'])
    found = []
    sgn = lambda A: np.sign(A)
    g4 = [RG[:-1, :-1], RG[1:, :-1], RG[:-1, 1:], RG[1:, 1:]]
    p4 = [RP[:-1, :-1], RP[1:, :-1], RP[:-1, 1:], RP[1:, 1:]]
    o4 = ok[:-1, :-1] & ok[1:, :-1] & ok[:-1, 1:] & ok[1:, 1:]
    gch = (np.minimum.reduce(g4) < 0) & (np.maximum.reduce(g4) > 0)
    pch = (np.minimum.reduce(p4) < 0) & (np.maximum.reduce(p4) > 0) & (np.maximum.reduce([np.abs(x) for x in p4]) < 0.6)
    for i, j in np.argwhere(o4 & gch & pch):
        q = [(i, j), (i + 1, j), (i, j + 1), (i + 1, j + 1)]
        if max(abs(wrap_pi(au[a, b] - au[i, j])) for a, b in q) > 0.3 or \
           max(abs(wrap_pi(ad[a, b] - ad[i, j])) for a, b in q) > 0.3:
            continue

        def F(x):
            y_, s_ = np.array([math.exp(x[0])]), np.array([math.exp(x[1])])
            Mu_, Md_ = ip.blocks(y_, s_)
            c = conditions(Mu_, Md_, y_, s_, sig, yt, yb, ytau)
            return [float(c['RG'][0]), float(c['RP'][0])]
        x0 = [math.log(0.5 * (yy[i, j] + yy[i + 1, j])), math.log(math.sqrt(ss[i, j] * ss[i, j + 1]))]
        r = root(F, x0, method='hybr', options=dict(xtol=1e-12))
        if r.success and max(abs(v) for v in F(r.x)) < 1e-8:
            y_, s_ = math.exp(r.x[0]), math.exp(r.x[1])
            if all(abs(math.log(y_ / f[0])) > 1e-5 or abs(math.log(s_ / f[1])) > 1e-5 for f in found):
                found.append((y_, s_))
    return found


def contour_G(ip, sig, Lb, ny=420, ns=560, yt=YT, yb=YB, ytau=YTAU, M=None):
    """points of the R_G = 0 set on the mesh (linear interpolation along mesh edges, u0 continuous across the edge),
    with tan b, S1, |E|, S1 margin, the up state's Sigma share: the whole model-G family (a reading)."""
    C = M if M is not None else mesh_eval(ip, sig, Lb, ny, ns, yt, yb, ytau)
    yy, ss = C['yy'], C['ss']; ny, ns = yy.shape
    ok = C['ok'] & C['adm']; RG = C['RG']; au = line_angle(C['cu'], C['su'])
    pts = []
    for (di, dj) in ((1, 0), (0, 1)):
        a = RG[:ny - di, :ns - dj]; b = RG[di:, dj:]
        okk = ok[:ny - di, :ns - dj] & ok[di:, dj:]
        cont = np.abs(wrap_pi(au[di:, dj:] - au[:ny - di, :ns - dj])) < 0.1
        for i, j in np.argwhere(okk & cont & (a * b < 0)):
            w = a[i, j] / (a[i, j] - b[i, j])
            y_ = yy[i, j] + w * (yy[i + di, j + dj] - yy[i, j])
            s_ = math.exp(math.log(ss[i, j]) + w * (math.log(ss[i + di, j + dj]) - math.log(ss[i, j])))
            pts.append((y_, s_))
    if not pts:
        return []
    P = np.array(pts)
    Mu_, Md_ = ip.blocks(P[:, 0], P[:, 1])
    c = conditions(Mu_, Md_, P[:, 0], P[:, 1], sig, yt, yb, ytau)
    return [dict(y=float(P[k, 0]), s=float(P[k, 1]), tanb=float(c['tb'][k]), S1=bool(c['S1'][k]), E=float(c['Enorm'][k]),
                 S1_margin=float(c['S1_margin'][k]), sigma_u=float(c['su'][k] ** 2), sd=float(c['sd'][k]),
                 RP=float(c['RP'][k])) for k in range(len(P))]


# ----------------------------------------------------------------------------------------------- exact refinement
def exact_cond(ev, st, Lb, cfg, y, s, sig, lN=1e4, want_gw=False):
    r = ev.at(st, Lb, cfg, y, s, want_gw=want_gw, lN=lN)
    if not r['adm']:
        return None, r
    Mu = tuple(np.array([x]) for x in r['Mu']); Md = tuple(np.array([x]) for x in r['Md'])
    c = conditions(Mu, Md, np.array([y]), np.array([s]), sig, st.yt, st.yb, st.ytau)
    return {k: (float(v[0]) if isinstance(v, np.ndarray) else v) for k, v in c.items()}, r


def refine_G(ev, st, Lb, cfg, sig, tb, ua, ub, lN=1e4, flag='ok'):
    """exact root of R_G along model G's curve. For a sign-change bracket: brentq in ln u, the bracket widened in steps
    of 2 % (three times) if the exact signs agree. For a 'near' bracket (u_a, u_b around a local minimum of |R_G|):
    exact R_G at five points across it; brentq on the first sign change, else None. Returns (y, s) or None."""
    def f(lu):
        y, s = yt_s_of_u(sig, tb, math.exp(lu), st.yb, st.ytau)
        c, r = exact_cond(ev, st, Lb, cfg, float(y), float(s), sig, lN)
        if c is None:
            raise ValueError('inadmissible')
        return c['RG']
    a, b = math.log(ua), math.log(ub)
    if flag == 'near':
        xs = np.linspace(a, b, 5)
        try:
            fs = [f(x) for x in xs]
        except ValueError:
            return None
        for x1, x2, f1, f2 in zip(xs, xs[1:], fs, fs[1:]):
            if f1 * f2 < 0:
                lu = brentq(f, x1, x2, xtol=1e-13, rtol=1e-13, maxiter=200)
                y, s = yt_s_of_u(sig, tb, math.exp(lu), st.yb, st.ytau)
                return float(y), float(s)
        return None
    try:
        fa, fb = f(a), f(b)
    except ValueError:
        return None
    k = 0
    while fa * fb > 0 and k < 3:
        a -= 0.02; b += 0.02; k += 1
        try:
            fa, fb = f(a), f(b)
        except ValueError:
            return None
    if fa * fb > 0:
        return None
    lu = brentq(f, a, b, xtol=1e-13, rtol=1e-13, maxiter=200)
    y, s = yt_s_of_u(sig, tb, math.exp(lu), st.yb, st.ytau)
    return float(y), float(s)


def refine_P(ev, st, Lb, cfg, sig, y0, s0, lN=1e4):
    from scipy.optimize import root

    def F(x):
        y, s = math.exp(x[0]), math.exp(x[1])
        c, r = exact_cond(ev, st, Lb, cfg, y, s, sig, lN)
        if c is None:
            return [10.0, 10.0]
        return [c['RG'], c['RP']]
    r = root(F, [math.log(y0), math.log(s0)], method='hybr', options=dict(xtol=1e-12))
    if not r.success or max(abs(v) for v in F(r.x)) > 1e-9:
        return None
    return math.exp(r.x[0]), math.exp(r.x[1])


# ----------------------------------------------------------------------------------------------- the chain's pieces
def V1_full(hs, phi, c, g, fam, mu):
    """GL-H's glh_run.V1_full (copied): full one-loop potential (MS-bar, Landau gauge)."""
    S = hs.S; C = hs.C
    Hs = np.tensordot(c, np.array(S.M.B.hess(phi)), axes=1); ms = np.linalg.eigvalsh(Hs)
    mv = np.linalg.eigvalsh(C.mass2(phi, {0: g['4'], 1: g['L'], 2: g['R']}))
    mf = []
    for cp in fam:
        MF = sum(cp[k] * S.M.ys[k](phi) for k in S.names); mf += list(np.linalg.svd(MF, compute_uv=False) ** 2)

    def part(m2, cst, mult):
        m2 = m2[np.abs(m2) > 1e-30]; return mult * np.sum(m2 ** 2 * (np.log(np.abs(m2) / mu ** 2) - cst))
    return K64 * (part(ms, 1.5, 1) + part(mv, 5 / 6, 3) + part(np.array(mf), 1.5, -2))


def d2(fun, phi0, e, h):
    f0 = fun(phi0)
    sd_ = lambda hh: (fun(phi0 + hh * e) - 2 * f0 + fun(phi0 - hh * e)) / hh ** 2
    a, b = sd_(h), sd_(2 * h)
    return (4 * a - b) / 3


def iv_at(hs, cs, g, fam, gw, E):
    """GL-H's glh_run.iv_at (copied; evaluated at mu_e: mu* in W1's convention, the matching scale in the extended
    one): Delta_iv = lambda_col - lambda_light, tree and with the finite CW parts; E held at its matching-scale value."""
    H = hs.H; S = hs.S
    Mh, _ = H.Mh(cs)
    bl = H.blocks(cs)
    M4 = np.block([[bl['Mu'], E], [E.conj().T, bl['Md']]])
    w4, U4 = np.linalg.eigh(M4)
    col = {}
    for nm in ('LQ1_a0', 'LQ1_a1', 'LQ2_a0', 'LQ2_a1', 'oct_a0', 'oct_a1'):
        Q = S.sec[nm]; w, U = np.linalg.eigh(Q.conj().T @ Mh @ Q); col[nm] = (float(w[0]), Q @ U[:, 0])
    kc = min(col, key=lambda k: col[k][0]); lam_col, ucol = col[kc]
    lam_light = float(w4[0])
    vr = gw['v'] / gw['mu_e']; phi0 = vr * H.n; hh = 0.02 * vr
    fun = lambda p: V1_full(hs, p, cs, g, fam, 1.0)
    dcol = d2(fun, phi0, H.zdir(ucol), hh) / vr ** 2
    rl = H.real_dir(U4[:, 0])
    dl = d2(fun, phi0, rl, hh) / vr ** 2
    return dict(lam_col=lam_col, col_sector=kc, lam_light=lam_light, M4_eig=w4.tolist(), Delta_iv_tree=lam_col - lam_light,
                dcol=dcol, dlight=dl, Delta_iv_CW=(lam_col + dcol) - (lam_light + dl))


def tree_multifield_E(hs, c, r, lam_h, Ehess):
    """GL-H's tree exchange -1/2 J^T H^-1 J (heavy scalars other than the radial mode; Goldstones and h excluded), with
    the declared mixing's Hessian Ehess added to H (r is then exactly massless after the tuning). Ehess = 0 gives
    GL-H's own version."""
    H = hs.H; B = hs.S.M.B; n = H.n; eps = 1e-4
    Hp = np.tensordot(c, np.array(B.hess(n + eps * r)), axes=1); Hm = np.tensordot(c, np.array(B.hess(n - eps * r)), axes=1)
    J = ((Hp - Hm) / (2 * eps)) @ r
    Hh_ = np.tensordot(c, hs.S.H_D5, axes=1).copy() + Ehess
    for i in H.DOUB:
        Hh_[i, i] -= lam_h
    Q = H.heavy_basis(Hh_, r)
    Hh = Q.T @ Hh_ @ Q; Jh = Q.T @ J
    w = np.linalg.eigvalsh(Hh)
    return float(-0.5 * Jh @ np.linalg.solve(Hh, Jh)), float(w.min()), float(abs(r @ Hh_ @ r))


def V1_heavy_E(hs, c, g, fam, v, r, lam_h, mu, E):
    """GL-H's V1_heavy_fn with the declared mixing in the scalar mass matrix (its Hessian times |Delta_R|^2, constant
    along v n + p r). E = 0 gives GL-H's own version."""
    S = hs.S; C = hs.C; B = S.M.B; H = hs.H; n = H.n; gg = {0: g['4'], 1: g['L'], 2: g['R']}
    E1 = hs.E_hess(E)

    def Hs(phi):
        Hm = np.tensordot(c, np.array(B.hess(phi)), axes=1).copy() + E1 * float(phi[hs.Rblock] @ phi[hs.Rblock])
        for i in H.DOUB:
            Hm[i, i] -= lam_h * v * v
        return Hm
    Q = H.heavy_basis(Hs(v * n) / v ** 2, r)
    MV0 = C.mass2(v * n, gg); wv, Vv = np.linalg.eigh(MV0); Qv = Vv[:, wv > 1e-8 * v * v]
    Qf = []
    for cp in fam:
        MF = sum(cp[k] * S.M.ys[k](v * n) for k in S.names); A = MF @ MF.conj().T
        w, U = np.linalg.eigh(A); Qf.append(U[:, w > 1e-8 * v * v])

    def part(m2, cst, mult):
        m2 = m2[np.abs(m2) > 1e-30]
        return mult * np.sum(m2 ** 2 * (np.log(np.abs(m2) / mu ** 2) - cst))

    def V1(p):
        phi = v * n + p * r
        ms = np.linalg.eigvalsh(Q.T @ Hs(phi) @ Q)
        mv = np.linalg.eigvalsh(Qv.T @ C.mass2(phi, gg) @ Qv)
        mf = []
        for cp, Qk in zip(fam, Qf):
            MF = sum(cp[k] * S.M.ys[k](phi) for k in S.names); A = MF @ MF.conj().T
            mf += list(np.linalg.eigvalsh(Qk.conj().T @ A @ Qk))
        return K64 * (part(ms, 1.5, 1) + part(mv, 5 / 6, 3) + part(np.array(mf), 1.5, -2))
    return V1, float(np.linalg.eigvalsh(Q.T @ Hs(v * n) @ Q).min() / v ** 2)


def light_from(hs, bl, d, beta, yv, sv):
    """GL-H's light_state on the real parts of the blocks (their imaginary parts are ODE noise, recorded separately),
    with the lowest up state from a real eigen-decomposition (GL-H's blocks() fixes the phase on the first component,
    which is ill-conditioned when that component is tiny) and oriented so that y_t > 0 (y cu + kq s su > 0)."""
    MuR = np.real(bl['Mu']).astype(complex); MdR = np.real(bl['Md']).astype(complex)
    w, U = np.linalg.eigh(np.real(bl['Mu'])); u0 = U[:, 0].astype(complex)
    if (yv * u0[0].real + KQ * sv * u0[1].real) < 0:
        u0 = -u0
    LS = hs.H.light_state(MuR, MdR, u0, d, beta)
    return LS, u0


SM_HIGGS = (122.2, 128.2)


# ----------------------------------------------------------------------------------------------- SM side at any scale
def lam_at(lMt, mu1):
    return L.sm_run(lMt, mu1=mu1).y[4, -1]


def Mh_of_at(lm, mu1=MR):
    """GL-H's L.Mh_of with the matching scale mu1 (GL-W's conversion); None if no electroweak vacuum."""
    if lam_at(1e-4, mu1) > lm:
        return None, None
    l = brentq(lambda x: lam_at(x, mu1) - lm, 1e-4, 0.4, xtol=1e-12)
    return 125.15 + (l - 0.12604 + 0.00004 * (172.57 - 173.34)) / 0.00206, l


def stability_at(lMt, mu1=MR):
    s = L.sm_run(lMt, mu1=mu1, dense=True)
    ts = np.linspace(math.log(172.57), math.log(mu1), 600)
    lam = s.sol(ts)[4]
    margin = lam - np.array([L.lam_crit(math.exp(t)) for t in ts])
    k = int(np.argmin(margin))
    return dict(lam_min=float(lam.min()), mu_lam_min=float(math.exp(ts[int(np.argmin(lam))])),
                margin_min=float(margin[k]), stable=bool(lam.min() >= 0), long_lived=bool(margin[k] >= 0))


clean = L.clean

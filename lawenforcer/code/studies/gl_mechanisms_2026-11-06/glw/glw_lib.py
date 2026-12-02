"""Test GL-W library (machinery only; no decisive output of its own).

The window of the gauge-loop GW vacuum with Sigma (15,2,2) inside the norm (content B2 + Sigma, n = 248 real scalars),
built on the record's code, imported read-only (sys.dont_write_bytecode, nothing written in those folders):
  - GL-S (../gls/): gls_rg.GLS (83-element PQ-neutral basis with Sigma, one-loop running, W1's GW method 1, the sector
    analysis at D5, FastVS, sigma_starts, orbit_info_S), the fits F, F' and the fitted structure constants;
    gls_rg.GLS('rlp') is the same machinery without Sigma (21 elements; GL-S's K0 control reproduces W1 with it);
  - GL-C (../glc/): glc_thresholds (Hall's one-loop matching, i4 T2 formulas, the record's two-loop SM running);
    twoloop (two-loop gauge coefficients, general product-group formula);
  - GL-O (../scope/): glo_sm (two-loop SM running and M_h from a matched quartic, Buttazzo et al. 1307.3536).
New here: method 2 / the extended convention for the Sigma model; the SM embedding for the content with Sigma (SU(3)
generators expanded in W1's su(4) generators, so they act on every field); the heavy spectrum with Sigma; generalised
Yukawa fits (for the rematch at m_R(own)); the light-doublet stability machinery with Sigma; inflation estimates;
the O(n) boundary series (Kleinert et al. coefficients copied from GL-C's c2_boundary.py)."""
import sys, math, json, pathlib, hashlib, time
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq, minimize

HERE = pathlib.Path(__file__).resolve().parent
GLM = HERE.parent                                     # N/gl_mechanisms_2026-11-06
NOTES = GLM.parent
for sub in ('gls', 'glc', 'scope'):
    p = str(GLM / sub)
    if p not in sys.path:
        sys.path.append(p)
import gls_rg as GR                                    # noqa: E402  (GL-S, read-only)
import glc_thresholds as GT                            # noqa: E402  (GL-C, read-only; imports W1 modules read-only)
import twoloop as TL                                   # noqa: E402  (GL-C)
import glo_sm as GS                                    # noqa: E402  (GL-O)
from fields import SU4 as _SU4                         # noqa: E402  (W1)
from pscore import su_n_generators                     # noqa: E402  (W1 phase0)

PI = math.pi; K16 = 16 * PI * PI
MR = GR.MR; G0 = dict(GR.G0); BAND = GR.BAND; PATS = GR.PATS
YT, YB, YTAU = GR.YT, GR.YB, GR.YTAU
KQ, KL = GR.KQ, GR.KL
MPL = 2.435e18
MARKER = b'----- marker: everything above this line is frozen -----'
PROTO = HERE / 'GLW_PROTOCOL.txt'
WITNESS = HERE / 'GLW_FREEZE_WITNESS.txt'
FROZEN = '40d0c340e1ced87aa8d21bd11d4aece4f45c59e1edeff416fc022595b61c85aa'   # frozen 2026-11-06T18:46:23Z UTC


# ----------------------------------------------------------------------------------------------- freeze
def protocol_hash():
    b = PROTO.read_bytes()
    return hashlib.sha256(b[:b.index(MARKER) + len(MARKER)]).hexdigest()


def assert_frozen(frozen):
    h = protocol_hash()
    assert h == frozen, 'GLW protocol prefix changed'
    assert frozen in WITNESS.read_text(encoding='utf-8'), 'GLW witness does not carry the frozen hash'
    return h


# ----------------------------------------------------------------------------------------------- fits
def fit_F_g(sin2, yt=YT, yb=YB, ytau=YTAU):
    """GL-S prescription F_theta (gls_rg.fit_F) with the data (y_t, y_b, y_tau) as arguments."""
    th = math.asin(math.sqrt(sin2)); c, s = math.cos(th), math.sin(th)
    X = (yb - ytau) / (KQ - KL); Y = yb - KQ * X
    cotb = yt / yb
    sb = 1 / math.sqrt(1 + cotb ** 2); cb = cotb * sb
    y = Y / (c * sb); ys = X / (s * sb)
    chk = (cb * (y * c + KQ * ys * s) - yt, sb * (y * c + KQ * ys * s) - yb, sb * (y * c + KL * ys * s) - ytau)
    return dict(family='F', sin2=sin2, y=y, s=ys, tanb=1 / cotb, ynu=cb * (y * c + KL * ys * s),
                th_u=th, th_d=th, fit_residual=max(abs(x) for x in chk))


def fit_Fp_g(sin2d, yt=YT, yb=YB, ytau=YTAU):
    """GL-S prescription F' (gls_rg.fit_Fp): theta_u = 0, sin^2(theta_d) = sin2d."""
    th = math.asin(math.sqrt(sin2d)); c, s = math.cos(th), math.sin(th)
    X = (yb - ytau) / (KQ - KL); Y = yb - KQ * X
    tanb = Y / (yt * c)
    sb = tanb / math.sqrt(1 + tanb ** 2); cb = 1 / math.sqrt(1 + tanb ** 2)
    y = yt / cb; ys = X / (s * sb)
    chk = (cb * y - yt, sb * (y * c + KQ * ys * s) - yb, sb * (y * c + KL * ys * s) - ytau)
    return dict(family="F'", sin2=sin2d, y=y, s=ys, tanb=tanb, ynu=cb * y, th_u=0.0, th_d=th,
                fit_residual=max(abs(x) for x in chk))


def fit_by_label(label, yt=YT, yb=YB, ytau=YTAU):
    """'F:0.5', "F':0.5", or 'W1' (no Sigma Yukawa; y = y_t: W1's content, used only for the controls without Sigma)."""
    if label == 'W1':
        return dict(family='W1', sin2=None, y=yt, s=0.0, tanb=0.0, ynu=yt, th_u=0.0, th_d=0.0, fit_residual=0.0)
    fam, x = label.split(':')
    return fit_F_g(float(x), yt, yb, ytau) if fam == 'F' else fit_Fp_g(float(x), yt, yb, ytau)


def fam_for(fm, pat, fit):
    return [{'f': fm * PATS[pat][i], 'y': (fit['y'] if i == 2 else 0.0), 's': (fit['s'] if i == 2 else 0.0)}
            for i in range(3)]


# ----------------------------------------------------------------------------------------------- fast beta (same formula)
class FastBeta:
    """GL-S's GLS.beta_c, vectorised (same structure constants, same formula; checked equal to rounding):
    16pi^2 dc/dt = 1/2 Gm(c,c) + 3/2 sum g^2 g^2 T - sum_fam prod(y) F + (deg . gamma) c, gamma = Y2 - 3 C2.
    Takes the raw up-run vector v = [g4, gL, gR, fam_0[names], fam_1[names], fam_2[names]] (GLS.run_up's packing)."""

    def __init__(self, S):
        K = S.K; self.K = K
        self.G2 = np.ascontiguousarray(S.Gm.reshape(K * K, K))
        fi = {'4': 0, 'L': 1, 'R': 2}
        self.Tkeys = list(S.Tm.keys())
        self.Tarr = np.array([S.Tm[k] for k in self.Tkeys])
        self.Ti1 = np.array([fi[k[0]] for k in self.Tkeys]); self.Ti2 = np.array([fi[k[1]] for k in self.Tkeys])
        self.names = list(S.names); ns = len(self.names); self.ns = ns
        self.Fkeys = list(S.Fm.keys())
        self.Farr = np.array([S.Fm[k] for k in self.Fkeys])
        Lk = set(len(k) for k in self.Fkeys)
        assert len(Lk) == 1
        self.Fidx = np.array([[self.names.index(s) for s in k] for k in self.Fkeys])
        groups = S.groups
        self.Y2m = np.array([[S.Y2[(gname, s)] for s in self.names] for gname in groups])
        self.C2m = np.array([[S.C2[(gname, f)] for f in ('4', 'L', 'R')] for gname in groups])
        self.deg = np.asarray(S.deg, float)

    def beta(self, c, v):
        K = self.K
        g2 = v[:3] ** 2
        Y = v[3:3 + 3 * self.ns].reshape(3, self.ns)
        bt = 0.5 * ((self.G2 @ c).reshape(K, K) @ c)
        bt += (1.5 * g2[self.Ti1] * g2[self.Ti2]) @ self.Tarr
        wF = np.prod(Y[:, self.Fidx], axis=2).sum(axis=0)
        bt -= wF @ self.Farr
        gam = self.Y2m @ (Y ** 2).sum(axis=0) - 3.0 * (self.C2m @ g2)
        bt += (self.deg @ gam) * c
        return bt / K16


# ----------------------------------------------------------------------------------------------- model wrapper
class GLW:
    """GL-S's model with Sigma (tag 'sigma'; or 'rlp' without Sigma, for controls) plus GL-W's extensions."""

    def __init__(self, tag='sigma'):
        self.S = GR.GLS(tag); S = self.S; C = S.C; self.C = C
        self.with_sigma = S.with_sigma
        self.n = C.n; self.nD5 = S.nD5; self.vD5 = S.vD5; self.H_D5 = S.H_D5; self.gD5 = S.gD5
        oP = C.off['P']
        if self.with_sigma:
            oS = C.off['S']
            self.DOUBLET = list(range(oP, oP + 8)) + [oS + 56 + k for k in range(4)] + [oS + 60 + 56 + k for k in range(4)]
            SING = [oS + 56 + k for k in range(4)] + [oS + 60 + 56 + k for k in range(4)]
            self.SCOL = [i for i in range(oS, oS + 120) if i not in set(SING)]
            self.PSblock = list(range(oP, oP + 8)) + list(range(oS, oS + 120))
        else:
            self.DOUBLET = list(range(oP, oP + 8)); self.SCOL = []
            self.PSblock = list(range(oP, oP + 8))
        self.COMP = [i for i in range(self.n) if i not in set(self.DOUBLET)]
        self._sm_embed()
        self.FB = FastBeta(S)

    # ---------------- running ----------------
    def up(self, fm, pat, fit, Ltop, g0=None, mR=MR):
        """one-loop gauge + Yukawa up-run from mR to Ltop (GL-S's run_up, blow event at sqrt(4 pi)).
        Returns (su, info); info['t_ok'] = the largest ln(mu) up to which the run is admissible."""
        S = self.S
        su = S.run_up(g0 or G0, fam_for(fm, pat, fit), Ltop, mR=mR)
        tb = su.t_events[0][0] if len(su.t_events[0]) else math.log(Ltop)
        info = dict(t_ok=float(tb), maxres=float(S.maxres), maxcoupling=float(su.maxcoupling),
                    blew=bool(len(su.t_events[0])), res_ok=bool(S.maxres < 1e-8))
        return su, info

    def admissible(self, info, Lb):
        return bool(info['res_ok'] and math.log(Lb) <= info['t_ok'] + 1e-12)

    def down(self, su, lN, Lb, mend=MR, inside=True, nsave=200):
        """GL-S's run_down (RK45, rtol 1e-9, atol 1e-13, the same save grid) with the vectorised beta function."""
        from scipy.integrate import solve_ivp
        S = self.S; FB = self.FB
        c0 = lN * (S.cN if inside else S.cN_RLP)
        ts = np.linspace(math.log(Lb), math.log(mend), nsave)
        return solve_ivp(lambda t, c: FB.beta(c, su.sol(t)), (math.log(Lb), math.log(mend)), c0, method='RK45',
                         rtol=1e-9, atol=1e-13, t_eval=ts, dense_output=True)

    def down_gls(self, su, lN, Lb, mend=MR, inside=True, nsave=200):
        """GL-S's own run_down (control only)."""
        S = self.S
        c0 = lN * (S.cN if inside else S.cN_RLP)
        return S.run_down(su, c0, Lb, mR=mend, nsave=nsave)

    # ---------------- GW: method 1 and method 2 ----------------
    def mwr_at(self, v, g):
        M2 = self.C.mass2(v * self.nD5, {0: g['4'], 1: g['L'], 2: g['R']})
        return math.sqrt(M2[18, 18])

    def method1(self, sd, su):
        """W1's method 1 (GL-S's gw): first zero of lambda_D5 going down; v = mu* exp(-A/2B - 1/4)."""
        S = self.S
        G = S.gw(sd, su)
        if G is None:
            return None
        g, fam = S.unpack(su.sol(G['tstar']))
        G['g'] = g; G['fam'] = fam
        return G

    def method2(self, sd, su, t):
        """one-loop potential at mu = e^t with all couplings run to mu: v = mu exp(-(lambda + A)/2B - 1/4)."""
        S = self.S
        c = sd.sol(t); g, fam = S.unpack(su.sol(t))
        lam = float(c @ self.vD5); A, B, parts = S.cw_AB(c, g, fam)
        out = dict(mu=math.exp(t), lam=lam, A=A, B=B, c=c, g=g, fam=fam)
        if B > 0:
            v = math.exp(t - (lam + A) / (2 * B) - 0.25)
            out.update(v=v, MWR=self.mwr_at(v, g))
        return out

    def point(self, su, Lb, lN, mmatch=MR, inside=True):
        """the GW point in W1's convention (method 1 with the D5 zero above mmatch and B > 0), else the extended
        convention (method 2 at mu = mmatch). Returns a dict (keeps sd, c, g, fam for later use)."""
        sd = self.down(su, lN, Lb, mend=mmatch, inside=inside)
        r = self.method1(sd, su)
        if r is not None and r['B'] > 0 and 'MWR' in r:
            return dict(crossing=True, MWR=r['MWR'], v=r['v'], mustar=r['mustar'], tstar=r['tstar'], A=r['A'],
                        B=r['B'], Bparts=r['Bparts'], c=r['cs'], g=r['g'], fam=r['fam'], sd=sd, t_eval=r['tstar'])
        tm = math.log(mmatch)
        r2 = self.method2(sd, su, tm)
        out = dict(crossing=False, crossing_noB=(r is not None), MWR=r2.get('MWR'), v=r2.get('v'), mustar=None,
                   lam_m=r2['lam'], A=r2['A'], B=r2['B'], c=r2['c'], g=r2['g'], fam=r2['fam'], sd=sd, t_eval=tm)
        return out

    # ---------------- spherical Hessian at D5 and the sector analysis (GL-S) ----------------
    def sph_mins(self, c):
        n = self.nD5; C = self.C
        Vpp = np.tensordot(c, self.H_D5, axes=1); g = c @ self.gD5
        Pp = np.eye(C.n) - np.outer(n, n)
        Hs = Pp @ (Vpp - (g @ n) * np.eye(C.n)) @ Pp

        def mn(M):
            ev = np.linalg.eigvalsh(M)
            ev = ev[np.abs(ev) > 1e-12 * max(1.0, np.abs(ev).max())]
            return float(ev.min()) if len(ev) else 0.0
        return mn(Hs), mn(Hs[np.ix_(self.COMP, self.COMP)])

    def analysis(self, c):
        """GL-S's sector analysis (GLS.analyze) plus the spherical-Hessian minima (all; outside the doublets)."""
        A = self.S.analyze(c) if self.with_sigma else {}
        smin, smin_nd = self.sph_mins(c)
        A.update(sph_min=smin, sph_min_nondoublet=smin_nd)
        return A

    # ---------------- SM embedding (works for any content: generators from C.t) ----------------
    def _sm_embed(self):
        C = self.C
        su3 = [np.pad(T, ((0, 1), (0, 1))) for T in su_n_generators(3)]
        # expand each padded su(3) generator in W1's su(4) generators (tr T_A T_B = delta/2): T = sum 2 tr(T T_A) T_A
        coef = np.array([[2 * np.trace(T @ _SU4[A]).real for A in range(15)] for T in su3])
        assert np.allclose(np.einsum('kA,Aij->kij', coef, _SU4), np.array(su3), atol=1e-13)
        self.t3 = np.einsum('kA,Aij->kij', coef, C.t[:15])
        self.tL = C.t[15:18]
        self.tY = C.t[20] + math.sqrt(6) / 3 * C.t[14]
        self.C3 = -np.einsum('aij,ajk->ik', self.t3, self.t3)
        self.CL = -np.einsum('aij,ajk->ik', self.tL, self.tL)
        self.CY = -self.tY @ self.tY
        nD5 = self.nD5
        self.embed_check = dict(su3=float(np.abs(self.t3 @ nD5).max()), su2L=float(np.abs(self.tL @ nD5).max()),
                                Y=float(np.abs(self.tY @ nD5).max()))

    def b_of(self, V):
        """(b1 GUT, b2, b3) of the real subspace spanned by the orthonormal columns of V (complex scalars counted as
        two real; b = (1/6) tr_E C2 / dim G)."""
        S3 = np.trace(V.T @ self.C3 @ V) / 8; S2 = np.trace(V.T @ self.CL @ V) / 3; SY = np.trace(V.T @ self.CY @ V)
        return np.array([3 / 5 * SY, S2, S3]) / 6.0

    # ---------------- the colour-singlet doublets ----------------
    def doublet_sector(self, c, which):
        """lowest eigenpair of the neutral-component 2x2 (phi, sigma) block of a colour-singlet doublet sector
        (which = 'up': column a = 0, neutral component k = 0; 'dn': a = 1, k = 3). Returns (lambda, real unit vector
        n_h along the neutral component, the complex coefficients (c_phi, c_sigma), the 4-dim real eigenspace)."""
        C = self.C; S = self.S
        Vpp = np.tensordot(c, self.H_D5, axes=1)
        oP = C.off['P']; nP = C.nc['P']
        k_neu = 0 if which == 'up' else 3
        kk = (0, 2) if which == 'up' else (1, 3)
        if self.with_sigma:
            oS = C.off['S']; nS = C.nc['S']
            xs = lambda k: [oP + k, oS + 56 + k]                 # real-part indices: Phi(k), Sigma(14, k)
            ys = lambda k: [oP + nP + k, oS + nS + 56 + k]       # imaginary-part indices
        else:
            xs = lambda k: [oP + k]
            ys = lambda k: [oP + nP + k]
        xi, yi = xs(k_neu), ys(k_neu)
        Vxx = Vpp[np.ix_(xi, xi)]; Vyy = Vpp[np.ix_(yi, yi)]; Vxy = Vpp[np.ix_(xi, yi)]; Vyx = Vpp[np.ix_(yi, xi)]
        Mh = 0.5 * (Vxx + Vyy + 1j * (Vyx - Vxy))
        w, U = np.linalg.eigh(Mh)
        u = U[:, 0]
        u = u * np.exp(-1j * np.angle(u[np.argmax(np.abs(u))]))   # fix the overall phase
        nh = np.zeros(C.n); nh[xi] = math.sqrt(2) * u.real; nh[yi] = math.sqrt(2) * u.imag
        nh /= np.linalg.norm(nh)
        # 4-dim real eigenspace of the doublet (both SU(2)_L components, both real directions)
        vecs = []
        for k in kk:
            xk, yk = xs(k), ys(k)
            Vxx = Vpp[np.ix_(xk, xk)]; Vyy = Vpp[np.ix_(yk, yk)]; Vxy = Vpp[np.ix_(xk, yk)]; Vyx = Vpp[np.ix_(yk, xk)]
            Mk = 0.5 * (Vxx + Vyy + 1j * (Vyx - Vxy))
            wk, Uk = np.linalg.eigh(Mk)
            z = Uk[:, 0]
            r1 = np.zeros(C.n); r1[xk] = z.real; r1[yk] = z.imag
            r2 = np.zeros(C.n); r2[xk] = -z.imag; r2[yk] = z.real
            vecs += [r1 / np.linalg.norm(r1), r2 / np.linalg.norm(r2)]
        E = np.array(vecs).T
        return float(w[0]), nh, u, E

    def light_doublet(self, c):
        """the computed lowest colour-singlet doublet at the coefficient vector c (up or down column)."""
        lu = self.doublet_sector(c, 'up'); ld = self.doublet_sector(c, 'dn')
        return ('up', lu) if lu[0] <= ld[0] else ('dn', ld)

    def fit_h_vector(self, fit):
        """the fit's light Higgs direction (real unit vector along the neutral components):
        h = cos b h_u + sin b h_d, h_u = cos th_u phi_u + sin th_u sigma_u, h_d = cos th_d phi_d + sin th_d sigma_d."""
        C = self.C; oP = C.off['P']; oS = C.off['S']
        b = math.atan(fit['tanb'])
        v = np.zeros(C.n)
        v[oP + 0] += math.cos(b) * math.cos(fit['th_u']); v[oS + 56 + 0] += math.cos(b) * math.sin(fit['th_u'])
        v[oP + 3] += math.sin(b) * math.cos(fit['th_d']); v[oS + 56 + 3] += math.sin(b) * math.sin(fit['th_d'])
        return v / np.linalg.norm(v)

    # ---------------- heavy spectrum at the GW vacuum (thresholds) ----------------
    def spectrum(self, c, g, v, light_E=None, cluster_rtol=1e-7):
        """Heavy SM-charged scalar eigenspaces at v n_D5 from the tree Hessian v^2 V_4''(n; c) (couplings g), with the
        9 Goldstones, the radial direction and the light doublet's 4 real directions (light_E) removed; every other
        state (all other colour-singlet doublets included) is heavy at its own mass. Returns heavy list
        [(b, ln(M/M_WR), info)], r_LQ, r_Z', M_WR and diagnostics (GL-C's glc_thresholds.spectrum, extended)."""
        C = self.C; n = C.n; nD5 = self.nD5
        Vpp = np.tensordot(c, self.H_D5, axes=1)
        M2 = v * v * Vpp
        Gs = np.array([t @ nD5 for t in C.t]).T
        U, s, _ = np.linalg.svd(Gs, full_matrices=False)
        Gb = U[:, s > 1e-9 * s.max()]
        remove = [Gb, nD5[:, None]] + ([light_E] if light_E is not None else [])
        Rm = np.concatenate(remove, axis=1)
        Q, _ = np.linalg.qr(Rm)
        Pc = np.eye(n) - Q @ Q.T
        Uc, sc, _ = np.linalg.svd(Pc)
        Bc = Uc[:, sc > 0.5]
        Mr = Bc.T @ M2 @ Bc
        ev, evec = np.linalg.eigh(0.5 * (Mr + Mr.T))
        gv = {0: g['4'], 1: g['L'], 2: g['R']}
        MV2 = C.mass2(v * nD5, gv)
        MV = np.linalg.eigvalsh(MV2)
        MWR2 = MV2[18, 18]; MWR = math.sqrt(MWR2)
        out = []; i = 0
        while i < len(ev):
            j = i + 1
            while j < len(ev) and abs(ev[j] - ev[i]) <= cluster_rtol * max(abs(ev[i]), 1e-30) + 1e-14 * MWR2:
                j += 1
            Vsub = Bc @ evec[:, i:j]
            out.append(dict(m2=float(ev[i:j].mean()), dim=j - i, b=self.b_of(Vsub)))
            i = j
        heavy = []
        for e in out:
            lm = 0.5 * math.log(e['m2'] / MWR2) if e['m2'] > 0 else None
            heavy.append((e['b'], lm, e))
        nz = MV[MV > 1e-10 * MV.max()]
        vals, cnt = np.unique(np.round(nz / MWR2, 8), return_counts=True)
        rLQ = math.sqrt(vals[cnt == 6][0]); rZp = math.sqrt(vals[cnt == 1][0])
        return dict(heavy=heavy, rLQ=rLQ, rZp=rZp, MWR=MWR, nGold=Gb.shape[1], ndim_heavy=Bc.shape[1],
                    min_m2=min(e['m2'] for e in out), clusters=out)

    # ---------------- light doublet: tree matching and stability (GL-O's machinery with Sigma) ----------------
    def doublet_setup(self, nh):
        """basis-level values for the light direction nh: I(nh), D3 matrix (83 x n), Goldstone basis, heavy subspace
        (complement of Goldstones + the whole Phi and Sigma block), radial direction inside it."""
        B = self.S.M.B; C = self.C; n = self.nD5
        Ih = B.val(nh)
        D3m = B.grad(n + nh) + B.grad(n - nh) - 2 * B.grad(n)
        U = (C.t @ n)
        u, s, vt = np.linalg.svd(U, full_matrices=False)
        r = int((s > 1e-10 * s.max()).sum()); G = vt[:r].T
        E = np.zeros((C.n, len(self.PSblock))); E[self.PSblock, np.arange(len(self.PSblock))] = 1.0
        X = np.concatenate([G, E], axis=1)
        q, _ = np.linalg.qr(X)
        P_comp = np.eye(C.n) - q @ q.T
        w_, V_ = np.linalg.eigh(P_comp)
        QH = V_[:, w_ > 0.5]
        return dict(nh=nh, Ih=Ih, D3m=D3m, G=G, QH=QH, nH=QH.T @ n, nG=r)

    def heavy_M2(self, ds, cs, B, scalon_factor=1.0):
        Vpp = np.tensordot(cs, self.H_D5, axes=1)
        M = ds['QH'].T @ Vpp @ ds['QH'] + scalon_factor * 8.0 * B * np.outer(ds['nH'], ds['nH'])
        return 0.5 * (M + M.T)

    def match(self, ds, c_m, M2H):
        """GL-O's tree-level light quartic (rho^4 units; SM lambda = 4 x). K = portal (V_4 contains K a^2 b^2)."""
        Lam_h = float(c_m @ ds['Ih'])
        D3 = c_m @ ds['D3m']
        dH = ds['QH'].T @ D3
        x = np.linalg.solve(M2H, dH)
        T_all = 0.125 * float(dH @ x)
        nH = ds['nH']
        dsr = float(dH @ nH)
        Pt = np.eye(len(dH)) - np.outer(nH, nH)
        Mt = Pt @ M2H @ Pt + np.outer(nH, nH)
        dt = Pt @ dH
        T_t = 0.125 * float(dt @ np.linalg.solve(Mt, dt))
        m_s = float(nH @ M2H @ nH)
        T_s = 0.125 * dsr * dsr / m_s
        return dict(Lam_h=Lam_h, K=dsr / 4.0, T_all=T_all, T_s=T_s, T_t=T_t, Lam_eff=Lam_h - T_all,
                    lam_match=4 * (Lam_h - T_all), lam_tree=4 * Lam_h, lam_T4=4 * (Lam_h - T_t),
                    D3_G=float(np.linalg.norm(ds['G'].T @ D3)), D3_PS=float(np.linalg.norm(D3[self.PSblock])),
                    D3_norm=float(np.linalg.norm(D3)), M2H_min=float(np.linalg.eigvalsh(M2H).min()))

    @staticmethod
    def two_field(B, K, Lh):
        """GL-O's P2 at one scale (units v = 1): V(a, b) = B a^4 (ln a^2 - 1/2) + K a^2 b^2 + Lh b^4 - K b^2 (the
        declared mass tunes b massless at a = 1). Global minimum by a grid and a polish. Returns the minimum, the
        D5-point value, the local quartic Lh - K^2/(4B), and the b-axis depth -K^2/(4 Lh) (if Lh > 0)."""
        def V(a, b):
            a = np.abs(np.asarray(a, float)); b = np.asarray(b, float)
            a4ln = np.where(a > 0, a ** 4 * np.log(np.where(a > 0, a * a, 1.0)), 0.0)    # a^4 ln a^2 -> 0 at a = 0
            return B * (a4ln - 0.5 * a ** 4) + K * a * a * b * b + Lh * b ** 4 - K * b * b
        A_, B_ = np.meshgrid(np.linspace(0.0, 1.6, 641), np.linspace(0.0, 3.0, 1201), indexing='ij')
        VV = V(A_, B_)
        i = np.unravel_index(np.argmin(VV), VV.shape)
        x0 = np.array([A_[i], B_[i]])
        r = minimize(lambda x: float(V(abs(x[0]), x[1])), x0, method='Nelder-Mead',
                     options=dict(xatol=1e-12, fatol=1e-16, maxiter=20000))
        a_m, b_m, v_m = abs(r.x[0]), abs(r.x[1]), float(r.fun)
        vD5 = float(V(1.0, 0.0))
        lam_loc = Lh - K * K / (4 * B)
        baxis = (-K * K / (4 * Lh)) if Lh > 0 else -np.inf
        glob = bool(v_m >= vD5 - 1e-12 * abs(vD5) and abs(a_m - 1.0) < 1e-3 and b_m < 1e-3)
        return dict(a_min=a_m, b_min=b_m, V_min=v_m, V_D5=vD5, lam_local=lam_loc, V_baxis=baxis,
                    D5_global=glob, ratio_depth=v_m / vD5 if vD5 != 0 else None)


# ----------------------------------------------------------------------------------------------- multistart (GL-S)
def flat_first(glw, c, nrand=16, seed=77, gtol=1e-10, ftol=1e-14):
    """GL-S's global check (gls_flat.py): W1's 11 special starts, 9 Sigma starts, 16 random; L-BFGS on the unit
    sphere of all fields. Criterion (GL-S s.3): (a) min V_4 >= -1e-9, or (b) the minimiser is D5 up to parity and
    colour-singlet doublets (larger Delta Takagi rank one; the smaller Delta and the coloured Sigma below 1e-5)."""
    S = glw.S; C = glw.C
    fv = GR.FastVS(S, c)
    rng = np.random.default_rng(seed)
    starts = list(S.sp.values()) + (list(GR.sigma_starts(S).values()) if glw.with_sigma else []) + \
        [rng.normal(size=C.n) for _ in range(nrand)]
    pol = GR.sphere_min_lbfgs(fv, np.array(starts), gtol=gtol, ftol=ftol)
    del fv
    vbest, xbest = pol[0]
    info = GR.orbit_info_S(S, xbest) if glw.with_sigma else None
    if info is None:
        return dict(minV=float(vbest), flat_first=bool(vbest >= -1e-9))
    big = max(info['normR'], info['normL']); small = min(info['normR'], info['normL'])
    rank = info['rankR'] if info['normR'] >= info['normL'] else info['rankL']
    ncol = float(np.linalg.norm(xbest[glw.SCOL]))
    b = bool(big > 0 and rank == 1 and small < 1e-5 * big and ncol < 1e-5 * big)
    return dict(minV=float(vbest), second=float(pol[1][0]), nstarts=len(starts), isD5_strict=bool(GR.is_D5_S(info)),
                info={k: (float(x) if isinstance(x, (float, np.floating)) else x) for k, x in info.items()},
                coloured_sigma_norm=ncol, D5_up_to_doublets=b, flat_first=bool(vbest >= -1e-9 or b))


# ----------------------------------------------------------------------------------------------- full-field tree check
def tree_doublet_check(glw, c, E_light, K, nrand=12, seed=5):
    """minimise F(phi) = V_4(phi; c) - K |P phi|^2 over all real fields (units v = 1), P the projector on the light
    doublet's 4 real directions E_light (the declared mass that tunes it massless at the D5 point). Multistart
    L-BFGS. Compare with the GW depth of D5, -B/2 (the caller does). Returns the lowest F, its point's content."""
    S = glw.S; C = glw.C
    fv = GR.FastVS(S, c)
    P = E_light @ E_light.T
    rng = np.random.default_rng(seed)
    nh = E_light[:, 0]
    starts = [nh, (glw.nD5 + nh) / math.sqrt(2), (glw.nD5 + 0.3 * nh)]
    starts += list(S.sp.values()) + (list(GR.sigma_starts(S).values()) if glw.with_sigma else [])
    starts += [rng.normal(size=C.n) for _ in range(nrand)]
    starts += [E_light @ rng.normal(size=4) + 0.3 * rng.normal(size=C.n) / math.sqrt(C.n) for _ in range(4)]

    def obj(x):
        v, gr = fv.val_grad(x[None, :])
        Px = P @ x
        return float(v[0] - K * (x @ Px)), gr[0] - 2 * K * Px
    best = None; vals = []
    for s0 in starts:
        x0 = s0 / np.linalg.norm(s0)
        # scale the start to the ray minimum if it has doublet content
        q = float(x0 @ P @ x0); v4 = float(fv.val_grad(x0[None, :])[0][0])
        r0 = math.sqrt(K * q / (2 * v4)) if (q > 1e-6 and v4 > 1e-12) else 1.0
        res = minimize(obj, r0 * x0, jac=True, method='L-BFGS-B', options=dict(maxiter=20000, gtol=1e-11, ftol=1e-15))
        vals.append(float(res.fun))
        if best is None or res.fun < best[0]:
            best = (float(res.fun), res.x)
    x = best[1]; r = float(np.linalg.norm(x))
    q = float(x @ P @ x) / max(r * r, 1e-300)
    oP = C.off['P']
    info = dict(F_min=best[0], r=r, doublet_fraction=q, nD5_overlap=float(abs(x @ glw.nD5)) / max(r, 1e-300),
                PS_fraction=float(np.sum(x[glw.PSblock] ** 2)) / max(r * r, 1e-300), nstarts=len(starts),
                F_sorted=sorted(vals)[:5])
    del fv
    return info


# ----------------------------------------------------------------------------------------------- two-loop gauge (W-G)
class Gauge2L:
    """two-loop gauge coefficients for GL-S's content (GL-C's twoloop.gauge_two_loop_coeffs, general formula),
    with the Yukawa terms per unit coupling squared of each structure (f, y, s)."""

    def __init__(self, glw):
        S = glw.S; C = glw.C
        tF = np.array([G for _, G in S.M.fg])
        self.gd = TL.GaugeData(C.t, C.factor, tF, {0: 4.0, 1: 2.0, 2: 2.0}, nfam=3)
        b, Bm, _ = TL.gauge_two_loop_coeffs(self.gd, [np.zeros_like(S.M.Ya['f'])])
        self.b = np.array([b[f] for f in self.gd.factors]); self.Bm = Bm
        self.Y4u = {}
        for s in S.names:
            _, _, y4 = TL.gauge_two_loop_coeffs(self.gd, [S.M.Ya[s]])
            self.Y4u[s] = np.array([y4[f] for f in self.gd.factors])


def run_up_2L(glw, g2l, fm, pat, fit, Ltop, g0=None, mR=MR):
    """GL-S's up-run with the two-loop gauge terms added (Yukawas one loop)."""
    from scipy.integrate import solve_ivp
    S = glw.S; names = S.names; fam0 = fam_for(fm, pat, fit); nf = 3; g0 = g0 or G0

    def pack(g, fam): return np.array([g['4'], g['L'], g['R']] + [fam[i][s] for i in range(nf) for s in names])

    def unpack(v):
        return {'4': v[0], 'L': v[1], 'R': v[2]}, [{s: v[3 + len(names) * i + j] for j, s in enumerate(names)}
                                                     for i in range(nf)]
    bv = np.array([S.b['4'], S.b['L'], S.b['R']])

    def rhs(t, v):
        g, fam = unpack(v)
        gv = v[:3]
        dg1, dfam, res = S.beta_gy(g, fam)
        y4 = sum(g2l.Y4u[s] * sum(cp[s] ** 2 for cp in fam) for s in names)
        dg = -bv * gv ** 3 / K16 + gv ** 3 * (g2l.Bm @ (gv * gv) - y4) / K16 ** 2
        return pack(dict(zip(['4', 'L', 'R'], dg)), dfam)
    sol = solve_ivp(rhs, (math.log(mR), math.log(Ltop)), pack(g0, fam0), method='RK45', rtol=1e-9, atol=1e-12,
                    dense_output=True)
    return sol


# ----------------------------------------------------------------------------------------------- inflation (W-F)
def inflation(Lb, B, v, xi=1.0 / 6.0):
    """GL-I's criterion with V^(1/4) = Lambda_b: H = Lambda_b^2/(sqrt3 Mbar); the GW well survives as the global minimum
    iff 6 xi H^2 < e^(-1/2) B v^2, and exists iff 6 xi H^2 < (2/e) B v^2; r = 0.01 (Lambda_b/1.0225e16 GeV)^4
    (A_s = 2.1e-9, Mbar = 2.435e18)."""
    H = Lb * Lb / (math.sqrt(3.0) * MPL)
    lhs = 6 * xi * H * H
    r = Lb ** 4 / (1.5 * PI * PI * 2.1e-9 * MPL ** 4)
    return dict(H=H, H_over_v=H / v, global_ok=bool(lhs < math.exp(-0.5) * B * v * v),
                exist_ok=bool(lhs < 2 / math.e * B * v * v), ratio_global=lhs / (math.exp(-0.5) * B * v * v),
                xi_max=math.exp(-0.5) * B * v * v / (6 * H * H), r=r, Hmax_conf=0.779 * math.sqrt(B) * v)


# ----------------------------------------------------------------------------------------------- O(n) series (W-G)
_Z = (1.2020569031595943, 1.0823232337111382, 1.0369277551433699, 1.0173430619844491, 1.0083492773819228)


def on_coeffs(n):
    """Kleinert et al. hep-th/9503230 eq. (analbeta): du/dln mu^2 = c1 u^2 + ... + c5 u^6, u = g/16pi^2,
    V = (g/4!)(phi.phi)^2 (copied from GL-C's c2_boundary.py)."""
    z3, z4, z5, z6, z7 = _Z
    c1 = (n + 8) / 6
    c2 = -(3 * n + 14) / 6
    c3 = (33 * n ** 2 + 922 * n + 2960 + 96 * z3 * (5 * n + 22)) / 432
    c4 = -(-5 * n ** 3 + 6320 * n ** 2 + 80456 * n + 196648 + 96 * z3 * (63 * n ** 2 + 764 * n + 2332)
           - 288 * z4 * (5 * n + 22) * (n + 8) + 1920 * z5 * (2 * n ** 2 + 55 * n + 186)) / 7776
    c5 = (13 * n ** 4 + 12578 * n ** 3 + 808496 * n ** 2 + 6646336 * n + 13177344
          + 16 * z3 * (-9 * n ** 4 + 1248 * n ** 3 + 67640 * n ** 2 + 552280 * n + 1314336)
          + 768 * z3 ** 2 * (-6 * n ** 3 - 59 * n ** 2 + 446 * n + 3264)
          - 288 * z4 * (63 * n ** 3 + 1388 * n ** 2 + 9532 * n + 21120)
          + 256 * z5 * (305 * n ** 3 + 7466 * n ** 2 + 66986 * n + 165084)
          - 9600 * z6 * (n + 8) * (2 * n ** 2 + 55 * n + 186)
          + 112896 * z7 * (14 * n ** 2 + 189 * n + 526)) / 124416
    return [c1, c2, c3, c4, c5]


def on_b(n):
    """d lambda_N/dt = sum_k b_k lambda_N^(k+1) in W1's normalisation (g = 6 lambda_N, t = ln mu)."""
    return [ck * 6 ** (k + 2) / (3 * K16 ** (k + 1)) for k, ck in enumerate(on_coeffs(n))]


def jclean(o):
    if isinstance(o, dict):
        return {str(k): jclean(v) for k, v in o.items() if k not in ('sd', 'c', 'cs', 'fam_obj')}
    if isinstance(o, (list, tuple)):
        return [jclean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, complex):
        return [o.real, o.imag]
    return o


# ----------------------------------------------------------------------------------------------- W-A: points, windows
def scan_point(glw, su, Lb, lN, want_sph=False, want_analysis=False):
    """one grid point: W1's convention (method 1, D5 zero above m_R, B > 0) or the extended convention (method 2 at
    m_R). Returns (JSON-able dict, the raw point)."""
    r = glw.point(su, Lb, lN)
    out = dict(crossing=r['crossing'], MWR=r['MWR'], B=r['B'], v=r['v'])
    if r['crossing']:
        out.update(mustar=r['mustar'], A=r['A'], Bparts=r['Bparts'], Lb_over_MWR=Lb / r['MWR'])
        if want_sph or want_analysis:
            smin, smin_nd = glw.sph_mins(r['c'])
            out.update(sph_min=smin, sph_min_nondoublet=smin_nd)
        if want_analysis:
            a = glw.analysis(r['c'])
            out['analysis'] = {k: a[k] for k in ('lam_up', 'lam_dn', 'Delta_ii', 'lam_col', 'lam_col_sector', 'lam_light',
                                                 'Delta_iv', 'Delta_iv_up', 'sigma_frac_up', 'sigma_frac_dn',
                                                 'coloured_min', 'hol_max', 'off_sector_max', 'PS_Delta_coupling')
                               if k in a}
    else:
        out.update(crossing_noB=r.get('crossing_noB'), lam_mR=r.get('lam_m'))
    return out, r


def windows_at_limit(glw, su, info, LBS, recs, lN=1e4):
    """GL-C's C1 windows (c1_scan.py) for one (case, fit) at lambda_N = lN, from the grid records recs (list of dicts
    with key 'Lb' and str(lN)) and root-finding in ln Lambda_b (brentq, xtol 1e-4; crossing edge by bisection to 1e-5)."""
    adm = [Lb for Lb in LBS if glw.admissible(info, Lb)]
    if not adm:
        return dict(L_hi=None, L_cross=None, L_06=None, L_lo_M1=None, L_lo_ext=None, L_c=None)
    lo, hi = math.log(adm[0]), math.log(adm[-1])

    def M_at(lnL):
        p, _ = scan_point(glw, su, math.exp(lnL), lN)
        return p

    def lnM(lnL):
        m = M_at(lnL)['MWR']
        if m is None:
            raise ValueError('no M_WR (B <= 0)')
        return math.log(m)
    w = {}
    try:
        w['L_hi'] = math.exp(brentq(lambda x: lnM(x) - math.log(BAND[1]), lo, hi, xtol=1e-4))
    except ValueError:
        w['L_hi'] = None
    pts = [(p['Lb'], p[str(lN)]) for p in recs if p.get(str(lN)) is not None]
    cross = [Lb for Lb, r in pts if r['crossing']]
    if cross:
        Lmin = min(cross); idx = [Lb for Lb, _ in pts].index(Lmin)
        a_ = math.log(Lmin)
        if idx > 0:
            b_ = math.log(pts[idx - 1][0])
            for _ in range(60):
                mid = 0.5 * (a_ + b_)
                if M_at(mid)['crossing']:
                    a_ = mid
                else:
                    b_ = mid
                if abs(a_ - b_) < 1e-5:
                    break
        w['L_cross'] = math.exp(a_)
    else:
        w['L_cross'] = None
    try:
        w['L_06'] = math.exp(brentq(lambda x: lnM(x) - math.log(BAND[0]), lo, hi, xtol=1e-4))
    except ValueError:
        w['L_06'] = None
    if w['L_cross'] is not None:
        r_edge = M_at(math.log(w['L_cross'] * (1 + 1e-6)))
        w['MWR_at_L_cross'] = r_edge['MWR']; w['mustar_at_L_cross'] = r_edge.get('mustar')
        if r_edge['crossing'] and r_edge['MWR'] < BAND[0] and w['L_06'] is not None:
            w['L_lo_M1'] = w['L_06']
        else:
            w['L_lo_M1'] = w['L_cross']
    else:
        w['L_lo_M1'] = None
    w['L_lo_ext'] = w['L_06'] if (w['L_06'] is not None and (w['L_cross'] is None or w['L_06'] <= w['L_cross'])) \
        else w['L_lo_M1']
    if w['L_hi'] and w['L_lo_M1'] and w['L_hi'] > w['L_lo_M1']:
        w['L_c'] = math.sqrt(w['L_hi'] * w['L_lo_M1'])
    else:
        w['L_c'] = None
    return w


# ----------------------------------------------------------------------------------------------- W-D: thresholds
class Thresholds:
    """GL-C's C3 (c3_thresholds.py) for the content with Sigma: own spectrum, Hall matching, own band, rematch."""

    def __init__(self, glw):
        self.glw = glw
        self.sm = GT.sm_solution()

    def own(self, gwp, su, light_E, at_v=False, ln_kappa=0.0, smsol=None):
        glw = self.glw; S = glw.S
        smsol = smsol or self.sm
        if at_v:
            sd = gwp['sd']
            tv = min(max(math.log(gwp['v']), sd.t[-1]), sd.t[0])
            c = sd.sol(tv); g, fam = S.unpack(su.sol(tv))
        else:
            c, g = gwp['c'], gwp['g']
        sp = glw.spectrum(c, g, gwp['v'], light_E=light_E)
        D = GT.thresholds_D(sp['heavy'], sp['rLQ'], ln_kappa=ln_kappa)
        r = GT.mR_own(smsol, D, ln_kappa=ln_kappa)
        r['spec'] = sp; r['D'] = D
        return r

    def light_E_at(self, gwp):
        which, (lam, nh, u, E) = self.glw.light_doublet(gwp['c'])
        return which, lam, E

    def evaluate(self, fm, pat, flab, Lb, su, lN=1e4, full=True, fit_override=None, light_E=None, need_u=True):
        """GL-C's evaluate(case, Lb) with the fit label flab ('F:0.5' or "F':0.5"). su: the up-run from W1's m_R.
        light_E: override of the light doublet's real 4-dim eigenspace (controls); default the computed lowest."""
        glw = self.glw
        gwp = glw.point(su, Lb, lN)
        if light_E is None:
            which, lam_l, E = self.light_E_at(gwp)
        else:
            which, lam_l, E = 'given', None, light_E
        o = self.own(gwp, su, E)
        sp = o['spec']
        rec = dict(case=[fm, pat], fit=flab, Lb=Lb, crossing=gwp['crossing'], MWR=gwp['MWR'], v=gwp['v'], B=gwp['B'],
                   light=which, lam_light=lam_l, mR_own=o['MWR'], mR_own_ratio=o['MWR'] / MR, rho=gwp['MWR'] / o['MWR'],
                   g4_match=o['g4'], gL_match=o['gL'], yt_match=o['yt'], D=[float(x) for x in o['D']], rLQ=sp['rLQ'],
                   rZp=sp['rZp'], min_m2_over_MWR2=sp['min_m2'] / sp['MWR'] ** 2,
                   scalon_over_MWR=(math.sqrt(8 * gwp['B']) * gwp['v'] / gwp['MWR']) if gwp['B'] > 0 else None)
        rec['clusters'] = [dict(m_over_MWR=(math.sqrt(e['m2']) / sp['MWR'] if e['m2'] > 0 else -math.sqrt(-e['m2']) / sp['MWR']),
                                dim=e['dim'], b=[float(x) for x in e['b']],
                                parity_comb=float(e['b'][0] - 0.6 * e['b'][1] - 0.4 * e['b'][2])) for e in sp['clusters']]
        if not full:
            return rec, gwp
        if need_u:
            o_v = self.own(gwp, su, E, at_v=True)
            o_k = [self.own(gwp, su, E, ln_kappa=math.log(k)) for k in (0.5, 2.0)]
            u_spec = abs(math.log(o_v['MWR'] / o['MWR']))
            u_match = max(abs(math.log(x['MWR'] / o['MWR'])) for x in o_k)
            rec.update(u_spec=u_spec, u_match=u_match, u=u_spec + u_match)
        # rematch at mu_m = m_R(own): PS couplings from the threshold-corrected matching, y_t(mu_m) from the SM, y_b and
        # y_tau held at their m_R values (declared), the fit re-solved at mu_m, f as declared
        mu_m = o['mu']
        fit_m = fit_override or fit_by_label(flab, yt=o['yt'])
        su_m, info_m = glw.up(fm, pat, fit_m, max(Lb * 1.5, 5e16), g0={'4': o['g4'], 'L': o['gL'], 'R': o['gL']}, mR=mu_m)
        rec['admissible_re'] = glw.admissible(info_m, Lb)
        gw2 = glw.point(su_m, Lb, lN, mmatch=mu_m)
        rec.update(MWR_re=gw2['MWR'], crossing_re=gw2['crossing'], rho_re=(gw2['MWR'] / o['MWR']) if gw2['MWR'] else None,
                   B_re=gw2['B'], mustar_re=gw2.get('mustar'), mu_m=mu_m, fit_re=dict(y=fit_m['y'], s=fit_m['s']))
        if gw2['MWR']:
            if light_E is None:
                w2, l2, E2 = self.light_E_at(gw2)
            else:
                E2 = light_E
            o2 = self.own(gw2, su_m, E2)
            rec.update(mR_own_2=o2['MWR'], iter_change=o2['MWR'] / o['MWR'] - 1)
        rec['_gw2'] = gw2
        return rec, gwp


# ----------------------------------------------------------------------------------------------- W-E: light doublet
def doublet_eval(glw, gwp, su, light='lowest', fit=None, mlist=(), want_tree=False):
    """the light colour-singlet doublet tuned massless at the GW point by a declared mass.
    light = 'lowest' (the computed lowest colour-singlet doublet at mu*), 'fit' (the fit's h), 'up' (the up column's
    lowest, GL-O's choice on B2). Primary: the two-field GW potential at mu* (GL-O's P2) and the local quartic.
    Readings: GL-O's tree matching at the scales in mlist [(name, mu)] and, if want_tree, the full-field tree check."""
    c_star = gwp['c']; B = gwp['B']
    if light == 'lowest':
        which, (lam, nh, u, E) = glw.light_doublet(c_star)
    elif light == 'up':
        which = 'up'; lam, nh, u, E = glw.doublet_sector(c_star, 'up')
    else:
        which = 'fit'
        nh = glw.fit_h_vector(fit)
        Vpp = np.tensordot(c_star, glw.H_D5, axes=1)
        lam = float(nh @ Vpp @ nh)
        E = glw.doublet_sector(c_star, 'up')[3]
        u = None
    ds = glw.doublet_setup(nh)
    M2H = glw.heavy_M2(ds, c_star, B)
    ms = glw.match(ds, c_star, M2H)
    K, Lh = ms['K'], ms['Lam_h']
    tf = glw.two_field(B, K, Lh)
    tf_t = glw.two_field(B, K, Lh - ms['T_t'])
    out = dict(light=which, lam_light_hessian=lam, K=K, K_check=lam / 2, Lam_h=Lh, T_s=ms['T_s'], T_t=ms['T_t'],
               lam_local=Lh - K * K / (4 * B), lam_local_t=Lh - ms['T_t'] - K * K / (4 * B), B=B,
               two_field=tf, two_field_with_Tt=tf_t, D3_G=ms['D3_G'], D3_PS=ms['D3_PS'], D3_norm=ms['D3_norm'],
               M2H_min=ms['M2H_min'],
               phi_sigma=(None if u is None else [[float(z.real), float(z.imag)] for z in u]))
    for nm, mu in mlist:
        cm = gwp['sd'].sol(math.log(mu))
        mm = glw.match(ds, cm, M2H)
        rec = {k: mm[k] for k in ('Lam_h', 'K', 'T_s', 'T_t', 'lam_match', 'lam_T4')}
        try:
            smr = GS.Mh_from_lambda_match(mu, mm['lam_match'])
            rec['SM'] = {k: smr[k] for k in ('status', 'Mh', 'lam_Mt', 'lam_mu_at_lo') if k in smr}
        except Exception as e:                                   # noqa: BLE001
            rec['SM'] = dict(status='error', err=str(e))
        out['match_' + nm] = rec
    if want_tree:
        tc = tree_doublet_check(glw, c_star, E, K)
        tc['GW_depth_D5'] = -B / 2
        tc['deeper_than_D5'] = bool(tc['F_min'] < -B / 2)
        out['tree_check'] = tc
    return out

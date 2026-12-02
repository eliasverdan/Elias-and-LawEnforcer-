"""Test GL-T library (machinery only; no decisive output of its own). Protocol: ../working/GLT_PROTOCOL.txt.

GL-T: the gauge-loop Pati-Salam vacuum with classical scale invariance (premise B3) dropped in favour of W1's
shape-neutral mass-term reading P1 (a common radial mass term m^2 N(phi) for all scalars), plus the declared
colour-singlet-doublet tuning of input (v). B1 at the strong limit (lambda_N = 1e4), content B2 + Sigma (GL-W's model).

Imports (read-only, sys.dont_write_bytecode = True; nothing is written in those folders):
  - GL-HS's library glhs/glhs_lib.py (the light-Higgs machinery: HS, Evaluator, conditions, the map, InterpLocal,
    roots_G, cands_P, refine_G, refine_P, light_from, tree_multifield_E, V1_heavy_E, iv_at, Mh_of_at, stability_at);
  - through it GL-W's glw/glw_lib.py, GL-S's gls/gls_rg.py and gls_model.py, and W1's modules;
  - GL-H's glh/glh_lib.py is NOT imported from glh/ (another session's folder): a verbatim copy, glt/glh_lib_copy.py
    (sha256 d6502562...5b72, equal to the original), is loaded under the module name 'glh_lib' before glhs_lib is
    imported, so glhs_lib's `import glh_lib` resolves to the copy; glh/ is then removed from sys.path.
New here (P1):
  - the P1 vacuum at the matching scale mu_m: v fixed by M_WR = kappa m_R (declared input (v)); the common mass term
    mu^2 from the one-loop vacuum condition on the D5 ray; the radial (dilaton) stiffness B_rad from the one-loop
    potential on the ray, with the P1 scalar masses (Hessian of V_4 minus 2 mu^2; Goldstones excluded);
  - the P1 matching: lambda(mu_m) = 4 [Lam_h - K^2/(4 B_rad)] + dl_mf + dl_1loop (+ the one-loop cubic correction);
  - the singlet-channel tree-unitarity measure a0 = (N + 2) <V_4>_sphere / (4 pi), N = 248;
  - P1 (iv): GL-HS's iv_at with the P1 scalar masses in the Coleman-Weinberg parts."""
import sys, math, json, pathlib, hashlib, time, importlib.util
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent              # .../gl_mechanisms_2026-11-06/glt
GLMF = HERE.parent                                          # .../gl_mechanisms_2026-11-06

# ---------------------------------------------------------------------------------------- imports (read-only)
_spec = importlib.util.spec_from_file_location('glh_lib', str(HERE / 'glh_lib_copy.py'))
_glh = importlib.util.module_from_spec(_spec)
sys.modules['glh_lib'] = _glh
_spec.loader.exec_module(_glh)
if str(GLMF / 'glhs') not in sys.path:
    sys.path.insert(0, str(GLMF / 'glhs'))
import glhs_lib as G                                        # noqa: E402  (GL-HS, read-only)
# glhs_lib put glh/ on sys.path; the module glh_lib is already the copy. Remove glh/ so nothing else resolves there.
sys.path[:] = [p for p in sys.path if pathlib.Path(p).resolve() != (GLMF / 'glh').resolve()]
assert pathlib.Path(G.L.__file__).resolve() == (HERE / 'glh_lib_copy.py').resolve(), 'glh_lib must be the glt copy'
L, W, gr, gm = G.L, G.W, G.gr, G.gm

PI = math.pi; K16 = 16 * PI * PI; K64 = 1 / (64 * PI * PI)
MR = gr.MR; BAND = gr.BAND; PATS = gr.PATS
YT, YB, YTAU, KQ, KL = gr.YT, gr.YB, gr.YTAU, gr.KQ, gr.KL
NREAL = 248
MARKER = b'----- marker: everything above this line is frozen -----'
PROTO = GLMF / 'working' / 'GLT_PROTOCOL.txt'
WITNESS = GLMF / 'working' / 'GLT_FREEZE_WITNESS.txt'


def proto_hash(path=PROTO):
    """GL-HS's convention (glhs_lib.proto_hash): sha256 of the bytes up to and including the marker text."""
    b = pathlib.Path(path).read_bytes()
    return hashlib.sha256(b[:b.index(MARKER) + len(MARKER)]).hexdigest()


def assert_frozen():
    """decisive scripts call this: the protocol prefix must hash to the value in the witness."""
    w = WITNESS.read_text(encoding='utf-8')
    frozen = w.split('sha256 ')[1].split()[0]
    h = proto_hash()
    assert h == frozen, 'GLT protocol prefix changed'
    return h


def sha256_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


# ---------------------------------------------------------------------------------------- small helpers
def goldstone_basis(hs):
    """orthonormal basis (248 x 9) of the PS Goldstone directions t_A n_D5 (as GL-H's heavy_basis)."""
    U, sv, _ = np.linalg.svd(hs.H.Tn.T, full_matrices=False)
    return U[:, sv > 1e-9 * sv.max()]


def gdict(g):
    return {0: g['4'], 1: g['L'], 2: g['R']}


def v_of_MWR(hs, g, MWR):
    """v (GeV) with M_WR(v n_D5; g) = MWR (M_WR^2 is quadratic in v; W1's index 18)."""
    m2 = hs.C.mass2(hs.S.nD5, gdict(g))[18, 18]
    return MWR / math.sqrt(m2)


# ---------------------------------------------------------------------------------------- the P1 vacuum on the D5 ray
class Ray:
    """The one-loop P1 potential on the D5 ray phi = rho n_D5 at the matching scale mu_m (GeV), MS-bar, Landau gauge:
        V(rho) = -mu2 rho^2 + lam rho^4
                 + K64 [ sum_s x_s^2 (ln|x_s|/mu_m^2 - 3/2) + 3 sum_V x_V^2 (ln(x_V/mu_m^2) - 5/6)
                         - 2 sum_F x_F^2 (ln(x_F/mu_m^2) - 3/2) ],
        x_s = rho^2 h_s - 2 mu2 (scalars: the P1 common mass term -mu2 |phi|^2 shifts every scalar mass^2 by -2 mu2),
        x_V = rho^2 m_V^2, x_F = rho^2 m_F^2.
    h_s: the eigenvalues of V_4''(n_D5; c) on the complement of the 9 Goldstone directions (all other scalars, untuned,
    as in GL-S's cw_AB, which defines the GW coefficients A and B); m_V^2, m_F^2 per unit field (cw_AB's sets).
    With mu2 = 0 this is cw_AB's rho^4 [lam + A + B ln(rho^2/mu_m^2)] less the 9 Goldstone terms (which vanish at mu*,
    where lam = 0, and are (4 lam)^2-sized otherwise).
    The vacuum condition V'(v) = 0 fixes mu2 at given v (P1: v is declared through M_WR = kappa m_R); the radial
    (dilaton) stiffness is B_rad = V''(v) / (8 v^2): B_rad = lam at tree level, B_rad = B in the GW limit."""

    def __init__(self, hs, c, g, fam, mu_m, QG=None):
        S = hs.S; C = hs.C
        self.mu_m = float(mu_m)
        self.lam = float(c @ S.vD5)
        Vpp = np.tensordot(c, S.H_D5, axes=1)
        QG = goldstone_basis(hs) if QG is None else QG
        P = np.eye(C.n) - QG @ QG.T
        w, V = np.linalg.eigh(P @ Vpp @ P)
        ov = np.sum((QG.T @ V) ** 2, axis=0)
        self.h_s = w[ov < 0.5]                                   # 239 non-Goldstone scalar curvatures
        self.h_G = np.linalg.eigvalsh(QG.T @ Vpp @ QG)           # 9 Goldstone curvatures (= 4 lam: a check)
        mv = np.linalg.eigvalsh(C.mass2(S.nD5, gdict(g)))
        self.m_V = mv[np.abs(mv) > 1e-14]
        mf = []
        for cp in fam:
            MF = sum(cp[k] * S.M.ys[k](S.nD5) for k in S.names)
            mf += list(np.linalg.svd(MF, compute_uv=False) ** 2)
        mf = np.array(mf); self.m_F = mf[np.abs(mf) > 1e-14]

    def _terms(self, rho, mu2):
        hs_ = self.h_s; mV = self.m_V; mF = self.m_F
        h = np.concatenate([hs_, mV, mF])
        x = np.concatenate([rho * rho * hs_ - 2 * mu2, rho * rho * mV, rho * rho * mF])
        w = np.concatenate([np.ones(len(hs_)), 3 * np.ones(len(mV)), -2 * np.ones(len(mF))])
        cst = np.concatenate([1.5 * np.ones(len(hs_)), 5 / 6 * np.ones(len(mV)), 1.5 * np.ones(len(mF))])
        return h, x, w, cst

    def V(self, rho, mu2):
        h, x, w, cst = self._terms(rho, mu2)
        L_ = np.log(np.abs(x) / self.mu_m ** 2)
        return -mu2 * rho * rho + self.lam * rho ** 4 + K64 * float(np.sum(w * x * x * (L_ - cst)))

    def dV(self, rho, mu2):
        h, x, w, cst = self._terms(rho, mu2)
        L_ = np.log(np.abs(x) / self.mu_m ** 2)
        return -2 * mu2 * rho + 4 * self.lam * rho ** 3 + K64 * float(np.sum(w * 2 * rho * h * x * (2 * L_ - 2 * cst + 1)))

    def d2V(self, rho, mu2):
        h, x, w, cst = self._terms(rho, mu2)
        L_ = np.log(np.abs(x) / self.mu_m ** 2)
        return -2 * mu2 + 12 * self.lam * rho * rho + K64 * float(np.sum(
            w * (2 * h * x * (2 * L_ - 2 * cst + 1) + 4 * rho * rho * h * h * (2 * L_ - 2 * cst + 3))))

    def min_abs_x(self, rho, mu2):
        """smallest |scalar mass^2| / rho^2 at rho (an IR log would sit there)."""
        if len(self.h_s) == 0:
            return float('inf')
        return float(np.min(np.abs(self.h_s - 2 * mu2 / (rho * rho))))

    def vacuum(self, v, mu2=None):
        """mu2 from V'(v) = 0 (one loop; P1), unless mu2 is given (the GW limit: mu2 = 0). Returns a dict."""
        if mu2 is None:
            if self.lam <= 0:
                return dict(ok=False, why='lam_D5 <= 0 at mu_m: no P1 vacuum (unbounded; W1 K2)', lam=self.lam)
            m0 = 2 * self.lam * v * v
            f = lambda m: self.dV(v, m)
            a, b = 0.5 * m0, 1.5 * m0
            k = 0
            while f(a) * f(b) > 0 and k < 8:
                a *= 0.5; b *= 1.5; k += 1
            if f(a) * f(b) > 0:
                return dict(ok=False, why='no root of the one-loop vacuum condition', lam=self.lam)
            mu2 = brentq(f, a, b, xtol=1e-14 * m0, rtol=1e-14, maxiter=200)
        d2 = self.d2V(v, mu2)
        return dict(ok=True, lam=self.lam, mu2=float(mu2), mu2_tree=float(2 * self.lam * v * v),
                    dmu2_rel=(float(mu2 / (2 * self.lam * v * v) - 1) if self.lam > 0 else None),
                    B_rad=float(d2 / (8 * v * v)), B_tree=self.lam, dV_at_v=float(self.dV(v, mu2) / v ** 3),
                    m_rad2_over_v2=float(d2 / (v * v)), min_abs_x=self.min_abs_x(v, mu2),
                    hG_minus_4lam=float(np.abs(self.h_G - 4 * self.lam).max()))


# ---------------------------------------------------------------------------------------- V_4'' on the (n, r) plane
class Plane:
    """V_4''(a n + b r; c) by the bilinear expansion (V_4'' is homogeneous quadratic in phi):
       H(a n + b r) = a^2 H(n) + b^2 H(r) + 2 a b H(n, r),  H(n, r) = [H(n + r) - H(n) - H(r)] / 2.
    Two calls of W1's Basis.hess (each ~1 s) replace one call per evaluation point."""

    def __init__(self, hs, c, r):
        S = hs.S; B = S.M.B
        self.n = S.nD5; self.r = np.asarray(r, float)
        self.Hn = np.tensordot(c, S.H_D5, axes=1)
        self.Hr = np.tensordot(c, np.array(B.hess(self.r)), axes=1)
        Hs = np.tensordot(c, np.array(B.hess(self.n + self.r)), axes=1)
        self.Hnr = 0.5 * (Hs - self.Hn - self.Hr)

    def hess(self, a, b):
        return a * a * self.Hn + b * b * self.Hr + 2 * a * b * self.Hnr


class Bilin:
    """V_4'' along s0 n + t e (n the D5 vector, e a direction), by the same bilinear expansion."""

    def __init__(self, hs, c, e):
        S = hs.S; B = S.M.B
        e = np.asarray(e, float)
        self.Hn = np.tensordot(c, S.H_D5, axes=1)
        self.He = np.tensordot(c, np.array(B.hess(e)), axes=1)
        Hs = np.tensordot(c, np.array(B.hess(S.nD5 + e)), axes=1)
        self.Hne = 0.5 * (Hs - self.Hn - self.He)

    def hess(self, s0, t):
        return s0 * s0 * self.Hn + t * t * self.He + 2 * s0 * t * self.Hne


# ---------------------------------------------------------------------------------------- heavy one-loop potential on the plane
class Wplane:
    """GL-HS's V1_heavy_E (glhs_lib) on the whole (n, r) plane, with the P1 common mass term:
       phi = v (a n + b r) (GeV); heavy subspaces fixed at (a, b) = (1, 0) exactly as GL-HS (scalars: complement of the
       Goldstones, n, r and the zero modes, from GL-H's heavy_basis; vectors and fermions: massive at (1, 0));
       scalar mass^2 matrix  v^2 [H(a n + b r) + a^2 E1] + diag(shift),
         shift = -lam_h v^2 on the colour-singlet doublets (the declared tuning; GL-HS's) and -2 mu2 on every other scalar
         (the P1 common mass term; on the doublets the tuning absorbs it, so the light state is massless at (1, 0));
       E1: GL-HS's E_hess(E) (the declared mixing, |Delta_R|^2 times the bilinear; |Delta_R|^2 = a^2 on the plane).
    With mu2 = 0, W(1, p / v) is GL-HS's V1_heavy_E's V1(p) (a control)."""

    def __init__(self, hs, plane, g, fam, v, mu2, lam_h, E, mu, r):
        S = hs.S; C = hs.C; H = hs.H; n = S.nD5
        self.hs, self.plane, self.v, self.mu = hs, plane, float(v), float(mu)
        self.gg = gdict(g); self.fam = fam; self.r = np.asarray(r, float); self.n = n
        self.E1 = hs.E_hess(E)
        PD = np.zeros(C.n); PD[H.DOUB] = 1.0
        self.shift = -2.0 * mu2 * (1.0 - PD) - lam_h * v * v * PD
        self.Q = H.heavy_basis(self.Ms(1.0, 0.0) / (v * v), self.r)
        MV0 = C.mass2(v * n, self.gg); wv, Vv = np.linalg.eigh(MV0); self.Qv = Vv[:, wv > 1e-8 * v * v]
        self.Qf = []
        for cp in fam:
            MF = sum(cp[k] * S.M.ys[k](v * n) for k in S.names); A = MF @ MF.conj().T
            w, U = np.linalg.eigh(A); self.Qf.append(U[:, w > 1e-8 * v * v])
        self.heavy_min = float(np.linalg.eigvalsh(self.Q.T @ self.Ms(1.0, 0.0) @ self.Q).min() / (v * v))

    def Ms(self, a, b):
        v = self.v
        M = v * v * (self.plane.hess(a, b) + a * a * self.E1)
        M[np.diag_indices_from(M)] += self.shift
        return M

    def __call__(self, a, b):
        S = self.hs.S; C = self.hs.C; v = self.v; mu = self.mu
        phi = v * (a * self.n + b * self.r)
        ms = np.linalg.eigvalsh(self.Q.T @ self.Ms(a, b) @ self.Q)
        mv = np.linalg.eigvalsh(self.Qv.T @ C.mass2(phi, self.gg) @ self.Qv)
        mf = []
        for cp, Qk in zip(self.fam, self.Qf):
            MF = sum(cp[k] * S.M.ys[k](phi) for k in S.names); A = MF @ MF.conj().T
            mf += list(np.linalg.eigvalsh(Qk.conj().T @ A @ Qk))

        def part(m2, cst, mult):
            m2 = m2[np.abs(m2) > 1e-30]
            return mult * np.sum(m2 ** 2 * (np.log(np.abs(m2) / mu ** 2) - cst))
        return K64 * (part(ms, 1.5, 1) + part(mv, 5 / 6, 3) + part(np.array(mf), 1.5, -2))


TS = (0.01, 0.015, 0.02, 0.025, 0.03, 0.035, 0.04)


def b_coefs(Wf, a, ts=TS):
    """fit W(a, t) = w0 + w2 t^2 + w4 t^4 + w6 t^6 over t in ts (GL-H's quartic_coef design); returns (w2, w4, the w4
    spread from dropping the largest t), all in GeV^4."""
    vals = {t: Wf(a, t) for t in ts}

    def fit(tt):
        X = np.array([[1, t ** 2, t ** 4, t ** 6] for t in tt]); yv = np.array([vals[t] for t in tt])
        co, *_ = np.linalg.lstsq(X, yv, rcond=None)
        return co
    c1 = fit(ts); c2 = fit(ts[:-1])
    return float(c1[1]), float(c1[2]), float(abs(c1[2] - c2[2]))


def cubic_1loop(Wf, v, d=(0.01, 0.02)):
    """the one-loop correction dK1 to the cubic a-h^2 coupling, g_abb = 2 (K + dK1):
       dK1 = (d w2 / d a)(a = 1) / (2 v^4), central differences in a with Richardson over d = 0.01, 0.02.
    Returns (dK1, its Richardson spread)."""
    D = []
    for da in d:
        wp, _, _ = b_coefs(Wf, 1 + da); wm, _, _ = b_coefs(Wf, 1 - da)
        D.append((wp - wm) / (2 * da))
    DR = (4 * D[0] - D[1]) / 3
    return float(DR / (2 * v ** 4)), float(abs(D[0] - DR) / (2 * v ** 4))


# ---------------------------------------------------------------------------------------- tree exchange of the heavy scalars
def tree_multifield_P1(hs, plane, c, r, lam_h, Ehess, mu2_over_v2):
    """GL-HS's tree_multifield_E with the P1 common mass term (-2 mu2 / v^2 on every non-doublet scalar; the doublets keep
    GL-HS's tuning -lam_h) and J from the bilinear expansion (J = V_4'''(n)[r, r, .] = 2 H(n, r) r, exact).
    Returns (dl_mf in the SM normalisation, lowest heavy mass^2 / v^2, |r.H.r|)."""
    H = hs.H; C = hs.C
    J = 2.0 * plane.Hnr @ r
    PD = np.zeros(C.n); PD[H.DOUB] = 1.0
    Hh_ = np.tensordot(c, hs.S.H_D5, axes=1).copy() + Ehess
    Hh_[np.diag_indices_from(Hh_)] += -lam_h * PD - 2.0 * mu2_over_v2 * (1.0 - PD)
    Q = H.heavy_basis(Hh_, r)
    Hh = Q.T @ Hh_ @ Q; Jh = Q.T @ J
    w = np.linalg.eigvalsh(Hh)
    return float(-0.5 * Jh @ np.linalg.solve(Hh, Jh)), float(w.min()), float(abs(r @ Hh_ @ r))


# ---------------------------------------------------------------------------------------- (iv) with the P1 masses
def V1_full_P1(hs, Hs, phi, g, fam, mu, mu2):
    """GL-H's V1_full (all 248 scalars untuned, MS-bar, Landau gauge) with the scalar Hessian Hs given and the P1 common
    mass term (-2 mu2 on every scalar)."""
    S = hs.S; C = hs.C
    ms = np.linalg.eigvalsh(Hs - 2.0 * mu2 * np.eye(C.n))
    mv = np.linalg.eigvalsh(C.mass2(phi, gdict(g)))
    mf = []
    for cp in fam:
        MF = sum(cp[k] * S.M.ys[k](phi) for k in S.names); mf += list(np.linalg.svd(MF, compute_uv=False) ** 2)

    def part(m2, cst, mult):
        m2 = m2[np.abs(m2) > 1e-30]; return mult * np.sum(m2 ** 2 * (np.log(np.abs(m2) / mu ** 2) - cst))
    return K64 * (part(ms, 1.5, 1) + part(mv, 5 / 6, 3) + part(np.array(mf), 1.5, -2))


def iv_P1(hs, cs, g, fam, v, mu_e, mu2, E):
    """GL-HS's iv_at (Delta_iv = lambda_col - lambda_light at mu_e, tree and with the finite CW parts, E held at its
    matching-scale value) with the P1 common mass term in the CW scalar masses (mu2 = 0 is GL-HS's iv_at) and the scalar
    Hessians from the bilinear expansion. Units mu_e = 1 as in GL-HS (vr = v / mu_e)."""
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
    vr = v / mu_e; hh = 0.02 * vr; m2r = mu2 / mu_e ** 2

    def d2dir(e):
        bi = Bilin(hs, cs, e)
        f = lambda t: V1_full_P1(hs, bi.hess(vr, t), vr * S.nD5 + t * e, g, fam, 1.0, m2r)
        f0 = f(0.0)
        sd_ = lambda h_: (f(h_) - 2 * f0 + f(-h_)) / h_ ** 2
        a, b = sd_(hh), sd_(2 * hh)
        return (4 * a - b) / 3
    ec = H.zdir(ucol); el = H.real_dir(U4[:, 0])
    dcol = d2dir(ec) / vr ** 2; dl = d2dir(el) / vr ** 2
    return dict(lam_col=lam_col, col_sector=kc, lam_light=lam_light, M4_eig=w4.tolist(),
                Delta_iv_tree=lam_col - lam_light, dcol=float(dcol), dlight=float(dl),
                Delta_iv_CW=float((lam_col + dcol) - (lam_light + dl)))


# ---------------------------------------------------------------------------------------- singlet-channel tree unitarity
def sphere_trace_vector(hs, cache=HERE / 'glt_tau.npy'):
    """tau_m = sum_k tr V_m''(e_k) over the 248 real unit vectors (basis only; cached). For V_4 = c . I:
       Delta^2 V_4 = 2 c . tau,  <V_4>_sphere = c . tau / (4 N (N + 2)),  and the O(N)-singlet s-wave amplitude
       a0 = (1/N) Delta^2 V_4 / (32 pi) = c . tau / (16 pi N)  (identical-particle pairs; for V = (l/4)(phi.phi)^2 this is
       (N + 2) l / (16 pi); N = 4 gives the SM's 3 lambda / (8 pi))."""
    if pathlib.Path(cache).exists():
        return np.load(cache)
    B = hs.S.M.B; n = hs.C.n
    tau = np.zeros(hs.S.K)
    for k in range(n):
        e = np.zeros(n); e[k] = 1.0
        Hk = np.array(B.hess(e))
        tau += np.einsum('mii->m', Hk)
    np.save(cache, tau)
    return tau


def a0_singlet(c, tau, N=NREAL):
    return float(c @ tau / (16 * PI * N))


# ---------------------------------------------------------------------------------------- batched down-run (map nodes only)
def batched_down(hs, sus, c0, Lb, mend, rtol=1e-9, atol=1e-13, nt=800):
    """the one-loop quartic down-run from Lb to mend for a batch of up-runs (one per (y, s) map node), stacked in one
    RK45 solve with GL-W's FastBeta formula vectorised over the batch; the up-run couplings enter through cubic splines
    on nt points (the up-runs' own dense output sampled once). Returns c(mend), shape (nb, K). Used for the map nodes
    only; every exact evaluation (validation, refinement, the chain) uses GL-HS's Evaluator (single RK45 solve)."""
    from scipy.integrate import solve_ivp
    from scipy.interpolate import CubicSpline
    FB = hs.FB
    nb = len(sus); K = FB.K; ns = FB.ns
    t0, t1 = math.log(Lb), math.log(mend)
    ts = np.linspace(t1, t0, nt)
    Yv = np.array([su.sol(ts) for su in sus])                 # (nb, nv, nt)
    cs = CubicSpline(ts, np.moveaxis(Yv, 2, 0), axis=0)       # (nt, nb, nv)
    G2T = np.ascontiguousarray(FB.G2.T)                       # (K, K*K)
    C0 = np.tile(np.asarray(c0, float), (nb, 1))
    Y2mT = FB.Y2m.T; C2mT = FB.C2m.T; degT = FB.deg.T

    def rhs(t, y):
        C = y.reshape(nb, K)
        V = cs(t)
        g2 = V[:, :3] ** 2
        Y = V[:, 3:3 + 3 * ns].reshape(nb, 3, ns)
        GC = (C @ G2T).reshape(nb, K, K)
        bt = 0.5 * np.einsum('bij,bj->bi', GC, C)
        bt += (1.5 * g2[:, FB.Ti1] * g2[:, FB.Ti2]) @ FB.Tarr
        wF = np.prod(Y[:, :, FB.Fidx], axis=3).sum(axis=1)
        bt -= wF @ FB.Farr
        gam = (Y ** 2).sum(axis=1) @ Y2mT - 3.0 * (g2 @ C2mT)
        bt += (gam @ degT) * C
        return (bt / K16).ravel()
    sol = solve_ivp(rhs, (t0, t1), C0.ravel(), method='RK45', rtol=rtol, atol=atol)
    out = sol.y[:, -1].reshape(nb, K)
    return out, dict(status=int(sol.status), nfev=int(sol.nfev), finite=bool(np.isfinite(out).all()))


def build_map_P1(hs, st, Lbs, cfg=(1.0, 1.0), lN=1e4, yg=None, sg=None, Ltop=3e16, log=None):
    """GL-HS's (y, s) map (its YGRID x SGRID by default) at the matching scale st.mend for every Lambda_b in Lbs, with the
    batched down-run. Per node and Lambda_b: the blocks M_u, M_d (real parts; GL-HS's glh blocks()), admissibility
    (GL-S's: no gauge or Yukawa coupling reaches sqrt(4 pi) in the up-run below Lambda_b), lam_D5 = V_4(n_D5) and the
    singlet-channel a0 at the matching scale. Arrays are indexed [iy, js, k] as GL-HS's build_map, so GL-HS's
    InterpLocal reads them unchanged."""
    yg = np.array(G.YGRID if yg is None else yg); sg = np.array(G.SGRID if sg is None else sg)
    ny, ns, nk = len(yg), len(sg), len(Lbs)
    Mu = np.full((ny, ns, nk, 3), np.nan); Md = np.full((ny, ns, nk, 3), np.nan)
    adm = np.zeros((ny, ns, nk), bool); tok = np.full((ny, ns), np.nan)
    lamD5 = np.full((ny, ns, nk), np.nan); a0 = np.full((ny, ns, nk), np.nan); imag = np.zeros((ny, ns, nk))
    tau = sphere_trace_vector(hs)
    t0 = time.time()
    sus = {}
    for i, y in enumerate(yg):
        for j, s in enumerate(sg):
            su = hs.run_up(st.fm, st.pat, float(y), float(s), Ltop, g0=st.g0, mR=st.mend)
            sus[(i, j)] = su; tok[i, j] = su.t_ok
    if log:
        log(f'  up-runs done ({time.time() - t0:.0f} s)')
    c0 = hs.c0(lN, cfg[0], cfg[1])
    info = []
    for k, Lb in enumerate(Lbs):
        keys = [key for key, su in sus.items() if hs.admissible(su, Lb)]
        if not keys:
            info.append(dict(Lb=Lb, n=0)); continue
        C, inf = batched_down(hs, [sus[key] for key in keys], c0, Lb, st.mend)
        inf.update(Lb=Lb, n=len(keys)); info.append(inf)
        for (i, j), c in zip(keys, C):
            if not np.isfinite(c).all():
                continue
            bl = hs.blocks(c)
            adm[i, j, k] = True
            Mu[i, j, k] = (float(bl['Mu'][0, 0].real), float(bl['Mu'][1, 1].real), float(bl['Mu'][0, 1].real))
            Md[i, j, k] = (float(bl['Md'][0, 0].real), float(bl['Md'][1, 1].real), float(bl['Md'][0, 1].real))
            imag[i, j, k] = float(max(np.abs(bl['Mu'].imag).max(), np.abs(bl['Md'].imag).max()) /
                                  max(np.abs(bl['Mu']).max(), np.abs(bl['Md']).max()))
            lamD5[i, j, k] = float(c @ hs.S.vD5); a0[i, j, k] = a0_singlet(c, tau)
        if log:
            log(f'  Lambda_b {Lb:.4e}: {len(keys)} admissible nodes, nfev {inf["nfev"]} ({time.time() - t0:.0f} s)')
    return dict(yg=yg, sg=sg, Mu=Mu, Md=Md, adm=adm, t_ok=tok, lamD5=lamD5, a0=a0, imag=imag, Lbs=np.array(Lbs),
                info=info)


# ---------------------------------------------------------------------------------------- the P1 chain for one candidate
SM_WINDOW = (122.2, 128.2)
A0_MAX = 0.5                     # control region: |a0(singlet)| <= 1/2 at the matching scale
KAPPAS = (0.6, 1.7)              # variants: M_WR = kappa m_R (the band edges)
TB_SET = tuple(sorted(set(G.TB_GRID) | {0.97, 0.98, 0.99, 0.995, 0.999}))


class P1Chain:
    """GL-HS's chain (glhs_run.chain) with the P1 reading in place of the GW point:
      S1-S4 exactly as GL-HS (they are blind to a common mass term: it shifts every eigenvalue of M4 equally and leaves
      E = u0 x^dag, x = tan b (lam_h - M_d) d, unchanged);
      ORDER (P1): GL-S's multistart of V_4(mu_m) on the full sphere (once per (setting, Lambda_b), at its first
      self-consistent solution) returns D5 with min = V_4(D5) > 0; Lam_h > 0 along r at 40 scales in [mu_m, Lambda_b];
      V_4 > 0 on the sphere at two higher scales (multistart, once per (setting, Lambda_b), run only where a solution
      is otherwise admissible);
      the P1 vacuum: v from M_WR = m_R; mu2 from the one-loop vacuum condition (Ray); B_rad;
      the matching lambda(mu_m) = 4 [Lam_h - K^2 / (4 B_rad)] + dl_mf + dl_1loop + dl_cubic, with
        K = lam_h / 2 (GL-HS's, E included), dl_mf and dl_1loop GL-HS's with the P1 heavy masses, and
        dl_cubic = -(2 K dK1 + dK1^2) / B_rad from the one-loop cubic coupling g_abb = 2 (K + dK1);
      the SM side (GL-H's two-loop SM, GL-W's linear M_h, GL-H's tunnelling rule) at mu_m;
      (iv) P1 at mu_m; the singlet-channel a0 at mu_m."""

    def __init__(self, hs, ev, lN=1e4, cfg=(1.0, 1.0), kappas=KAPPAS, high_check=True):
        self.hs, self.ev, self.lN, self.cfg, self.kappas = hs, ev, lN, cfg, kappas
        self.tau = sphere_trace_vector(hs)
        self.QG = goldstone_basis(hs)
        self.ORDER = {}; self.HIGH = {}; self.high_check = high_check

    def light(self, st, r, sig, y, s):
        hs = self.hs
        Mu = tuple(np.array([x]) for x in r['Mu']); Md = tuple(np.array([x]) for x in r['Md'])
        c = {k: (float(v[0]) if isinstance(v, np.ndarray) else v) for k, v in
             G.conditions(Mu, Md, np.array([y]), np.array([s]), sig, st.yt, st.yb, st.ytau).items()}
        beta = math.atan(c['tb']); d = np.array([c['cd'], c['sd']])
        LS, u0 = G.light_from(hs, r['bl'], d, beta, y, s)
        return c, beta, d, LS, u0

    def run(self, st, key, Lb, sig, y, s, model, tb, want_full=True, force=False):
        """force = True (pre-freeze smoke test only): every stage runs whatever S1-S3 give."""
        hs, ev = self.hs, self.ev; S = hs.S; H = hs.H
        t0 = time.time()
        r = ev.at(st, Lb, self.cfg, y, s, want_gw=False, lN=self.lN)
        rec = dict(kind='solution', key=key, Lb=Lb, Lb_over_mR=Lb / MR, sig=sig, model=model, tb_grid=tb, y=y, s=s,
                   lN=self.lN, mu_m=st.mend)
        if not r['adm']:
            rec.update(S4=False, self_consistent=False, fail='S4', sec=round(time.time() - t0, 1)); return rec
        c, beta, d, LS, u0 = self.light(st, r, sig, y, s)
        cb, sb = math.cos(beta), math.sin(beta)
        yt_e = cb * (y * u0[0].real + KQ * s * u0[1].real)
        yb_e = sb * (y * d[0] + KQ * s * d[1]); ytau_e = sb * (y * d[0] + KL * s * d[1])
        rec.update(S4=True, tanb=c['tb'], d=d.tolist(), u0=u0.real.tolist(), d0=[c['cd0'], c['sd0']],
                   wu=[c['wu0'], c['wu1']], wd=[c['wd0'], c['wd1']], lam_h=LS['lam'], M4_eig=LS['eig'], Enorm=LS['Enorm'],
                   S1=bool(LS['lowest']), S1_closed=bool(c['S1']), S1_margin=c['S1_margin'], S2=bool(LS['Enorm'] <= 0.01),
                   RG=c['RG'], RP=c['RP'], Delta_ii=c['wu0'] - c['wd0'], sigma_u=float(u0[1].real ** 2),
                   masses_GeV=dict(mt=abs(yt_e) * gr.V_EW, mb=abs(yb_e) * gr.V_EW, mtau=abs(ytau_e) * gr.V_EW),
                   imag=r['imag'], down_ok=r['down_ok'])
        S3 = abs(c['RG']) < 1e-8 and (model != 'P' or abs(c['RP']) < 1e-8) and abs(abs(yb_e) - st.yb) < 1e-10 and \
            abs(abs(ytau_e) - st.ytau) < 1e-10
        rec['S3'] = bool(S3)
        rec['self_consistent'] = bool(rec['S1'] and rec['S2'] and S3)
        c_m = r['c_m']
        lamD5 = float(c_m @ S.vD5); a0 = a0_singlet(c_m, self.tau)
        rec.update(lam_D5=lamD5, a0=a0, control=bool(abs(a0) <= A0_MAX))
        if not rec['self_consistent'] and not force:
            rec['fail'] = 'S1' if not rec['S1'] else ('S2' if not rec['S2'] else 'S3')
            rec['sec'] = round(time.time() - t0, 1); return rec
        g_m, fam_m = hs.unpack(r['su'].sol(math.log(st.mend)))
        h = LS['h']; rdir = H.real_dir(h); E = LS['M4'][:2, 2:]; lam_h = LS['lam']
        # ---------------- ORDER (P1) ----------------
        Ir = S.M.B.val(rdir)
        ts = np.linspace(math.log(st.mend), math.log(Lb), 40)
        Lh_min = min(float(r['sd'].sol(t) @ Ir) for t in ts)
        okey = (key, round(math.log(Lb), 9))
        if okey not in self.ORDER and lamD5 > 0:
            ff, fv = gr.flat_first(S, c_m, nrand=6); del fv
            self.ORDER[okey] = dict(minV=float(ff['minV']), isD5=bool(ff['isD5']), lamD5_at=lamD5,
                                    from_sol=dict(sig=sig, model=model, tb=tb, y=y, s=s), info=ff['info'])
        ff = self.ORDER.get(okey)
        order_mu_m = bool(lamD5 > 0 and ff is not None and ff['isD5'] and ff['minV'] >= ff['lamD5_at'] - 1e-9)
        rec['ORDER'] = dict(Lh_min=Lh_min, lamD5_pos=bool(lamD5 > 0), multistart=ff, mu_m_ok=order_mu_m,
                            ok_mu_m_and_r=bool(order_mu_m and Lh_min > 0))
        if lamD5 <= 0:
            rec['fail'] = 'ORDER (V_4(D5) <= 0 at mu_m: no P1 vacuum)'; rec['sec'] = round(time.time() - t0, 1)
            return rec
        # ---------------- the P1 vacuum ----------------
        v = v_of_MWR(hs, g_m, MR)
        ray = Ray(hs, c_m, g_m, fam_m, st.mend, QG=self.QG)
        vac = ray.vacuum(v)
        rec['vac'] = vac; rec['v'] = v
        if not vac['ok']:
            rec['fail'] = 'P1 vacuum condition'; rec['sec'] = round(time.time() - t0, 1); return rec
        if not want_full:
            rec['sec'] = round(time.time() - t0, 1); return rec
        # ---------------- the matching ----------------
        (lD, Kp, Lh), pres = H.plane(c_m, rdir)
        hbd = float(np.real(h.conj() @ np.block([[r['bl']['Mu'], np.zeros((2, 2))], [np.zeros((2, 2)), r['bl']['Md']]]) @ h))
        K = Kp + (lam_h - hbd) / 2
        pl = Plane(hs, c_m, rdir)
        Eh = hs.E_hess(E)
        out = dict(Lam_h=Lh, K_plane=Kp, K=K, K_over_half_lam=K / (lam_h / 2), lam_D5_plane=lD, plane_res=pres)

        def match_at(vv, vacv):
            dl_mf, mfmin, rmass = tree_multifield_P1(hs, pl, c_m, rdir, lam_h, Eh, vacv['mu2'] / vv ** 2)
            Wf = Wplane(hs, pl, g_m, fam_m, vv, vacv['mu2'], lam_h, E, st.mend, rdir)
            w2, w4, sp = b_coefs(Wf, 1.0)
            dl1 = 4 * w4 / vv ** 4
            dK1, dK1sp = cubic_1loop(Wf, vv)
            Br = vacv['B_rad']
            two = 4 * (Lh - K * K / (4 * Br))
            dlc = -(2 * K * dK1 + dK1 * dK1) / Br
            lam = two + dl_mf + dl1 + dlc
            Mh, lMt = G.Mh_of_at(lam, st.mend)
            Mh_tc, lMt_tc = G.Mh_of_at(lam - dlc, st.mend)
            o = dict(B_rad=Br, two_field=two, dl_mf=dl_mf, mf_heavy_min=mfmin, dl_1loop=dl1, dl_1loop_spread=4 * sp / vv ** 4,
                     dK1=dK1, dK1_spread=dK1sp, dl_cubic=dlc, heavy_min=Wf.heavy_min, w2_over_v4=w2 / vv ** 4,
                     lam=lam, Mh=Mh, lam_Mt=lMt, lam_treecubic=lam - dlc, Mh_treecubic=Mh_tc)
            if Mh is not None:
                o['stability'] = G.stability_at(lMt, st.mend)
            if Mh_tc is not None:
                o['stability_treecubic'] = G.stability_at(lMt_tc, st.mend)
            return o
        out.update(match_at(v, vac))
        out['variants'] = {}
        for kap in self.kappas:
            vk = kap * v; vk_ = ray.vacuum(vk)
            if vk_['ok']:
                mk = match_at(vk, vk_)
                out['variants'][f'MWR_{kap}'] = dict(mu2=vk_['mu2'], B_rad=vk_['B_rad'], lam=mk['lam'], Mh=mk['Mh'],
                                                     two_field=mk['two_field'], dl_1loop=mk['dl_1loop'], dl_cubic=mk['dl_cubic'],
                                                     long_lived=(mk.get('stability') or {}).get('long_lived'))
        rec['match'] = out
        # ---------------- (iv) P1 at mu_m ----------------
        rec['iv'] = iv_P1(hs, c_m, g_m, fam_m, v, st.mend, vac['mu2'], E)
        # ---------------- admissibility ----------------
        stb = out.get('stability')
        ew = bool(out['Mh'] is not None and stb is not None and (stb['stable'] or stb['long_lived']))
        rec['EW_vacuum'] = dict(exists=bool(out['Mh'] is not None), stable_or_long_lived=ew)
        pre = bool(rec['ORDER']['ok_mu_m_and_r'] and ew)
        high_ok = None
        if (pre or force) and self.high_check:
            if okey not in self.HIGH:
                res = []
                for frac in (1 / 3, 2 / 3):
                    mu = math.exp(math.log(st.mend) + frac * (math.log(Lb) - math.log(st.mend)))
                    ch = r['sd'].sol(math.log(mu))
                    f2, fv2 = gr.flat_first(S, ch, nrand=6); del fv2
                    res.append(dict(mu=mu, minV=float(f2['minV']), isD5=bool(f2['isD5'])))
                self.HIGH[okey] = res
            high_ok = bool(all(x['minV'] > 0 for x in self.HIGH[okey]))
            rec['ORDER']['higher_scales'] = self.HIGH[okey]
        rec['ORDER']['higher_ok'] = high_ok
        rec['ORDER']['ok'] = bool(rec['ORDER']['ok_mu_m_and_r'] and (high_ok is not False))
        rec['admissible'] = bool(pre and high_ok is True)
        rec['window'] = bool(rec['admissible'] and SM_WINDOW[0] <= out['Mh'] <= SM_WINDOW[1])
        if not rec['admissible']:
            if not rec['ORDER']['ok_mu_m_and_r']:
                rec['fail'] = 'ORDER'
            elif out['Mh'] is None:
                rec['fail'] = 'no EW vacuum (exchange)'
            elif not ew:
                rec['fail'] = 'EW vacuum short-lived (SM side)'
            else:
                rec['fail'] = 'ORDER (higher scales)'
        rec['sec'] = round(time.time() - t0, 1)
        return rec


# ---------------------------------------------------------------------------------------- GL-HS's search with the P1 chain
def search_P1(CH, st, key, Lb, mp, k, emit, log=print, force=False, max_chain=None, cfg=(1.0, 1.0)):
    """GL-HS's search (glhs_run.search) at one (setting, Lambda_b) with the P1 chain: InterpLocal on the map, per-point
    margins from validate_interp (12 exact off-grid points), model G at every tan b of TB_SET on both branches (sign
    changes of R_G on the interpolant, level-crossing subdivision, near brackets), refinement of every root passing S1
    and S2 on the interpolant within the margins plus the first two other roots per branch (a validation sample),
    model P on the 420 x 560 mesh, the family reading. force / max_chain: smoke test only."""
    ev = CH.ev; lN = CH.lN
    ip = G.InterpLocal(mp, k)
    adm_k = mp['adm'][:, :, k]
    edge = dict(y_edge=bool(adm_k[-1, :].any()), s_edge=bool(adm_k[:, -1].any()))
    seed = int(sum(ord(ch) * (i + 1) for i, ch in enumerate(f'{key}|{Lb:.6e}')))
    verr = G.validate_interp(ip, ev, st, Lb, cfg, n=12, seed=seed, lN=lN)
    mS1 = max(3 * verr['S1m'], 1e-4); mE = max(3 * verr['E'], 5e-4); mRG = max(3 * verr['RG'], 2e-3)
    summary = dict(kind='search', key=key, Lb=Lb, adm_fraction=float(adm_k.mean()), domain_edge_admissible=edge,
                   nroots={}, nrefined=0, nSC=0, nadm=0, nwin=0, interp_errors=verr, margins=dict(S1=mS1, E=mE, RG=mRG))
    sols = []
    nchain = [0]

    def chain(sig, y, s, model, tb, extra):
        if max_chain is not None and nchain[0] >= max_chain:
            return None
        nchain[0] += 1
        rec = CH.run(st, key, Lb, sig, y, s, model, tb, force=force)
        rec.update(extra)
        emit(rec)
        m = rec.get('match', {})
        if not force:
            log(f"   {key} Lb {Lb:.4e} sig {sig:+d} {model} tb {tb}: y {y:.5f} s {s:.5f} SC {rec.get('self_consistent')} "
                f"lamD5 {rec.get('lam_D5', float('nan')):+.5f} a0 {rec.get('a0', float('nan')):.3f} adm {rec.get('admissible')} "
                f"lam {m.get('lam')} Mh {m.get('Mh')} fail {rec.get('fail')} ({rec.get('sec')} s)")
        else:
            log(f"   [smoke] chain stage done ({rec.get('sec')} s)")
        sols.append(rec)
        return rec
    for sig in (1, -1):
        allroots = []
        for tb in TB_SET:
            for br in G.roots_G(ip, sig, tb, Lb, st.yt, st.yb, st.ytau, near=mRG):
                ua, ub, flag = br
                um = math.sqrt(ua * ub)
                yv, sv = G.yt_s_of_u(sig, tb, um, st.yb, st.ytau)
                Mu_, Md_ = ip.blocks(np.array([float(yv)]), np.array([float(sv)]))
                ci = G.conditions(Mu_, Md_, np.array([float(yv)]), np.array([float(sv)]), sig, st.yt, st.yb, st.ytau)
                allroots.append(dict(tb=tb, ua=ua, ub=ub, flag=flag, y=float(yv), s=float(sv), S1=bool(ci['S1'][0]),
                                     S1_margin=float(ci['S1_margin'][0]), E=float(ci['Enorm'][0]),
                                     sigma_u=float(ci['su'][0] ** 2)))
        summary['nroots'][f'G{sig:+d}'] = len(allroots)
        near = [rt for rt in allroots if rt['S1_margin'] > -mS1 and rt['E'] < 0.01 + mE]
        others = [rt for rt in allroots if rt not in near and rt['flag'] != 'near'][:2]
        emit(dict(kind='roots', key=key, Lb=Lb, sig=sig, model='G', roots=allroots, n_near=len(near),
                  validation=[(rt['tb'], rt['y'], rt['s']) for rt in others]))
        for rt in near + others:
            if max_chain is not None and nchain[0] >= max_chain:
                break
            yy = G.refine_G(ev, st, Lb, cfg, sig, rt['tb'], rt['ua'], rt['ub'], lN, flag=rt['flag'])
            summary['nrefined'] += 1
            if yy is None:
                emit(dict(kind='refine_fail', key=key, Lb=Lb, sig=sig, model='G', tb=rt['tb'], interp=rt,
                          validation=rt in others))
                continue
            chain(sig, yy[0], yy[1], 'G', rt['tb'], dict(interp=rt, validation=rt in others))
        candP = G.cands_P(ip, sig, Lb, yt=st.yt, yb=st.yb, ytau=st.ytau)
        summary['nroots'][f'P{sig:+d}'] = len(candP)
        emit(dict(kind='roots', key=key, Lb=Lb, sig=sig, model='P', roots=candP))
        for (y0, s0) in candP:
            if max_chain is not None and nchain[0] >= max_chain:
                break
            yy = G.refine_P(ev, st, Lb, cfg, sig, y0, s0, lN)
            summary['nrefined'] += 1
            if yy is None:
                emit(dict(kind='refine_fail', key=key, Lb=Lb, sig=sig, model='P', interp=[y0, s0])); continue
            chain(sig, yy[0], yy[1], 'P', None, dict(interp=[y0, s0]))
        Mm = G.mesh_eval(ip, sig, Lb, yt=st.yt, yb=st.yb, ytau=st.ytau)
        cont = G.contour_G(ip, sig, Lb, yt=st.yt, yb=st.yb, ytau=st.ytau, M=Mm)
        pas = [p for p in cont if p['S1'] and p['E'] <= 0.01]
        emit(dict(kind='family', key=key, Lb=Lb, sig=sig, npts=len(cont), npass=len(pas),
                  tanb_range=[min(p['tanb'] for p in cont), max(p['tanb'] for p in cont)] if cont else None,
                  tanb_pass=sorted(set(round(p['tanb'], 4) for p in pas))[:400]))
    summary['nSC'] = sum(1 for r in sols if r.get('self_consistent'))
    summary['nadm'] = sum(1 for r in sols if r.get('admissible'))
    summary['nwin'] = sum(1 for r in sols if r.get('window'))
    summary['ORDER'] = CH.ORDER.get((key, round(math.log(Lb), 9)))
    summary['HIGH'] = CH.HIGH.get((key, round(math.log(Lb), 9)))
    emit(summary)
    return sols


# ---------------------------------------------------------------------------------------- branches and window crossings
def load_records(paths):
    out = []
    for p in paths:
        p = pathlib.Path(p)
        if not p.exists():
            continue
        for line in open(p, encoding='utf-8'):
            line = line.strip()
            if line:
                out.append(json.loads(line))
    return out


def sc_order(rec):
    """a self-consistent solution with ORDER (a)-(c) and a P1 vacuum (the set on which M_h is followed)."""
    o = rec.get('ORDER') or {}
    return bool(rec.get('kind') == 'solution' and rec.get('self_consistent') and o.get('ok_mu_m_and_r')
                and (rec.get('vac') or {}).get('ok') and 'match' in rec)


def mh_value(rec):
    m = rec.get('match') or {}
    return m.get('Mh') if m.get('Mh') is not None else -math.inf


def branches(recs, key):
    """link the sc_order solutions of one setting across Lambda_b into branches: same (model, sig, tan b grid value),
    adjacent Lambda_b values (in the sorted set of evaluated Lambda_b), nearest (ln y, ln s) with distance < 0.3.
    Returns a list of branches, each a list of records sorted by decreasing Lambda_b."""
    sols = [r for r in recs if r.get('key') == key and sc_order(r)]
    Lset = sorted(set(round(math.log(r['Lb']), 9) for r in recs if r.get('key') == key and r.get('kind') == 'solution'),
                  reverse=True)
    groups = {}
    for r in sols:
        groups.setdefault((r['model'], r['sig'], r.get('tb_grid')), []).append(r)
    out = []
    for gk, rs in groups.items():
        byL = {}
        for r in rs:
            byL.setdefault(round(math.log(r['Lb']), 9), []).append(r)
        open_br = []
        for lL in Lset:
            here = byL.get(lL, [])
            used = set(); new_open = []
            for br in open_br:
                last = br[-1]
                if Lset.index(round(math.log(last['Lb']), 9)) != Lset.index(lL) - 1:
                    out.append(br); continue
                best = None
                for j, r in enumerate(here):
                    if j in used:
                        continue
                    dd = math.hypot(math.log(r['y'] / last['y']), math.log(r['s'] / last['s']))
                    if dd < 0.3 and (best is None or dd < best[0]):
                        best = (dd, j)
                if best is None:
                    out.append(br)
                else:
                    used.add(best[1]); br.append(here[best[1]]); new_open.append(br)
            for j, r in enumerate(here):
                if j not in used:
                    new_open.append([r])
            open_br = new_open
        out += open_br
    return out


def crossing_intervals(recs, key):
    """grid intervals (as pairs of ln Lambda_b, upper first) in which some branch has M_h on opposite sides of a window
    edge at its two ends (no electroweak vacuum counts as -inf) or in the window at one end."""
    ints = {}
    for br in branches(recs, key):
        for a, b in zip(br, br[1:]):
            fa, fb = mh_value(a), mh_value(b)
            cross = any((fa - E) * (fb - E) < 0 for E in SM_WINDOW if math.isfinite(fa) or math.isfinite(fb)) or \
                any(SM_WINDOW[0] <= f <= SM_WINDOW[1] for f in (fa, fb))
            if cross:
                k = (round(math.log(a['Lb']), 9), round(math.log(b['Lb']), 9))
                ints[k] = ints.get(k, 0) + 1
    return ints

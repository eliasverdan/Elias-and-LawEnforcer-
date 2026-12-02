"""Referee library for GL-T (written by the GL-T referee, 8 Nov 2026). Nothing is written outside working/referee_glt/.

Record model code reused (read-only, sys.dont_write_bytecode = True):
  - the running and c(m_R): GL-HS's HS and Evaluator (glhs/glhs_lib.py). GL-H's glh_lib is loaded from GL-T's
    verbatim copy glt/glh_lib_copy.py (sha256-equal to glh/glh_lib.py), exactly as GL-T did; nothing is imported from glh/.
  - W1's Basis (val, grad, hess) and Content (generators t, mass2, tensor, off, nc); GL-S's Yukawa structures S.M.ys,
    index lists S.xi, S.yi, sectors S.sec, n_D5 = S.nD5, H_D5.
  - GL-HS's Mh_of_at and stability_at (GL-H's SM side) for M_h.
New here (independent of GL-T's Ray, Wplane, Plane, cubic_1loop, b_coefs, a0_singlet, tree_multifield_P1, iv_P1):
  the light state and E (model G), the E-term Hessian (GL-H's |Delta_R|^2 E1 model, its exact Hessian, and an
  SU(2)_L-completed E), the full tree Hessian of the P1 potential on the (n, r) plane, the heavy/light split (by
  overlap with the light subspace at (1, 0), or by GL-H-style projection), the one-loop potential, the P1 vacuum,
  B_rad, w2(a), w4, dK1, the strict and frozen matchings, the 2D minimisation, the sphere Monte Carlo for a0."""
import sys, math, pathlib, importlib.util, hashlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent             # working/referee_glt
GLMF = HERE.parents[1]                                     # gl_mechanisms_2026-11-06
_spec = importlib.util.spec_from_file_location('glh_lib', str(GLMF / 'glt' / 'glh_lib_copy.py'))
_glh = importlib.util.module_from_spec(_spec); sys.modules['glh_lib'] = _glh; _spec.loader.exec_module(_glh)
if str(GLMF / 'glhs') not in sys.path:
    sys.path.insert(0, str(GLMF / 'glhs'))
import glhs_lib as G                                       # noqa: E402  (record code, read-only)
sys.path[:] = [p for p in sys.path if pathlib.Path(p).resolve() != (GLMF / 'glh').resolve()]
assert pathlib.Path(G.L.__file__).resolve() == (GLMF / 'glt' / 'glh_lib_copy.py').resolve()
gr = G.gr
PI = math.pi; K64 = 1.0 / (64 * PI * PI)
MR = gr.MR; YT, YB, YTAU, KQ, KL = gr.YT, gr.YB, gr.YTAU, gr.KQ, gr.KL
IU = (0, 60); ID = (3, 63)          # complex 64-coordinates: up neutral (Phi[0,0], Sigma15[0,0]); down (Phi[1,1], Sigma15[1,1])
IUP = (2, 62); IDP = (1, 61)        # their SU(2)_L partners: Phi[1,0], Sigma15[1,0]; Phi[0,1], Sigma15[0,1]  (k = 2 al + a)
CASE = {'1e-05H_mR': (1e-05, 'H'), '0.4D_mR': (0.4, 'D'), '0.5681D_mR': (0.5681, 'D'), '0.5681S_mR': (0.5681, 'S')}


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


# ------------------------------------------------------------------------------------------------ model handle
class Model:
    def __init__(self):
        self.hs = G.HS(); self.ev = G.Evaluator(self.hs)
        S = self.hs.S; self.S = S; self.C = S.C; self.B = S.M.B; self.n = S.nD5.copy(); self.N = self.C.n
        C = self.C
        self.PR = np.zeros(self.N); self.PR[C.off['R']:C.off['R'] + 2 * C.nc['R']] = 1.0
        oP = C.off['P']; oS = C.off['S']
        self.DOUB = list(range(oP, oP + 8)) + [oS + 56 + k for k in range(4)] + [oS + 60 + 56 + k for k in range(4)]
        self.PD = np.zeros(self.N); self.PD[self.DOUB] = 1.0
        # broken / unbroken generators at n_D5
        Tn = np.einsum('aij,j->ai', C.t, self.n)                       # (21, 248): row A = t_A n
        U, sv, Vt = np.linalg.svd(Tn, full_matrices=True)
        self.nbroken = int((sv > 1e-9 * sv.max()).sum())
        self.unbroken = U[:, self.nbroken:].T                           # (12, 21): combinations xi with sum xi_A t_A n = 0
        Ug, sg, _ = np.linalg.svd(Tn.T, full_matrices=False)
        self.QG = Ug[:, sg > 1e-9 * sg.max()]                           # (248, 9) Goldstone directions
        self.tau_cache = None

    def setting(self, key):
        fm, pat = CASE[key]
        return G.Setting(fm, pat, label='m_R')

    def point(self, key, Lb, y, s, lN=1e4, mend=None):
        st = self.setting(key)
        if mend is not None:
            st = G.Setting(st.fm, st.pat, mend=mend, label='mu')
        r = self.ev.at(st, Lb, (1.0, 1.0), y, s, want_gw=False, lN=lN)
        if not r['adm']:
            return None
        g, fam = self.hs.unpack(r['su'].sol(math.log(st.mend)))
        return dict(c=r['c_m'], g=g, fam=fam, st=st, r=r)

    # quartic pieces (W1's basis)
    def Hq(self, c, phi):
        return np.tensordot(c, np.array(self.B.hess(phi)), axes=1)

    def V4(self, c, phi):
        return float(c @ self.B.val(phi))


# ------------------------------------------------------------------------------------------------ light state (model G)
def blocks(M, c):
    S = M.S
    Vpp = np.tensordot(c, S.H_D5, axes=1)
    xi, yi = S.xi, S.yi
    Vxx = Vpp[np.ix_(xi, xi)]; Vyy = Vpp[np.ix_(yi, yi)]; Vxy = Vpp[np.ix_(xi, yi)]; Vyx = Vpp[np.ix_(yi, xi)]
    Mh = 0.5 * (Vxx + Vyy + 1j * (Vyx - Vxy))
    Mu = np.real(Mh[np.ix_(IU, IU)]); Md = np.real(Mh[np.ix_(ID, ID)])
    return Mu, Md, Mh, Vpp


def light_state(Mu, Md, y, s, sig, yt=YT, yb=YB, ytau=YTAU):
    """model G at (y, s), branch sig: sin b and d from the b, tau equations; u0 the lowest up state; the closed-form
    lam_h and rank-one E making h = (cb u0, sb d) an eigenvector of M4 = [[Mu, E], [E^T, Md]]."""
    XD = (yb - sig * ytau) / (KQ - KL); YD = yb - KQ * XD
    A = YD / y; Bq = XD / s; sb2 = A * A + Bq * Bq
    if not sb2 < 1:
        return None
    sb = math.sqrt(sb2); cb = math.sqrt(1 - sb2); d = np.array([A / sb, Bq / sb])
    wu, Uu = np.linalg.eigh(Mu); u0 = Uu[:, 0].copy()
    if y * u0[0] + KQ * s * u0[1] < 0:
        u0 = -u0
    wd, Ud = np.linalg.eigh(Md)
    dM = float(d @ Md @ d)
    lam = (sb2 * dM - cb * cb * wu[0]) / (sb2 - cb * cb)
    tb = sb / cb
    x = tb * ((lam * np.eye(2) - Md) @ d)
    E = np.outer(u0, x)
    M4 = np.block([[Mu, E], [E.T, Md]])
    w4, U4 = np.linalg.eigh(M4)
    h = np.concatenate([cb * u0, sb * d])
    res = float(np.linalg.norm(M4 @ h - lam * h))
    yt_e = cb * (y * u0[0] + KQ * s * u0[1]); yb_e = sb * (y * d[0] + KQ * s * d[1]); ytau_e = sb * (y * d[0] + KL * s * d[1])
    return dict(sb=sb, cb=cb, tb=tb, d=d, u0=u0, wu=wu, wd=wd, lam=lam, E=E, Enorm=float(np.linalg.norm(E)), M4=M4,
                w4=w4, h=h, resid=res, lowest=bool(lam <= w4[0] + 1e-12), gap=float(w4[1] - lam) if abs(w4[0] - lam) < 1e-9 else float(w4[0] - lam),
                RG=float(yt_e - yt), yb_err=float(abs(yb_e) - yb), ytau_err=float(abs(ytau_e) - ytau),
                S1_margin_GLHS=float(min(wd[0], wu[1]) - lam))


def real_dir(M, h):
    """unit real 248-vector of the light state: up part z = cb u0, down part entering conjugated (GL-H's convention)."""
    S = M.S; r = np.zeros(M.N)
    z = np.zeros(64, complex)
    z[IU[0]], z[IU[1]] = h[0], h[1]; z[ID[0]], z[ID[1]] = np.conj(h[2]), np.conj(h[3])
    for k in range(64):
        r[S.xi[k]] = z[k].real; r[S.yi[k]] = z[k].imag
    return r / np.linalg.norm(r)


def E1_matrix(M, E, su2=False):
    """real Hessian of the bilinear Re(sum_ab E_ab z_u,a z_d,b) (GL-H's E term; 1/2 phi.E1.phi equals it).
    su2 = True adds the SU(2)_L partners with the epsilon sign: Re(E_ab (z_u,a z_d,b - z_u',a z_d',b))."""
    S = M.S; Hm = np.zeros((M.N, M.N))
    for a in range(2):
        for b in range(2):
            e = float(np.real(E[a, b]))
            pairs = [(IU[a], ID[b], 1.0)] + ([(IUP[a], IDP[b], -1.0)] if su2 else [])
            for u, d, sg in pairs:
                xu, xd, yu, yd = S.xi[u], S.xi[d], S.yi[u], S.yi[d]
                Hm[xu, xd] += sg * e; Hm[xd, xu] += sg * e
                Hm[yu, yd] -= sg * e; Hm[yd, yu] -= sg * e
    return Hm


# ------------------------------------------------------------------------------------------------ the P1 point
class P1Point:
    """everything at one solution, in units where field values are in GeV (v ~ 1e14) but mass matrices are handled as
    m^2 / v^2 where convenient. mu2 is in GeV^2."""

    def __init__(self, M, key, Lb, y, s, sig, lN=1e4, mend=None, Emode='glh', su2=False):
        self.M = M; self.key = key; self.Lb = Lb; self.y = y; self.s = s; self.sig = sig
        p = M.point(key, Lb, y, s, lN=lN, mend=mend)
        assert p is not None, 'inadmissible'
        self.c = p['c']; self.g = p['g']; self.fam = p['fam']; self.st = p['st']; self.run = p['r']
        self.mu = self.st.mend
        self.gg = {0: self.g['4'], 1: self.g['L'], 2: self.g['R']}
        Mu, Md, Mh, Vpp = blocks(M, self.c)
        self.Mu, self.Md, self.Mh = Mu, Md, Mh
        L = light_state(Mu, Md, y, s, sig, self.st.yt, self.st.yb, self.st.ytau)
        self.L = L
        self.lam_h = L['lam']; self.E = L['E']
        self.rdir = real_dir(M, L['h'])
        n = M.n; r = self.rdir
        self.Hn = Vpp
        self.Hr = M.Hq(self.c, r)
        self.Hnr = 0.5 * (M.Hq(self.c, n + r) - self.Hn - self.Hr)
        self.E1 = E1_matrix(M, self.E, su2=su2); self.su2 = su2; self.Emode = Emode
        self.lD = M.V4(self.c, n); self.Lh = M.V4(self.c, r)
        # V_4(a n + b r) = lD a^4 + Kp a^2 b^2 + Lh b^4 (no odd b terms: PQ); d2/db2 at (1, 0) = 2 Kp = r.Hn.r
        self.Kp = 0.5 * float(r @ self.Hn @ r)
        self.eh = float(r @ self.E1 @ r)                          # the E term's a^2 b^2 part is eh/2
        self.K = self.Kp + 0.5 * self.eh
        self.mv_n = np.linalg.eigvalsh(M.C.mass2(n, self.gg))
        # v from M_WR = m_R (W1's index 18)
        self.v1 = MR / math.sqrt(M.C.mass2(n, self.gg)[18, 18])
        self.v = self.v1

    @classmethod
    def at_scale(cls, base, c, g, fam, mu):
        """the same solution matched at another scale mu: couplings c, g, fam at mu (run in the full theory), the declared
        E held fixed, the light state = the lowest eigenvector of M4(mu) = [[Mu(mu), E], [E^T, Md(mu)]] (oriented as
        the base h), v kept (physical)."""
        P = cls.__new__(cls)
        M = base.M; P.M = M; P.key = base.key; P.Lb = base.Lb; P.y = base.y; P.s = base.s; P.sig = base.sig
        P.c = c; P.g = g; P.fam = fam; P.mu = mu; P.st = base.st; P.run = None
        P.gg = {0: g['4'], 1: g['L'], 2: g['R']}
        Mu, Md, Mh, Vpp = blocks(M, c); P.Mu, P.Md, P.Mh = Mu, Md, Mh
        E = base.E.copy(); P.E = E
        M4 = np.block([[Mu, E], [E.T, Md]]); w4, U4 = np.linalg.eigh(M4)
        h = U4[:, 0].copy()
        if h @ base.L['h'] < 0:
            h = -h
        P.L = dict(base.L); P.L.update(h=h, w4=w4, lam=float(w4[0]), M4=M4, overlap=float((h @ base.L['h']) ** 2))
        P.lam_h = float(w4[0]); P.rdir = real_dir(M, h)
        n = M.n; r = P.rdir
        P.Hn = Vpp; P.Hr = M.Hq(c, r); P.Hnr = 0.5 * (M.Hq(c, n + r) - P.Hn - P.Hr)
        P.E1 = E1_matrix(M, E, su2=base.su2); P.su2 = base.su2; P.Emode = base.Emode
        P.lD = M.V4(c, n); P.Lh = M.V4(c, r); P.Kp = 0.5 * float(r @ P.Hn @ r); P.eh = float(r @ P.E1 @ r); P.K = P.Kp + 0.5 * P.eh
        P.mv_n = np.linalg.eigvalsh(M.C.mass2(n, P.gg)); P.v1 = base.v1; P.v = base.v
        return P

    # ---------------- tree Hessian of the P1 potential at phi = v (a n + b r), in units of v^2 ----------------
    def hess_tree(self, a, b, m, Emode=None):
        """M^2(phi) / v^2 with m = mu2 / v^2: -2 m + (2 m - lam_h) P_D + V_4''(a n + b r) + E-term Hessian."""
        Emode = Emode or self.Emode
        M = self.M; n = M.n; r = self.rdir
        H = a * a * self.Hn + b * b * self.Hr + 2 * a * b * self.Hnr
        if Emode == 'glh':
            H = H + a * a * self.E1
        elif Emode == 'full':
            E1r = self.E1 @ r
            H = H + a * a * self.E1 + b * b * self.eh * np.diag(M.PR) + 2 * a * b * (np.outer(n, E1r) + np.outer(E1r, n))
        elif Emode == 'none':
            pass
        H = H.copy()
        H[np.diag_indices_from(H)] += -2 * m + (2 * m - self.lam_h) * M.PD
        return H

    def vec_mass(self, a, b):
        return self.M.C.mass2(a * self.M.n + b * self.rdir, self.gg)      # per v^2

    def ferm_A(self, a, b):
        S = self.M.S; phi = a * self.M.n + b * self.rdir
        out = []
        for cp in self.fam:
            MF = sum(cp[k] * S.M.ys[k](phi) for k in S.names)
            out.append(MF @ MF.conj().T)
        return out                                                             # per v^2


def fCW(x, lnfac, cst):
    """sum x^2 (ln|x| + lnfac - cst) over x (x = m^2 / v^2; lnfac = ln(v^2 / mu^2)); zero entries dropped."""
    x = np.asarray(x, float); x = x[np.abs(x) > 1e-300]
    return float(np.sum(x * x * (np.log(np.abs(x)) + lnfac - cst)))


class HeavySplit:
    """the heavy/light split at (1, 0). Scalars: light = the zero modes of the tree Hessian at (1, 0) with the TREE mu2
    (9 PS Goldstones and the massless light-doublet components), found numerically; projection mode 'glh' instead
    removes span{t_A n, n, r} and the zero modes (GL-H's heavy_basis), i.e. also the radial mode.
    Vectors: heavy = massive at (1, 0). Fermions: heavy = mass^2 > 1e-8 v^2 at (1, 0)."""

    def __init__(self, P, tol=1e-7):
        M = P.M; self.P = P
        m_tree = 2 * P.lD
        H0 = P.hess_tree(1.0, 0.0, m_tree)
        w, V = np.linalg.eigh(H0)
        self.zero = V[:, np.abs(w) < tol]                         # light scalar subspace (tree mu2)
        self.nlight = self.zero.shape[1]
        self.w0 = w
        # GL-H-style projection basis: complement of [t_A n, n, r] and zero modes
        Gs = np.concatenate([M.QG, M.n[:, None], P.rdir[:, None]], axis=1)
        U, sv, _ = np.linalg.svd(Gs, full_matrices=False); U = U[:, sv > 1e-9 * sv.max()]
        Pp = np.eye(M.N) - U @ U.T
        w2, V2 = np.linalg.eigh(Pp @ H0 @ Pp)
        self.Qglh = V2[:, np.abs(w2) > 1e-6]
        # vectors
        wv, Vv = np.linalg.eigh(P.vec_mass(1.0, 0.0)); self.Qv = Vv[:, wv > 1e-8]; self.nVh = self.Qv.shape[1]
        self.Qf = []
        for A in P.ferm_A(1.0, 0.0):
            wf, Uf = np.linalg.eigh(A); self.Qf.append(Uf[:, wf > 1e-8])
        self.nFh = sum(q.shape[1] for q in self.Qf)

    @staticmethod
    def pick_heavy(Mmat, Qh):
        """eigenvalues of the full matrix whose eigenvectors overlap most with the heavy subspace Qh (as many as Qh has
        columns); returns (heavy eigenvalues, min heavy overlap, max light overlap)."""
        w, V = np.linalg.eigh(Mmat)
        ov = np.sum(np.abs(Qh.conj().T @ V) ** 2, axis=0)
        k = Qh.shape[1]
        idx = np.argsort(-ov)
        hv = idx[:k]; lt = idx[k:]
        return w[hv], float(ov[hv].min()) if k else 1.0, float(ov[lt].max()) if len(lt) else 0.0


def W_heavy(P, HS_, a, b, m, mode='full', Emode=None, parts=False, ovinfo=False, radial=True):
    """heavy one-loop CW potential at phi = v (a n + b r) in units of v^4 (MS-bar, Landau gauge, scale P.mu).
    mode 'full': exact eigenvalues of the full matrices, heavy ones picked by overlap (scalars: complement of the
    light zero modes at (1, 0), so the radial mode is included; vectors, fermions: overlap with the heavy sets);
    mode 'proj': GL-H-style projection on the fixed heavy subspaces at (1, 0) (radial mode, Goldstones, r, zero modes
    removed; vectors and fermions projected), as GL-HS's V1_heavy_E / GL-T's Wplane do."""
    lnfac = math.log(P.v ** 2 / P.mu ** 2)
    Hs = P.hess_tree(a, b, m, Emode=Emode)
    MV = P.vec_mass(a, b); AF = P.ferm_A(a, b)
    info = {}
    if mode == 'full':
        # scalars: the light set = zero modes at (1,0): pick the eigenvectors overlapping most with it, drop them
        w, V = np.linalg.eigh(Hs)
        ovl = np.sum((HS_.zero.T @ V) ** 2, axis=0)
        idx = np.argsort(-ovl); light = idx[:HS_.nlight]; heavy = idx[HS_.nlight:]
        if not radial:                                  # drop the eigenvector overlapping most with n (the radial mode)
            ovn = (P.M.n @ V[:, heavy]) ** 2
            info['radial_ov'] = float(ovn.max())
            heavy = np.delete(heavy, int(np.argmax(ovn)))
        ms = w[heavy]
        info['s_light_ov_min'] = float(ovl[light].min()); info['s_heavy_ov_max'] = float(ovl[heavy].max()) if len(heavy) else 0.0
        mv, o1, o2 = HeavySplit.pick_heavy(MV, HS_.Qv); info['v_ov'] = (o1, o2)
        mf = []
        for A, Q in zip(AF, HS_.Qf):
            if Q.shape[1] == 0:
                continue
            x, o1, o2 = HeavySplit.pick_heavy(A, Q); mf += list(x); info.setdefault('f_ov', []).append((o1, o2))
        mf = np.array(mf)
    else:
        Q = HS_.Qglh
        ms = np.linalg.eigvalsh(Q.T @ Hs @ Q)
        mv = np.linalg.eigvalsh(HS_.Qv.T @ MV @ HS_.Qv)
        mf = []
        for A, Qk in zip(AF, HS_.Qf):
            if Qk.shape[1]:
                mf += list(np.linalg.eigvalsh(Qk.conj().T @ A @ Qk))
        mf = np.array(mf)
    S_ = fCW(ms, lnfac, 1.5); V_ = 3 * fCW(mv, lnfac, 5 / 6); F_ = -2 * fCW(mf, lnfac, 1.5) if len(mf) else 0.0
    tot = K64 * (S_ + V_ + F_)
    if parts:
        return tot, dict(S=K64 * S_, V=K64 * V_, F=K64 * F_), info
    if ovinfo:
        return tot, info
    return tot


def polyfit_even(fun, bs, deg=(2, 4, 6, 8)):
    """fit fun(b) - fun(0) = sum_k c_k b^k over bs; returns the coefficients dict and the fit residual."""
    f0 = fun(0.0)
    y = np.array([fun(b) - f0 for b in bs])
    X = np.array([[b ** k for k in deg] for b in bs])
    co, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = float(np.abs(X @ co - y).max())
    return dict(zip(deg, co)), res


# ------------------------------------------------------------------------------------------------ ray (b = 0) one loop
def ray_V(P, HS_, rho_over_v, m, m_cw=None, mode='full', Emode=None, ray_style=None):
    """V(rho)/v^4 on the D5 ray: -m a^2 + lD a^4 + W(a, 0); m_cw: the mu2/v^2 used inside the CW masses (default m).
    ray_style = 'glt': GL-T's Ray physics (untuned doublets, no E, 9 Goldstones excluded, everything else in), written
    independently here."""
    a = rho_over_v
    mc = m if m_cw is None else m_cw
    if ray_style == 'glt':
        M = P.M
        lnfac = math.log(P.v ** 2 / P.mu ** 2)
        Pp = np.eye(M.N) - M.QG @ M.QG.T
        w, V = np.linalg.eigh(Pp @ P.Hn @ Pp)
        ov = np.sum((M.QG.T @ V) ** 2, axis=0)
        hs_ = w[ov < 0.5]
        x = a * a * hs_ - 2 * mc
        mv = P.mv_n[np.abs(P.mv_n) > 1e-14] * a * a
        mf = []
        for A in P.ferm_A(1.0, 0.0):
            wf = np.linalg.eigvalsh(A); mf += list(wf[np.abs(wf) > 1e-14])
        mf = np.array(mf) * a * a
        W = K64 * (fCW(x, lnfac, 1.5) + 3 * fCW(mv, lnfac, 5 / 6) - 2 * fCW(mf, lnfac, 1.5))
    else:
        W = W_heavy(P, HS_, a, 0.0, mc, mode=mode, Emode=Emode)
    return -m * a * a + P.lD * a ** 4 + W


def ray_derivs(P, HS_, m, m_cw=None, h=2e-3, **kw):
    """V'(a) and V''(a) at a = 1 (units v^4), Richardson-extrapolated central differences."""
    f = lambda a: ray_V(P, HS_, a, m, m_cw=m_cw, **kw)
    def d1(hh): return (f(1 + hh) - f(1 - hh)) / (2 * hh)
    def d2(hh): return (f(1 + hh) - 2 * f(1.0) + f(1 - hh)) / hh ** 2
    D1 = (4 * d1(h) - d1(2 * h)) / 3; D2 = (4 * d2(h) - d2(2 * h)) / 3
    return D1, D2


def solve_mu2(P, HS_, selfcons=True, **kw):
    """m = mu2/v^2 from V'(1) = 0. selfcons: the same m inside the CW masses (GL-T's Ray); else the tree value 2 lD."""
    m_tree = 2 * P.lD
    if selfcons:
        g = lambda m: ray_derivs(P, HS_, m, m_cw=m, **kw)[0]
    else:
        g = lambda m: ray_derivs(P, HS_, m, m_cw=m_tree, **kw)[0]
    a, b = 0.5 * m_tree, 1.5 * m_tree
    k = 0
    while g(a) * g(b) > 0 and k < 10:
        a *= 0.7; b *= 1.3; k += 1
    m = brentq(g, a, b, xtol=1e-13, rtol=1e-12)
    mc = m if selfcons else m_tree
    D1, D2 = ray_derivs(P, HS_, m, m_cw=mc, **kw)
    # in units a = rho / v: V''(rho) = D2 / v^2 (with V in v^4 units) -> B_rad = V''(rho)/(8 v^2) = D2 / 8
    return dict(m=m, m_cw=mc, m_tree=m_tree, B_rad=D2 / 8, D1=D1)


def Mh_of(lam, mu=MR):
    return G.Mh_of_at(lam, mu)

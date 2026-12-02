"""Test GL-C common machinery: W1's model (read-only import from N/gauge_loop_so77_2026-11-05/w1/), the two-loop quartic
beta functional fitted onto W1's 37-term basis, two-loop gauge running, RG drivers and the Gildener-Weinberg (GW)
assembly (W1's method 1 and method 2, copied from w1/k3_scan.py and w1/gw_check.py).
Nothing in W1's folder is written; w1_dense.pkl is only read (by W1's own class)."""
import sys, math, pathlib, hashlib, time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
W1DIR = NOTES / 'gauge_loop_so77_2026-11-05' / 'w1'
sys.path.insert(0, str(W1DIR))
sys.path.insert(0, str(W1DIR.parent / 'phase0'))
sys.path.insert(0, str(HERE))
from w1_rg import W1, orbit_info, is_D5, special_starts          # noqa: E402
from fastv2 import FastV2, sphere_min_lbfgs                      # noqa: E402
from ps_model import fermion_C2                                  # noqa: E402
from betacore import yukawa_beta_matrices                        # noqa: E402
import twoloop as TL                                             # noqa: E402

PI = math.pi; K16 = 16 * PI * PI
MR = 4.518000e13; G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}; Y3 = 0.458480
BAND = (0.6 * MR, 1.7 * MR)
PATS = {'S': (0.0, 0.0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}
FMAP = {'4': 0, 'L': 1, 'R': 2}
MARKER = b'----- marker: everything above this line is frozen -----'


def protocol_hash():
    p = HERE.parent / 'working' / 'GLC_PROTOCOL.txt'
    b = p.read_bytes()
    return hashlib.sha256(b[:b.index(MARKER) + len(MARKER)]).hexdigest()


def assert_frozen():
    wit = (HERE.parent / 'working' / 'GLC_FREEZE_WITNESS.txt').read_text(encoding='utf-8')
    h = protocol_hash()
    assert h in wit, 'GLC protocol prefix does not match the freeze witness'
    return h


def fam0_of(fm, pat, y3=Y3):
    return [{'f': fm * PATS[pat][i], 'y': (y3 if i == 2 else 0.0)} for i in range(3)]


class V3Eval:
    """Third derivative V'''(phi) of V = c.I(phi), from W1's dense slot tensors (batched over points)."""
    def __init__(self, w, c):
        self.C = w.C
        types = {}
        for (slots, T, part), cm in zip(w.dense, c):
            if cm == 0.0:
                continue
            wgt = cm if part == 're' else -1j * cm
            types[slots] = types.get(slots, 0) + wgt * T
        self.items = [(slots, T) for slots, T in types.items() if np.abs(T).max() > 0]

    def v3(self, Phi):
        C = self.C; n = C.n; B = Phi.shape[0]
        Z = {}
        for name, nc in C.fields:
            o = C.off[name]
            Z[name] = (Phi[:, o:o + nc] + 1j * Phi[:, o + nc:o + 2 * nc]) / math.sqrt(2)
        U3 = np.zeros((B, n, n, n))
        r2 = 1 / math.sqrt(2)
        for slots, T in self.items:
            us = [Z[f].conj() if cj else Z[f] for f, cj in slots]
            for s in range(4):
                oth = [p for p in range(4) if p != s]
                W = np.tensordot(us[s], T, axes=([1], [s]))                 # (B, d_o1, d_o2, d_o3)
                ph = [np.array([r2, (-1j if slots[p][1] else 1j) * r2]) for p in oth]
                Wf = (W[:, None, :, None, :, None, :] * ph[0][None, :, None, None, None, None, None]
                      * ph[1][None, None, None, :, None, None, None] * ph[2][None, None, None, None, None, :, None])
                d = W.shape[1:]
                Wr = Wf.real.reshape(B, 2 * d[0], 2 * d[1], 2 * d[2])
                o = [C.off[slots[p][0]] for p in oth]
                U3[:, o[0]:o[0] + 2 * d[0], o[1]:o[1] + 2 * d[1], o[2]:o[2] + 2 * d[2]] += Wr
        V3 = (U3 + U3.transpose(0, 1, 3, 2) + U3.transpose(0, 2, 1, 3) + U3.transpose(0, 2, 3, 1)
              + U3.transpose(0, 3, 1, 2) + U3.transpose(0, 3, 2, 1))
        return V3


class Model:
    """W1 plus GL-C two-loop machinery."""
    def __init__(self, npts=50, seed=606, verbose=True):
        t0 = time.time()
        self.w = W1(); self.C = self.w.C; w = self.w
        self.sp = special_starts(w); self.nD5 = self.sp['D5_R']
        self.H_D5 = np.array(w.M.B.hess(self.nD5)); self.vD5 = w.M.B.val(self.nD5); self.gD5 = np.array(w.M.B.grad(self.nD5))
        n = self.C.n
        tF = np.array([G for _, G in w.M.fg])
        self.gd = TL.GaugeData(self.C.t, self.C.factor, tF, {0: 4.0, 1: 2.0, 2: 2.0}, nfam=3)
        self.Yu = {s: w.M.Ya[s] for s in ('f', 'y')}          # (n, 16, 16) unit structures
        rng = np.random.default_rng(seed)
        self.pts = rng.normal(size=(npts, n))
        self.Vmat = np.array([w.M.B.val(p) for p in self.pts])
        self.groups = ['R', 'L', 'P']
        self.gslices = {X: slice(self.C.off[X], self.C.off[X] + 2 * self.C.nc[X]) for X in self.groups}
        # probe indices for the per-group (Schur) values of Lambda^2(S): a few coordinates per group
        self.probe = {X: [self.C.off[X], self.C.off[X] + 1, self.C.off[X] + self.C.nc[X]] for X in self.groups}
        self.gauge2 = None
        if verbose:
            print(f'[glc] model ready in {time.time() - t0:.1f} s; S2S {self.gd.S2S}, S2F {self.gd.S2F}, '
                  f'f-check {self.gd.check_fstruct():.1e}', flush=True)

    # -------------------------------------------------------------------- couplings
    def gA(self, g):
        return np.array([g[{0: '4', 1: 'L', 2: 'R'}[f]] for f in self.C.factor], float)

    def Yfams(self, fam):
        return [cp['f'] * self.Yu['f'] + cp['y'] * self.Yu['y'] for cp in fam]

    # -------------------------------------------------------------------- two-loop quartic beta
    def group_values(self, M, name=''):
        vals = []
        for X in self.groups:
            sl = self.gslices[X]
            d = np.diag(M)[sl]
            vals.append(d.mean())
        return np.array(vals)

    def lambda2_groups(self, c, V3E=None):
        """Lambda^2(X) = (1/6) sum_bcd lambda_abcd^2 for a in X (Schur: independent of a in X); mean over probes,
        with the spread returned as a check."""
        V3E = V3E or V3Eval(self.w, c)
        out = []; spread = 0.0
        for X in self.groups:
            E = np.eye(self.C.n)[self.probe[X]]
            V3 = V3E.v3(E)
            v = np.array([np.sum(V3[i] ** 2) for i in range(len(E))]) / 6.0
            out.append(v.mean()); spread = max(spread, np.ptp(v) / max(abs(v.mean()), 1e-300))
        return np.array(out), spread

    def sym_basis(self):
        """orthonormal basis (37 x r) of the PQ-neutral, parity-even coefficient subspace (deviation D1)."""
        w = self.w
        S = 0.5 * (np.eye(w.K) + w.Pm.T)
        S[w.pq != 0, :] = 0.0; S[:, w.pq != 0] = 0.0
        U, s, _ = np.linalg.svd(S)
        return U[:, s > 1e-8]

    def beta2(self, c, g, fam, chunk=10, return_parts=False, full_inv=False, project=True, fit='full', nsym_extra=6):
        """Two-loop part of dc/dt (already divided by (16 pi^2)^2). Returns (beta2, diag). project: remove the
        (numerically tiny) PQ-charged and parity-odd parts, which vanish exactly for a PQ-neutral parity-even c.
        fit = 'full': all sample points, fit onto the 37 basis terms (protocol s.3.1); fit = 'sym' (deviation D1):
        c is first set exactly PQ-neutral, and the functional is fitted onto the r-dimensional PQ-neutral parity-even
        subspace with the first r + nsym_extra sample points."""
        w = self.w; gd = self.gd; gA = self.gA(g)
        if fit == 'sym':
            c = np.array(c, float).copy(); c[w.pq != 0] = 0.0; c = 0.5 * (c + w.Pm.T @ c)   # exactly PQ-neutral, parity-even
            if not hasattr(self, '_Usym'):
                self._Usym = self.sym_basis()
            npts_use = self._Usym.shape[1] + nsym_extra
        else:
            npts_use = len(self.pts)
        V3E = V3Eval(w, c)
        Yf = self.Yfams(fam)
        C2S, C2Sf = TL.scalar_casimir(gd, gA); C2F = TL.fermion_casimir(gd, gA)
        inv = TL.yukawa_invariants(Yf, C2F, diag_only=not full_inv)
        F = np.zeros(npts_use); parts = {}
        for i0 in range(0, npts_use, chunk):
            P = self.pts[i0:min(i0 + chunk, npts_use)]
            V3 = V3E.v3(P); V2 = 0.5 * np.einsum('xabc,xc->xab', V3, P, optimize=True)
            if return_parts:
                f, pp = TL.functional_terms(P, V2, V3, gd, gA, Yf, inv, C2S, C2F, return_parts=True)
                for k_, v_ in pp.items():
                    parts.setdefault(k_, np.zeros(npts_use))[i0:i0 + chunk] = v_
            else:
                f = TL.functional_terms(P, V2, V3, gd, gA, Yf, inv, C2S, C2F)
            F[i0:i0 + chunk] = f
        if fit == 'sym':
            Xd = self.Vmat[:npts_use] @ self._Usym
            a_, *_ = np.linalg.lstsq(Xd, F, rcond=None)
            coef = self._Usym @ a_
            res = np.linalg.norm(Xd @ a_ - F) / max(np.linalg.norm(F), 1e-300)
            fitfun = lambda v_: self._Usym @ np.linalg.lstsq(Xd, v_, rcond=None)[0]
        else:
            coef, *_ = np.linalg.lstsq(self.Vmat, F, rcond=None)
            res = np.linalg.norm(self.Vmat @ coef - F) / max(np.linalg.norm(F), 1e-300)
            fitfun = lambda v_: np.linalg.lstsq(self.Vmat, v_, rcond=None)[0]
        L2, spread = self.lambda2_groups(c, V3E)
        Lam2 = np.zeros((self.C.n, self.C.n))
        for X, v in zip(self.groups, L2):
            sl = self.gslices[X]; Lam2[sl, sl] = v * np.eye(sl.stop - sl.start)
        Q = TL.wavefunction_Q(gd, gA, inv, Lam2, C2S, C2Sf)
        Qg = self.group_values(Q)
        offd = np.abs(Q - np.diag(np.diag(Q))).max(); dspread = max(np.ptp(np.diag(Q)[self.gslices[X]]) for X in self.groups)
        wf = (w.deg @ Qg) * c
        b2 = (coef + wf) / K16 ** 2
        sc = max(np.abs(b2).max(), 1e-300)
        diag = dict(fit_res=res, lam2_spread=spread, Q_offdiag=offd, Q_diag_spread=dspread, Lam2=L2.tolist(), Qg=Qg.tolist(),
                    pq_leak=float(np.abs(b2[w.pq != 0]).max() / sc), parity_leak=float(np.abs(w.Pm.T @ b2 - b2).max() / sc))
        if project:
            b2 = b2.copy(); b2[w.pq != 0] = 0.0; b2 = 0.5 * (b2 + w.Pm.T @ b2)
        if return_parts:
            pcoef = {k_: fitfun(v_) / K16 ** 2 for k_, v_ in parts.items()}
            diag['parts'] = pcoef; diag['wf'] = wf / K16 ** 2
        diag['npts'] = npts_use; diag['fit'] = fit
        return b2, diag

    def beta1_sample(self, c, g, fam, chunk=10):
        """One-loop dc/dt from the sample-point machinery (check against W1's engine)."""
        w = self.w; gd = self.gd; gA = self.gA(g)
        V3E = V3Eval(w, c); Yf = self.Yfams(fam)
        C2S, _ = TL.scalar_casimir(gd, gA); C2F = TL.fermion_casimir(gd, gA)
        inv = TL.yukawa_invariants(Yf, C2F)
        F = np.zeros(len(self.pts))
        for i0 in range(0, len(self.pts), chunk):
            P = self.pts[i0:i0 + chunk]
            V3 = V3E.v3(P); V2 = 0.5 * np.einsum('xabc,xc->xab', V3, P, optimize=True)
            F[i0:i0 + chunk] = TL.one_loop_functional(P, V2, gd, gA, Yf)
        coef, *_ = np.linalg.lstsq(self.Vmat, F, rcond=None)
        Qg = self.group_values(inv['Y2S'] - 3 * C2S)
        return (coef + (w.deg @ Qg) * c) / K16

    # -------------------------------------------------------------------- gauge running
    def gauge_coeffs(self, fam_probe=None):
        """one- and two-loop gauge coefficients; Y4 per unit coupling of each structure (it is quadratic)."""
        b, Bm, _ = TL.gauge_two_loop_coeffs(self.gd, [np.zeros_like(self.Yu['f'])])
        Y4u = {}
        for s in ('f', 'y'):
            _, _, y4 = TL.gauge_two_loop_coeffs(self.gd, [self.Yu[s]])
            Y4u[s] = np.array([y4[f] for f in self.gd.factors])
        self.gauge2 = (np.array([b[f] for f in self.gd.factors]), Bm, Y4u)
        return self.gauge2

    def run_up(self, fam0, Lb_top=2.435e18, loops=1, g0=None, mR=MR):
        """gauge (loops = 1 or 2) + one-loop Yukawa from m_R to Lb_top (W1's up-run; two-loop gauge terms from the
        general formula, with the Yukawa term 2k Y4(F) of both structures)."""
        w = self.w; g0 = g0 or G0
        if loops == 2 and self.gauge2 is None:
            self.gauge_coeffs()
        nf = len(fam0)
        def pack(g, fam): return np.array([g['4'], g['L'], g['R']] + [fam[i][s] for i in range(nf) for s in ('f', 'y')])
        def unpack(v): return {'4': v[0], 'L': v[1], 'R': v[2]}, [{'f': v[3 + 2 * i], 'y': v[4 + 2 * i]} for i in range(nf)]
        bv = np.array([w.b['4'], w.b['L'], w.b['R']])
        def rhs(t, v):
            g, fam = unpack(v)
            gv = v[:3]
            dg = -bv * gv ** 3 / K16
            if loops == 2:
                b1, Bm, Y4u = self.gauge2
                y4 = sum(Y4u[s] * sum(cp[s] ** 2 for cp in fam) for s in ('f', 'y'))
                dg = dg + gv ** 3 * (Bm @ (gv * gv) - y4) / K16 ** 2
            by, res = yukawa_beta_matrices(w.M.Ya, fam, fermion_C2(w.M, g))
            return pack(dict(zip(['4', 'L', 'R'], dg)), [{s: vv / K16 for s, vv in d.items()} for d in by])
        sol = solve_ivp(rhs, (math.log(mR), math.log(Lb_top)), pack(g0, fam0), method='RK45', rtol=1e-9, atol=1e-12,
                        dense_output=True)
        sol.unpack = unpack
        return sol

    def run_down_1L(self, su, c0, Lb, t_end, nsave=200):
        w = self.w
        def rhs(t, c):
            g, fam = su.unpack(su.sol(t))
            return w.beta_c(c, g, fam)
        ts = np.linspace(math.log(Lb), t_end, nsave)
        return solve_ivp(rhs, (math.log(Lb), t_end), c0, method='RK45', rtol=1e-9, atol=1e-13, t_eval=ts, dense_output=True)

    def run_down_src(self, su, c_start, t_start, t_end, src=None, nsave=200):
        """dc/dt = one-loop + src(t) (src: callable t -> two-loop part)."""
        w = self.w
        def rhs(t, c):
            g, fam = su.unpack(su.sol(t))
            b = w.beta_c(c, g, fam)
            return b + (src(t) if src is not None else 0.0)
        ts = np.linspace(t_start, t_end, nsave)
        return solve_ivp(rhs, (t_start, t_end), c_start, method='RK45', rtol=1e-9, atol=1e-13, t_eval=ts, dense_output=True)

    # -------------------------------------------------------------------- GW assembly (W1 method 1 / method 2)
    def cw_AB(self, c, g, fam):
        C = self.C; w = self.w; nD5 = self.nD5
        Vpp = np.tensordot(c, self.H_D5, axes=1); ms = np.linalg.eigvalsh(Vpp)
        MV = np.linalg.eigvalsh(C.mass2(nD5, {0: g['4'], 1: g['L'], 2: g['R']}))
        mf = []
        for cp in fam:
            MF = cp['f'] * w.M.ys['f'](nD5) + cp['y'] * w.M.ys['y'](nD5)
            mf += list(np.linalg.svd(MF, compute_uv=False) ** 2)
        mf = np.array(mf)
        def part(m2, cst, mult):
            m2 = m2[np.abs(m2) > 1e-14]
            return mult * np.sum(m2 ** 2), mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst))
        bS, aS = part(ms, 1.5, 1); bV, aV = part(MV, 5 / 6, 3); bF, aF = part(mf, 1.5, -2)
        Kc = 1 / (64 * PI * PI)
        return Kc * (aS + aV + aF), Kc * (bS + bV + bF), float(ms.min()), dict(bS=Kc * bS, bV=Kc * bV, bF=Kc * bF)

    def MWR_at(self, v, g):
        M2 = self.C.mass2(v * self.nD5, {0: g['4'], 1: g['L'], 2: g['R']})
        return math.sqrt(M2[18, 18])

    def gw_method1(self, sd, su):
        """first zero of lambda_D5 going down; v = mu* exp(-A/2B - 1/4) (W1 protocol s.2)."""
        ts = sd.t
        vals = np.array([sd.y[:, k] @ self.vD5 for k in range(len(ts))])
        neg = np.where(vals <= 0)[0]
        if not len(neg):
            return None
        k = neg[0]
        tstar = ts[0] if k == 0 else brentq(lambda t: sd.sol(t) @ self.vD5, ts[k], ts[k - 1], xtol=1e-12)
        cs = sd.sol(tstar); g, fam = su.unpack(su.sol(tstar))
        A, B, msmin, bparts = self.cw_AB(cs, g, fam)
        r = dict(tstar=tstar, mustar=math.exp(tstar), A=A, B=B, cs=cs, g=g, fam=fam, scalar_min=msmin, bparts=bparts)
        if B > 0:
            r['v'] = math.exp(tstar - A / (2 * B) - 0.25); r['MWR'] = self.MWR_at(r['v'], g)
        return r

    def gw_method2(self, sd, su, t):
        """one-loop potential at scale mu = e^t with couplings run to mu: phi_min = mu exp(-(lam + A)/2B - 1/4)."""
        c = sd.sol(t); g, fam = su.unpack(su.sol(t))
        lam = c @ self.vD5; A, B, _, _ = self.cw_AB(c, g, fam)
        phi = math.exp(t - (lam + A) / (2 * B) - 0.25)
        return dict(mu=math.exp(t), lam=lam, A=A, B=B, v=phi, MWR=self.MWR_at(phi, g))

    def sph_hess_min(self, c):
        n = self.nD5
        Vpp = np.tensordot(c, self.H_D5, axes=1); gr = c @ self.gD5
        Pp = np.eye(self.C.n) - np.outer(n, n)
        Hs = Pp @ (Vpp - (gr @ n) * np.eye(self.C.n)) @ Pp
        ev = np.linalg.eigvalsh(Hs)
        ev = ev[np.abs(ev) > 1e-12 * max(1.0, np.abs(ev).max())]
        return float(ev.min()) if len(ev) else 0.0

    def flat_first(self, cs, nrand=16, seed=77):
        """W1's direction check at mu* (k3_scan.flat_first): multistart L-BFGS, D3 tolerances."""
        rng = np.random.default_rng(seed)
        fv = FastV2(self.w, cs)
        S = np.array(list(self.sp.values()) + [rng.normal(size=self.C.n) for _ in range(nrand)])
        pol = sphere_min_lbfgs(fv, S, gtol=1e-10, ftol=1e-14)
        info = orbit_info(self.w, pol[0][1])
        return dict(minV=float(pol[0][0]), isD5=bool(is_D5(info)),
                    info={k: (float(v) if not isinstance(v, list) else v) for k, v in info.items()
                          if k in ('normR', 'normL', 'normP', 'stab', 'rankR', 'rankL')})

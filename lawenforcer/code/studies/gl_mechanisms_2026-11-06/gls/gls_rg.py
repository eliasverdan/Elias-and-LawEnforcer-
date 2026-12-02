"""GL-S running, GW vacuum and the (1,2,2)+(15,2,2) mass analysis at D5 (library; no decisive output of its own).

Running (as W1's w1_rg.py, extended to Sigma and its Yukawa s):
  gauge one loop, b_a from the content (with Sigma: b = (-2/3, -26/3, -26/3)); Yukawas one loop, general formula,
  projected on the structures f, y, s; quartics one loop on the 83-element PQ-neutral basis
  16pi^2 dc/dt = 1/2 Gm(c,c) + 3/2 sum g^2 g^2 T - sum y^4 F + (deg . gamma) c.
Yukawa fit prescription F_theta (protocol GLS s.3): light Higgs h = cos(beta) h_u + sin(beta) h_d,
  h_u = cos(theta) phi_u + sin(theta) sigma_u, h_d = cos(theta) phi_d + sin(theta) sigma_d (sigma = colour-singlet,
  B-L direction of Sigma); third-family y_t, y_b, y_tau at m_R reproduced exactly:
  y_t = c_b (y c_th + kq s s_th), y_b = s_b (y c_th + kq s s_th) ... with kq = 1/sqrt12, kl = -3/sqrt12."""
import sys, math, json, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gls_model as gm
from betacore import yukawa_beta_matrices           # W1 (read-only)
from fastv2 import FastV2, sphere_min_lbfgs, sym_iso  # W1 (read-only)
from w1_rg import special_starts                    # W1 (read-only)

PI = math.pi; K16 = 16 * PI * PI
MR = 4.518000e13
G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}
V_EW = 174.104
YT = 0.458480                      # W1's y_3 (record two-loop SM m_t(m_R) = 79.8232 GeV over 174.104 GeV)
YB = 1.099884 / V_EW               # Test Y data vector at m_R (notes/test_y_2026-10-11/dry/ty_controls_run2_output.txt)
YTAU = 1.700188 / V_EW
KQ = 1 / math.sqrt(12.0); KL = -3 / math.sqrt(12.0)
BAND = (0.6 * MR, 1.7 * MR)
PATS = {'S': (0, 0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}

def fit_F(sin2):
    """prescription F_theta: (y, s) at m_R for sin^2(theta) = sin2; also tan(beta) and the light Higgs' y_nu."""
    th = math.asin(math.sqrt(sin2)); c, s = math.cos(th), math.sin(th)
    X = (YB - YTAU) / (KQ - KL)            # s * sin(theta) * sin(beta)
    Y = YB - KQ * X                        # y * cos(theta) * sin(beta)
    cotb = YT / YB
    sb = 1 / math.sqrt(1 + cotb**2); cb = cotb * sb
    y = Y / (c * sb); ys = X / (s * sb)
    ynu = cb * (y * c + KL * ys * s)
    chk = (cb * (y * c + KQ * ys * s) - YT, sb * (y * c + KQ * ys * s) - YB, sb * (y * c + KL * ys * s) - YTAU)
    return dict(family='F', sin2=sin2, y=y, s=ys, tanb=1 / cotb, ynu=ynu, fit_residual=max(abs(x) for x in chk))

def fit_Fp(sin2d):
    """prescription F': theta_u = 0 (h_u = phi_u, the record's m_D = m_u), sin^2(theta_d) = sin2d."""
    th = math.asin(math.sqrt(sin2d)); c, s = math.cos(th), math.sin(th)
    X = (YB - YTAU) / (KQ - KL)            # s * sin(theta_d) * sin(beta)
    Y = YB - KQ * X                        # y * cos(theta_d) * sin(beta)
    tanb = Y / (YT * c)                    # from y cos(beta) = y_t
    sb = tanb / math.sqrt(1 + tanb**2); cb = 1 / math.sqrt(1 + tanb**2)
    y = YT / cb; ys = X / (s * sb)
    ynu = cb * y
    chk = (cb * y - YT, sb * (y * c + KQ * ys * s) - YB, sb * (y * c + KL * ys * s) - YTAU)
    return dict(family="F'", sin2=sin2d, y=y, s=ys, tanb=tanb, ynu=ynu, fit_residual=max(abs(x) for x in chk))

FIT_GRID = (0.1, 0.3, 0.5, 0.7, 0.9)
def all_fits():
    return [fit_F(x) for x in FIT_GRID] + [fit_Fp(x) for x in FIT_GRID]

class GLS:
    def __init__(self, tag='sigma'):
        self.tag = tag; self.with_sigma = tag == 'sigma'
        self.M = gm.build(with_sigma=self.with_sigma); self.C = self.M.C
        d = np.load(HERE / f'gls_fit_{tag}.npz', allow_pickle=True)
        meta = json.load(open(HERE / f'gls_fit_{tag}_meta.json'))
        self.Gm = d['Gm']; self.Pm = d['Pm']; self.deg = d['deg']; self.cN = d['cN']; self.cN_RLP = d['cN_RLP']
        self.Tm = {(k[0], k[1]): v for k, v in zip(d['Tkeys'], d['Tvals'])}
        self.Fm = {tuple(k): v for k, v in zip(d['Fkeys'], d['Fvals'])}
        self.Y2 = {tuple(k.split('|')): v for k, v in meta['Y2'].items()}
        self.C2 = {tuple(k.split('|')): v for k, v in meta['C2'].items()}
        self.names = meta['structures']; self.K = self.Gm.shape[0]
        self.groups = [name for name, _ in self.C.fields]
        self.M.Ya = {}
        for s in self.M.ys:
            Y = []
            for a in range(self.C.n):
                e = np.zeros(self.C.n); e[a] = 1.0; Y.append(self.M.ys[s](e))
            self.M.Ya[s] = np.array(Y)
        self.b = self.gauge_b()
        sp = special_starts(self)            # W1's special directions (uses self.C only)
        self.sp = sp
        self.nD5 = sp['D5_R']
        self.H_D5 = np.array(self.M.B.hess(self.nD5))
        self.gD5 = np.array(self.M.B.grad(self.nD5)); self.vD5 = self.M.B.val(self.nD5)
        if self.with_sigma:
            self._sectors()

    def gauge_b(self):
        b = {}
        for f, CG in (('4', 4.0), ('L', 2.0), ('R', 2.0)):
            S2F = 3 * 2.0
            sel = np.array([{0: '4', 1: 'L', 2: 'R'}[x] for x in self.C.factor]) == f
            S2S = -np.trace(np.einsum('Aab,Abc->ac', self.C.t[sel], self.C.t[sel])) / sel.sum()
            b[f] = 11 / 3 * CG - 2 / 3 * S2F - 1 / 6 * S2S
        return b

    # ---------------- beta functions ----------------
    def beta_c(self, c, g, fam):
        bt = 0.5 * np.einsum('mkl,k,l->m', self.Gm, c, c, optimize=True)
        for (f1, f2), T in self.Tm.items():
            bt += 1.5 * g[f1]**2 * g[f2]**2 * T
        for key, F in self.Fm.items():
            bt -= sum(np.prod([cp[s] for s in key]) for cp in fam) * F
        gam = np.zeros(len(self.groups))
        for i, gname in enumerate(self.groups):
            y2 = sum(self.Y2[(gname, s)] * sum(cp[s]**2 for cp in fam) for s in self.names)
            c2 = sum(self.C2[(gname, f)] * g[f]**2 for f in ('4', 'L', 'R'))
            gam[i] = y2 - 3.0 * c2
        bt += (self.deg @ gam) * c
        return bt / K16

    def beta_gy(self, g, fam):
        dg = {f: -self.b[f] * g[f]**3 / K16 for f in g}
        C2F = gm.fermion_C2(self.M, g)
        by, res = yukawa_beta_matrices(self.M.Ya, fam, C2F)
        return dg, [{s: v / K16 for s, v in d.items()} for d in by], res

    def run_up(self, g0, fam0, Lb, mR=MR):
        nf = len(fam0); names = self.names
        def pack(g, fam): return np.array([g['4'], g['L'], g['R']] + [fam[i][s] for i in range(nf) for s in names])
        def unpack(v):
            g = {'4': v[0], 'L': v[1], 'R': v[2]}
            fam = [{s: v[3 + len(names) * i + j] for j, s in enumerate(names)} for i in range(nf)]
            return g, fam
        self.maxres = 0.0; self.maxy = 0.0
        def rhs(t, v):
            g, fam = unpack(v)
            dg, dfam, res = self.beta_gy(g, fam)
            self.maxres = max(self.maxres, res)
            return pack(dg, dfam)
        def blow(t, v):                     # stop at a Yukawa or gauge coupling of sqrt(4 pi)
            return math.sqrt(4 * PI) - np.abs(v).max()
        blow.terminal = True
        sol = solve_ivp(rhs, (math.log(mR), math.log(Lb)), pack(g0, fam0), method='RK45', rtol=1e-9, atol=1e-12,
                        dense_output=True, events=blow)
        self.unpack = unpack
        sol.admissible = sol.status == 0 and len(sol.t_events[0]) == 0
        sol.maxcoupling = float(np.abs(sol.y).max())
        return sol

    def run_down(self, sol_up, c0, Lb, mR=MR, nsave=200):
        def rhs(t, c):
            g, fam = self.unpack(sol_up.sol(t))
            return self.beta_c(c, g, fam)
        ts = np.linspace(math.log(Lb), math.log(mR), nsave)
        return solve_ivp(rhs, (math.log(Lb), math.log(mR)), c0, method='RK45', rtol=1e-9, atol=1e-13, t_eval=ts,
                         dense_output=True)

    # ---------------- GW ----------------
    def cw_AB(self, c, g, fam):
        Vpp = np.tensordot(c, self.H_D5, axes=1); ms = np.linalg.eigvalsh(Vpp)
        MV = np.linalg.eigvalsh(self.C.mass2(self.nD5, {0: g['4'], 1: g['L'], 2: g['R']}))
        mf = []
        for cp in fam:
            MF = sum(cp[s] * self.M.ys[s](self.nD5) for s in self.names)
            mf += list(np.linalg.svd(MF, compute_uv=False)**2)
        mf = np.array(mf)
        def part(m2, cst, mult):
            m2 = m2[np.abs(m2) > 1e-14]
            return mult * np.sum(m2**2), mult * np.sum(m2**2 * (np.log(np.abs(m2)) - cst))
        bS, aS = part(ms, 1.5, 1); bV, aV = part(MV, 5 / 6, 3); bF, aF = part(mf, 1.5, -2)
        Kc = 1 / (64 * PI * PI)
        return Kc * (aS + aV + aF), Kc * (bS + bV + bF), dict(B_scalar=Kc * bS, B_vector=Kc * bV, B_fermion=Kc * bF)

    def gw(self, sd, su):
        ts = sd.t; vals = np.array([sd.y[:, k] @ self.vD5 for k in range(len(ts))])
        neg = np.where(vals <= 0)[0]
        if not len(neg):
            return None
        k = neg[0]
        tstar = ts[0] if k == 0 else brentq(lambda t: sd.sol(t) @ self.vD5, ts[k], ts[k - 1], xtol=1e-12)
        cs = sd.sol(tstar); g, fam = self.unpack(su.sol(tstar))
        A, B, parts = self.cw_AB(cs, g, fam)
        out = dict(tstar=tstar, mustar=math.exp(tstar), A=A, B=B, cs=cs, Bparts=parts)
        if B > 0:
            v = math.exp(tstar) * math.exp(-A / (2 * B) - 0.25)
            M2 = self.C.mass2(v * self.nD5, {0: g['4'], 1: g['L'], 2: g['R']})
            out.update(v=v, MWR=math.sqrt(M2[18, 18]))
        return out

    # ---------------- spherical Hessian at D5 ----------------
    def sph_hess_min(self, c):
        n = self.nD5
        Vpp = np.tensordot(c, self.H_D5, axes=1); g = c @ self.gD5
        Pp = np.eye(self.C.n) - np.outer(n, n)
        Hs = Pp @ (Vpp - (g @ n) * np.eye(self.C.n)) @ Pp
        ev = np.linalg.eigvalsh(Hs)
        ev = ev[np.abs(ev) > 1e-12 * max(1.0, np.abs(ev).max())]
        return float(ev.min()) if len(ev) else 0.0

    # ---------------- sectors of the (1,2,2)+(15,2,2) block at D5 ----------------
    def _sectors(self):
        """orthonormal bases (columns, in the 64 complex coordinates z_P[0..3], z_S[0..59]) of the SU(3) x U(1)_Y
        sectors at D5 (colour 3 = lepton; doublet column a = k % 2, a = 0 up-type)."""
        def pidx(k): return k
        def sidx(A, k): return 4 + 4 * A + k
        sec = {nm: [] for nm in ('sing_up', 'sing_dn', 'LQ1_a0', 'LQ1_a1', 'LQ2_a0', 'LQ2_a1', 'oct_a0', 'oct_a1')}
        def e(i):
            v = np.zeros(64, complex); v[i] = 1.0; return v
        for k in range(4):
            a = k % 2; tagud = 'sing_up' if a == 0 else 'sing_dn'
            sec[tagud].append(e(pidx(k))); sec[tagud].append(e(sidx(14, k)))
            for A in (12, 13):
                sec[f'oct_a{a}'].append(e(sidx(A, k)))
        pairs = [(j, l) for j in range(4) for l in range(j + 1, 4)]
        for p, (j, l) in enumerate(pairs):
            Are, Aim = 2 * p, 2 * p + 1
            for k in range(4):
                a = k % 2
                if l == 3:   # Sigma[j,3] = (z_re - i z_im)/sqrt2 (quark-lepton^c), Sigma[3,j] = (z_re + i z_im)/sqrt2
                    sec[f'LQ1_a{a}'].append((e(sidx(Are, k)) + 1j * e(sidx(Aim, k))) / np.sqrt(2))
                    sec[f'LQ2_a{a}'].append((e(sidx(Are, k)) - 1j * e(sidx(Aim, k))) / np.sqrt(2))
                else:
                    sec[f'oct_a{a}'].append(e(sidx(Are, k))); sec[f'oct_a{a}'].append(e(sidx(Aim, k)))
        self.sec = {k: np.array(v).T for k, v in sec.items()}
        Q = np.concatenate(list(self.sec.values()), axis=1)
        assert Q.shape == (64, 64) and np.allclose(Q.conj().T @ Q, np.eye(64), atol=1e-12)
        o = self.C.off
        self.xi = list(range(o['P'], o['P'] + 4)) + list(range(o['S'], o['S'] + 60))
        self.yi = list(range(o['P'] + 4, o['P'] + 8)) + list(range(o['S'] + 60, o['S'] + 120))
        self.PSidx = self.xi[:4] + self.yi[:4] + self.xi[4:] + self.yi[4:]

    def analyze(self, c):
        """the (1,2,2)+(15,2,2) mass matrix at D5 per unit v^2 (V_4'' at the unit vector n_D5), by sector."""
        Vpp = np.tensordot(c, self.H_D5, axes=1)
        xi, yi = self.xi, self.yi
        Vxx = Vpp[np.ix_(xi, xi)]; Vyy = Vpp[np.ix_(yi, yi)]; Vxy = Vpp[np.ix_(xi, yi)]; Vyx = Vpp[np.ix_(yi, xi)]
        Mh = 0.5 * (Vxx + Vyy + 1j * (Vyx - Vxy))
        Mhol = 0.5 * (Vxx - Vyy - 1j * (Vxy + Vyx))
        rest = [i for i in range(self.C.n) if i not in set(self.PSidx)]
        out = dict(hol_max=float(np.abs(Mhol).max()), PS_Delta_coupling=float(np.abs(Vpp[np.ix_(self.PSidx, rest)]).max()))
        eig = {}; vec = {}
        for nm, Q in self.sec.items():
            w, U = np.linalg.eigh(Q.conj().T @ Mh @ Q); eig[nm] = w; vec[nm] = U
        offmax = 0.0
        names = list(self.sec)
        for i, a in enumerate(names):
            for b in names[i + 1:]:
                offmax = max(offmax, np.abs(self.sec[a].conj().T @ Mh @ self.sec[b]).max())
        out['off_sector_max'] = float(offmax)
        lam_up, lam_dn = float(eig['sing_up'][0]), float(eig['sing_dn'][0])
        # Sigma fraction of the lightest up / down eigenvector (basis order in the sector: P(k), S(14,k), ...)
        def sfrac(nm):
            u = vec[nm][:, 0]; Q = self.sec[nm]
            z = Q @ u
            return float(np.sum(np.abs(z[4:])**2))
        col = {nm: float(eig[nm][0]) for nm in ('LQ1_a0', 'LQ1_a1', 'LQ2_a0', 'LQ2_a1', 'oct_a0', 'oct_a1')}
        cmin_nm = min(col, key=col.get); lam_col = col[cmin_nm]
        lam_light = min(lam_up, lam_dn)
        out.update(lam_up=lam_up, lam_dn=lam_dn, Delta_ii=lam_up - lam_dn, sigma_frac_up=sfrac('sing_up'),
                   sigma_frac_dn=sfrac('sing_dn'), up_second=float(eig['sing_up'][2]), dn_second=float(eig['sing_dn'][2]),
                   coloured_min=col, lam_col=lam_col, lam_col_sector=cmin_nm, lam_light=lam_light,
                   Delta_iv=lam_col - lam_light, Delta_iv_up=lam_col - lam_up,
                   min_PS=float(min(w.min() for w in eig.values())))
        return out

    # ---------------- first-order leading log (variant V-LL) ----------------
    def leading_log(self, c0, g, fam, L):
        """c(m_R) ~ c0 - L beta(c0) with couplings held fixed (W1's iv_leading_log convention, all one-loop terms)."""
        return c0 - L * self.beta_c(c0, g, fam)

# ---------------- global minimisation with Sigma (merged dense tensors per slot type) ----------------
def dense_tensor(C, slots, spec, neps):
    ops = [C.basis[f].conj() if cj else C.basis[f] for f, cj in slots]
    lhs = spec.split('->')[0].split(',')
    subs = [L + lhs[s] for s, L in enumerate('ZYXW')] + lhs[len(slots):]
    return np.einsum(','.join(subs) + '->ZYXW', *ops, *([gm.EPS] * neps), optimize=True)

class FastVS(FastV2):
    """W1's FastV2 evaluator (val_grad, Sym^2 compression), with the per-type tensors accumulated one invariant at a
    time (the per-invariant dense cache of W1 would need ~3 GB with Sigma)."""
    def __init__(self, gls, c):
        self.C = gls.C
        types = {}
        for (slots, spec, neps, part), cm in zip(gls.M.B.terms, c):
            if cm == 0:
                continue
            T = dense_tensor(gls.C, slots, spec, neps)
            w = cm if part == 're' else -1j * cm
            if slots in types:
                types[slots] += w * T
            else:
                types[slots] = w * T
            del T
        self.items = []
        cache = {}
        for slots, T in types.items():
            if np.abs(T).max() == 0:
                continue
            same12 = slots[0] == slots[1]; same34 = slots[2] == slots[3]
            if same12: T = 0.5 * (T + T.transpose(1, 0, 2, 3))
            if same34: T = 0.5 * (T + T.transpose(0, 1, 3, 2))
            d = T.shape
            S12 = cache.setdefault(d[0], sym_iso(d[0])) if same12 else None
            S34 = cache.setdefault(d[2], sym_iso(d[2])) if same34 else None
            Tm = T.reshape(d[0] * d[1], d[2] * d[3])
            if same12: Tm = S12.T @ Tm
            if same34: Tm = Tm @ S34
            self.items.append((slots, d, same12, same34, S12, S34, Tm))
        del types

def sigma_starts(gls):
    C = gls.C; out = {}
    def S_of(T4):
        return C.assemble({'S': T4})
    from fields import SU4 as _SU4, EP as _EP
    def gen(A, k):
        return np.sqrt(2) * np.einsum('ij,ab->ijab', _SU4[A], _EP[k])
    out['Sig15_up'] = S_of(gen(14, 0)); out['Sig15_dn'] = S_of(gen(14, 1))
    out['Sig15_diag'] = S_of((gen(14, 0) + gen(14, 3)) / np.sqrt(2))
    out['Sig_oct'] = S_of(gen(12, 0))
    T = np.zeros((4, 4, 2, 2), complex); T[0, 3, 0, 0] = 1.0; out['Sig_LQ1'] = S_of(T)
    T = np.zeros((4, 4, 2, 2), complex); T[3, 0, 0, 1] = 1.0; out['Sig_LQ2'] = S_of(T)
    n = gls.nD5
    for nm in ('Sig15_up', 'Sig_LQ1', 'Sig_oct'):
        v = out[nm] / np.linalg.norm(out[nm])
        out['D5_R+' + nm] = n + 0.3 * v
    return {k: v / np.linalg.norm(v) for k, v in out.items()}

def orbit_info_S(gls, phi, tol=1e-6):
    C = gls.C
    HR = C.tensor(phi, 'R').reshape(8, 8); HL = C.tensor(phi, 'L').reshape(8, 8); P = C.tensor(phi, 'P')
    S = C.tensor(phi, 'S')
    nR, nL, nP, nS = (float(np.linalg.norm(x)) for x in (HR, HL, P, S))
    U = (C.t @ phi)
    sv = np.linalg.svd(U, compute_uv=False)
    stab = int((sv < tol * max(1.0, sv.max())).sum())
    tR = np.linalg.svd(HR, compute_uv=False); tL = np.linalg.svd(HL, compute_uv=False)
    rankR = int((tR > 1e-4 * max(tR.max(), 1e-300)).sum()); rankL = int((tL > 1e-4 * max(tL.max(), 1e-300)).sum())
    return dict(normR=nR, normL=nL, normP=nP, normS=nS, stab=stab, rankR=rankR, rankL=rankL)

def is_D5_S(info, tol=1e-5):
    big, small = (info['normR'], info['normL']) if info['normR'] >= info['normL'] else (info['normL'], info['normR'])
    rank = info['rankR'] if info['normR'] >= info['normL'] else info['rankL']
    return (small < tol * big and info['normP'] < tol * big and info['normS'] < tol * big and rank == 1
            and info['stab'] == 12)

def flat_first(gls, c, nrand=16, seed=77, gtol=1e-10, ftol=1e-14):
    """multistart L-BFGS on the unit sphere of all fields (W1's D3 settings) at the coefficient vector c."""
    fv = FastVS(gls, c)
    rng = np.random.default_rng(seed)
    starts = list(gls.sp.values()) + list(sigma_starts(gls).values()) + [rng.normal(size=gls.C.n) for _ in range(nrand)]
    pol = sphere_min_lbfgs(fv, np.array(starts), gtol=gtol, ftol=ftol)
    v, x = pol[0]
    info = orbit_info_S(gls, x)
    return dict(minV=float(v), isD5=is_D5_S(info), info=info, nstarts=len(starts),
                second=float(pol[1][0]) if len(pol) > 1 else None), fv

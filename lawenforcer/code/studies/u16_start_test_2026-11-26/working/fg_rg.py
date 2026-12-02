"""Test FG running library (GL-S gls_rg.GLS generalised to any content tag, incl. the sextet X).
Gauge one loop with the content's b; Yukawas one loop (general formula, structures f, y, s); quartics one loop on the
fitted basis. GW along any unit direction n: A, B from W1's cw_AB convention; v = mu* exp(-A/(2B) - 1/4)."""
import sys, math, json, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fg_fields as ff
import fg_model as fm
from betacore import yukawa_beta_matrices             # W1 (read-only)
from fastv2 import sphere_min_lbfgs                   # W1 (read-only)
from w1_rg import special_starts                      # W1 (read-only)
import gls_rg as gr                                   # GL-S (read-only): fits, constants, FastVS
PI = math.pi; K16 = 16 * PI * PI
MR = gr.MR; G0 = gr.G0; PATS = {'S': (0, 0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}

class FG:
    def __init__(self, tag, load_fit=True):
        self.tag = tag; self.names = list(tag)
        self.M = fm.build(tag); self.C = self.M.C; C = self.C
        self.ysn = list(self.M.ys)
        self.M.Ya = {}
        for s in self.M.ys:
            Y = []
            for a in range(C.n):
                e = np.zeros(C.n); e[a] = 1.0; Y.append(self.M.ys[s](e))
            self.M.Ya[s] = np.array(Y)
        self.b = self.gauge_b()
        self.sp = special_starts(self)
        self.nD5 = self.sp['D5_R']
        if load_fit:
            d = np.load(HERE / f'fit_{tag}.npz', allow_pickle=True)
            meta = json.load(open(HERE / f'fit_{tag}_meta.json'))
            self.Gm = d['Gm']; self.deg = d['deg']
            self.Tm = {(k[0], k[1]): v for k, v in zip(d['Tkeys'], d['Tvals'])}
            self.Fm = {tuple(k): v for k, v in zip(d['Fkeys'], d['Fvals'])}
            self.NN = {k[3:]: d[k] for k in d.files if k.startswith('NN_')}
            self.Y2 = {tuple(k.split('|')): v for k, v in meta['Y2'].items()}
            self.C2 = {tuple(k.split('|')): v for k, v in meta['C2'].items()}
            self.K = self.Gm.shape[0]
            self.groups = [name for name, _ in C.fields]

    def gauge_b(self):
        b = {}
        for f, CG in (('4', 4.0), ('L', 2.0), ('R', 2.0)):
            sel = np.array([{0: '4', 1: 'L', 2: 'R'}[x] for x in self.C.factor]) == f
            S2S = -np.trace(np.einsum('Aab,Abc->ac', self.C.t[sel], self.C.t[sel])) / sel.sum()
            b[f] = 11 / 3 * CG - 2 / 3 * 6.0 - 1 / 6 * S2S
        return b

    # ---- starts: V4 = sum_ab w[a][b] N_a N_b (N_a = |a|^2) ----
    def start(self, weights):
        """weights: dict 'ab' (a <= b in content order) -> coefficient of N_a N_b."""
        c = np.zeros(self.K)
        for k, w in weights.items():
            key = k if k in self.NN else k[::-1]
            c += w * self.NN[key]
        return c

    def norm_start(self, lam, inside, lamP=None):
        """lam (sum_{a in inside} N_a)^2 + lamP N_P^2 (if P not inside)."""
        w = {}
        ins = [a for a in self.names if a in inside]
        for i, a in enumerate(ins):
            for b in ins[i:]:
                w[a + b] = w.get(a + b, 0) + (lam if a == b else 2 * lam)
        if lamP is not None:
            w['PP'] = w.get('PP', 0) + lamP
        return self.start(w)

    def Q2_start(self, lam, signs, lamP):
        """lam (sum_a eps_a N_a)^2 + lamP N_P^2, signs: dict a -> +-1."""
        w = {}
        ins = [a for a in self.names if a in signs]
        for i, a in enumerate(ins):
            for b in ins[i:]:
                w[a + b] = w.get(a + b, 0) + lam * signs[a] * signs[b] * (1 if a == b else 2)
        w['PP'] = w.get('PP', 0) + lamP
        return self.start(w)

    # ---- running ----
    def beta_c(self, c, g, fam):
        bt = 0.5 * np.einsum('mkl,k,l->m', self.Gm, c, c, optimize=True)
        for (f1, f2), T in self.Tm.items():
            bt += 1.5 * g[f1]**2 * g[f2]**2 * T
        for key, F in self.Fm.items():
            bt -= sum(np.prod([cp[s] for s in key]) for cp in fam) * F
        gam = np.zeros(len(self.groups))
        for i, gname in enumerate(self.groups):
            y2 = sum(self.Y2[(gname, s)] * sum(cp[s]**2 for cp in fam) for s in self.ysn)
            c2 = sum(self.C2[(gname, f)] * g[f]**2 for f in ('4', 'L', 'R'))
            gam[i] = y2 - 3.0 * c2
        bt += (self.deg @ gam) * c
        return bt / K16

    def beta_gy(self, g, fam):
        dg = {f: -self.b[f] * g[f]**3 / K16 for f in g}
        by, res = yukawa_beta_matrices(self.M.Ya, fam, fm.fermion_C2(self.M, g))
        return dg, [{s: v / K16 for s, v in d.items()} for d in by], res

    def run_up(self, g0, fam0, Lb, mR=MR):
        nf = len(fam0); names = self.ysn
        def pack(g, fam): return np.array([g['4'], g['L'], g['R']] + [fam[i][s] for i in range(nf) for s in names])
        def unpack(v):
            g = {'4': v[0], 'L': v[1], 'R': v[2]}
            return g, [{s: v[3 + len(names) * i + j] for j, s in enumerate(names)} for i in range(nf)]
        self.maxres = 0.0
        def rhs(t, v):
            g, fam = unpack(v); dg, dfam, res = self.beta_gy(g, fam); self.maxres = max(self.maxres, res)
            return pack(dg, dfam)
        def blow(t, v): return math.sqrt(4 * PI) - np.abs(v).max()
        blow.terminal = True
        sol = solve_ivp(rhs, (math.log(mR), math.log(Lb)), pack(g0, fam0), method='RK45', rtol=1e-9, atol=1e-12,
                        dense_output=True, events=blow)
        self.unpack = unpack
        sol.admissible = sol.status == 0 and len(sol.t_events[0]) == 0
        return sol

    def run_down(self, sol_up, c0, Lb, mR=MR, nsave=400, tend=None):
        def rhs(t, c):
            g, fam = self.unpack(sol_up.sol(t)); return self.beta_c(c, g, fam)
        t1 = math.log(mR) if tend is None else tend
        ts = np.linspace(math.log(Lb), t1, nsave)
        return solve_ivp(rhs, (math.log(Lb), t1), c0, method='RK45', rtol=1e-9, atol=1e-13, t_eval=ts, dense_output=True)

    # ---- GW at a direction ----
    def cw_AB(self, c, g, fam, n, Hn=None):
        Hn = self.M.B.hess(n) if Hn is None else Hn
        Vpp = np.tensordot(c, Hn, axes=1); ms = np.linalg.eigvalsh(Vpp)
        MV = np.linalg.eigvalsh(self.C.mass2(n, {0: g['4'], 1: g['L'], 2: g['R']}))
        mf = []
        for cp in fam:
            MF = sum(cp[s] * self.M.ys[s](n) for s in self.ysn)
            mf += list(np.linalg.svd(MF, compute_uv=False)**2)
        mf = np.array(mf)
        def part(m2, cst, mult):
            m2 = m2[np.abs(m2) > 1e-14]
            return mult * np.sum(m2**2), mult * np.sum(m2**2 * (np.log(np.abs(m2)) - cst))
        bS, aS = part(ms, 1.5, 1); bV, aV = part(MV, 5 / 6, 3); bF, aF = part(mf, 1.5, -2)
        Kc = 1 / (64 * PI * PI)
        return Kc * (aS + aV + aF), Kc * (bS + bV + bF), dict(B_scalar=Kc * bS, B_vector=Kc * bV, B_fermion=Kc * bF)

    def first_flat_library(self, sd, lib):
        """first library direction whose V4 reaches 0 running down; returns (name, tstar) or (None, None)."""
        vals = {nm: self.M.B.val(n) for nm, n in lib.items()}
        best = (None, None)
        for nm, vn in vals.items():
            curve = sd.y.T @ vn
            neg = np.where(curve <= 0)[0]
            if not len(neg): continue
            k = neg[0]
            ts = sd.t
            tstar = ts[0] if k == 0 else brentq(lambda t: sd.sol(t) @ vn, ts[k], ts[k - 1], xtol=1e-12)
            if best[1] is None or tstar > best[1] + 1e-9:          # ties (parity images) keep the earlier entry
                best = (nm, tstar)
        return best

    def gw_at(self, sd, su, tstar, n):
        cs = sd.sol(tstar); g, fam = self.unpack(su.sol(tstar))
        A, B, parts = self.cw_AB(cs, g, fam, n)
        out = dict(tstar=tstar, mustar=math.exp(tstar), A=A, B=B, Bparts=parts, g=g)
        if B > 0:
            v = math.exp(tstar) * math.exp(-A / (2 * B) - 0.25)
            M2 = self.C.mass2(v * n, {0: g['4'], 1: g['L'], 2: g['R']})
            out.update(v=v, MWR=math.sqrt(max(M2[18, 18], 0.0)), MV_spectrum=np.sqrt(np.clip(np.linalg.eigvalsh(M2), 0, None)))
        return out

    def sph_hess_min(self, c, n):
        Vpp = np.tensordot(c, self.M.B.hess(n), axes=1); gvec = c @ self.M.B.grad(n)
        Pp = np.eye(self.C.n) - np.outer(n, n)
        Hs = Pp @ (Vpp - (gvec @ n) * np.eye(self.C.n)) @ Pp
        ev = np.linalg.eigvalsh(Hs); ev = ev[np.abs(ev) > 1e-12 * max(1.0, np.abs(ev).max())]
        return float(ev.min()) if len(ev) else 0.0, int((np.abs(np.linalg.eigvalsh(Hs)) < 1e-10).sum())

# ---------------- direction library ----------------
def sextet_dirs(C):
    out = {}
    def X(i, j):
        T = np.zeros((4, 4), complex); T[i, j] = 1; T[j, i] = -1; return T
    out['X_cl'] = C.assemble({'X': X(0, 3)})                    # colour-lepton (the 3 of SU(3) x U(1))
    out['X_cc'] = C.assemble({'X': X(0, 1)})                    # colour-colour (3bar)
    out['X_symp'] = C.assemble({'X': X(0, 1) + X(2, 3)})        # Pfaffian != 0: real SO(6) vector, stabiliser Sp(4)
    out['X_symp_c'] = C.assemble({'X': X(0, 1) + 1j * X(2, 3)})
    return {k: v / np.linalg.norm(v) for k, v in out.items()}

def sigma_dirs(C):
    out = {}
    def gen(A, k): return np.sqrt(2) * np.einsum('ij,ab->ijab', ff.SU4[A], ff.EP[k])
    def S_of(T4): return C.assemble({'S': T4})
    out['Sig15_up'] = S_of(gen(14, 0)); out['Sig15_dn'] = S_of(gen(14, 1))
    out['Sig15_diag'] = S_of((gen(14, 0) + gen(14, 3)) / np.sqrt(2))
    out['Sig_oct'] = S_of(gen(12, 0))
    T = np.zeros((4, 4, 2, 2), complex); T[0, 3, 0, 0] = 1.0; out['Sig_LQ1'] = S_of(T)
    T = np.zeros((4, 4, 2, 2), complex); T[3, 0, 0, 1] = 1.0; out['Sig_LQ2'] = S_of(T)
    return {k: v / np.linalg.norm(v) for k, v in out.items()}

def library(fgo):
    C = fgo.C
    lib = dict(fgo.sp)
    if 'X' in C.nc:
        xs = sextet_dirs(C); lib.update(xs)
        for k in ('X_cl', 'X_symp'):
            v = fgo.nD5 + 0.5 * xs[k]; lib['D5_R+' + k] = v / np.linalg.norm(v)
    if 'S' in C.nc:
        ss = sigma_dirs(C); lib.update(ss)
        for k in ('Sig15_up', 'Sig_LQ1', 'Sig_oct'):
            v = fgo.nD5 + 0.3 * ss[k]; lib['D5_R+' + k] = v / np.linalg.norm(v)
    return lib

# ---------------- global multistart ----------------
class _Shim:
    def __init__(self, fgo): self.C = fgo.C; self.M = fgo.M

def flat_first(fgo, c, nrand=16, seed=77, gtol=1e-10, ftol=1e-14, extra_starts=()):
    fv = gr.FastVS(_Shim(fgo), c)
    rng = np.random.default_rng(seed)
    starts = list(library(fgo).values()) + list(extra_starts) + [rng.normal(size=fgo.C.n) for _ in range(nrand)]
    pol = sphere_min_lbfgs(fv, np.array(starts), gtol=gtol, ftol=ftol)
    return pol

def orbit_info(fgo, phi, tol=1e-6):
    C = fgo.C; out = {}
    for nm in C.nc:
        out['norm2_' + nm] = C.norm2(phi, nm)
    U = (C.t @ phi)                                       # 21 x n
    sv = np.linalg.svd(U, compute_uv=False)
    out['stab'] = int((sv < tol * max(1.0, sv.max())).sum())
    fac = C.factor
    for f, nm in ((0, 'su4'), (1, 'su2L'), (2, 'su2R')):
        sel = fac == f
        # dim of (stab intersect factor) = dim of null space of U restricted to that factor's generators
        sv_f = np.linalg.svd(U[sel], compute_uv=False)
        out['stab_' + nm] = int(sel.sum() - (sv_f > tol * max(1.0, sv.max())).sum())
    return out

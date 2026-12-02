# Library scan of the full 1134-point grid: first-flat direction, fixed-order depth at mu*, RG-improved depth for
# c in {0.5, 1, 2, auto} in several field ranges.   usage: py -3.11 scanfull.py <worker> <nworkers> <tag> [found.pkl]
import sys, os, time, pickle, numpy as np
import dlib as D
from dlib import rge, m, MR, K64
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

LBS = [1.0e16, 3.0e16, 1.0e17, 3.0e17, 1.0e18, 2.435e18]
LAMS = [0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1.0]
FMAX = [1e-5, 1e-3, 0.03, 0.1, 0.2, 0.3, 0.4, 0.5, 0.5681]
PATS = ['S', 'H', 'D']
GRID = [(Lb, lam, pat, fm) for Lb in LBS for lam in LAMS for fm in FMAX for pat in PATS]
SCHEMES = ['0.5', '1', '2', 'auto']
RANGES = ['R1', 'R1p', 'R2', 'R3']          # phi<=Lb ; phi<=Lb & perturbative UV cut ; heaviest vector mass<=Lb ; phi<=3Lb
LAMBAR_MAX = 0.3
CPERT = 10.0

class Library:
    def __init__(self, extra=None):
        d = D.base_library()
        if extra:
            for k, v in extra.items(): d[k] = D.unit(v)
        q = D._load_q()
        rng = np.random.default_rng(1); ctest = q['Qb'] @ rng.normal(size=q['Qb'].shape[1])
        Ptest = D.QPot(ctest, [1.0, 0.7, 0.3, 0.2, 0.5, 0.4])
        names = []; X = []; fps = []
        for k, x in d.items():
            sp = Ptest.spectra(x)
            fp = np.concatenate([np.sort(sp['wS']), sp['wV'], np.sort(np.concatenate([e[0] for e in sp['fe']]))])
            dup = any(np.max(np.abs(fp-f0)) < 1e-7 for f0 in fps)
            if dup and not k.startswith('D5'): continue
            names.append(k); X.append(x); fps.append(fp)
        self.names = names; self.X = np.array(X); n = len(names)
        self.isD5 = np.array([bool(rge.is_D5(x)) for x in self.X])
        self.IV = rge.ivals(self.X)                                   # (n,37)
        Qj = []
        Dm = q['D']
        import scipy.sparse as sp_
        self.Hn = np.zeros((n, Dm.shape[1], 128, 128))
        for j in range(Dm.shape[1]):
            Q = sp_.csr_matrix((Dm[:, j], q['cols'], q['indptr']), shape=(128*128, 128*128))
            for i in range(n):
                self.Hn[i, j] = (Q @ np.outer(self.X[i], self.X[i]).ravel()).reshape(128, 128)
        self.Gram = np.zeros((n, 21, 21)); self.A0 = np.zeros((n, 16, 16), complex); self.B0 = np.zeros((n, 16, 16), complex)
        for i in range(n):
            Vm = D.THS @ self.X[i]; self.Gram[i] = Vm @ Vm.T
            self.A0[i] = np.tensordot(self.X[i], D._YA, axes=(0, 0)); self.B0[i] = np.tensordot(self.X[i], D._YB, axes=(0, 0))
        self.wA = np.array([np.linalg.eigvalsh(a @ a.conj().T) for a in self.A0])
        self.desc = [D.cls_str(x) for x in self.X]
        rr = np.random.default_rng(77); R = rr.normal(size=(4000, 128)); R /= np.linalg.norm(R, axis=1)[:, None]
        self.mbar = rge.ivals(R).mean(axis=0)                           # sphere average of the invariants
    def tables(self, fl, tg):
        """A, B, max vector mass^2 for every library direction on the scale grid tg."""
        q = D._load_q()
        C = np.array([fl.c(t) for t in tg]); U = np.array([fl.u(t) for t in tg])
        a = C @ q['Qb']
        n = len(self.names); nt = len(tg)
        A = np.zeros((n, nt)); B = np.zeros((n, nt)); M2 = np.zeros((n, nt))
        gv = np.where(D.IS4[None, :], U[:, 0:1], U[:, 1:2])                    # (nt,21)
        def acc(w, k):
            aw = np.where(np.abs(w) > 1e-13, np.abs(w), 1.0)
            return np.sum(w**2*(np.log(aw)-k), axis=-1), np.sum(w**2, axis=-1)
        for i in range(n):
            wS = np.linalg.eigvalsh(np.tensordot(a, self.Hn[i], axes=(1, 0)))
            wV = np.linalg.eigvalsh(gv[:, :, None]*self.Gram[i][None]*gv[:, None, :])
            M3 = U[:, 4][:, None, None]*self.A0[i][None]+U[:, 5][:, None, None]*self.B0[i][None]
            w3 = np.linalg.eigvalsh(M3 @ np.conj(np.transpose(M3, (0, 2, 1))))
            w12 = np.concatenate([U[:, 2:3]**2*self.wA[i][None], U[:, 3:4]**2*self.wA[i][None]], axis=1)
            aS, bS = acc(wS, 1.5); aV, bV = acc(wV, 5/6); a3, b3 = acc(w3, 1.5); a12, b12 = acc(w12, 1.5)
            A[i] = (aS+3*aV-2*(a3+a12))/K64; B[i] = (bS+3*bV-2*(b3+b12))/K64; M2[i] = wV[:, -1]
        return A, B, M2

def first_flat(fl, lib):
    ts = np.arange(fl.tb, fl.t_bot, -0.01)
    vals = lib.IV @ fl.sd.sol(ts)                                        # (n, nt)
    mn = vals.min(axis=0)
    idx = np.where(mn <= 0)[0]
    if len(idx) == 0: return None, None
    i = idx[0]
    if i == 0: return ts[0], int(np.argmin(vals[:, 0]))
    best = (-np.inf, None)
    for j in range(len(lib.names)):
        if vals[j, i-1] > 0 and vals[j, i] <= 0:
            tz = brentq(lambda tt: lib.IV[j] @ fl.c(tt), ts[i], ts[i-1], xtol=1e-12)
            if tz > best[0]: best = (tz, j)
    return best

def analyse(Lb, lam, pat, fm, lib, full=False):
    fl = D.Flow(Lb, lam, D.pattern(pat, fm), t_lo=-4.0)
    out = dict(key=(Lb, lam, pat, fm), tb=fl.tb)
    ts, jf = first_flat(fl, lib)
    if ts is None: out['fail'] = 'no crossing'; return out
    out.update(t_star=ts, mu_star=MR*np.exp(ts), first=lib.names[jf], first_D5=bool(lib.isD5[jf]))
    # perturbative scale window (max|c| <= CPERT)
    tt = np.arange(fl.tb, fl.t_top, 0.01); cm = np.max(np.abs(fl.sup.sol(tt)), axis=0)
    bad = np.where(cm > CPERT)[0]; t_hi = (tt[bad[0]-1] if len(bad) else fl.t_top)-1e-9
    tt = np.arange(fl.tb, fl.t_bot, -0.01); cm = np.max(np.abs(fl.sd.sol(tt)), axis=0)
    bad = np.where(cm > CPERT)[0]; t_floor = (tt[bad[0]-1] if len(bad) else fl.t_bot)+1e-9
    t_lo = max(t_floor, ts-3.0)
    out.update(t_hi=t_hi, t_lo=t_lo, t_floor=t_floor)
    ng = int(np.ceil((t_hi-t_lo)/0.1))+1
    tg = np.linspace(t_lo, t_hi, ng)
    A, B, M2 = lib.tables(fl, tg)
    tf = np.linspace(t_lo, t_hi, int((t_hi-t_lo)/0.004)+2)
    Cf = np.where(tf[None, :] <= fl.tb, fl.sd.sol(np.minimum(tf, fl.tb)), fl.sup.sol(np.maximum(tf, fl.tb)))
    V4 = lib.IV @ Cf
    Af = CubicSpline(tg, A, axis=1)(tf); Bf = CubicSpline(tg, B, axis=1)(tf); M2f = CubicSpline(tg, M2, axis=1)(tf)
    lambar = 4*(lib.mbar @ Cf)
    # perturbative UV cut per scheme: generic-direction (O(128) estimate with lambar) one-loop term <= HALF the tree term, and 1.72*lambar <= 1
    t_pert = {}
    with np.errstate(all='ignore'):
        for sch in SCHEMES:
            lc2 = 0.0 if sch == 'auto' else np.log(float(sch)**2)
            dlt = (127*lambar**2*(np.log(np.abs(lambar))-1.5-lc2)+9*lambar**2*(np.log(np.abs(3*lambar))-1.5-lc2))/K64
            badm = (lambar > 1/1.72) if sch == 'auto' else ((np.abs(dlt) > 0.5*np.abs(lambar)/4) | (lambar > 1/1.72))
            up = np.where((tf > ts) & badm)[0]
            t_pert[sch] = tf[up[0]] if len(up) else np.inf
    out['t_pert'] = t_pert; out['lambar_b'] = float(4*(lib.mbar @ fl.c0))
    iD = int(np.where(lib.isD5)[0][0])
    # fixed order at mu*
    v = lib.IV @ fl.c(ts); a_ = CubicSpline(tg, A, axis=1)(ts); b_ = CubicSpline(tg, B, axis=1)(ts)
    with np.errstate(all='ignore'):
        lnphi0 = ts+0.5*(-0.5-(v+a_)/b_)
        dep = np.where(b_ > 0, -(b_/2)*np.exp(4*(lnphi0-fl.tb)), np.nan)          # V_min in units Lb^4 (unrestricted)
        depR1 = np.where(lnphi0 <= fl.tb, dep, v+a_+b_*2*(fl.tb-ts))
    jw = int(np.nanargmin(dep)); jw1 = int(np.nanargmin(depR1))
    non = np.where(~lib.isD5)[0]
    out['fo'] = dict(win=lib.names[jw], win_D5=bool(lib.isD5[jw]), V_win=dep[jw], lnphi_win=lnphi0[jw]-fl.tb, V_D5=dep[iD], lnphi_D5=lnphi0[iD]-fl.tb,
                     B_D5=b_[iD], A_D5=a_[iD], best_non=lib.names[non[int(np.nanargmin(dep[non]))]], V_non=float(np.nanmin(dep[non])),
                     winR1=lib.names[jw1], winR1_D5=bool(lib.isD5[jw1]), V_winR1=depR1[jw1], V_D5R1=depR1[iD], D5_interior_R1=bool(lnphi0[iD] <= fl.tb))
    res = {}
    for sch in SCHEMES:
        with np.errstate(all='ignore'):
            if sch == 'auto':
                lnphi = np.where(Bf > 0, tf[None, :]-Af/(2*Bf), np.nan); W = V4
            else:
                c = float(sch); lnphi = np.broadcast_to(tf[None, :]-np.log(c), V4.shape); W = V4+Af-Bf*np.log(c**2)
            Vh = np.exp(4*(lnphi-fl.tb))*W
            for rg_ in RANGES:
                if rg_ == 'R1': lim = np.full(V4.shape, fl.tb); mask = lnphi <= lim
                elif rg_ == 'R1p': lim = np.full(V4.shape, fl.tb); mask = (lnphi <= lim) & (tf[None, :] <= t_pert[sch])
                elif rg_ == 'R3': lim = np.full(V4.shape, fl.tb+np.log(3.0)); mask = lnphi <= lim
                else: lim = fl.tb-0.5*np.log(np.maximum(M2f, 1e-300)); mask = lnphi <= lim
                Vm = np.where(mask & np.isfinite(Vh), Vh, np.inf)
                im = np.argmin(Vm, axis=1); rows = np.arange(len(im))
                vmin = Vm[rows, im]; lp = lnphi[rows, im]
                # interior: the masked point with the largest phi is not the minimiser
                lpmax = np.nanmax(np.where(mask, lnphi, -np.inf), axis=1)
                interior = (lp < lpmax-0.006) & (vmin < 0)
                j = int(np.argmin(vmin)); jn = non[int(np.argmin(vmin[non]))]
                res[(sch, rg_)] = dict(win=lib.names[j], win_D5=bool(lib.isD5[j]), V_win=float(vmin[j]), lnphi_win=float(lp[j]-fl.tb), int_win=bool(interior[j]),
                                       t_win=float(tf[im[j]]), W_win=float(W[j, im[j]]), B_win=float(Bf[j, im[j]]), lambar_win=float(lambar[im[j]]), m2max_win=float(M2f[j, im[j]]), m2max_D5=float(M2f[iD, im[iD]]),
                                       V_D5=float(vmin[iD]), lnphi_D5=float(lp[iD]-fl.tb), int_D5=bool(interior[iD]), t_D5=float(tf[im[iD]]), B_D5=float(Bf[iD, im[iD]]),
                                       non=lib.names[jn], V_non=float(vmin[jn]), lnphi_non=float(lp[jn]-fl.tb), int_non=bool(interior[jn]), t_non=float(tf[im[jn]]))
                # deepest INTERIOR local minimum in phi (strict), per direction
                loc = np.zeros(Vm.shape, bool)
                loc[:, 1:-1] = (Vm[:, 1:-1] < Vm[:, :-2]) & (Vm[:, 1:-1] <= Vm[:, 2:]) & np.isfinite(Vm[:, 2:]) & np.isfinite(Vm[:, :-2]) & (Vm[:, 1:-1] < 0)
                Vl = np.where(loc, Vm, np.inf); il = np.argmin(Vl, axis=1); vl = Vl[rows, il]; lpl = lnphi[rows, il]
                ji = int(np.argmin(vl)); jni = non[int(np.argmin(vl[non]))]
                res[(sch, rg_)]['imin'] = dict(win=lib.names[ji] if np.isfinite(vl[ji]) else None, win_D5=bool(lib.isD5[ji]) and bool(np.isfinite(vl[ji])), V_win=float(vl[ji]), lnphi_win=float(lpl[ji]-fl.tb),
                                              V_D5=float(vl[iD]), lnphi_D5=float(lpl[iD]-fl.tb), t_D5=float(tf[il[iD]]), m2max_D5=float(M2f[iD, il[iD]]), B_D5=float(Bf[iD, il[iD]]),
                                              non=lib.names[jni], V_non=float(vl[jni]), lnphi_non=float(lpl[jni]-fl.tb))
                if full: res[(sch, rg_)]['all'] = (vmin.copy(), lp-fl.tb, interior.copy(), vl.copy(), lpl-fl.tb)
    out['rg'] = res
    u = fl.u(ts); out['u_star'] = u
    if full: out['aux'] = dict(tf=tf, V4=V4, Af=Af, Bf=Bf, M2f=M2f, lambar=lambar, tg=tg)
    return out

if __name__ == '__main__':
    w, nw, tag = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    extra = pickle.load(open(sys.argv[4], 'rb')) if len(sys.argv) > 4 else None
    t0 = time.time(); lib = Library(extra)
    print("library: %d directions (%d on the D5 orbit)  %.0fs" % (len(lib.names), lib.isD5.sum(), time.time()-t0), flush=True)
    outs = []
    for i, key in enumerate(GRID):
        if i % nw != w: continue
        t1 = time.time()
        try:
            o = analyse(*key, lib)
        except Exception as e:
            o = dict(key=key, fail=repr(e))
        outs.append(o)
        if 'rg' in o:
            r = o['rg'][('1', 'R1')]
            print("%4d %s  mu*/Lb=%.3e first=%s | fo: %s | c=1 R1: %s (V=%.3e, phi/Lb=%.3f, int=%s) D5 V=%.3e  [%.1fs]" % (
                i, key, np.exp(o['t_star']-o['tb']), 'D5' if o['first_D5'] else o['first'], 'D5' if o['fo']['win_D5'] else o['fo']['win'],
                'D5' if r['win_D5'] else r['win'], r['V_win'], np.exp(r['lnphi_win']), r['int_win'], r['V_D5'], time.time()-t1), flush=True)
        else:
            print("%4d %s FAIL %s" % (i, key, o.get('fail')), flush=True)
        if len(outs) % 20 == 0: pickle.dump(outs, open('scan_%s_w%d.pkl' % (tag, w), 'wb'))
    pickle.dump(outs, open('scan_%s_w%d.pkl' % (tag, w), 'wb'))
    print("DONE %.0fs" % (time.time()-t0), flush=True)

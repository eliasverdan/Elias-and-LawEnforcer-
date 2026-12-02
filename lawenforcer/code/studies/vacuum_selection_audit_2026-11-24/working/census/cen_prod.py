"""cen_prod.py -- product groups, one coupling per factor.

V = V_1 (x) V_2 (x) ... (U(1) factors act by a charge).  Generators g_A T_a^(A);  F = sum over all pairs of generators
  F = <Omega^2> + (1/4) sum_A g_A^2 C_A <Omega_A>,   Omega = sum_A Omega_A,  Omega_A = g_A^2 sum_{a in A} T_a (x) T_a  (= g_A^2 Omega_A^0).
The Omega_A commute, so Psi = H (x) H is decomposed in their JOINT eigenspaces (labels w = (w_1, ..., w_m) at unit couplings):
  F = sum_R k_R(g) p_R,   k_R(g) = (sum_A g_A^2 w_A)^2 + (1/4) sum_A g_A^4 C_A w_A.
The weights p_R (and the t-channel weights q_S) do not depend on the couplings; only k does.  LP as in cen_core.span_lp.
"""
import json, os, sys, time
import numpy as np
import scipy.sparse as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cen_lie import group, build_rep
from cen_core import Engine, spectral, span_lp, spectrum_string, real_structure

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cen_results')


class Product:
    def __init__(self, factors, name):
        """factors: list of ('A', n, lam) simple factors or ('U1', charge)."""
        self.name = name
        reps = []
        for fct in factors:
            if fct[0] == 'U1':
                reps.append(None)
            else:
                reps.append(build_rep(group(fct[0], fct[1]), fct[2]))
        dims = [r['d'] if r is not None else 1 for r in reps]
        self.d = int(np.prod(dims))
        self.factors = factors
        self.Tfac, self.CA = [], []
        for i, (fct, r) in enumerate(zip(factors, reps)):
            if r is None:
                self.Tfac.append([sp.identity(self.d, dtype=complex, format='csr') * fct[1]])
                self.CA.append(0.0)
                continue
            Ts = []
            for T in r['Ts']:
                M = sp.identity(1, dtype=complex, format='csr')
                for j, dj in enumerate(dims):
                    M = sp.kron(M, T if j == i else sp.identity(dj, dtype=complex), format='csr')
                Ts.append(M)
            self.Tfac.append(Ts)
            self.CA.append(float(r['rs'].CA))
        hw = np.ones(1, complex)
        for r, dj in zip(reps, dims):
            hw = np.kron(hw, r['hw'] if r is not None else np.ones(1))
        self.hw = hw
        self.eng_fac = [Engine(Ts) for Ts in self.Tfac]
        self.m = len(factors)
        self.cgen = np.array([1.0, 0.6180339887, 0.3819660113, 0.2360679775])[:self.m] * np.array([1.0, 1.31, 1.77, 2.03])[:self.m]

    def engine(self, g2, real_U=None):
        Ts = []
        for A in range(self.m):
            Ts += [np.sqrt(g2[A]) * T for T in self.Tfac[A]]
        if real_U is not None:
            U = real_U
            return Engine([1j * np.imag(U.conj().T @ (T @ U)) for T in Ts], real=True)
        return Engine(Ts)

    # joint spectral measure
    def joint(self, X0, chan, engs=None):
        engs = engs or self.eng_fac
        ops = [(e.op_s if chan == 's' else e.op_t) for e in engs]
        c = self.cgen
        op = lambda X: sum(ci * o(X) for ci, o in zip(c, ops))
        w, wt, (basis, Uk) = spectral(op, X0)
        out = []
        for j in range(len(w)):
            if wt[j] < 1e-10:
                continue
            R = sum(Uk[i, j] * basis[i] for i in range(len(basis)))
            wA = [float(np.real(np.vdot(R, o(R)))) for o in ops]
            out.append((tuple(np.round(wA, 7)), wt[j]))
        return out

    def collect(self, Hs, real=False, engs=None):
        raw_s, raw_t = [], []
        for H in Hs:
            H = H / np.linalg.norm(H)
            raw_s.append(self.joint(np.outer(H, H), 's', engs))
            if not real:
                raw_t.append(self.joint(np.outer(H, H.conj()), 't', engs))

        def table(raw):
            labels = []
            for lst in raw:
                for lab, x in lst:
                    if not any(np.allclose(lab, l2, atol=1e-5) for l2 in labels):
                        labels.append(lab)
            labels.sort()
            Z = np.zeros((len(raw), len(labels)))
            for i, lst in enumerate(raw):
                for lab, x in lst:
                    j = next(jj for jj, l2 in enumerate(labels) if np.allclose(lab, l2, atol=1e-5))
                    Z[i, j] += x
            return labels, Z
        ls, P = table(raw_s)
        if real:
            return ls, P, None, None
        lt, Q = table(raw_t)
        return ls, P, lt, Q

    def kvec(self, labels, g2):
        g2 = np.asarray(g2, float)
        W = np.array(labels)                                         # (nR, m)
        tot = W @ g2
        return tot ** 2 + 0.25 * (W * (g2 ** 2 * np.array(self.CA))[None, :]).sum(axis=1)


def samples(d, n, rng, real, special):
    Hs = []
    for i in range(n):
        H = rng.normal(size=d) + (0 if real else 1j * rng.normal(size=d))
        if i % 3 == 1:
            mask = rng.random(d) < min(1.0, 3.0 / d)
            mask[rng.integers(d)] = True
            H = H * mask
        if i % 3 == 2 and special is not None:
            H = special + rng.choice([0.05, 0.3, 1.0]) * H / np.linalg.norm(H)
        Hs.append(H / np.linalg.norm(H))
    return Hs


def scan(prod, g2_of_t, tvals, log, nstart=16, real=False, ref=None, ms_tvals=None, extra=14, label_extra=''):
    """LP bound, Casimir verdict and multistart as functions of the coupling parameter t."""
    rng = np.random.default_rng(7)
    d = prod.d
    U = None
    engs = None
    if real:
        e1 = prod.engine([1.0] * prod.m)
        CVtot = float(np.real(np.vdot(prod.hw, sum((T @ (T @ prod.hw)) for T in e1.Ts))))
        U, S, err = real_structure(e1, CVtot)
        engs = [Engine([1j * np.imag(U.conj().T @ (T @ U)) for T in Ts], real=True) for Ts in prod.Tfac]
        ref = 2 * np.real(U.conj().T @ prod.hw); ref /= np.linalg.norm(ref)
        log(f'   real field: real-structure error {err:.1e}; reference vector = real part of the highest-weight vector')
    elif ref is None:
        ref = prod.hw
    gen = [rng.normal(size=d) + (0 if real else 1j * rng.normal(size=d)) for _ in range(3)]
    ls, P0, lt, Q0 = prod.collect(gen, real, engs)
    nsamp = len(ls) + (0 if real else len(lt)) + extra
    Hs = gen + samples(d, nsamp, rng, real, ref)
    ls, P, lt, Q = prod.collect(Hs, real, engs)
    Z = P if real else np.hstack([P, Q])
    ns = len(ls)
    log(f'   joint s-channel components (w_A at unit couplings): {[tuple(float(x) for x in l) for l in ls]}')
    if not real:
        log(f'   joint t-channel components: {[tuple(float(x) for x in l) for l in lt]}')
    # p at the reference vector
    lref, Pref, _, _ = prod.collect([ref], real, engs)
    pref = np.zeros(ns)
    for lab, x in zip(lref, Pref[0]):
        j = next(jj for jj, l2 in enumerate(ls) if np.allclose(lab, l2, atol=1e-5))
        pref[j] = x
    top = int(np.argmax(pref))
    log(f'   p(reference) = {np.round(pref, 6).tolist()}')
    rows = []
    for t in tvals:
        g2 = g2_of_t(t)
        k = prod.kvec(ls, g2)
        eng = prod.engine(g2, U)
        Fs = np.array([eng.F(H) for H in Hs])
        resF = float(np.abs(P @ k - Fs).max())
        Fref = eng.F(ref)
        c = np.concatenate([k, np.zeros(Z.shape[1] - ns)])
        lp, zstar, mult, r, smin, gap = span_lp(Z, c)
        cas = bool(k[top] >= k.max() - 1e-9 * max(1, abs(k).max())) and abs(pref[top] - 1) < 1e-9
        row = dict(t=float(t), F_ref=float(Fref), lp=float(lp), lp_ratio=float(lp / Fref), casimir=cas, resF=resF, rank=r)
        if ms_tvals is not None and any(abs(t - x) < 1e-12 for x in ms_tvals):
            ms = eng.maximise(nstart=nstart, seeds=[ref] * 3)
            Hm = ms[0][1]
            M = eng.M(Hm)
            spec, nzero = spectrum_string(M)
            specr, nzr = spectrum_string(eng.M(ref))
            row.update(ms_max=float(ms[0][0]), ms_ratio=float(ms[0][0] / Fref), max_spec=spec, max_unbroken=nzero,
                       ref_spec=specr, ref_unbroken=nzr, ms_ends=sorted(set(np.round([m[0] for m in ms], 6).tolist()), reverse=True)[:5])
            row['maxvec'] = [[float(np.real(x)), float(np.imag(x))] for x in Hm] if d <= 30 else None
        rows.append(row)
        msg = f'   t = {t:8.4f}: F(ref) = {Fref:11.6f}  LP/F(ref) = {lp / Fref:.6f}  Casimir {"HOLDS" if cas else "fails"}  (F = k.p resid {resF:.0e}, span rank {r})'
        if 'ms_max' in row:
            msg += (f'\n        multistart max/F(ref) = {row["ms_ratio"]:.8f}; ref: unbroken {row["ref_unbroken"]}, masses {row["ref_spec"]};'
                    f'\n        max: unbroken {row["max_unbroken"]}, masses {row["max_spec"]}; ends {row["ms_ends"]}')
        log(msg)
    return dict(labels_s=[list(map(float, l)) for l in ls], labels_t=(None if real else [list(map(float, l)) for l in lt]),
                p_ref=pref.tolist(), rows=rows, Z=Z, ls=ls, top=top)


def bisect_threshold(prod, res, g2_of_t, lo, hi, tol=1e-6):
    """largest t in [lo, hi] with LP = F(ref), assuming it holds at lo and fails at hi."""
    Z, ls, top = res['Z'], res['ls'], res['top']
    ns = len(ls)

    def tight(t):
        k = prod.kvec(ls, g2_of_t(t))
        c = np.concatenate([k, np.zeros(Z.shape[1] - ns)])
        lp = span_lp(Z, c)[0]
        return lp <= k[top] * (1 + 1e-9)
    if not tight(lo) or tight(hi):
        return None
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        if tight(mid):
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


if __name__ == '__main__':
    lines = []

    def log(s):
        lines.append(s)
        print(s, flush=True)
    results = {}
    which = sys.argv[1:] or ['ps10', 'ps4', 'lr', 'flip', 'trin', 'ps15']
    t0 = time.time()
    if 'ps10' in which:
        log('=== Pati-Salam (10,1,3): SU(4) x SU(2)_R, t = g_R^2/g_4^2 (SU(2)_L acts trivially) ===')
        pr = Product([('A', 3, (2, 0, 0)), ('A', 1, (2,))], 'PS (10,1,3)')
        g = lambda t: [1.0, t]
        tv = [0.05, 0.25, 0.5, 0.906, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 5.5, 5.9, 6.0, 6.1, 7.0, 10.0]
        res = scan(pr, g, tv, log, nstart=20, ms_tvals=[0.25, 0.906, 2.0, 4.0, 5.5, 5.9, 6.1, 7.0, 10.0])
        ok = [r['t'] for r in res['rows'] if r['lp_ratio'] <= 1 + 1e-8]
        log(f'   LP proves hw at t in {ok}')
        if ok and max(ok) < 10:
            th = bisect_threshold(pr, res, g, max(ok), min(r['t'] for r in res['rows'] if r['t'] > max(ok)))
            log(f'   LP-proof threshold (upper): t = {th}')
            res['lp_upper'] = th
        if ok and min(ok) > 0.05:
            pass
        th = None
        # lower end: check tiny t
        for tt in (1e-3, 1e-2):
            k = pr.kvec(res['ls'], g(tt)); c = np.concatenate([k, np.zeros(res['Z'].shape[1] - len(k))])
            log(f'   t = {tt}: LP/F(hw) = {span_lp(res["Z"], c)[0] / k[res["top"]]:.8f}')
        cas = [r['t'] for r in res['rows'] if r['casimir']]
        log(f'   Casimir criterion holds at t in {cas}')
        res.pop('Z'); res.pop('ls'); results['ps10'] = res
    if 'ps4' in which:
        log('=== Pati-Salam (4,1,2): SU(4) x SU(2)_R, t = g_R^2/g_4^2 ===')
        pr = Product([('A', 3, (1, 0, 0)), ('A', 1, (1,))], 'PS (4,1,2)')
        g = lambda t: [1.0, t]
        tv = [0.05, 0.25, 0.5, 0.906, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 10.0, 30.0]
        res = scan(pr, g, tv, log, nstart=20, ms_tvals=tv)
        # rank-2 comparison vector: (e1 x u1 + e2 x u2)/sqrt2
        r2 = np.zeros(8, complex); r2[0] = 1; r2[3] = 1; r2 /= np.sqrt(2)
        for t in tv:
            eng = pr.engine(g(t))
            spec, nz = spectrum_string(eng.M(r2))
            log(f'   t = {t:8.4f}: rank-2 vector F/F(hw) = {eng.F(r2) / eng.F(pr.hw):.6f}  unbroken {nz}  masses {spec}')
        res.pop('Z'); res.pop('ls'); results['ps4'] = res
    if 'lr' in which:
        log('=== Left-right: SU(2)_R x U(1)_{B-L}, triplet with charge; t = g_BL^2 Q^2 / g_R^2 (Q = generator eigenvalue) ===')
        pr = Product([('A', 1, (2,)), ('U1', 1.0)], 'LR triplet')
        g = lambda t: [1.0, t]
        tv = [0.0, 0.1, 0.25, 0.5, 1.0, 2.0, 4.0, 10.0]
        res = scan(pr, g, tv, log, nstart=20, ms_tvals=tv)
        res.pop('Z'); res.pop('ls'); results['lr'] = res
    if 'flip' in which:
        log('=== Flipped SU(5) x U(1): (10, q); t = g_X^2 q^2 / g_5^2 ===')
        pr = Product([('A', 4, (0, 1, 0, 0)), ('U1', 1.0)], 'flipped 10')
        g = lambda t: [1.0, t]
        tv = [0.0, 0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 4.0, 10.0]
        res = scan(pr, g, tv, log, nstart=20, ms_tvals=tv)
        res.pop('Z'); res.pop('ls'); results['flip'] = res
    if 'trin' in which:
        log('=== Trinification: SU(3)_L x SU(3)_R, (3, 3bar); t = g_R^2/g_L^2 ===')
        pr = Product([('A', 2, (1, 0)), ('A', 2, (0, 1))], 'trinification (3,3bar)')
        g = lambda t: [1.0, t]
        tv = [0.1, 0.25, 0.5, 1.0, 2.0, 4.0, 10.0]
        res = scan(pr, g, tv, log, nstart=20, ms_tvals=tv)
        res.pop('Z'); res.pop('ls'); results['trin'] = res
    if 'ps15' in which:
        log('=== Pati-Salam (15,2,2): SU(4) x SU(2)_L x SU(2)_R, g_L = g_R, t = g_2^2/g_4^2; complex field ===')
        pr = Product([('A', 3, (1, 0, 1)), ('A', 1, (1,)), ('A', 1, (1,))], 'PS (15,2,2)')
        g = lambda t: [1.0, t, t]
        tv = [0.25, 0.906, 1.0, 3.0, 5.9, 10.0]
        res = scan(pr, g, tv, log, nstart=14, ms_tvals=tv, extra=10)
        res.pop('Z'); res.pop('ls'); results['ps15'] = res
        log('=== Pati-Salam (15,2,2), real field ===')
        res = scan(pr, g, tv, log, nstart=14, ms_tvals=tv, real=True, extra=10)
        res.pop('Z'); res.pop('ls'); results['ps15_real'] = res
    log(f'done in {time.time() - t0:.0f}s')
    with open(os.path.join(OUT, 'product_' + '_'.join(which) + '.json'), 'w') as fh:
        json.dump(results, fh, indent=1, default=str)

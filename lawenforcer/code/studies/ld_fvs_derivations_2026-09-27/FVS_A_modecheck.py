"""FVS_A_modecheck.py -- gauge-free test that the predicted scalar-sector masses are exact solutions of ALL the
linearised field equations (every component of E_MN = R_MN - Tbar_MN and of both Maxwell equations).

For a harmonic Y = Y_k(y) Y_l(z) and a trial 4D mass m2, take the plane wave e^{kappa.x} with kappa^2 = m2 and the span
of ALL scalar-sector field structures (no gauge fixing):
   h_mn = eta_mn Y, kappa_m kappa_n Y ; h_{m a_i} = kappa_m d_a Y ; h_{a_i b_i} = g Y, nabla_(a nabla_b) Y ;
   h_{a_i b_j} = nabla_a nabla_b Y ; B_i = eps^g_{..} nabla_g Y      (each times e^{kappa.x})
Each structure's linearised equations are evaluated exactly (complex step, FVS_A_numcheck machinery) at two random
points; the columns are stacked and the singular values of the resulting matrix computed.  Linearised gauge
transformations lie in this span for every kappa, giving N_gauge = 1 + #(non-constant sphere factors) null vectors.
A physical mode at m2 adds one more.  So: #(null singular values) = N_gauge + multiplicity at the predicted m2, and
= N_gauge at a control value of m2 that is not in the spectrum.
Evaluated at: a toy system (p=3, n=(3,2)), and our system ONLY at the comparison points rho = 0.77.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
import sys, itertools, math, time
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
import sympy as sp
import mpmath as mp

DEL = 1e-30
mp.mp.dps = 50
HST = mp.mpf('1e-15')


def say(*a):
    print(' '.join(str(x) for x in a), flush=True)


def perm_parity(seq):
    seq = list(seq); s = 1
    for i in range(len(seq)):
        while seq[i] != i:
            j = seq[i]; seq[i], seq[j] = seq[j], seq[i]; s = -s
    return s


class System:
    def __init__(self, p, ns, R2s, ks, kap):
        self.p, self.ns, self.ks = p, ns, ks
        n1, n2 = ns
        self.D = D = p + n1 + n2
        self.xs = sp.symbols('x0:%d' % p); self.ys = sp.symbols('y0:%d' % n1); self.zs = sp.symbols('z0:%d' % n2)
        self.X = X = list(self.xs) + list(self.ys) + list(self.zs)
        self.ix = list(range(p)); self.iy = list(range(p, p + n1)); self.iz = list(range(p + n1, D))
        R = [sp.sqrt(sp.nsimplify(R2s[0])), sp.sqrt(sp.nsimplify(R2s[1]))]
        self.c2 = [2.0 * (n1 - 1) / R2s[0], 2.0 * (n2 - 1) / R2s[1]]
        self.c = [math.sqrt(v) for v in self.c2]
        self.Lam = sum((n - 1) * cc / 4.0 for n, cc in zip(ns, self.c2))
        ry = sum(v ** 2 for v in self.ys); rz = sum(v ** 2 for v in self.zs)
        self.Om = Om = [2 * R[0] / (1 + ry), 2 * R[1] / (1 + rz)]
        u = [R[0] * 2 * v / (1 + ry) for v in self.ys] + [R[0] * (1 - ry) / (1 + ry)]
        w = [R[1] * 2 * v / (1 + rz) for v in self.zs] + [R[1] * (1 - rz) / (1 + rz)]

        def harm(e, k):
            if k == 0: return sp.Integer(1)
            if k == 1: return e[0] + sp.Rational(3, 7) * e[1]
            if k == 2: return e[0] * e[1] + sp.Rational(2, 5) * (e[2] ** 2 - e[-1] ** 2)
            if k == 3: return e[0] * e[1] * e[2] + sp.Rational(1, 3) * e[0] * (e[0] ** 2 - 3 * e[-1] ** 2)
            if k == 4: return e[0] * e[1] * e[2] * e[3] + sp.Rational(1, 5) * (e[0] ** 4 - 6 * e[0] ** 2 * e[-1] ** 2 + e[-1] ** 4)
            raise ValueError
        self.Y1, self.Y2 = harm(u, ks[0]), harm(w, ks[1])
        self.Y = self.Y1 * self.Y2
        self.eta = np.diag([-1.0] + [1.0] * (p - 1))
        self.kap = kap
        self.pw = sp.exp(sum(float(kap[m]) * self.xs[m] for m in range(p)))
        self.gb = sp.zeros(D, D)
        for m in self.ix: self.gb[m, m] = self.eta[m, m]
        for a in self.iy: self.gb[a, a] = Om[0] ** 2
        for a in self.iz: self.gb[a, a] = Om[1] ** 2

    def hess(self, Yf, coords, Omf):
        n = len(coords); H = sp.zeros(n, n)
        dl = [sp.diff(sp.log(Omf), v) for v in coords]
        for a in range(n):
            for b in range(n):
                gam = lambda cc: (dl[b] if cc == a else 0) + (dl[a] if cc == b else 0) - (dl[cc] if a == b else 0)
                H[a, b] = sp.diff(Yf, coords[a], coords[b]) - sum(gam(cc) * sp.diff(Yf, coords[cc]) for cc in range(n))
        return H

    def structures(self):
        """list of (name, h matrix or None, (sphere index, potential comps) or None)"""
        p, D, Y, pw, kap = self.p, self.D, self.Y, self.pw, self.kap
        out = []
        h = sp.zeros(D, D)
        for m in self.ix: h[m, m] = self.eta[m, m] * Y * pw
        out.append(('A eta', h, None))
        h = sp.zeros(D, D)
        for m in self.ix:
            for n in self.ix: h[m, n] = float(kap[m] * kap[n]) * Y * pw
        out.append(('E kk', h, None))
        for i, (sid, coords, Yi, Yo, Omf, n) in enumerate([(self.iy, self.ys, self.Y1, self.Y2, self.Om[0], self.ns[0]),
                                                            (self.iz, self.zs, self.Y2, self.Y1, self.Om[1], self.ns[1])]):
            if self.ks[i] == 0:
                h = sp.zeros(D, D)
                for a in sid: h[a, a] = Omf ** 2 * Y * pw
                out.append(('h_%d' % i, h, None))
                continue
            h = sp.zeros(D, D)
            for m in self.ix:
                for a_, a in enumerate(sid):
                    h[m, a] = h[a, m] = float(kap[m]) * sp.diff(Yi, coords[a_]) * Yo * pw
            out.append(('C_%d' % i, h, None))
            h = sp.zeros(D, D)
            for a in sid: h[a, a] = Omf ** 2 * Y * pw
            out.append(('h_%d' % i, h, None))
            if self.ks[i] >= 2:
                H = self.hess(Yi, coords, Omf)
                lam = -self.ks[i] * (self.ks[i] + n - 1) / Omf ** 0  # placeholder (not used)
                h = sp.zeros(D, D)
                trH = sum(H[a, a] for a in range(n)) / Omf ** 2
                for a_, a in enumerate(sid):
                    for b_, b in enumerate(sid):
                        h[a, b] = (H[a_, b_] - (Omf ** 2 if a == b else 0) * trH / n) * Yo * pw
                out.append(('phi_%d' % i, h, None))
            # potential
            comps = {}
            for S in itertools.combinations(range(n), n - 1):
                gm = [g for g in range(n) if g not in S][0]
                comps[tuple(sid[s] for s in S)] = perm_parity([gm] + list(S)) * Omf ** (n - 2) * sp.diff(Yi, coords[gm]) * Yo * pw
            out.append(('b_%d' % i, None, (i, comps)))
        if self.ks[0] >= 1 and self.ks[1] >= 1:
            h = sp.zeros(D, D)
            for a_, a in enumerate(self.iy):
                for b_, b in enumerate(self.iz):
                    h[a, b] = h[b, a] = sp.diff(self.Y1, self.ys[a_]) * sp.diff(self.Y2, self.zs[b_]) * pw
            out.append(('theta', h, None))
        return out

    # --- numerics ---
    def jets(self, exprs, pt):
        f = sp.lambdify(self.X, exprs, 'mpmath')
        D = self.D
        ptm = [mp.mpf(repr(float(v))) for v in pt]
        ev = lambda dx: [mp.mpf(v) for v in f(*[ptm[q] + dx.get(q, 0) for q in range(D)])]
        f0 = ev({}); m = len(exprs)
        v0 = np.array([float(v) for v in f0]); d1 = np.zeros((D, m)); d2 = np.zeros((D, D, m))
        fp = {q: ev({q: HST}) for q in range(D)}; fm = {q: ev({q: -HST}) for q in range(D)}
        for q in range(D):
            d1[q] = [float((a - b) / (2 * HST)) for a, b in zip(fp[q], fm[q])]
            d2[q, q] = [float((a - 2 * c + b) / HST ** 2) for a, b, c in zip(fp[q], fm[q], f0)]
        for q in range(D):
            for r in range(q + 1, D):
                pp = ev({q: HST, r: HST}); pm = ev({q: HST, r: -HST}); mpp = ev({q: -HST, r: HST}); mm = ev({q: -HST, r: -HST})
                d2[q, r] = d2[r, q] = [float((a - b - c + d) / (4 * HST ** 2)) for a, b, c, d in zip(pp, pm, mpp, mm)]
        return v0, d1, d2

    def metric_arrays(self, Mat, pt):
        D = self.D
        ent = [(a, b) for a in range(D) for b in range(a, D) if Mat[a, b] != 0]
        G = np.zeros((D, D)); dG = np.zeros((D, D, D)); ddG = np.zeros((D, D, D, D))
        if not ent:
            return G, dG, ddG
        v0, d1, d2 = self.jets([Mat[a, b] for a, b in ent], pt)
        for e, (a, b) in enumerate(ent):
            G[a, b] = G[b, a] = v0[e]; dG[:, a, b] = dG[:, b, a] = d1[:, e]; ddG[:, :, a, b] = ddG[:, :, b, a] = d2[:, :, e]
        return G, dG, ddG

    def dform(self, comps, rank):
        out = {}
        for S in itertools.combinations(range(self.D), rank + 1):
            tot = 0
            for s in range(rank + 1):
                rest = S[:s] + S[s + 1:]
                if rest in comps:
                    tot += (-1) ** s * sp.diff(comps[rest], self.X[S[s]])
            if tot != 0:
                out[S] = tot
        return out

    def form_arrays(self, comps, rank, pt):
        D = self.D
        F = np.zeros((D,) * rank); dFa = np.zeros((D,) + (D,) * rank)
        keys = list(comps)
        if not keys:
            return F, dFa
        v0, d1, d2 = self.jets([comps[k] for k in keys], pt)
        for ii, S in enumerate(keys):
            for perm in itertools.permutations(range(rank)):
                sg = perm_parity(perm); T = tuple(S[q] for q in perm)
                F[T] = sg * v0[ii]
                dFa[(slice(None),) + T] = sg * d1[:, ii]
        return F, dFa

    def background(self, pt):
        Gb = self.metric_arrays(self.gb, pt)
        Fb = []
        for i, (sid, n) in enumerate([(self.iy, self.ns[0]), (self.iz, self.ns[1])]):
            Fb.append(self.form_arrays({tuple(sid): self.c[i] * self.Om[i] ** n}, n, pt))
        return Gb, Fb

    def linearised(self, pt, Gb, Fb, hmat, form):
        D = self.D
        Gh = self.metric_arrays(hmat, pt) if hmat is not None else (np.zeros((D, D)), np.zeros((D, D, D)), np.zeros((D,) * 4))
        dF = [(np.zeros((D,) * n), np.zeros((D,) * (n + 1))) for n in self.ns]
        if form is not None:
            i, comps = form
            dF[i] = self.form_arrays(self.dform(comps, self.ns[i] - 1), self.ns[i], pt)
        eps = 1j * DEL
        g = Gb[0] + eps * Gh[0]; dg = Gb[1] + eps * Gh[1]; ddg = Gb[2] + eps * Gh[2]
        gi = np.linalg.inv(g)
        dgi = -np.einsum('ab,qbc,cd->qad', gi, dg, gi)
        Gl = 0.5 * (np.einsum('bdc->dbc', dg) + np.einsum('cdb->dbc', dg) - dg)
        Gam = np.einsum('ad,dbc->abc', gi, Gl)
        dGl = 0.5 * (np.einsum('ebdc->edbc', ddg) + np.einsum('ecdb->edbc', ddg) - ddg)
        dGam = np.einsum('ead,dbc->eabc', dgi, Gl) + np.einsum('ad,edbc->eabc', gi, dGl)
        Ric = (np.einsum('aabc->bc', dGam) - np.einsum('caba->bc', dGam)
               + np.einsum('aad,dbc->bc', Gam, Gam) - np.einsum('acd,dba->bc', Gam, Gam))
        That = 2 * self.Lam / (D - 2) * g
        Max = []
        for i, n in enumerate(self.ns):
            F = Fb[i][0] + eps * dF[i][0]; dFf = Fb[i][1] + eps * dF[i][1]
            Fu = F.copy()
            for ax in range(1, n):
                Fu = np.moveaxis(np.tensordot(gi, Fu, axes=([1], [ax])), 0, ax)
            FF = np.tensordot(F, Fu, axes=(list(range(1, n)), list(range(1, n))))
            F2 = np.sum(F * np.tensordot(gi, Fu, axes=([1], [0])))
            That = That + FF / (2 * math.factorial(n - 1)) - (n - 1) / (2 * (D - 2) * math.factorial(n)) * F2 * g
            covd = dFf - np.einsum('bam,b...->am...', Gam, F)
            for k in range(1, n):
                covd = covd - np.moveaxis(np.tensordot(Gam, F, axes=([0], [k])), 1, k + 1)
            div = np.einsum('am,am...->...', gi, covd)
            Max.append((div.imag / DEL))
        E = (Ric - That).imag / DEL
        vec = [E[np.triu_indices(D)]]
        for i, n in enumerate(self.ns):
            idx = list(itertools.combinations(range(D), n - 1))
            vec.append(np.array([Max[i][t] for t in idx]))
        return np.concatenate(vec)


def kappa_for(m2, p, rng):
    v = rng.normal(size=p - 1)
    v = v / np.linalg.norm(v)
    k0 = 0.4
    s2 = m2 + k0 ** 2
    if s2 <= 0:
        k0 = math.sqrt(-m2) + 0.3
        s2 = m2 + k0 ** 2
    return np.concatenate([[k0], v * math.sqrt(s2)])


def test(p, ns, R2s, ks, m2, seed, label):
    rng = np.random.default_rng(seed)
    kap = kappa_for(m2, p, rng)
    S = System(p, ns, R2s, ks, kap)
    kap2 = float(kap @ S.eta @ kap)
    t0 = time.time()
    structs = S.structures()
    cols = []
    for pt_i in range(2):
        pt = np.concatenate([rng.normal(size=p) * 0.3, rng.normal(size=ns[0]) * 0.5, rng.normal(size=ns[1]) * 0.5])
        Gb, Fb = S.background(pt)
        col = [S.linearised(pt, Gb, Fb, h, f) for (name, h, f) in structs]
        cols.append(np.array(col).T)
    M = np.vstack(cols)
    M = M / np.linalg.norm(M, axis=0)
    sv = np.linalg.svd(M, compute_uv=False)
    ngauge = 1 + sum(1 for k in ks if k >= 1)
    nnull = int(np.sum(sv / sv[0] < 1e-9))
    say('  %-28s (k,l)=%s m2=%+.8f (kappa^2=%+.8f) fields=%d  sv/sv0 (smallest 6) = %s  -> null=%d (gauge %d)  [%.0fs]'
        % (label, ks, m2, kap2, len(structs), np.array2string(np.sort(sv / sv[0])[:6], precision=2), nnull, ngauge, time.time() - t0))
    return nnull - ngauge


if __name__ == '__main__':
    ok = True
    say('=' * 110)
    say('toy system p=3, n=(3,2), R^2=(1, 0.64): predictions from FVS_A_scalar.reduce_case')
    say('=' * 110)
    sys.path.insert(0, str(_REPO / "code/studies/ld_fvs_derivations_2026-09-27"))
    import FVS_A_scalar as FA

    def predicted(p, ns, R2s, ks):
        sph = FA.with_lams(FA.sph_list(list(ns), [sp.nsimplify(r) for r in R2s], 0), list(ks))
        X, Sm, info = FA.reduce_case(sph, 0, p + sum(ns), list(ks))
        return sorted(np.real(FA.eigs(Sm)))
    for ks in [(2, 2), (1, 1), (2, 0)]:
        ev = predicted(3, (3, 2), (1.0, 0.64), ks)
        for e in ev[:2]:
            r = test(3, (3, 2), (1.0, 0.64), ks, e, 11, 'toy predicted')
            ok &= (r >= 1)
        r = test(3, (3, 2), (1.0, 0.64), ks, ev[0] + 0.7317, 12, 'toy control (not a mass)')
        ok &= (r == 0)
    say('=' * 110)
    say('our system p=4, n=(5,3), rho = 0.77 (comparison points only)')
    say('=' * 110)
    R2s = (1.0, 1 / 0.77 ** 2)
    for ks in [(2, 0), (1, 1), (2, 3)]:
        ev = predicted(4, (5, 3), R2s, ks)
        for e in ev[:2]:
            r = test(4, (5, 3), R2s, ks, e, 21, 'ours predicted')
            ok &= (r >= 1)
        r = test(4, (5, 3), R2s, ks, ev[0] + 0.7317, 22, 'ours control (not a mass)')
        ok &= (r == 0)
    say('\nMODECHECK overall:', 'PASS' if ok else 'FAIL')

"""Generic one-loop RG engine for a quartic scalar potential V = sum_m c_m I_m(phi) (real canonical scalars phi),
gauge generators t_A (real antisymmetric, delta phi = t_A phi) with couplings per factor, and Weyl fermions with
L = -1/2 psi^T M_F(phi) psi + h.c., M_F = sum_s y_s M_s(phi) (M_s linear in phi, complex symmetric).

One-loop beta functional (t = ln mu), from Machacek-Vaughn / Luo-Wang-Xiao in functional form:
  16 pi^2 dV/dt = 1/2 tr(V''^2) + 3/2 tr(M_V^4) - tr[(M_F M_F^dag)^2] + sum_X gamma_X (phi_X . grad_X V),
  M_V^2_AB = g_A g_B (t_A phi).(t_B phi),  gamma_X = Y2_X - 3 C2_X  (field-group anomalous dimensions).
Each functional is quartic and invariant, so it is fitted exactly (least squares on sample points) onto the basis.
Yukawa one-loop:
  16 pi^2 beta(Y^a) = 1/2 [Y2(F)^dag Y^a + Y^a Y2(F)] + 2 Y^b Y^dag a Y^b + Y^b Tr(Y^dag b Y^a) - 3 {C2(F), Y^a},
  Y2(F) = Y^dag b Y^b  (kappa = 1/2 for Weyl fermions, so 2 kappa Y^b Tr(...) = Y^b Tr(...)).
Gauge one-loop: 16 pi^2 dg_a/dt = -b_a g_a^3, b_a = 11/3 C2(G_a) - 2/3 S2_a(Weyl F) - 1/6 S2_a(real S).
"""
import numpy as np

class Basis:
    """wraps a list of contraction terms (from invariants.py) for a Content object."""
    def __init__(self, content, terms, eps):
        self.C = content; self.terms = terms; self.EPS = eps
        self.K = len(terms)
        self.groups = [name for name, _ in content.fields]
        self.deg = np.zeros((self.K, len(self.groups)), int)
        for m, (slots, spec, neps, part) in enumerate(terms):
            for f, cj in slots:
                self.deg[m, self.groups.index(f)] += 1
        self._letters = {}

    def _ops(self, phi, slots, neps):
        return [self.C.tensor(phi, f).conj() if cj else self.C.tensor(phi, f) for f, cj in slots] + [self.EPS] * neps

    def val(self, phi):
        out = np.zeros(self.K)
        for m, (slots, spec, neps, part) in enumerate(self.terms):
            v = np.einsum(spec, *self._ops(phi, slots, neps), optimize=True)
            out[m] = v.real if part == 're' else v.imag
        return out

    def _free(self, spec):
        used = set(spec)
        return [c for c in 'ZYXWVUTSRQPONMLKJIHGFEDCBA' if c not in used][:2]

    def grad(self, phi):
        G = np.zeros((self.K, self.C.n))
        for m, (slots, spec, neps, part) in enumerate(self.terms):
            lhs = spec.split('->')[0].split(',')
            ops = self._ops(phi, slots, neps)
            Y, _ = self._free(spec)
            for s, (f, cj) in enumerate(slots):
                D = self.C.dtensor(f)
                D = D.conj() if cj else D
                l2 = list(lhs); l2[s] = Y + l2[s]
                o2 = list(ops); o2[s] = D
                v = np.einsum(','.join(l2) + '->' + Y, *o2, optimize=True)
                v = v.real if part == 're' else v.imag
                o = self.C.off[f]
                G[m, o:o + len(v)] += v
        return G

    def hess(self, phi):
        H = np.zeros((self.K, self.C.n, self.C.n))
        for m, (slots, spec, neps, part) in enumerate(self.terms):
            lhs = spec.split('->')[0].split(',')
            ops = self._ops(phi, slots, neps)
            Y, Z = self._free(spec)
            for s, (f, cj) in enumerate(slots):
                for s2, (f2, cj2) in enumerate(slots):
                    if s2 == s:
                        continue
                    D1 = self.C.dtensor(f); D1 = D1.conj() if cj else D1
                    D2 = self.C.dtensor(f2); D2 = D2.conj() if cj2 else D2
                    l2 = list(lhs); l2[s] = Y + l2[s]; l2[s2] = Z + l2[s2]
                    o2 = list(ops); o2[s] = D1; o2[s2] = D2
                    v = np.einsum(','.join(l2) + '->' + Y + Z, *o2, optimize=True)
                    v = v.real if part == 're' else v.imag
                    o1 = self.C.off[f]; o2_ = self.C.off[f2]
                    H[m, o1:o1 + v.shape[0], o2_:o2_ + v.shape[1]] += v
        return H

def fit_onto(Vmat, F):
    """least-squares coefficients c with Vmat c = F; returns c and relative residual."""
    c, *_ = np.linalg.lstsq(Vmat, F, rcond=None)
    res = np.linalg.norm(Vmat @ c - F) / max(np.linalg.norm(F), 1e-300)
    return c, res

class Model:
    """basis: object with val/grad/hess/K/deg/groups; gens: (NA, n, n); gen_factor: (NA,) factor labels;
    group_slices: dict group -> slice of phi; ystructs: dict name -> function phi -> fermion mass matrix (linear);
    ferm_gens: list of (factor label, Hermitian NF x NF) acting on the Weyl fermions of one family;
    families: number of identical family copies (couplings per family passed separately)."""
    def __init__(self, basis, gens, gen_factor, group_slices, ystructs, ferm_gens, factors):
        self.B = basis; self.t = gens; self.gf = np.array(gen_factor); self.gs = group_slices
        self.ys = ystructs; self.fg = ferm_gens; self.factors = factors
        self.n = gens.shape[1]

    # ---------- sample-point fits ----------
    def fit(self, npts=None, seed=11, verbose=True):
        rng = np.random.default_rng(seed)
        K = self.B.K
        npts = npts or (2 * K + 10)
        pts = [rng.normal(size=self.n) for _ in range(npts)]
        V = np.array([self.B.val(p) for p in pts])
        self.Vmat = V
        Hs = [self.B.hess(p) for p in pts]
        # scalar loop: G_kl(phi) = tr(I_k'' I_l'')
        G = np.array([np.einsum('kab,lab->kl', h, h) for h in Hs])       # npts x K x K
        Gflat = G.reshape(npts, K * K)
        c, res = fit_onto(V, Gflat)
        self.Gm = c.reshape(K, K, K)                                      # [m, k, l]
        self.res = {'scalar': res}
        # gauge: T_ff'(phi) = sum_{A in f, B in f'} ((t_A phi).(t_B phi))^2
        self.Tm = {}
        for f1 in self.factors:
            for f2 in self.factors:
                vals = []
                for p in pts:
                    U = (self.t @ p)              # NA x n
                    M = U @ U.T
                    sel1 = self.gf == f1; sel2 = self.gf == f2
                    vals.append(np.sum(M[np.ix_(sel1, sel2)]**2))
                c, r = fit_onto(V, np.array(vals))
                self.Tm[(f1, f2)] = c; self.res[f'gauge {f1}{f2}'] = r
        # fermions: tr(M_s1 M_s2^dag M_s3 M_s4^dag) for all structure 4-tuples
        self.Fm = {}
        names = list(self.ys)
        for s1 in names:
            for s2 in names:
                for s3 in names:
                    for s4 in names:
                        vals = []
                        for p in pts:
                            A1, A2, A3, A4 = (self.ys[s](p) for s in (s1, s2, s3, s4))
                            vals.append(np.real(np.trace(A1 @ A2.conj().T @ A3 @ A4.conj().T)))
                        vals = np.array(vals)
                        if np.abs(vals).max() < 1e-12:
                            continue
                        c, r = fit_onto(V, vals)
                        self.Fm[(s1, s2, s3, s4)] = c; self.res[f'ferm {s1}{s2}{s3}{s4}'] = r
        # Yukawa-structure derivative tensors Y_s^a (constant)
        self.Ya = {}
        for s in names:
            Y = []
            for a in range(self.n):
                e = np.zeros(self.n); e[a] = 1.0
                Y.append(self.ys[s](e))
            self.Ya[s] = np.array(Y)
        # per group Y2 (for unit coupling of each structure) and C2 per factor
        self.Y2 = {}; self.C2 = {}
        for g, sl in self.gs.items():
            for s in names:
                Ys = self.Ya[s][sl]
                Y2ab = 0.5 * np.real(np.einsum('aij,bij->ab', Ys.conj(), Ys) + np.einsum('bij,aij->ab', Ys.conj(), Ys))
                d = np.diag(Y2ab)
                self.Y2[(g, s)] = d.mean()
                assert np.allclose(Y2ab, d.mean() * np.eye(len(d)), atol=1e-10), f'Y2 not scalar on {g},{s}'
            for f in self.factors:
                sel = self.gf == f
                Cab = -np.einsum('Aab,Abc->ac', self.t[sel][:, sl, :][:, :, sl], self.t[sel][:, sl, :][:, :, sl])
                d = np.diag(Cab)
                self.C2[(g, f)] = d.mean()
                assert np.allclose(Cab, d.mean() * np.eye(len(d)), atol=1e-10), f'C2 not scalar on {g},{f}'
        if verbose:
            worst = max(self.res.values())
            print(f'fit: {npts} points, K = {K}, worst relative residual {worst:.2e}')
        return self

    # ---------- beta functions ----------
    def beta_c(self, c, g, ysum4, ysum2):
        """dc/dt * 16 pi^2.  g: dict factor -> coupling; ysum4: dict (s1,s2,s3,s4) -> sum over families of
        y_s1 y_s2 y_s3 y_s4; ysum2: dict (group, s) -> sum over families of y_s^2 (for Y2)."""
        b = 0.5 * np.einsum('mkl,k,l->m', self.Gm, c, c)
        for (f1, f2), T in self.Tm.items():
            b += 1.5 * g[f1]**2 * g[f2]**2 * T
        for key, F in self.Fm.items():
            b -= ysum4.get(key, 0.0) * F
        gam = np.zeros(len(self.B.groups))
        for i, gname in enumerate(self.B.groups):
            y2 = sum(self.Y2[(gname, s)] * ysum2.get(s, 0.0) for s in self.ys)
            c2 = sum(self.C2[(gname, f)] * g[f]**2 for f in self.factors)
            gam[i] = y2 - 3.0 * c2
        b += (self.B.deg @ gam) * c
        return b

    def V(self, c, phi):
        return c @ self.B.val(phi)

def yukawa_beta_matrices(Ya_list, couplings, ferm_C2):
    """general one-loop beta of the Yukawa tensors, for block-diagonal families.
    Ya_list: dict s -> (n, NF, NF) unit structures; couplings: list over families of dict s -> y; ferm_C2: (NF,NF) matrix
    sum_f g_f^2 C2_f(F) for one family. Returns list over families of dict s -> projected beta (times 16pi^2),
    plus the maximal relative projection residual."""
    nfam = len(couplings)
    Yfam = [sum(cp[s] * Ya_list[s] for s in Ya_list) for cp in couplings]       # each (n, NF, NF)
    # trace over all fermions: T_ab = sum_fam Tr(Y^b dag Y^a)
    T = sum(np.einsum('bij,aij->ba', Y.conj(), Y, optimize=True) for Y in Yfam)                # [b, a]
    out = []; worst = 0.0
    for i, Y in enumerate(Yfam):
        Y2F = np.einsum('bji,bjk->ik', Y.conj(), Y, optimize=True)                              # sum_b Y^b dag Y^b
        term1 = 0.5 * (np.einsum('ji,ajk->aik', Y2F, Y) + np.einsum('aij,jk->aik', Y, Y2F))   # Y2(F)^T Y + Y Y2(F)
        Q = np.einsum('bij,bkl->ijkl', Y, Y, optimize=True)
        term2 = 2.0 * np.einsum('akj,ijkl->ail', Y.conj(), Q, optimize=True)   # sum_b Y^b Y^dag a Y^b               # Y^b Y^dag a Y^b (Y^dag a = conj(Y^a)^T)
        term3 = np.einsum('ba,bij->aij', T.real, Y, optimize=True)       # 2 kappa Y_ab Y^b, Y_ab = Re Tr(Y^dag a Y^b)
        term4 = -3.0 * (np.einsum('ji,ajk->aik', ferm_C2, Y) + np.einsum('aij,jk->aik', Y, ferm_C2))
        beta = term1 + term2 + term3 + term4
        # project onto structures
        proj = {}
        names = list(Ya_list)
        Gm = np.array([[np.real(np.vdot(Ya_list[s], Ya_list[t])) for t in names] for s in names])
        rhs = np.array([np.real(np.vdot(Ya_list[s], beta)) for s in names])
        coef = np.linalg.solve(Gm, rhs)
        recon = sum(cf * Ya_list[s] for cf, s in zip(coef, names))
        r = np.linalg.norm(beta - recon) / max(np.linalg.norm(beta), 1e-300)
        worst = max(worst, r)
        out.append(dict(zip(names, coef)))
    return out, worst

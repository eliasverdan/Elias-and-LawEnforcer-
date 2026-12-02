"""spsf_rge.py -- family-matrix one-loop Yukawa RGEs from single-copy Clebsch contractions (Test SPS-F, PROTOCOL 2.5).

Yh = sum_k F_k (x) C_k: structure k sits on the block (r_k, s_k) (r_k <= s_k in type order), with the transpose
F_k^T (x) C_k^T on (s_k, r_k) when r_k != s_k. A directed block i is (row type, column type, k, transposed).
Then Yh2 = sum_r M_r (x) 1_{d_r} and
  dF_n/dt = 1/2 (M_{r_n}^T F_n + F_n M_{s_n}) + sum_p F_p kappa_np(Y2S) + 2 sum_chains v A_l A_k^+ A_m
            - 3 (ch_{r_n} + ch_{s_n}) F_n,
with A = F or F^T by orientation. The coefficients are exact projections; spsf_run.py's K5 checks them against the
explicit engine.
"""
import numpy as np


class FamilyRGE:
    def __init__(self, content, structs):
        self.c = content
        self.S = structs
        db = []
        for k, st in enumerate(structs):
            if st['r'] == st['s']:
                db.append((st['r'], st['r'], k, False))
            else:
                db.append((st['r'], st['s'], k, False))
                db.append((st['s'], st['r'], k, True))
        self.db = db
        self.D = [np.transpose(structs[k]['C'], (0, 2, 1)) if tr else structs[k]['C'] for (_, _, k, tr) in db]
        self.home = {k: i for i, (_, _, kk, tr) in enumerate(db) for k in [kk] if not tr}
        mi = [structs[k]['mi'] for (_, _, k, _) in db]
        self.mi_db = mi
        # M_r terms: directed blocks i, j at the same position (t, r) and multiplet
        self.Mterms = {r: [] for r in content.keys}
        self.prop_dev = 0.0
        for i, (t, r, k, _) in enumerate(db):
            for j, (t2, r2, k2, _) in enumerate(db):
                if t2 == t and r2 == r and mi[i] == mi[j]:
                    Gm = np.einsum('axj,axk->jk', self.D[i].conj(), self.D[j])
                    d = Gm.shape[0]
                    lam = np.trace(Gm) / d
                    self.prop_dev = max(self.prop_dev, np.abs(Gm - lam * np.eye(d)).max())
                    if abs(lam) > 1e-14:
                        self.Mterms[r].append((i, j, lam))
        # scalar wave function: Y2S_sigma = Re sum_{i,j same position, same sigma} Tr(A_i^+ A_j) Gs_ij
        self.Gs = {}
        for i, (t, r, k, _) in enumerate(db):
            for j, (t2, r2, k2, _) in enumerate(db):
                if t2 == t and r2 == r and mi[i] == mi[j]:
                    self.Gs[(i, j)] = np.einsum('axy,bxy->ab', self.D[i].conj(), self.D[j])
        # projection kernels: K_np^{ab} = Tr(C_n^{a+} C_p^b) for n, p on the same position and multiplet
        self.Kp = {}
        for n, sn in enumerate(structs):
            for p, sp in enumerate(structs):
                if (sn['r'], sn['s'], sn['mi']) == (sp['r'], sp['s'], sp['mi']):
                    self.Kp[(n, p)] = np.einsum('axy,bxy->ab', sn['C'].conj(), sp['C'])
        # vertex chains for each n: l at (r_n, t), k at (u, t) with sigma_k = sigma_n, m at (u, s_n), sigma_m = sigma_l
        by_row, by_col = {}, {}
        for i, (row, col, _, _) in enumerate(db):
            by_row.setdefault(row, []).append(i)
            by_col.setdefault(col, []).append(i)
        self.chains = []
        for n, sn in enumerate(structs):
            rn, s_n = sn['r'], sn['s']
            Cn = sn['C'].conj()
            for l in by_row.get(rn, []):
                t = db[l][1]
                for kk in by_col.get(t, []):
                    if mi[kk] != sn['mi']:
                        continue
                    u = db[kk][0]
                    for m in by_row.get(u, []):
                        if db[m][1] != s_n or mi[m] != mi[l]:
                            continue
                        X = np.einsum('aij,ayx->ijyx', Cn, self.D[kk].conj())
                        Z = np.einsum('bix,byj->ixyj', self.D[l], self.D[m])
                        v = np.einsum('ijyx,ixyj->', X, Z)
                        if abs(v) > 1e-13:
                            self.chains.append((n, l, kk, m, v))
        self.cas = {r: content.types[r].cas for r in content.keys}
        self.d = {r: content.types[r].d for r in content.keys}

    # ------------------------------------------------------------------------------------------------- pieces
    def A(self, F, i):
        _, _, k, tr = self.db[i]
        return F[k].T if tr else F[k]

    def M(self, F, sigma=None):
        out = {}
        for r in self.c.keys:
            acc = None
            for i, j, lam in self.Mterms[r]:
                if sigma is not None and self.mi_db[i] != sigma:
                    continue
                term = lam * (self.A(F, i).conj().T @ self.A(F, j))
                acc = term if acc is None else acc + term
            out[r] = acc
        return out

    def Y2S(self, F):
        out = {}
        for (i, j), Gm in self.Gs.items():
            tau = np.trace(self.A(F, i).conj().T @ self.A(F, j))
            sig = self.mi_db[i]
            out[sig] = out.get(sig, 0) + tau * Gm
        return {s: np.real(v) for s, v in out.items()}

    def beta(self, F, alpha, parts=False):
        Ms = self.M(F)
        Y2S = self.Y2S(F)
        ch = {r: sum(alpha[f] * float(self.cas[r][f]) for f in ('4', 'L', 'R')) for r in self.c.keys}
        out, vert = [], []
        for n, sn in enumerate(self.S):
            rn, s_n = sn['r'], sn['s']
            Fn = F[n]
            wf = 0.5 * ((Ms[rn].T @ Fn if Ms[rn] is not None else 0 * Fn) + (Fn @ Ms[s_n] if Ms[s_n] is not None else 0 * Fn))
            sc = 0 * Fn
            Ys = Y2S.get(sn['mi'])
            if Ys is not None:
                for p, sp in enumerate(self.S):
                    if (n, p) in self.Kp:
                        sc = sc + F[p] * np.sum(Ys * self.Kp[(n, p)])
            out.append(wf + sc - 3 * (ch[rn] + ch[s_n]) * Fn)
            vert.append(0 * Fn)
        for n, l, kk, m, v in self.chains:
            vert[n] = vert[n] + 2 * v * (self.A(F, l) @ self.A(F, kk).conj().T @ self.A(F, m))
        out = [o + w for o, w in zip(out, vert)]
        if parts:
            return out, vert, Ms, Y2S
        return out

    def weights(self, F):
        """t_r^(sigma), T_sigma, t_r and S_a from the family data."""
        M = len(self.c.mults)
        t = {s: {} for s in range(M)}
        for s in range(M):
            Ms = self.M(F, s)
            for r in self.c.keys:
                t[s][r] = float(np.real(np.trace(Ms[r]))) * self.d[r] if Ms[r] is not None else 0.0
        T = {s: sum(t[s].values()) for s in range(M)}
        tr = {r: sum(t[s][r] for s in range(M)) for r in self.c.keys}
        S = {a: sum(float(self.cas[r][a]) * tr[r] for r in self.c.keys) / {'4': 15, 'L': 3, 'R': 3}[a]
             for a in ('4', 'L', 'R')}
        return t, T, tr, S

    def lemma(self, F, alpha):
        """Per multiplet s: 6 sum ch t^s, Tr(Yh2 Yh2^s), V_s and V_s,tau, ||Y2S|_s||^2, Tr(Yh2^tau Yh2^s),
        Tr((Yh2^s)^2) (from the family data)."""
        dF, vert, Ms, Y2S = self.beta(F, alpha, parts=True)
        ch = {r: sum(alpha[f] * float(self.cas[r][f]) for f in ('4', 'L', 'R')) for r in self.c.keys}
        M = len(self.c.mults)
        Msig = [self.M(F, s) for s in range(M)]
        vtau = {}
        for n, l, kk, m, v in self.chains:
            key = (n, self.mi_db[l])
            vtau[key] = vtau.get(key, 0) + 2 * v * (self.A(F, l) @ self.A(F, kk).conj().T @ self.A(F, m))
        res = []
        for s in range(M):
            Mss = Msig[s]
            lhs = sum(6 * ch[r] * float(np.real(np.trace(Mss[r]))) * self.d[r] for r in self.c.keys if Mss[r] is not None)
            tyy = sum(self.d[r] * np.trace(Ms[r] @ Mss[r]) for r in self.c.keys if Mss[r] is not None)
            V = sum((2 if sn['r'] != sn['s'] else 1) * np.trace(F[n].conj().T @ vert[n])
                    for n, sn in enumerate(self.S) if sn['mi'] == s)
            Vt = {}
            for tau in range(M):
                Vt[tau] = sum((2 if sn['r'] != sn['s'] else 1) * np.trace(F[n].conj().T @ vtau[(n, tau)])
                              for n, sn in enumerate(self.S) if sn['mi'] == s and (n, tau) in vtau)
            cross = {}
            for tau in range(M):
                cross[tau] = sum(self.d[r] * np.trace(Msig[tau][r] @ Mss[r]) for r in self.c.keys
                                 if Mss[r] is not None and Msig[tau][r] is not None)
            y2 = float(np.sum(Y2S[s] ** 2)) if s in Y2S else 0.0
            res.append({'lhs': lhs, 'TrY2Y2s': tyy, 'V': V, 'Vt': Vt, 'Y2Snorm2': y2, 'cross': cross})
        return res

    # ------------------------------------------------------------------------------------- democratic reduction (2.5)
    def reduced(self, E):
        """Reduced cubic form of the democratic ansatz F_k = y_k E_k, with E_k in {'I', 'J'} (J symplectic).
        Returns (T0, T1, other0, other1) as term lists: beta_n = sum (T0 + rho T1)_n^{ijm} conj(y_i) y_j y_m
        (+ gauge); 'other' collects the components orthogonal to E_n (closure)."""
        def mat(e, tr=False):
            if e == 'I':
                return (1.0, 0.0)
            return (0.0, -1.0) if tr else (0.0, 1.0)

        def mul(x, y):
            return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])

        def dag(x):
            return (np.conj(x[0]), -np.conj(x[1]))

        def T(x):
            return (x[0], -x[1])

        def proj(n, x):
            """(component along E_n, component orthogonal) for a real-coefficient element x."""
            return (x[0], x[1]) if E[n] == 'I' else (x[1], x[0])
        Ei = [mat(E[k], tr) for (_, _, k, tr) in self.db]
        Ek = [mat(E[k]) for k in range(len(self.S))]
        T0, T1, O0, O1 = [], [], [], []
        for n, sn in enumerate(self.S):
            rn, s_n = sn['r'], sn['s']
            # wave function 1/2 (M_rn^T F_n + F_n M_sn)
            for which, r in (('L', rn), ('R', s_n)):
                for i, j, lam in self.Mterms[r]:
                    m_ij = mul(dag(Ei[i]), Ei[j])
                    x = mul(T(m_ij), Ek[n]) if which == 'L' else mul(Ek[n], m_ij)
                    a, b = proj(n, x)
                    ki, kj = self.db[i][2], self.db[j][2]
                    T0.append((n, ki, kj, n, 0.5 * lam * a))
                    O0.append((n, ki, kj, n, 0.5 * lam * b))
        # scalar wave function
        for n, sn in enumerate(self.S):
            for p, sp in enumerate(self.S):
                if (n, p) not in self.Kp:
                    continue
                a_np, b_np = proj(n, Ek[p])
                for (i, j), Gm in self.Gs.items():
                    if self.mi_db[i] != sn['mi']:
                        continue
                    aij = mul(dag(Ei[i]), Ei[j])[0]          # Tr(E_i^+ E_j) = rho * aij
                    ki, kj = self.db[i][2], self.db[j][2]
                    g1 = np.sum(Gm * self.Kp[(n, p)])
                    g2 = np.sum(np.conj(Gm) * self.Kp[(n, p)])
                    T1.append((n, ki, kj, p, 0.5 * aij * g1 * a_np))
                    T1.append((n, kj, ki, p, 0.5 * np.conj(aij) * g2 * a_np))
                    O1.append((n, ki, kj, p, 0.5 * aij * g1 * b_np))
                    O1.append((n, kj, ki, p, 0.5 * np.conj(aij) * g2 * b_np))
        # vertex 2 v A_l A_k^+ A_m  ->  conj(y_k) y_l y_m
        for n, l, kk, m, v in self.chains:
            x = mul(mul(Ei[l], dag(Ei[kk])), Ei[m])
            a, b = proj(n, x)
            T0.append((n, self.db[kk][2], self.db[l][2], self.db[m][2], 2 * v * a))
            O0.append((n, self.db[kk][2], self.db[l][2], self.db[m][2], 2 * v * b))
        return T0, T1, O0, O1


def _combine(terms, ns):
    acc = {}
    for n, i, j, m, c in terms:
        if j > m:
            j, m = m, j
        key = (n, i, j, m)
        acc[key] = acc.get(key, 0) + c
    keys = [k for k, v in acc.items() if abs(v) > 1e-15]
    if not keys:
        z = np.zeros(0, int)
        return z, z, z, z, np.zeros(0, complex)
    a = np.array(keys)
    return a[:, 0], a[:, 1], a[:, 2], a[:, 3], np.array([acc[k] for k in keys], complex)


class Reduced:
    """beta_n(y) = sum_terms c conj(y_i) y_j y_m + g_n(alpha) y_n for the democratic ansatz at size rho."""

    def __init__(self, fr, E, rho):
        T0, T1, O0, O1 = fr.reduced(E)
        ns = len(E)
        self.ns = ns
        self.n, self.i, self.j, self.m, self.c = _combine(T0 + [(n, i, j, m, rho * c) for n, i, j, m, c in T1], ns)
        self.on, self.oi, self.oj, self.om, self.oc = _combine(O0 + [(n, i, j, m, rho * c) for n, i, j, m, c in O1],
                                                               ns)
        self.gc = np.array([[-3 * float(fr.cas[st['r']][f] + fr.cas[st['s']][f]) for f in ('4', 'L', 'R')]
                            for st in fr.S])

    def beta(self, y, a):
        out = np.zeros(self.ns, complex)
        if self.c.size:
            np.add.at(out, self.n, self.c * np.conj(y[self.i]) * y[self.j] * y[self.m])
        return out + (self.gc @ a) * y

    def other(self, y):
        out = np.zeros(self.ns, complex)
        if self.oc.size:
            np.add.at(out, self.on, self.oc * np.conj(y[self.oi]) * y[self.oj] * y[self.om])
        return out

    def jac(self, y, a):
        dy = np.zeros((self.ns, self.ns), complex)
        dyb = np.zeros((self.ns, self.ns), complex)
        if self.c.size:
            yi, yj, ym = np.conj(y[self.i]), y[self.j], y[self.m]
            np.add.at(dy, (self.n, self.j), self.c * yi * ym)
            np.add.at(dy, (self.n, self.m), self.c * yi * yj)
            np.add.at(dyb, (self.n, self.i), self.c * yj * ym)
        dy[np.arange(self.ns), np.arange(self.ns)] += self.gc @ a
        return dy, dyb

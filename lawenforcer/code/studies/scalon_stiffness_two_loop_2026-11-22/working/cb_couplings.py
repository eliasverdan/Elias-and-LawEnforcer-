"""Computation CB: coupling extraction for the two-loop effective potential (PROTOCOL_CB.txt s.1.2).
Machinery only; no decisive output of its own. Imports the record's GL-S model read-only, through glhs_lib.

Provides, for the 248-real-scalar content (Delta_R, Delta_L, Phi, Sigma) with quartic coefficients c:
 - third_tensor(c, phi): T_abk = d^3 V0 / dphi_a dphi_b dphi_k at phi. This is linear in phi. It is built from W1's basis
   terms by placing derivative tensors in three slots and phi in the fourth, with exact symmetrisation.
 - quartic_AA(c, A1, A2) = sum_abcd lambda_abcd A1_ab A2_cd, with lambda_abcd = d^4 V0, for symmetric A1, A2. Again from
   the basis terms.
 - structure constants f_ABC of the 21 real generators ([t_A, t_B] = f_ABC t_C).
 - takagi(M): M = W diag(m) W^T for complex symmetric M, robust to degeneracies and zero modes.
Conventions: V0 = c . B.val(phi), with W1's Basis (betacore.py). Hessian H(phi) = c . B.hess(phi).
"""
import itertools
import math
import pathlib
import sys

sys.dont_write_bytecode = True
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
GLHS_DIR = NOTES / 'gl_mechanisms_2026-11-06' / 'glhs'
if str(GLHS_DIR) not in sys.path:
    sys.path.insert(0, str(GLHS_DIR))
import glhs_lib as G   # noqa: E402

LETTERS = 'ZYXWVUTSRQPONMLKJIHGFEDCBA'


class Couplings:
    def __init__(self, hs):
        self.hs = hs; self.S = hs.S; self.M = hs.S.M; self.C = hs.S.C; self.B = hs.S.M.B
        self._paths = {}                                                  # einsum contraction paths (quartic_AA)
        C = self.C
        self.n = C.n
        self.D = {f: C.dtensor(f) for f, _ in C.fields}                 # (2 nc, *tensor) complex
        self.off = C.off
        self.dim = {f: 2 * C.nc[f] for f, _ in C.fields}
        t = C.t
        self.t = t
        NA = t.shape[0]
        self.NA = NA
        f = np.zeros((NA, NA, NA))
        nrm = np.einsum('aij,aij->a', t, t)
        for A in range(NA):
            for Bb in range(NA):
                com = t[A] @ t[Bb] - t[Bb] @ t[A]
                f[A, Bb] = np.einsum('ij,cij->c', com, t) / nrm
        self.f = f
        self.fac = np.array(C.factor)

    # ------------------------------------------------------------------ helpers on the basis terms
    def _slot_tensor(self, phi, f, cj):
        T = self.C.tensor(phi, f)
        return T.conj() if cj else T

    def _slot_D(self, f, cj):
        D = self.D[f]
        return D.conj() if cj else D

    def third_tensor(self, c, phi):
        """T_abk = sum_l lambda_abkl phi_l (dense n x n x n, real)."""
        n = self.n
        T = np.zeros((n, n, n))
        for (slots, spec, neps, part), cm in zip(self.B.terms, c):
            if cm == 0.0:
                continue
            lhs = spec.split('->')[0].split(',')
            used = set(spec)
            free = [L for L in LETTERS if L not in used][:3]
            for sphi in range(4):                                         # slot holding phi
                ds = [s for s in range(4) if s != sphi]                   # derivative slots, increasing
                ops = []; l2 = list(lhs)
                for s in range(4):
                    f, cj = slots[s]
                    if s == sphi:
                        ops.append(self._slot_tensor(phi, f, cj))
                    else:
                        ops.append(self._slot_D(f, cj))
                for k, s in enumerate(ds):
                    l2[s] = free[k] + l2[s]
                ops += [self.B.EPS] * neps
                out = ''.join(free)
                X = np.einsum(','.join(l2) + '->' + out, *ops, optimize=True)
                X = cm * (X.real if part == 're' else X.imag)
                fs = [slots[s][0] for s in ds]
                offs = [self.off[f_] for f_ in fs]; dims = [self.dim[f_] for f_ in fs]
                for perm in itertools.permutations(range(3)):             # place the block in all index orders
                    o = [offs[p] for p in perm]; d = [dims[p] for p in perm]
                    T[o[0]:o[0] + d[0], o[1]:o[1] + d[1], o[2]:o[2] + d[2]] += X.transpose(perm)
        return T

    def quartic_AA(self, c, A1, A2):
        """sum_abcd lambda_abcd A1_ab A2_cd, lambda_abcd = d^4 V0 (all 24 slot orderings, exactly)."""
        tot = 0.0
        Ablk = {}
        for (slots, spec, neps, part), cm in zip(self.B.terms, c):
            if cm == 0.0:
                continue
            lhs = spec.split('->')[0].split(',')
            val = 0.0
            for perm in itertools.permutations(range(4)):
                s1, s2, s3, s4 = perm                                      # (s1, s2) <- A1, (s3, s4) <- A2
                f1, c1 = slots[s1]; f2, c2 = slots[s2]; f3, c3 = slots[s3]; f4, c4 = slots[s4]
                key1 = (1, f1, c1, f2, c2); key2 = (2, f3, c3, f4, c4)
                for key, Am, (fa, ca, fb, cb) in ((key1, A1, (f1, c1, f2, c2)), (key2, A2, (f3, c3, f4, c4))):
                    if key not in Ablk:
                        Da = self._slot_D(fa, ca); Db = self._slot_D(fb, cb)
                        blk = Am[self.off[fa]:self.off[fa] + self.dim[fa], self.off[fb]:self.off[fb] + self.dim[fb]]
                        Ablk[key] = np.tensordot(np.tensordot(Da, blk, axes=([0], [0])), Db, axes=([Da.ndim - 1], [0]))
                M1 = Ablk[key1]; M2 = Ablk[key2]
                l12 = lhs[s1] + lhs[s2]; l34 = lhs[s3] + lhs[s4]
                rest = [lhs[k] for k in range(4, len(lhs))]
                expr = ','.join([l12, l34] + rest) + '->'
                ops = (M1, M2) + (self.B.EPS,) * neps
                pkey = (expr, tuple(o.shape for o in ops))        # rev. 22 Nov: contraction paths cached (same path
                path = self._paths.get(pkey)                       # as optimize=True; planned once per expression)
                if path is None:
                    path = np.einsum_path(expr, *ops, optimize=True)[0]
                    self._paths[pkey] = path
                v = np.einsum(expr, *ops, optimize=path)
                val += v
            tot += cm * (val.real if part == 're' else val.imag)
        return float(tot)

    # ------------------------------------------------------------------ vectors
    def vector_masses(self, phi, g):
        gv = np.array([g[k] for k in ('4', 'L', 'R')])[self.fac]
        U = (self.t @ phi).T * gv                                         # (n, NA)
        M2 = U.T @ U
        w, N = np.linalg.eigh(M2)
        return w, N, gv

    # ------------------------------------------------------------------ fermions
    @staticmethod
    def takagi(M, tol=1e-12):
        """complex symmetric M = W diag(m) W^T, W unitary, m >= 0 ascending."""
        n = M.shape[0]
        A = np.block([[M.real, M.imag], [M.imag, -M.real]])
        w, V = np.linalg.eigh(A)
        scale = max(1.0, float(np.abs(M).max()))
        pos = w > tol * scale
        Wp = (V[:n, pos] + 1j * V[n:, pos])
        mp = w[pos]
        k = n - int(pos.sum())
        if k > 0:
            U, sv, Vh = np.linalg.svd(M)
            null = Vh.conj().T[:, n - k:]                                 # M null = 0  -> w = conj(null)
            W0 = null.conj()
            # orthogonalise against the massive vectors (they are already orthogonal in exact arithmetic)
            W0 = W0 - Wp @ (Wp.conj().T @ W0)
            q, _ = np.linalg.qr(W0)
            W = np.concatenate([q, Wp], axis=1); m = np.concatenate([np.zeros(k), mp])
        else:
            W = Wp; m = mp
        return m, W

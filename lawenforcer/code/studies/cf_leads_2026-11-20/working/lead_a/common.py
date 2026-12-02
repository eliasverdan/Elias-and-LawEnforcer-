"""Common helpers for Lead A (no expectations here; each a*.py header carries its own)."""
import numpy as np

s = [np.array([[0, 1], [1, 0]], dtype=complex), np.array([[0, -1j], [1j, 0]]), np.diag([1.0 + 0j, -1.0])]
tau = [-0.5j * x for x in s]
I2, I4, I8 = np.eye(2), np.eye(4), np.eye(8)
HC = [np.diag([1.0, -1, 0, 0]), np.diag([0.0, 1, -1, 0]), np.diag([0.0, 0, 1, -1])]   # colour Cartan (Hermitian)


def su_basis(n):
    out = []
    for a in range(n):
        for b in range(a + 1, n):
            m = np.zeros((n, n), dtype=complex); m[a, b] = 1; m[b, a] = -1; out.append(m)
            m = np.zeros((n, n), dtype=complex); m[a, b] = 1j; m[b, a] = 1j; out.append(m)
    for a in range(n - 1):
        m = np.zeros((n, n), dtype=complex); m[a, a] = 1j; m[a + 1, a + 1] = -1j; out.append(m)
    return out


def sp4_basis():
    """sp(4) on C^2 (x) C^2 preserving eps (x) delta: tau_i (x) S (S real symmetric), 1 (x) A (A real antisym)."""
    S = [np.eye(2), np.array([[0, 1.0], [1, 0]]), np.diag([1.0, -1])]
    out = [np.kron(t, x) for t in tau for x in S]
    out.append(np.kron(I2, np.array([[0, 1.0], [-1, 0]])).astype(complex))
    return out


class Model:
    """G = product of factors (name, n, basis in the n-dim defining rep; empty basis = global multiplicity index).
    V = sum of blocks; block = list of (factor index, conj flag): tensor product of defining reps / conjugates."""

    def __init__(self, factors, blocks):
        self.factors, self.blocks = factors, blocks
        self.bd = [int(np.prod([factors[f][1] for f, _ in b])) for b in blocks]
        self.dim = sum(self.bd)
        self.gens, self.gfac = [], []
        for f, (_, _, basis) in enumerate(factors):
            for X in basis:
                self.gens.append(self.rep(f, X)); self.gfac.append(f)
        self.gfac = np.array(self.gfac)

    def rep(self, f, X):
        out = np.zeros((self.dim, self.dim), dtype=complex)
        o = 0
        for b, d in zip(self.blocks, self.bd):
            blk = np.zeros((d, d), dtype=complex)
            for k, (g, cj) in enumerate(b):
                if g != f:
                    continue
                m = np.eye(1)
                for k2, (g2, _) in enumerate(b):
                    m = np.kron(m, (X.conj() if cj else X) if k2 == k else np.eye(self.factors[g2][1]))
                blk += m
            out[o:o + d, o:o + d] = blk
            o += d
        return out

    def el(self, spec):
        """spec: list of (factor index, matrix in defining rep) -> matrix on V."""
        return sum(self.rep(f, X) for f, X in spec)

    def gdim(self):
        Gm = np.array([m.reshape(-1) for m in self.gens])
        return np.linalg.matrix_rank(np.vstack([Gm.real.T, Gm.imag.T]))

    def centraliser(self, tg):
        rows = []
        for t in tg:
            M = np.array([(m @ t - t @ m).reshape(-1) for m in self.gens]).T
            rows.append(M.real); rows.append(M.imag)
        M = np.vstack(rows)
        _, sv, vh = np.linalg.svd(M, full_matrices=True)
        r = int((sv > 1e-8).sum())
        cen = vh[r:]
        comps = [int(np.linalg.matrix_rank(cen[:, self.gfac == f], tol=1e-8)) if (self.gfac == f).any() and len(cen) else 0
                 for f in range(len(self.factors))]
        # centre of the centraliser
        cm = [sum(c * g for c, g in zip(row, self.gens)) for row in cen]
        if len(cm):
            R = []
            for y in cm:
                A = np.array([(x @ y - y @ x).reshape(-1) for x in cm]).T
                R.append(A.real); R.append(A.imag)
            R = np.vstack(R)
            zdim = len(cm) - int(np.linalg.matrix_rank(R, tol=1e-8))
        else:
            zdim = 0
        return cen, comps, zdim

    def in_centraliser(self, X, tg):
        return all(np.allclose(X @ t, t @ X) for t in tg)

    def adjoint_spins(self, tg):
        B = np.array([m.reshape(-1) for m in self.gens])
        Y = []
        for m in self.gens:
            y = sum(t @ (t @ m - m @ t) - (t @ m - m @ t) @ t for t in tg)
            Y.append(y.reshape(-1))
        Y = np.array(Y)
        Gr = (B.conj() @ B.T).real
        Mm = (B.conj() @ Y.T).real
        ev = np.linalg.eigvals(np.linalg.solve(Gr, Mm)).real
        out = {}
        for v in ev:
            J = (-1 + np.sqrt(max(1 - 4 * v, 0))) / 2
            Jr = round(2 * J) / 2
            assert abs(J - Jr) < 1e-6, J
            out[Jr] = out.get(Jr, 0) + 1
        return {J: (n, n / (2 * J + 1)) for J, n in sorted(out.items())}

    def weights(self, tg, cart):
        """multiset of weights of the Hermitian diagonal matrices 1j*X, X in cart, on the T3_grav = +1/2 states."""
        T3 = (1j * tg[2])
        assert np.allclose(T3, np.diag(np.diag(T3)))
        ds = []
        for X in cart:
            D = 1j * X
            assert np.allclose(D, np.diag(np.diag(D)))
            ds.append(np.diag(D).real)
        return sorted(tuple(round(float(d[n]), 6) + 0.0 for d in ds) for n in range(self.dim) if T3[n, n].real > 0)


def w16():
    """weights (L3, R3, h1, h2, h3) of 16 = (4,2,1) + (4bar,1,2)."""
    out = []
    for j in range(4):
        c = tuple(float(h[j, j]) for h in HC)
        for m in (0.5, -0.5):
            out.append((m, 0.0) + c)
            out.append((0.0, m) + tuple(-x + 0.0 for x in c))
    return sorted(tuple(round(x, 6) + 0.0 for x in w) for w in out)


def wother(l4, r4):
    """weights of (l4,2,1) + (r4,1,2), l4/r4 = +1 for 4, -1 for 4bar."""
    out = []
    for j in range(4):
        c = tuple(float(h[j, j]) for h in HC)
        for m in (0.5, -0.5):
            out.append((m, 0.0) + tuple(l4 * x + 0.0 for x in c))
            out.append((0.0, m) + tuple(r4 * x + 0.0 for x in c))
    return sorted(tuple(round(x, 6) + 0.0 for x in w) for w in out)

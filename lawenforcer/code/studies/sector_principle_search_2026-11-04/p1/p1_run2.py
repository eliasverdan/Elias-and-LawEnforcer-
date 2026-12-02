"""Test P1, run 2 (PROTOCOL_P1.txt + amendment P1-A1 in FREEZE.txt): robust uniqueness detector."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / 'wb_uniqueness_2026-11-04'))
import tss_extract2 as T  # noqa: E402
import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402
from scipy.linalg import expm  # noqa: E402

w = np.exp(2j * np.pi / 3)
SU4 = {'A': [1, 1, 1, 1], 'B': [w, w, w, 1], 'C': [1, 1, w, w.conjugate()], 'D': [w, w, w.conjugate(), w.conjugate()]}
SU2 = {'I': [1, 1], 'w': [w, w.conjugate()]}
C2, C4 = 1.0, 0.5


def herm_basis(n):
    B = []
    for i in range(n):
        for j in range(i, n):
            if i == j:
                if i < n - 1:
                    M = np.zeros((n, n), complex); M[i, i] = 1; M[i + 1, i + 1] = -1; B.append(M)
            else:
                M = np.zeros((n, n), complex); M[i, j] = M[j, i] = 1; B.append(M)
                M = np.zeros((n, n), complex); M[i, j] = -1j; M[j, i] = 1j; B.append(M)
    return B


def commutant(hol):
    """Basis of the commutant of diag(hol) in su(n). Cartan elements always commute; off-diagonal ones iff hol_i = hol_j."""
    d = np.diag(hol)
    return [M for M in herm_basis(len(hol)) if np.allclose(d @ M, M @ d)]


def X_of(x):
    return (x[0::2] + 1j * x[1::2]).reshape(4, 2)


def x_of(X):
    return np.stack([X.real.ravel(), X.imag.ravel()], 1).ravel()


def V(X):
    H = T.composite(X); HH = H @ H.conj().T
    return 2 * C4 * np.trace(HH @ HH).real - 2 * C2 * np.sum(np.abs(H) ** 2)


class Sector:
    def __init__(self, a, l, r):
        self.name = '%s-%s-%s' % (a, l, r)
        h4, hr = np.array(SU4[a]), np.array(SU2[r])
        h8 = np.array([h4[i // 2] * hr[i % 2] for i in range(8)])
        self.TW = np.abs(np.outer(h8, h8) - 1) > 1e-9
        self.g4, self.gr, self.gl = commutant(h4), commutant(hr), commutant(np.array(SU2[l]))

    def W(self, x, lam):
        H = T.composite(X_of(x)); HH = H @ H.conj().T
        return (2 * C4 * np.trace(HH @ HH).real - 2 * C2 * np.sum(np.abs(H) ** 2)
                + lam * np.sum(np.abs(H[self.TW]) ** 2))

    def twn(self, x):
        return np.sqrt(np.sum(np.abs(T.composite(X_of(x))[self.TW]) ** 2))

    def orbit_rank(self, x):
        X = X_of(x)
        vecs = [x_of(1j * M @ X) for M in self.g4] + [x_of(1j * X @ M.T) for M in self.gr]
        return int(np.linalg.matrix_rank(np.array(vecs), tol=1e-7)) if vecs else 0

    def unbroken(self, x):
        return len(self.g4) + len(self.gr) - self.orbit_rank(x) + len(self.gl)


def hess(f, x, h=1e-4):
    n = len(x); Hm = np.zeros((n, n)); E = np.eye(n)
    for i in range(n):
        for j in range(i, n):
            Hm[i, j] = Hm[j, i] = (f(x + h * E[i] + h * E[j]) - f(x + h * E[i] - h * E[j])
                                   - f(x - h * E[i] + h * E[j]) + f(x - h * E[i] - h * E[j])) / (4 * h * h)
    return Hm


def fp(x):
    X = X_of(x)
    return np.concatenate([np.linalg.svd(X, compute_uv=False), np.linalg.svd(T.composite(X), compute_uv=False)])


def analyse(S, sig, rng):
    lam = 2 * C2 * sig
    sols = []
    for _ in range(200):
        z = rng.normal(size=16) * rng.uniform(0.2, 1.5)
        r = minimize(S.W, z, args=(lam,), method='L-BFGS-B')
        r = minimize(S.W, r.x, args=(lam,), method='BFGS', options=dict(gtol=1e-12, maxiter=20000))
        sols.append((r.fun, r.x))
    m = min(s[0] for s in sols)
    near = [x for f, x in sols if f < m + 1e-8 * max(1, abs(m))]
    tight = all(S.twn(x) < 1e-5 for x in near)
    zero = all(np.linalg.norm(x) < 5e-2 for x in near)
    if zero:
        # A1(b): vacuum X = 0. Unique iff W > 0 on the unit sphere (then W(r u) > 0 for all r > 0, since W = r^4 q(u)
        # + r^2 p(u) with p(u) >= W(u) - q(u)... checked directly: min over r of W(r u) along each start direction).
        ok = True
        for _ in range(100):
            u = rng.normal(size=16); u /= np.linalg.norm(u)
            rs = np.linspace(0.05, 3, 60)
            ok &= min(S.W(r * u, lam) for r in rs) > 0
        ub = len(S.g4) + len(S.gr) + len(S.gl)
        return dict(m=m, n=len(near), tight=True, ker=['X=0'], orb=[0], fok=True, unique=ok, unbroken=ub)
    kok, ker, orb = True, set(), set()
    for x in near[:12]:
        X = X_of(x)
        vecs = np.array([x_of(1j * M @ X) for M in S.g4] + [x_of(1j * X @ M.T) for M in S.gr])
        U_, sv, _ = np.linalg.svd(vecs.T, full_matrices=True)
        o = int(np.sum(sv > 1e-7 * max(1, sv.max())))
        Q = U_[:, o:]                                   # orthogonal complement of the orbit tangent
        ev = np.linalg.eigvalsh(Q.T @ hess(lambda y: S.W(y, lam), x) @ Q)
        ker.add(round(float(ev.min()), 4)); orb.add(o)
        kok &= ev.min() > 1e-3                          # A1(a): strict positivity transverse to the orbit
    f0 = fp(near[0]); fok = all(np.max(np.abs(fp(x) - f0)) < 1e-5 for x in near)
    return dict(m=m, n=len(near), tight=tight, ker=sorted(ker), orb=sorted(orb), fok=fok,
                unique=tight and kok and fok, unbroken=S.unbroken(near[0]))


def main():
    rng = np.random.default_rng(20261106)
    sectors = [Sector(a, l, r) for a in 'ABCD' for l in 'Iw' for r in 'Iw']
    k2 = True
    for S in sectors:
        x = rng.normal(size=16)
        U4 = expm(1j * sum(rng.normal() * M for M in S.g4)); Ur = expm(1j * sum(rng.normal() * M for M in S.gr))
        y = x_of(U4 @ X_of(x) @ Ur.T)
        k2 &= abs(V(X_of(y)) - V(X_of(x))) < 1e-10 * max(1, abs(V(X_of(x))))
        k2 &= abs(S.W(y, 3.0) - S.W(x, 3.0)) < 1e-10 * max(1, abs(S.W(x, 3.0)))
    print('K2 invariance: %s' % k2, flush=True)
    res = {}
    for S in sectors:
        for sig in (2.14, 3.0, 10.0):
            d = analyse(S, sig, rng); res[(S.name, sig)] = d
            print('%s sigma %5.2f: m %.10f near %3d tight %s min transverse eig %s orbit %s fp %s UNIQUE %s unbroken %d'
                  % (S.name, sig, d['m'], d['n'], d['tight'], d['ker'], d['orb'], d['fok'], d['unique'],
                     d['unbroken']), flush=True)
    b = res[('B-I-I', 3.0)]
    k1 = abs(b['m'] + 1) < 1e-9 and b['unique'] and b['orb'] == [3]
    k3 = not any(res[('A-I-I', s)]['unique'] for s in (2.14, 3.0, 10.0))
    print('K1 B-I-I: %s ; K3 A-I-I not unique: %s' % (k1, k3))
    names = [S.name for S in sectors]
    hi = (2.14, 3.0, 10.0)
    U = [n for n in names if all(res[(n, s)]['unique'] for s in hi)]
    und = [n for n in names if n not in U and not all(res[(n, s)]['tight'] for s in hi)]
    print('U: %s' % U)
    print('UNDECIDED outside U: %s' % und)
    top = []
    if U:
        mx = max(res[(n, 3.0)]['unbroken'] for n in U)
        top = [n for n in U if res[(n, 3.0)]['unbroken'] == mx]
        print('unbroken dims in U: %s ; step 2: %s' % ({n: res[(n, 3.0)]['unbroken'] for n in U}, top))
    if not (k1 and k2 and k3):
        v = 'INCONCLUSIVE (controls)'
    elif 'B-I-I' not in U:
        v = 'P1-DEAD (B-I-I not in U)'
    elif und:
        v = 'UNDECIDED-SECTORS'
    elif top == ['B-I-I']:
        v = 'P1-SURVIVES-XR (reads MODEL-BUILDING via X_L, DN f2)'
    else:
        v = 'P1-DEAD (step 2 returns %s)' % top
    print('VERDICT: %s' % v)


if __name__ == '__main__':
    main()

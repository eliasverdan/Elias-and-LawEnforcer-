"""Specialness audit: natural tensor spaces built from a metric, their inertia, compact type and the chiral-spinor
content under a block Pati-Salam (or SO(10)) embedding."""
import numpy as np, itertools

def inertia(Gm, tol=1e-9):
    w = np.linalg.eigvalsh((Gm + Gm.T) / 2)
    return int((w > tol).sum()), int((w < -tol).sum()), int((abs(w) <= tol).sum())

def sym_basis(d):
    B = []
    for i in range(d):
        for j in range(i, d):
            E = np.zeros((d, d)); E[i, j] = E[j, i] = 1.0 if i != j else 1.0
            B.append(E)
    return B

def dewitt(eta, lam):
    d = len(eta); g = np.diag(eta).astype(float); gi = np.linalg.inv(g); B = sym_basis(d)
    return np.array([[np.trace(gi @ h @ gi @ k) + lam * np.trace(gi @ h) * np.trace(gi @ k) for k in B] for h in B])

def traceless_dewitt(eta):
    d = len(eta); g = np.diag(eta).astype(float); gi = np.linalg.inv(g); B = sym_basis(d)
    # project to traceless: h0 = h - tr(g^-1 h) g / d
    P = [h - np.trace(gi @ h) * g / d for h in B]
    M = np.array([[np.trace(gi @ a @ gi @ b) for b in P] for a in P])
    w, U = np.linalg.eigh(M); keep = abs(w) > 1e-9
    return np.diag(w[keep])

def lambda2(eta):
    """Killing-type form on so(eta) = Lambda^2: <e_a^e_b, e_a^e_b> = eta_a eta_b (up to an overall negative factor:
    the Killing form of so(p,q) is negative on compact generators; we return the 'compact = positive' convention)."""
    d = len(eta)
    return np.diag([eta[a] * eta[b] for a, b in itertools.combinations(range(d), 2)]).astype(float)

def lambda3(eta):
    d = len(eta)
    return np.diag([eta[a] * eta[b] * eta[c] for a, b, c in itertools.combinations(range(d), 3)]).astype(float)

def spinor_content(p, q):
    """Best block PS embedding: so(6) in one factor, so(4) in one factor (same or different), leftover blocks.
    Returns list of (embedding, families, mirrors).  Families/mirrors = dims of the leftover half-spinors R+/R-.
    Total dimension odd -> no chirality -> R+ = R- = full leftover spinor."""
    out = []
    n = p + q
    for where6, where4 in (('p', 'q'), ('q', 'p'), ('p', 'p'), ('q', 'q')):
        need = {'p': 0, 'q': 0}; need[where6] += 6; need[where4] += 4
        if need['p'] > p or need['q'] > q:
            continue
        m = n - 10
        if n % 2 == 1:
            fam = mir = 2 ** ((m - 1) // 2)            # odd leftover: full spinor, both chiralities
        elif m == 0:
            fam, mir = 1, 0
        else:
            fam = mir = 2 ** (m // 2 - 1)
        out.append(('so6 in %s, so4 in %s' % (where6, where4), fam, mir))
    return out

def compact(p, q):
    return 'so(%d)+so(%d)' % (p, q)

L = lambda d: [-1] + [1] * (d - 1)
E = lambda d: [1] * d
rows = []
def add(name, Gm):
    p, q, z = inertia(Gm)
    if p < q:   # an overall sign of a bilinear form is conventional; report (larger, smaller) consistently? keep as is
        pass
    sc = spinor_content(p, q) or spinor_content(q, p)
    rows.append((name, p + q + z, (p, q, z), sc))

for d in (2, 3, 4, 5, 6):
    for lam, tag in ((-1.0, 'lam<-1/d'), (0.0, 'lam>-1/d')):
        add('Sym2  d=%d Lorentzian %s' % (d, tag), dewitt(L(d), lam))
        add('Sym2  d=%d Euclidean  %s' % (d, tag), dewitt(E(d), lam))
    add('Sym2_0 d=%d Lorentzian (TDiff)' % d, traceless_dewitt(L(d)))
add('Sym2  d=4 (2,2)        lam<-1/4', dewitt([-1, -1, 1, 1], -1.0))
add('Sym2  d=4 (2,2)        lam>-1/4', dewitt([-1, -1, 1, 1], 0.0))
for d in (4, 5, 6):
    add('Lam2  d=%d Lorentzian (so(1,%d))' % (d, d - 1), lambda2(L(d)))
    add('Lam2  d=%d Euclidean' % d, lambda2(E(d)))
add('Lam2  d=5 (2,3) (so(2,3), AdS)', lambda2([-1, -1, 1, 1, 1]))
add('Lam2  d=5 (3,2)', lambda2([-1, -1, -1, 1, 1]))
add('Lam3  d=5 Lorentzian', lambda3(L(5)))
add('V     d=10 Lorentzian', np.diag(L(10)).astype(float))
add('V     d=10 Euclidean', np.diag(E(10)).astype(float))
add('gl(d) trace form d=3 (tr AB)', np.diag([1.0] * 6 + [-1.0] * 3))
for r in rows:
    name, dim, inr, sc = r
    best = [s for s in sc]
    print('%-40s dim %3d inertia %-12s  PS blocks: %s' % (name, dim, inr, best if best else 'none'))

# Scoping FD: Lorentz content of vertical jets on the fibre of metrics, and induced kinetic signatures.
# EXPECTED (written before first run): V = Sym^2 R^{1,3} = (1,1)+(0,0). Every Sym^k V, and V (x) Sym^k V*, contains only
# (j1,j2) with j1, j2 both integers (since -1 in SL(2,C) acts trivially on V), so (1/2,1/2) multiplicity 0 at all orders,
# and no spinor. Kinetic form G^{-1} on V* has inertia (6,4); Sym^2 G has inertia (31,24).
from collections import Counter
import numpy as np, itertools

def weights_V():
    # weights (m1,m2) of (1,1)+(0,0) in units of 1/2 -> use integers 2m
    w = [(a, b) for a in (-2, 0, 2) for b in (-2, 0, 2)] + [(0, 0)]
    return w

def sym_weights(w, k):
    return [tuple(map(sum, zip(*c))) for c in itertools.combinations_with_replacement(w, k)]

def tensor(wa, wb):
    return [(a[0]+b[0], a[1]+b[1]) for a in wa for b in wb]

def decompose(ws):
    c = Counter(ws); out = Counter()
    while c:
        top = max(c, key=lambda t: (t[0]+t[1], t))
        a, b = max(t[0] for t in c if c[t] > 0), None
        # pick highest weight: maximal m1 then maximal m2 among those
        m1 = max(t[0] for t in c); m2 = max(t[1] for t in c if t[0] == m1)
        # ensure dominance via iterative peel
        n = c[(m1, m2)]
        out[(m1/2, m2/2)] += n
        for x in range(-m1, m1+1, 2):
            for y in range(-m2, m2+1, 2):
                c[(x, y)] -= n
                if c[(x, y)] == 0: del c[(x, y)]
    return out

def fmt(d): return ' + '.join(f"{n}x({a:g},{b:g})" for (a, b), n in sorted(d.items()))

V = weights_V()
cases = {"J1 scalar: V*": V, "J2 scalar: Sym2 V*": sym_weights(V, 2), "J3 scalar: Sym3 V*": sym_weights(V, 3),
         "vector field value: V": V, "J1 vector field: V x V*": tensor(V, V),
         "J2 vector field: V x Sym2 V*": tensor(V, sym_weights(V, 2))}
for name, ws in cases.items():
    d = decompose(ws)
    print(f"{name}: dim {len(ws)}; {fmt(d)}; (1/2,1/2) mult = {d.get((0.5,0.5),0)}")

# kinetic signatures: DeWitt G_lambda on V at g = eta, lambda = -1/2
eta = np.diag([-1., 1, 1, 1]); lam = -0.5
basis = []
for i in range(4):
    for j in range(i, 4):
        E = np.zeros((4, 4)); E[i, j] = E[j, i] = 1; basis.append(E)
ei = np.linalg.inv(eta)
def G(A, B): return np.trace(ei@A@ei@B) + lam*np.trace(ei@A)*np.trace(ei@B)
Gm = np.array([[G(A, B) for B in basis] for A in basis])
ev = np.linalg.eigvalsh(Gm); print("G inertia (+,-):", (ev > 1e-9).sum(), (ev < -1e-9).sum())
S2 = np.kron(Gm, Gm); P = []  # restrict to symmetric part
n = 10; idx = [(a, b) for a in range(n) for b in range(a, n)]
B = np.zeros((n*n, len(idx)))
for k, (a, b) in enumerate(idx):
    B[a*n+b, k] += 1; B[b*n+a, k] += 1
ev2 = np.linalg.eigvalsh(B.T@S2@B); print("Sym2 G inertia (+,-):", (ev2 > 1e-9).sum(), (ev2 < -1e-9).sum())

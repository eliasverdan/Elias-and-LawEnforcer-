# Check XV, steps 2-3: all 19 complex X-charged quartics (38 real with conjugates), content Delta_R, Delta_L, Phi, Sigma
# (248 real fields, the record's coordinates with Sigma: w1/fields.py Content(with_sigma=True), read-only).
#  (A) Taylor expansion about D5 (and its parity image): value c0, gradient c1, Hessian c2, cubic c3, quartic c4.
#  (B) sup over the unit sphere |phi| = 1 of |I|, and the N-normalised size s = sup|I| / N, N = (phi.phi)^2/4 = 1/4.
#  (C) values on the record's rays (W1 special directions); for the X = 4 invariants, which need Sigma, the maximum of
#      |Ihat| over all directions whose Delta_R (and Delta_L) part is proportional to the given ray, Sigma free.
import sys, pathlib, math, pickle, functools
import numpy as np
from scipy.optimize import minimize
sys.dont_write_bytecode = True
print = functools.partial(print, flush=True)
HERE = pathlib.Path(__file__).resolve().parent
W1DIR = HERE.parents[1] / 'gauge_loop_so77_2026-11-05' / 'w1'
sys.path.insert(0, str(W1DIR)); sys.path.insert(0, str(W1DIR.parent / 'phase0'))
from fields import Content                                          # noqa: E402
rng = np.random.default_rng(20261113 + 3)
C = Content(with_sigma=True); n = C.n
dense = pickle.load(open(HERE / 'xv_dense.pkl', 'rb'))
names = list(dense)

def zs(Phi):
    out = {}
    for f, nc in C.fields:
        o = C.off[f]; out[f] = (Phi[:, o:o + nc] + 1j * Phi[:, o + nc:o + 2 * nc]) / math.sqrt(2)
    return out

def val_grad(name, Phi):
    """complex value (B,) and list of complex slot gradients."""
    slots, T = dense[name]; Z = zs(Phi); B = len(Phi); d = T.shape
    u = [Z[f].conj() if cj else Z[f] for f, cj in slots]
    W12 = (u[0][:, :, None] * u[1][:, None, :]).reshape(B, -1); W34 = (u[2][:, :, None] * u[3][:, None, :]).reshape(B, -1)
    Tm = T.reshape(d[0] * d[1], d[2] * d[3]); A = W12 @ Tm; Bm = W34 @ Tm.T
    V = np.sum(A * W34, 1); A3 = A.reshape(B, d[2], d[3]); B3 = Bm.reshape(B, d[0], d[1])
    gs = [np.einsum('bij,bj->bi', B3, u[1]), np.einsum('bij,bi->bj', B3, u[0]),
          np.einsum('bkl,bl->bk', A3, u[3]), np.einsum('bkl,bk->bl', A3, u[2])]
    return V, gs

def abs_grad(name, Phi):
    V, gs = val_grad(name, Phi); slots = dense[name][0]
    a = np.abs(V); c = np.conj(V) / np.maximum(a, 1e-300); G = np.zeros_like(Phi)
    for s, (f, cj) in enumerate(slots):
        o = C.off[f]; nc = C.nc[f]; g = c[:, None] * gs[s] / math.sqrt(2)
        G[:, o:o + nc] += g.real; G[:, o + nc:o + 2 * nc] += (g.imag if cj else -g.imag)
    return a, G

x = rng.normal(size=(1, n)); d = rng.normal(size=n); h = 1e-6; worst = 0
for nm in names:
    a0, g0 = abs_grad(nm, x); ap, _ = abs_grad(nm, x + h * d); am, _ = abs_grad(nm, x - h * d)
    worst = max(worst, abs((ap - am)[0] / (2 * h) - g0[0] @ d) / abs(g0[0] @ d))
print('gradient check (all 19, central differences): worst rel. dev %.1e' % worst)

# ---------------- rays ----------------
e = lambda i, a: np.eye(8)[2 * i + a]
H = lambda m: m.reshape(4, 2, 4, 2)
def unit(v): return v / np.linalg.norm(v)
c3 = np.zeros(4); c3[3] = 1; c0 = np.zeros(4); c0[0] = 1; c1 = np.zeros(4); c1[1] = 1; u0 = np.array([1.0, 0])
RAYS = {  # W1's special directions (w1_rg.special_starts), as 8x8 symmetric decuplet matrices
    'D5': np.outer(e(3, 0), e(3, 0)),
    'Sinv': np.kron(np.outer(c3, c3), np.eye(2)),
    'rank2colour': np.kron(np.outer(c0, c0) + np.outer(c1, c1), np.outer(u0, u0)),
    'S8': np.eye(8),
    'D5(colour 1)': np.outer(e(0, 0), e(0, 0)),
}
def ray(field, key): return unit(C.assemble({field: H(RAYS[key].astype(complex))}))
D5R = ray('R', 'D5'); D5L = ray('L', 'D5')
print('D5_R: |phi| = 1, Tr H^dag H = %.3f, 8x8 rank %d' % (np.sum(abs(C.tensor(D5R, 'R')) ** 2), np.linalg.matrix_rank(C.tensor(D5R, 'R').reshape(8, 8))))

# ---------------- (A) Taylor about D5 ----------------
def taylor(f):
    ts = np.linspace(-1, 1, 9); vals = np.array([f(t) for t in ts])
    c, *_ = np.linalg.lstsq(np.vander(ts, 5, increasing=True).astype(complex), vals, rcond=None)
    return np.abs(c)
print('\n(A) TAYLOR COEFFICIENTS ABOUT D5 (unit vector) along 24 random unit fluctuations in ALL 248 fields: max |c_k|.')
print('    c0 value, c1 gradient, c2 Hessian (tree masses), c3, c4. Base D5_R; last columns: c0-c2 at the parity image D5_L.')
print('    %-11s %9s %9s %9s %9s %9s   | %9s %9s %9s' % ('invariant', 'c0', 'c1', 'c2', 'c3', 'c4', 'c0(L)', 'c1(L)', 'c2(L)'))
dirs = [unit(rng.normal(size=n)) for _ in range(24)]
flag = []
for nm in names:
    mR = np.zeros(5); mL = np.zeros(5)
    for X in dirs:
        mR = np.maximum(mR, taylor(lambda t: val_grad(nm, (D5R + t * X)[None, :])[0][0]))
        mL = np.maximum(mL, taylor(lambda t: val_grad(nm, (D5L + t * X)[None, :])[0][0]))
    print('    %-11s %9.1e %9.1e %9.1e %9.1e %9.1e   | %9.1e %9.1e %9.1e' % (nm, *mR, *mL[:3]))
    if max(mR[:3].max(), mL[:3].max()) > 1e-10: flag.append(nm)
print('    -> invariants with a non-zero value, gradient or Hessian at D5_R or D5_L: %s' % (flag if flag else 'NONE of the 19 (hence none of the 38)'))
print('    exact Hessian test for all 19 at D5_R: max |d^2 I / d phi_a d phi_b| by a 4-point stencil on the gradient:')
def hess_abs(nm, q):
    def grads(Phi, c):
        V, gs = val_grad(nm, Phi); G = np.zeros_like(Phi)
        for s, (f, cj) in enumerate(dense[nm][0]):
            o = C.off[f]; nc = C.nc[f]; g = c * gs[s] / math.sqrt(2)
            G[:, o:o + nc] += g.real; G[:, o + nc:o + 2 * nc] += (g.imag if cj else -g.imag)
        return G
    hh = 0.37; E = np.eye(n); out = 0.0
    for c in (1.0, -1j):
        Hs = (8 * (grads(q[None, :] + hh * E, c) - grads(q[None, :] - hh * E, c)) - (grads(q[None, :] + 2 * hh * E, c) - grads(q[None, :] - 2 * hh * E, c))) / (12 * hh)
        out = max(out, np.abs(Hs).max())
    return out
hmax = {nm: hess_abs(nm, D5R) for nm in names}
gen = unit(rng.normal(size=n))
print('      max over the 19: %.1e   (for scale, the same quantity at a random unit point: %.2f .. %.2f)' %
      (max(hmax.values()), min(hess_abs(nm, gen) for nm in names[:6]), max(hess_abs(nm, gen) for nm in names[:6])))

# ---------------- (B) sup over the sphere ----------------
def sphere_max(fobj, starts, proj=None):
    best = []
    for s in starts:
        def obj(p):
            r = math.sqrt(p @ p); q = p / r
            phi = q if proj is None else proj @ q
            v, gr = fobj(phi[None, :]); v = v[0]; gr = gr[0] if proj is None else proj.T @ gr[0]
            return -v + (r * r - 1) ** 2, -(gr - (gr @ q) * q) / r + 4 * (r * r - 1) * p
        res = minimize(obj, s / np.linalg.norm(s), jac=True, method='L-BFGS-B', options=dict(maxiter=3000, gtol=1e-11, ftol=1e-15))
        q = res.x / np.linalg.norm(res.x); phi = q if proj is None else proj @ q
        best.append((fobj(phi[None, :])[0][0], phi))
    best.sort(key=lambda z: -z[0]); return best
print('\n(B) SUP OVER THE UNIT SPHERE (248 real fields; 16 random starts each) of |I| in the raw contraction normalisation,')
print('    s = sup|I|/N (N = 1/4 on the sphere), rms of |I|/N over 4000 random unit directions, and the maximiser\'s norms.')
SUP = {}; MAXQ = {}
rnd = rng.normal(size=(4000, n)); rnd /= np.linalg.norm(rnd, axis=1, keepdims=True)
for nm in names:
    res = sphere_max(lambda P_, nm=nm: abs_grad(nm, P_), rng.normal(size=(16, n)))
    vals = np.array([r[0] for r in res]); q = res[0][1]; SUP[nm] = 4 * vals[0]; MAXQ[nm] = q
    nr = {f: math.sqrt(np.sum(abs(C.z(q, f)) ** 2) * 2) for f in 'RLPS'}
    rms = 4 * math.sqrt(np.mean(np.abs(val_grad(nm, rnd)[0]) ** 2))
    print('    %-11s sup|I| = %.5f  s = %.5f  (%2d/16 starts within 1e-5)  rms/s = %.2e   |R| %.3f |L| %.3f |P| %.3f |S| %.3f' %
          (nm, vals[0], SUP[nm], int((vals > vals[0] * (1 - 1e-5)).sum()), rms / SUP[nm], nr['R'], nr['L'], nr['P'], nr['S']))

# ---------------- (C) values on the record's rays ----------------
print('\n(C) |Ihat| / N ON RAYS, Ihat = I / s (so 1 = the largest value any direction can have). X = 8 invariants: pure rays.')
print('    %-28s %10s %10s %10s' % ('ray', 'R^4', 'R^2L^2', 'L^4'))
def show8(label, phi):
    v = [4 * abs(val_grad(nm, phi[None, :])[0][0]) / SUP[nm] for nm in ('R^4', 'R^2L^2', 'L^4')]
    print('    %-28s %10.2e %10.2e %10.2e' % (label, *v)); return v
for k in RAYS:
    show8(k + '_R', ray('R', k))
show8('D5_R + D5_L (same colour)', unit(D5R + D5L))
show8('D5_R + D5_L (other colour)', unit(D5R + ray('L', 'D5(colour 1)')))
show8('Sinv_R + Sinv_L', unit(ray('R', 'Sinv') + ray('L', 'Sinv')))
show8('S8_R + S8_L', unit(ray('R', 'S8') + ray('L', 'S8')))
show8('rank2colour_R + rank2c_L', unit(ray('R', 'rank2colour') + ray('L', 'rank2colour')))
# maximum of R^2L^2 with R on a given ray and L free / L on D5
oS = C.off['S']
def proj_for(rR, rL):
    cols = []
    if rR is not None: cols.append(rR)
    if rL is not None: cols.append(rL)
    M = np.zeros((n, len(cols) + 120))
    for i, c in enumerate(cols): M[:, i] = c
    M[oS:oS + 120, len(cols):] = np.eye(120)
    return M
print('\n    X = 4 invariants (they need Sigma): max over Sigma (and over the split of the norm) of |Ihat|/N with the Delta part')
print('    held on the given ray(s). 8 random starts each. Zero means: blind for every Sigma direction.')
cases = [('R = D5', 'D5', None), ('R = Sinv', 'Sinv', None), ('R = rank2colour', 'rank2colour', None), ('R = S8', 'S8', None),
         ('L = D5', None, 'D5'), ('L = S8', None, 'S8'),
         ('R = D5, L = D5 same col.', 'D5', 'D5'), ('R = D5, L = D5 other col.', 'D5', 'D5(colour 1)'), ('R = S8, L = S8', 'S8', 'S8')]
n4 = [nm for nm in names if nm not in ('R^4', 'R^2L^2', 'L^4')]
print('    %-26s' % 'Delta ray(s)' + ' '.join('%9s' % nm.replace('#', '.')[:9] for nm in n4))
for label, kR, kL in cases:
    M = proj_for(ray('R', kR) if kR else None, ray('L', kL) if kL else None); row = []
    for nm in n4:
        res = sphere_max(lambda P_, nm=nm: abs_grad(nm, P_), rng.normal(size=(8, M.shape[1])), proj=M)
        row.append(4 * res[0][0] / SUP[nm])
    print('    %-26s' % label + ' '.join('%9.2e' % v for v in row))
print('\ndone')

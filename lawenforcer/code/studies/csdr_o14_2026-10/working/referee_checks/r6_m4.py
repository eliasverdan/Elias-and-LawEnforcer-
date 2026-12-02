"""Referee check r6: model M4 (Spin(10), the natural R in S in Spin(10), both spheres).

Base points e0 (S^5, isotropy so(5) on e1..e5) and e6 (S^3, isotropy so(3) on e7..e9): different from the note's.
  (i)  dim Hom_R((5,1), so(10)) and dim Hom_R((1,3), so(10)) from the equivariance equations (note uses 2 + 2);
  (ii) the quartic along z || y, standard Yang-Mills relative weights a^-4 : b^-4 : (+-) a^-2 b^-2 per unordered pair;
  (iii) Riemannian vacua including the third S^3 scalar w (the so(3)-adjoint direction);
  (iv) natural (5,3) class: minimum over the whole scalar sphere of the quartic form, as a function of a/b.
"""
import numpy as np
from scipy.optimize import minimize

rng = np.random.default_rng(9)
out = []


def say(s=''):
    print(s, flush=True)
    out.append(s)


def E(i, j, n=10):
    M = np.zeros((n, n)); M[i, j], M[j, i] = 1.0, -1.0
    return M


def comm(A, B):
    return A @ B - B @ A


r5 = [E(i, j) for i in range(1, 6) for j in range(i + 1, 6)]
m5 = [E(0, a) for a in range(1, 6)]
r3 = [E(i, j) for i in range(7, 10) for j in range(i + 1, 10)]
m3 = [E(6, al) for al in range(7, 10)]
rr = r5 + r3
allb = rr + m5 + m3
Ab = np.array([x.ravel() for x in allb]).T


def sc(X):
    c, *_ = np.linalg.lstsq(Ab, X.ravel(), rcond=None)
    return c


# structure constants
f55 = np.array([[sc(comm(m5[a], m5[b]))[:13] for b in range(5)] for a in range(5)])
f33 = np.array([[sc(comm(m3[a], m3[b]))[:13] for b in range(3)] for a in range(3)])
mixed = max(np.abs(comm(x, y)).max() for x in m5 for y in m3)
sym = max(np.abs(sc(comm(x, y))[13:]).max() for x in m5 + m3 for y in m5 + m3)
say(f'product of symmetric presentations: max |[P_a, P_alpha]| = {mixed:.1e}, max |f_ab^c| = {sym:.1e}')
g_rm = np.array([[sc(comm(rr[I], m))[13:] for m in m5 + m3] for I in range(13)])   # [r_I, m_A] = g_IA^B m_B

so10 = [E(i, j) for i in range(10) for j in range(i + 1, 10)]
Bso = np.array([x.ravel() for x in so10]).T / np.sqrt(2)
crd = lambda X: Bso.T @ X.ravel()
N = len(so10)
ad = [np.array([crd(comm(r_, x / np.sqrt(2))) for x in so10]).T for r_ in rr]


def hom_dim(block):
    idxs = list(range(5)) if block == 5 else list(range(5, 8))
    k = len(idxs)
    rows = []
    for I in range(13):
        for ai, A in enumerate(idxs):
            blk = np.zeros((N, k * N))
            blk[:, ai * N:(ai + 1) * N] += ad[I]
            for bi, Bb in enumerate(idxs):
                blk[:, bi * N:(bi + 1) * N] -= g_rm[I, A, Bb] * np.eye(N)
            rows.append(blk)
    Mx = np.vstack(rows)
    U, s, Vt = np.linalg.svd(Mx, full_matrices=True)
    rank = int(np.sum(s > 1e-9 * s[0]))
    return k * N - rank, Vt[rank:]


d5, k5 = hom_dim(5)
d3, k3 = hom_dim(3)
say(f'dim Hom_R((5,1), so(10)) = {d5};  dim Hom_R((1,3), so(10)) = {d3}   (the note\'s M4 uses 2 and 2)')
# identify the three S^3 directions: y0 (with e0), y6 (with e6), and w (so(3) adjoint)
cand3 = {'y0: E(alpha, 0)': [E(al, 0) for al in range(7, 10)],
         'y6: E(alpha, 6)': [E(al, 6) for al in range(7, 10)],
         'w : eps E(beta, gamma)': [E(8, 9), E(9, 7), E(7, 8)]}
for name, ph in cand3.items():
    v = np.concatenate([crd(p) for p in ph])
    res = np.linalg.norm(v - k3.T @ (k3 @ v)) / np.linalg.norm(v)
    say(f'  candidate S^3 scalar {name}: in the solution space, residual {res:.1e}')

# scalar parametrisation: S^5: z = (z0, z6): phi_a = z0 E(a,0) + z6 E(a,6); S^3: y = (y0, y6), w
def scal(p):
    z0, z6, y0, y6, w = p
    ph5 = [z0 * E(a, 0) + z6 * E(a, 6) for a in range(1, 6)]
    wv = [E(8, 9), E(9, 7), E(7, 8)]
    ph3 = [y0 * E(al, 0) + y6 * E(al, 6) + w * wv[i] for i, al in enumerate(range(7, 10))]
    return ph5, ph3


def V(p, a=1.0, b=1.0, s=1.0, quartic_only=False):
    ph5, ph3 = scal(p)
    t5 = t3 = tm = 0.0
    for i in range(5):
        for j in range(i + 1, 5):
            F = (0 if quartic_only else sum(f55[i, j, I] * rr[I] for I in range(13))) - comm(ph5[i], ph5[j])
            t5 += np.sum(F * F)
    for i in range(3):
        for j in range(i + 1, 3):
            F = (0 if quartic_only else sum(f33[i, j, I] * rr[I] for I in range(13))) - comm(ph3[i], ph3[j])
            t3 += np.sum(F * F)
    for i in range(5):
        for j in range(3):
            F = comm(ph5[i], ph3[j])
            tm += np.sum(F * F)
    return t5 / a ** 4 + t3 / b ** 4 + s * tm / (a * a * b * b)


# (ii) quartic along z || y (z0 = y0 = t), w = 0
u = np.array([1.0, 0, 1.0, 0, 0])
q5 = V(u, 1, 1e9, 0, True)          # only S^5 block
q3 = V(u, 1e9, 1, 0, True)
qm = V(u, 1e9, 1e9, 0, True)
q5 = V(u, 1, 1e6, 0.0, True) - 0  # S^5 part (b large kills S^3 part)
parts = []
for blk in ('55', '33', 'mix'):
    ph5, ph3 = scal(u)
    if blk == '55':
        parts.append(sum(np.sum(comm(ph5[i], ph5[j]) ** 2) for i in range(5) for j in range(i + 1, 5)))
    elif blk == '33':
        parts.append(sum(np.sum(comm(ph3[i], ph3[j]) ** 2) for i in range(3) for j in range(i + 1, 3)))
    else:
        parts.append(sum(np.sum(comm(ph5[i], ph3[j]) ** 2) for i in range(5) for j in range(3)))
say(f'(ii) quartic along z || y (w = 0): {parts[0]:.4f}/a^4 + {parts[1]:.4f}/b^4 -+ {parts[2]:.4f}/(a^2 b^2)  (note: 20, 6, 30)')
A5, A3, AX = parts
disc = AX ** 2 - 4 * A5 * A3
y1, y2 = (AX - np.sqrt(disc)) / (2 * A5), (AX + np.sqrt(disc)) / (2 * A5)
say(f'    natural class negative for a/b in ({1 / np.sqrt(y2):.6f}, {1 / np.sqrt(y1):.6f})  (note: 0.890, 2.051)')

# (iii) Riemannian vacua with w
cls = {}
for k in range(40):
    r = minimize(lambda p: V(p), rng.standard_normal(5) * 1.2, method='BFGS', options={'gtol': 1e-11})
    z0, z6, y0, y6, w = r.x
    key = (round(r.fun, 8), round(np.hypot(z0, z6), 5), round(np.hypot(y0, y6), 5), round(w, 5), round(z0 * y0 + z6 * y6, 5))
    cls[key] = cls.get(key, 0) + 1
say(f'(iii) Riemannian (a = b = 1), 40 BFGS starts: (V, |z|, |y|, w, z.y) -> {dict(sorted(cls.items()))}')
for wv_ in (1.0, -1.0, 0.5):
    say(f'    V at z = (1, 0), y = 0, w = {wv_:+.1f}: {V(np.array([1.0, 0, 0, 0, wv_])):.3e}')
say('    => besides the class |y| = 1, z.y = 0, there are V = 0 vacua with y = 0 and w = +-1 (the (3,1) and (1,3)')
say('       extensions of so(3) on R^3): M4 on S5 x S3 is DEGENERATE, not "one class".')

# (iv) natural class: min of the quartic form over the unit sphere of all five scalars
def qmin(ab, with_w=True):
    best = np.inf
    for k in range(25):
        p0 = rng.standard_normal(5)
        if not with_w:
            p0[4] = 0
        def fq(p):
            if not with_w:
                p = np.concatenate([p[:4], [0.0]])
            p = p / np.linalg.norm(p)
            return V(p, ab, 1.0, -1.0, True)
        r = minimize(fq, p0 if with_w else p0[:4] if False else p0, method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-12, 'maxiter': 20000})
        best = min(best, r.fun)
    return best


say('(iv) natural (5,3) class: min over the unit scalar sphere of the quartic coefficient c4 (negative = unbounded below)')
for ab in (0.5, 0.7, 0.85, 0.89, 0.95, 1.0, 1.322, 2.0, 2.06, 2.5, 3.0, 5.0):
    say(f'    a/b = {ab:5.3f}: min c4 without w = {qmin(ab, False):+.5f}; with w = {qmin(ab, True):+.5f}')
open(__file__.replace('.py', '_output.txt'), 'w').write('\n'.join(out) + '\n')

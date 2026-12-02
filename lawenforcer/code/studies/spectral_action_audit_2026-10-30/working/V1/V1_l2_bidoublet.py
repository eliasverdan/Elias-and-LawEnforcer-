"""V1_l2_bidoublet.py -- verifier V1, item 3 (finding L-2).

Own construction of the one-family finite operator D_E(phi, H) on H_F = (L, R, L^c, R^c), 8 + 8 + 8 + 8:
  D = [[0, Y, 0, 0], [Y^dag, 0, 0, H^dag], [0, 0, 0, conj(Y)], [0, H, Y^T, 0]],  Y = 1_4 (x) phi  (bidoublet),
  H in Sym^2(C^8) the Majorana block (R -> R^c), index (colour I = 0..3, R-isospin a = 0, 1), lepton colour I = 3.
At phi = 0 the spectrum of D^2 is the Takagi values^2 of H, each twice, plus 16 zeros (RS lem:density): checked.
Density (RS lem:density): V = sum_{mu in spec D^2} F(mu/Lambda^2), F(m) = int_0^inf (v - m)_+ f(v) dv, so
  V(a) - V(b) = int_0^inf f(v) W(v) dv,  W(v) = sum_i (v - mu_i^a)_+ - sum_i (v - mu_i^b)_+.
For phi = 0 and a rank-one (majorising) Majorana spectrum W >= 0 (Karamata), so V(rank one) >= V(spread) for f >= 0.
Test: phi != 0, equal phi and equal ||H|| (equal Tr D^2). Find where W < 0, build a POSITIVE cutoff peaked there
  (f > 0 everywhere => pi_f > 0, no ghost), and evaluate V(rank one) - V(spread).
CONTROLS: the same cutoff at phi = 0 must give V(rank one) - V(spread) > 0; W at phi = 0 must be >= 0 everywhere;
  a Gaussian kernel check of F against direct quadrature.
Scaling: -min W / max W versus |phi|/m_R; fitted power.
"""
import numpy as np
from scipy.integrate import quad

def composite(X):
    # H_(Ia,Jb) = X_(J,a) X_(I,b)   (RS / RA convention), index Ia -> 2*I + a
    H = np.zeros((8, 8), complex)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b in range(2):
                    H[2 * I + a, 2 * J + b] = X[J, a] * X[I, b]
    return H

def DE(phi, H):
    Y = np.kron(np.eye(4), phi)
    Z = np.zeros((8, 8), complex)
    return np.block([[Z, Y, Z, Z],
                     [Y.conj().T, Z, Z, H.conj().T],
                     [Z, Z, Z, Y.conj()],
                     [Z, H, Y.T, Z]])

def spec2(phi, H):
    D = DE(phi, H)
    assert np.allclose(D, D.conj().T)
    return np.sort(np.linalg.eigvalsh(D @ D))

def takagi2(H):
    return np.sort(np.linalg.svd(H, compute_uv=False) ** 2)

# ---- configurations at fixed norm sum_k sigma_k^2 = M (m_R = Lambda = 1 -> M = 1)
e_nu = np.zeros((4, 2), complex); e_nu[3, 0] = 1.0                          # lepton colour, R-isospin up: nu_R line
def X_rank1(M=1.0):
    return np.sqrt(np.sqrt(M)) * e_nu                                       # H = sqrt(M) e e^T, sigma = sqrt(M)
def X_spread(M=1.0, ratio=1.0, c2=0):
    # singular values x, y = ratio x, c1 = lepton colour, c2 = colour c2, r1 = up, r2 = down
    X = np.zeros((4, 2), complex); X[3, 0] = 1.0; X[c2, 1] = ratio
    s = takagi2(composite(X)).sum()
    return X * (M / s) ** 0.25

def check_phi0():
    H1 = composite(X_rank1()); Hs = composite(X_spread())
    for H in (H1, Hs):
        sp = spec2(np.zeros((2, 2)), H)
        t = takagi2(H)
        expect = np.sort(np.concatenate([t, t, np.zeros(16)]))
        assert np.allclose(sp, expect, atol=1e-12)
    return takagi2(H1), takagi2(Hs)

t1, ts = check_phi0()
print('phi = 0: spectrum of D^2 = Takagi^2 twice + 16 zeros: PASS. Takagi^2 rank one %s ; cone spread y = x %s'
      % (np.round(t1[-1:], 6), np.round(ts[-4:], 6)))

def W_of(v, mua, mub):
    return np.maximum(v[:, None] - mua[None, :], 0).sum(1) - np.maximum(v[:, None] - mub[None, :], 0).sum(1)

def Fm(m, f, vmax=60.0):
    return quad(lambda v: (v - m) * f(v), m, vmax, limit=400, epsabs=1e-14, epsrel=1e-12)[0]

def Vdiff(mua, mub, f, pts):
    # V(a) - V(b) = sum F(mu_a) - sum F(mu_b); computed as int f W (avoids cancellation), with breakpoints
    edges = np.unique(np.concatenate([[0.0], mua, mub, pts, [60.0]]))
    tot = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        tot += quad(lambda v: f(v) * W_of(np.array([v]), mua, mub)[0], lo, hi, limit=200, epsabs=1e-15)[0]
    return tot

def phis(a, kind):
    if kind == 'quaternionic':
        return a * np.eye(2, dtype=complex)
    rng = np.random.default_rng(7)
    P = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    return a * P / np.sqrt(0.5 * np.trace(P.conj().T @ P).real)        # |phi|^2 = (1/2) tr phi^dag phi = a^2

H1 = composite(X_rank1()); Hs = composite(X_spread())
v = np.linspace(0.0, 3.0, 30001)
print('')
print('W(v) sign structure (rank one minus cone spread y = x), M = (m_R/Lambda)^2 = 1:')
for kind in ('quaternionic', 'random'):
    for a in (0.0, 0.3):
        p = phis(a, kind)
        mua, mub = spec2(p, H1), spec2(p, Hs)
        assert abs(mua.sum() - mub.sum()) < 1e-10           # equal Tr D^2
        W = W_of(v, mua, mub)
        neg = v[W < -1e-14]
        win = (neg.min(), neg.max()) if neg.size else None
        print('  %-12s |phi|/m_R = %.2f : min W = %+.6e at v = %.4f ; max W = %+.6e ; negative window %s'
              % (kind, a, W.min(), v[np.argmin(W)], W.max(), ('[%.4f, %.4f]' % win) if win else 'none'))

# ---- the counterexample: positive cutoff peaked on the negative window
a = 0.3
p = phis(a, 'quaternionic')
mua, mub = spec2(p, H1), spec2(p, Hs)
W = W_of(v, mua, mub)
neg = v[W < -1e-14]
lo, hi = neg.min(), neg.max()
c, hw = 0.5 * (lo + hi), 0.5 * (hi - lo)
def bump(x):
    y = (x - c) / hw
    return np.where(np.abs(y) < 1, (1 - y * y) ** 3, 0.0)     # C^2 bump supported on the window
for eps in (1e-2, 1e-1):
    f = lambda x, eps=eps: eps * np.exp(-x) + bump(x)
    d_phi = Vdiff(mua, mub, f, [lo, hi, c])
    m0a, m0b = spec2(np.zeros((2, 2)), H1), spec2(np.zeros((2, 2)), Hs)
    d_0 = Vdiff(m0a, m0b, f, [lo, hi, c])
    print('')
    print('cutoff f = %.0e e^-u + C^2 bump on [%.4f, %.4f] (f > 0 everywhere):' % (eps, lo, hi))
    print('  |phi| = 0.3 m_R : V(rank one) - V(spread) = %+.4e  -> rank one preferred: %s' % (d_phi, d_phi < 0))
    print('  CONTROL phi = 0 : V(rank one) - V(spread) = %+.4e  -> lock obeyed (must be > 0): %s' % (d_0, d_0 > 0))
# completely monotone cutoff at the same phi
f = lambda x: np.exp(-x)
print('  heat kernel e^-u at |phi| = 0.3 m_R: V(rank one) - V(spread) = %+.4e' % Vdiff(mua, mub, f, [lo, hi]))

# ---- F against direct quadrature for one value (code control)
fg = lambda x: np.exp(-x)
print('')
print('code control: F(0.7) for e^-u: quadrature %.12f vs exact e^-0.7 = %.12f' % (Fm(0.7, fg), np.exp(-0.7)))

# ---- scaling of the violation with |phi|/m_R
print('')
print('scaling: -min W / max W (rank one vs cone spread), and the negative-window location')
rows = []
for kind in ('quaternionic', 'random'):
    for a in (0.003, 0.01, 0.03, 0.1, 0.3):
        p = phis(a, kind)
        mua, mub = spec2(p, H1), spec2(p, Hs)
        vv = np.unique(np.concatenate([np.linspace(0, 3, 20001), mua, mub,
                                       np.geomspace(1e-8, 1e-1, 4000)]))
        W = W_of(vv, mua, mub)
        r = -W.min() / W.max()
        rows.append((kind, a, r, vv[np.argmin(W)]))
        print('  %-12s a = %.3f : ratio = %.6e  ratio/a^2 = %.6f  argmin W at v = %.3e (a^2 = %.3e)'
              % (kind, a, r, r / a ** 2, vv[np.argmin(W)], a * a))
for kind in ('quaternionic', 'random'):
    A = np.array([q[1] for q in rows if q[0] == kind]); R = np.array([q[2] for q in rows if q[0] == kind])
    pw = np.polyfit(np.log(A[:3]), np.log(R[:3]), 1)[0]
    print('  fitted power (%s, a <= 0.03): %.4f' % (kind, pw))

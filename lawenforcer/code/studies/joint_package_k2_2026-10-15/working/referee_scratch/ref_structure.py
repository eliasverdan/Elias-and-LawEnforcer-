"""Referee structural checks (independent of jp_structure.py).

(a) Invariant composites of the two quotient targets.  A1: (C^8 x C^8)/<c>, c = (-1, -1) on (X_L, X_R).
    A2: (C^8/+-1) x (C^8/+-1), i.e. Z2^L and Z2^R separately.  Which composites are invariant:
    S_L = X_L X_L^T, S_R, N = X_R X_L^dag, M = X_R X_L^T, and the Hermitian K_L = X_L X_L^dag, K_R = X_R X_R^dag.
(b) The identity O^2 = sum S_L^*(ai)(bk) Phi_ij Phi_kl S_R(aj)(bl), O = X_L^dag Phi X_R, and its split into the
    (10,3) x (10,3) part (symmetric in SU(4) and SU(2)) and the (6,1) x (6,1) part (antisymmetric in both).
(c) |X_L|^2 = ||S_L||_F is a function of S_L, but not a smooth (ambient) function of S_L: along the line
    S = t S_0 through the apex its one-sided derivatives in t differ.
(d) The left cone under a holomorphic source t (rank one), in the two function rings:
    A2-S (polynomials in S): V = m2 |S|^2 - 2 Re tr(t^dag S)  -> minimum on the cone at S = t/m2;
    A2-X (orbifold ring, Hermitian mass allowed): V = mchi2 |X|^2 + lam |X|^4 - 2 Re tr(t^dag X X^T)
    -> X = 0 unless 2|t| > mchi2.  Checked by direct minimisation over X in C^8 (random starts).
Read-only on the repo; output ref_structure_output.txt in this folder.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..'))
sys.path.insert(0, os.path.join(SR, 'scripts', '_deps'))
import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402

OUT = []


def out(s=''):
    OUT.append(str(s))
    print(s)


rng = np.random.default_rng(777)


def cr(*sh):
    return rng.normal(size=sh) + 1j * rng.normal(size=sh)


# ---- (a)
worst = {}
for _ in range(500):
    XL, XR = cr(4, 2), cr(4, 2)
    xl, xr = XL.reshape(-1), XR.reshape(-1)
    comps = {
        'S_L': lambda a, b: np.outer(a, a),
        'S_R': lambda a, b: np.outer(b, b),
        'N=X_R X_L^dag': lambda a, b: np.outer(b, a.conj()),
        'M=X_R X_L^T': lambda a, b: np.outer(b, a),
        'K_L=X_L X_L^dag': lambda a, b: np.outer(a, a.conj()),
        'K_R=X_R X_R^dag': lambda a, b: np.outer(b, b.conj()),
    }
    for nm, f in comps.items():
        v0 = f(xl, xr)
        for g, (sl, sr) in {'c': (-1, -1), 'Z2L': (-1, 1), 'Z2R': (1, -1)}.items():
            d = np.abs(f(sl * xl, sr * xr) - v0).max() / np.abs(v0).max()
            worst[(nm, g)] = max(worst.get((nm, g), 0.0), d)
out('(a) invariance of composites (max relative change; 0 = invariant, 2 = odd):')
for nm in ['S_L', 'S_R', 'N=X_R X_L^dag', 'M=X_R X_L^T', 'K_L=X_L X_L^dag', 'K_R=X_R X_R^dag']:
    row = {g: worst[(nm, g)] for g in ['c', 'Z2L', 'Z2R']}
    inA1 = row['c'] < 1e-12
    inA2 = row['Z2L'] < 1e-12 and row['Z2R'] < 1e-12
    out('   %-16s c %.0e  Z2L %.0e  Z2R %.0e  -> invariant on A1: %s, on A2: %s' % (
        nm, row['c'], row['Z2L'], row['Z2R'], inA1, inA2))
out('   K_L, K_R (hence |X_L|^2 = tr K_L and the portal |X_L|^2 |X_R|^2) are invariant on BOTH targets;')
out('   M = X_R X_L^T (the (6+10,2,2)) is invariant on A1 and missing from the note\'s A1 list.')

# ---- (b)
def split(S):
    """S[a,i,b,k] symmetric under (a,i)<->(b,k): the (10,3) part (sym in a<->b and in i<->k) and the rest, which is
    the (6,1) part (antisym in both)."""
    Sab = 0.5 * (S + S.transpose(2, 1, 0, 3))      # sym in a<->b
    Ss = 0.5 * (Sab + Sab.transpose(0, 3, 2, 1))   # and sym in i<->k
    return Ss, S - Ss


w = 0.0
part_ratio = []
for _ in range(2000):
    XL, XR, Phi = cr(4, 2), cr(4, 2), cr(2, 2)
    O = np.einsum('ai,ij,aj->', XL.conj(), Phi, XR)
    SL = np.einsum('ai,bk->aibk', XL, XL)
    SR = np.einsum('aj,bl->ajbl', XR, XR)
    Q = np.einsum('aibk,ij,kl,ajbl->', SL.conj(), Phi, Phi, SR)
    w = max(w, abs(Q - O ** 2) / abs(O) ** 2)
    SLs, SLa = split(SL)
    SRs, SRa = split(SR)
    Qs = np.einsum('aibk,ij,kl,ajbl->', SLs.conj(), Phi, Phi, SRs)
    Qa = np.einsum('aibk,ij,kl,ajbl->', SLa.conj(), Phi, Phi, SRa)
    Qx = Q - Qs - Qa
    part_ratio.append((abs(Qs) / abs(Q), abs(Qa) / abs(Q), abs(Qx) / abs(Q)))
pr = np.array(part_ratio)
out('(b) O^2 = S_L^* Phi Phi S_R: max rel. dev. %.1e (2000 configurations)' % w)
out('    split: |(10,3)x(10,3) part|/|total| median %.2f, |(6,1)x(6,1) part|/|total| median %.2f, cross terms max %.1e'
    % (np.median(pr[:, 0]), np.median(pr[:, 1]), pr[:, 2].max()))
out('    so the contraction is the (10,3)x(10,3) beta-type term PLUS a (6,1,1)x(6,1,1) det-Phi term; at the one-sided')
out('    vacuum <S_R> has no (6,1,1) part, so only the beta-type piece sources S_L.')
x0 = np.zeros((4, 2), complex)
x0[3, 0] = 1.0
S0 = np.einsum('aj,bl->ajbl', x0, x0)
S0s, S0a = split(S0)
out('    check: (6,1) part of <S_R> = X0 X0^T with X0 = e_lepton (x) e_up: %.1e' % np.abs(S0a).max())

# ---- (c)
X0 = cr(8)
S0m = np.outer(X0, X0)
nS0 = np.linalg.norm(S0m)
h = 1e-6
fplus = (np.linalg.norm(h * S0m) - 0.0) / h
fminus = (np.linalg.norm(-h * S0m) - 0.0) / (-h)
out('(c) ||t S0||_F along the real line through the apex: d/dt at 0+ = %.4f, at 0- = %.4f (||S0|| = %.4f): not smooth'
    % (fplus, fminus, nS0))

# ---- (d)
u = cr(8)
u /= np.linalg.norm(u)
tau = 0.7 + 0.4j
t = tau * np.outer(u, u)            # rank-one source


def vec2c(v):
    return v[:8] + 1j * v[8:]


def V_S(v, m2):
    X = vec2c(v)
    S = np.outer(X, X)
    return m2 * np.vdot(S, S).real - 2 * np.real(np.vdot(t, S))


def V_X(v, mchi2, lam):
    X = vec2c(v)
    S = np.outer(X, X)
    return mchi2 * np.vdot(X, X).real + lam * np.vdot(S, S).real - 2 * np.real(np.vdot(t, S))


best = None
for s in range(40):
    r = minimize(V_S, rng.normal(size=16), args=(1.3,), method='BFGS', options={'gtol': 1e-12})
    if best is None or r.fun < best.fun:
        best = r
Xb = vec2c(best.x)
Sb = np.outer(Xb, Xb)
out('(d) A2-S: V = m2|S|^2 - 2Re<t,S> on the cone (m2 = 1.3): min at S = t/m2 to %.1e; V_min = %.6f vs -|t|^2/m2 = %.6f'
    % (np.abs(Sb - t / 1.3).max(), best.fun, -abs(tau) ** 2 / 1.3))
for mchi2 in [0.5 * abs(tau), 1.5 * abs(tau), 2.5 * abs(tau), 10 * abs(tau)]:
    best = None
    for s in range(40):
        r = minimize(V_X, rng.normal(size=16) * 0.7, args=(mchi2, 1.3), method='BFGS', options={'gtol': 1e-12})
        if best is None or r.fun < best.fun:
            best = r
    Xb = vec2c(best.x)
    out('    A2-X: mchi2/|t| = %.1f: |X|^2 at the minimum = %.3e (prediction: max(0, (2|t| - mchi2)/(2 lam)) = %.3e)'
        % (mchi2 / abs(tau), np.vdot(Xb, Xb).real, max(0.0, (2 * abs(tau) - mchi2) / (2 * 1.3))))
out('    So with a Hermitian mass above 2|t| the left cone stays at its tip: no type II from the S_L tadpole.')
with open(os.path.join(HERE, 'ref_structure_output.txt'), 'wb') as fh:
    fh.write(('\n'.join(OUT) + '\n').encode('utf-8'))

"""r9_cert_float.py -- referee 3 (resumed): the certificates whose crossing matrix X was NOT re-derived exactly in r2/r2b
(G2 14, SO(7) 35, SO(9) 16, Sp(6) 14; plus the two-component G2 7, SO(7) 8 and the control SO(10) 45): floating-point check of
q(H) = X p(H) on random H with my own representations, and of  L - F(H) = alpha.p + beta.q >= 0.
(importing r2_cert re-runs its parts 1 and 2.)"""
import numpy as np
import r2_cert as r
from ref_lib import *


def so_sub_spinor(N, M, chir=+1):
    S = so_spinor(M, chir)
    idx = [k for k, (i, j) in enumerate([(i, j) for i in range(M) for j in range(i + 1, M)]) if j < N]
    return S[idx]


def chan_weights(H, T, eig, tchan):
    """weights of H(x)H (s) or H(x)Hbar (t) on the eigenspaces of Omega (eigenvalues eig), from moments; + annihilation residual."""
    if tchan:
        Psi = np.outer(H, H.conj())
        op = lambda P: -np.einsum('aij,jk,akl->il', T, P, T, optimize=True)
    else:
        Psi = np.outer(H, H)
        op = lambda P: np.einsum('aij,jk,alk->il', T, P, T, optimize=True)
    eig = [float(x) for x in eig]
    rr = len(eig)
    seq = [Psi]
    for _ in range(rr):
        seq.append(op(seq[-1]))
    mom = [np.vdot(seq[0], seq[n]).real for n in range(rr)]
    p = np.linalg.solve(np.array([[e ** n for e in eig] for n in range(rr)]), np.array(mom) / mom[0])
    cur = Psi
    for e in eig:
        cur = op(cur) - e * cur
    return p, np.abs(cur).max()


def sp_fund(n):
    N = 2 * n
    J = np.zeros((N, N)); J[:n, n:] = np.eye(n); J[n:, :n] = -np.eye(n)
    # Hermitian T with T^T J + J T = 0
    basis = []
    for i in range(N):
        for j in range(i, N):
            A = np.zeros((N, N), complex); A[i, j] = 1; A[j, i] = 1; basis.append(A)
            if j > i:
                A = np.zeros((N, N), complex); A[i, j] = 1j; A[j, i] = -1j; basis.append(A)
    rows = np.array([np.concatenate([(B.T @ J + J @ B).real.ravel(), (B.T @ J + J @ B).imag.ravel()]) for B in basis]).T
    u, s, vt = np.linalg.svd(rows)
    null = vt[np.sum(s > 1e-9):]
    G = [sum(c * B for c, B in zip(v, basis)) for v in null]
    # orthonormalise in the trace form
    Gm = np.array([[np.trace(a @ b).real for b in G] for a in G])
    w, U = np.linalg.eigh(Gm)
    G = [sum(U[k, i] * G[k] for k in range(len(G))) / np.sqrt(w[i]) for i in range(len(G))]
    return np.array(G)


g7 = g2_seven()
V7 = so_vec(7)
s8 = so_sub_spinor(7, 8)
s16 = so_sub_spinor(9, 10)
V10 = so_vec(10)
sp6 = sp_fund(3)
assert len(sp6) == 21
print('PART 4: floating-point check of the crossing matrices not re-derived exactly')
reps = [('G2 7', lambda: g7), ('G2 14', lambda: sub(tensor(g7, g7), C2=8.0, dim=14)),
        ('SO7 8', lambda: s8), ('SO7 35', lambda: top(s8, s8, 35)),
        ('SO9 16', lambda: s16), ('Sp6 14', lambda: sub(tensor(sp6, sp6), dim=14, C2=6.0)),
        ('SO10 45', lambda: sub(tensor(V10, V10), C2=16.0, dim=45))]
rng = np.random.default_rng(4)
for name, mk in reps:
    c = r.certs[name]
    try:
        T = mk()
    except AssertionError as ex:
        print(f'   {name}: construction failed {ex}'); continue
    w, e, X = c['w_R'], c['t-channel eigenvalues'], np.array([[float(x) for x in row] for row in c['X']])
    keys = [k for k in c.keys()]
    d = T.shape[1]
    worst = 0; res = 0; qmin = 1; slack_min = 1e9
    L = float(c['L']) if 'L' in c else None
    kR = np.array([float(x) for x in c['k_R']]) if 'k_R' in c else None
    al = np.array([float(x) for x in c['alpha']]) if 'alpha' in c else None
    be = np.array([float(x) for x in c['beta']]) if 'beta' in c else None
    for trial in range(12):
        H = rng.normal(size=d) + 1j * rng.normal(size=d); H /= np.linalg.norm(H)
        p, r1 = chan_weights(H, T, w, False)
        q, r2 = chan_weights(H, T, [-x for x in e], True)
        worst = max(worst, np.abs(q - X @ p).max()); res = max(res, r1, r2); qmin = min(qmin, q.min(), p.min())
        if L is not None and kR is not None:
            Fv = F(H, T)
            slack_min = min(slack_min, L - Fv)
            worst = max(worst, abs((L - Fv) - (al @ p + be @ q)), abs(Fv - kR @ p))
    print(f'   {name:8s} dim {d:3d} C2 = {casimir(T)[0, 0].real:.4f}: ns = {len(w)}, nt = {len(e)};  minimal-polynomial residual {res:.1e};  max |q - X p|, |F - k.p|, |L - F - alpha.p - beta.q| = {worst:.1e};'
          f'  min weight {qmin:+.1e};  min (L - F) over samples {slack_min:.4f}   [cert keys: {keys if name == "G2 7" else ""}]', flush=True)

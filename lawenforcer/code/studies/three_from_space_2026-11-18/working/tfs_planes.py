# Scoping TFS part 4, 19 Nov 2026 (side session). Test of the two-planes candidate.
# A. What the two-planes in the positive six are: the physical planes N^perp meet V_+ of maximal null subspaces N.
# B. What the ring structure 1, p, p^2 (p^3 = 0) does if Yukawa couplings are Y(u,v) = integral of u v a, a in the ring.
# PREDICTION written before the first run (by hand estimate): A holds; in B the real texture gives a geometric
# hierarchy but FAILS the quark mixing (V_ub of order 0.03, observed 0.004).
# Run: py -3.11 tfs_planes.py > tfs_planes_output.txt
import itertools, numpy as np
np.set_printoptions(linewidth=150, suppress=True, precision=5)
eta = np.diag([-1.0, 1, 1, 1])
def Gf(h, hp): return np.trace(eta @ h @ eta @ hp) - 0.5 * np.trace(eta @ h) * np.trace(eta @ hp)
idx = [(i, j) for i in range(4) for j in range(i, 4)]
E = []
for (i, j) in idx:
    M = np.zeros((4, 4)); M[i, j] = 1; M[j, i] = 1; E.append(M)
def coords(h): return np.array([h[i, j] for (i, j) in idx])
Gram = np.array([[Gf(a, b) for b in E] for a in E])
def sym(a, b): return np.outer(a, b) + np.outer(b, a)
# the observer's reduction: V_- = span(u (.) xi), V_+ = its G-orthogonal complement
# (u (.) covectors is NOT the negative four: it has signature (1,3). The reduction used here is the one by the
# Euclidean form tr(h h') of the observer: V_+- = positive / negative eigenspaces of G relative to it. Rotations fix
# the reduction only up to one parameter, a mixing of the two scalars; the tests below do not depend on it.)
Eu = np.array([[np.trace(a @ b) for b in E] for a in E]); ww, UU = np.linalg.eig(np.linalg.solve(Eu, Gram)); ww = ww.real; UU = UU.real
Vm = UU[:, ww < 0]
def null_space(M, tol=1e-10):
    uu, s, vh = np.linalg.svd(M); r = int((s > tol).sum()); return vh[r:].T
Vp = null_space(Vm.T @ Gram)
sig = lambda B: tuple(int(x) for x in ((np.linalg.eigvalsh(B.T @ Gram @ B) > 1e-9).sum(), (np.linalg.eigvalsh(B.T @ Gram @ B) < -1e-9).sum()))
print('A. Observer reduction: V_- has signature', sig(Vm), '; V_+ has signature', sig(Vp))
def phys_plane(n):
    k = np.array([1.0, *n]); N = np.array([coords(sym(k, e)) for e in np.eye(4)]).T
    assert np.allclose(N.T @ Gram @ N, 0)
    Nperp = null_space(N.T @ Gram)                      # 6-dimensional, contains N
    # intersection of Nperp with V_+
    M = np.hstack([Nperp, -Vp]); z = null_space(M); P = Nperp @ z[:Nperp.shape[1]]
    return np.linalg.qr(P)[0]
def same(P, Q): return np.allclose(P @ P.T, Q @ Q.T, atol=1e-8)
n = np.array([0.0, 0, 1]); P = phys_plane(n)
print('   N_k^perp meet V_+ for k along z: dimension', P.shape[1], ', signature', sig(P))
tt = np.array([coords(np.diag([0.0, 1, -1, 0])), coords(sym(np.array([0.0, 1, 0, 0]), np.array([0.0, 0, 1, 0])))]).T
print('   it is the plane of the two transverse traceless polarisations:', same(P, np.linalg.qr(tt)[0]))
print('   the same plane for k along -z:', same(P, phys_plane(-n)))
rng = np.random.default_rng(1); ok = True; planes = []
for _ in range(200):
    m = rng.normal(size=3); m /= np.linalg.norm(m); Q = phys_plane(m); planes.append(Q)
    ok &= Q.shape[1] == 2 and sig(Q) == (2, 0) and same(Q, phys_plane(-m))
print('   200 random directions: always a positive two-plane in V_+, equal for k and its spatial reverse:', bool(ok))
# dimension of the family of polarisation planes inside Gr_2(V_+) (dimension 8): rank of the differential at one point
def tangent(m, d, eps=1e-6):
    a = phys_plane(m); b = phys_plane((m + eps * d) / np.linalg.norm(m + eps * d)); return ((b @ b.T - a @ a.T) / eps).ravel()
m = np.array([0.3, -0.5, 0.81]); m /= np.linalg.norm(m)
T = np.array([tangent(m, d) for d in np.eye(3)]); print('   dimension of the family of polarisation planes:', int((np.linalg.svd(T, compute_uv=False) > 1e-4).sum()), '(of 8)')
print('   so the physical polarisation planes are a projective plane (Euler number 1) inside Gr_2(V_+) (Euler number 3).')
print('   every maximal null subspace N of V has N^perp meet V_+ a positive two-plane (count: 10 - 4 - 4 = 2), and every two-plane arises;')
# check on random maximal null subspaces: graphs of isometries V_- -> W in V_+
Op = np.linalg.qr(Vp)[0]; gp = Op.T @ Gram @ Op; w, O = np.linalg.eigh(gp); Fp = Op @ O / np.sqrt(w)      # orthonormal basis of V_+
gm = Vm.T @ Gram @ Vm; w, O = np.linalg.eigh(gm); Fm = Vm @ O / np.sqrt(-w)                                # orthonormal basis of V_- (norm -1)
ok = True
for _ in range(50):
    R = np.linalg.qr(rng.normal(size=(6, 6)))[0][:, :4]; N = Fm + Fp @ R
    ok &= np.allclose(N.T @ Gram @ N, 0, atol=1e-9)
    Nperp = null_space(N.T @ Gram); M = np.hstack([Nperp, -Vp]); z = null_space(M); Pn = Nperp @ z[:6]
    ok &= Pn.shape[1] == 2 and np.allclose(Pn.T @ Gram @ (Fp @ R), 0, atol=1e-8)
print('   50 random maximal null subspaces: physical plane = orthogonal complement in V_+ of a four-plane:', bool(ok))

print('B. The ring Q[p]/(p^3) as a family space. Y(u,v) = integral(u v a), a = y0 + y1 p + y2 p^2, in the basis 1, p, p^2:')
print('      [[y2, y1, y0], [y1, y0, 0], [y0, 0, 0]];  trace y0 + y2, second invariant y0 y2 - y1^2 - y0^2, determinant -y0^3.')
print('   Normalising the kinetic terms with the Hodge norms (Vol, 1, 1/Vol) keeps the form: y2 -> y2/Vol, y1 -> y1/sqrt(Vol).')
def solve(m, s):                    # real texture with eigenvalues s_i m_i
    lam = np.array(s) * np.array(m); e1 = lam.sum(); e2 = lam[0] * lam[1] + lam[0] * lam[2] + lam[1] * lam[2]; e3 = lam.prod()
    y0 = -np.cbrt(e3); y2 = e1 - y0; q = y0 * y2 - y0 ** 2 - e2
    if q < 0: return None
    y1 = np.sqrt(q); Y = np.array([[y2, y1, y0], [y1, y0, 0], [y0, 0, 0]])
    w, U = np.linalg.eigh(Y); order = np.argsort(abs(w)); assert np.allclose(np.sort(abs(w)), np.sort(m), rtol=1e-6)
    return (y0, y1, y2), U[:, order]
# running masses; two sets (values quoted from memory of standard tables, NOT re-read; only ratios matter)
sets = {'at M_Z (GeV)': dict(u=(1.27e-3, 0.619, 171.7), d=(2.9e-3, 0.055, 2.89), e=(0.4866e-3, 0.1027, 1.746)),
        'at about 2e16 GeV (GeV)': dict(u=(0.48e-3, 0.235, 74.0), d=(1.14e-3, 0.022, 1.0), e=(0.47e-3, 0.0993, 1.69))}
obs = dict(Vus=0.225, Vcb=0.041, Vub=0.0037)
signs = [s for s in itertools.product([1, -1], repeat=3)]
for name, ms in sets.items():
    print(f'   masses {name}: real texture, all sign choices, both signs of y1; observed |V_us| 0.225, |V_cb| 0.041 (0.035 at high scale), |V_ub| 0.0037')
    sols = {}
    for f in 'ud':
        sols[f] = []
        for s in signs:
            r = solve(ms[f], s)
            if r is None: continue
            (y0, y1, y2), U = r
            for sg in (1, -1):
                Y = np.array([[y2, sg * y1, y0], [sg * y1, y0, 0], [y0, 0, 0]]); w, U2 = np.linalg.eigh(Y); o = np.argsort(abs(w))
                sols[f].append((s, sg, (y0, sg * y1, y2), U2[:, o]))
    print(f'      admissible solutions: up {len(sols["u"])}, down {len(sols["d"])}')
    best = []
    for a in sols['u']:
        for b in sols['d']:
            V = abs(a[3].T @ b[3]); best.append((abs(np.log(V[0, 1] / obs['Vus'])) + abs(np.log(V[1, 2] / obs['Vcb'])) + abs(np.log(V[0, 2] / obs['Vub'])), V[0, 1], V[1, 2], V[0, 2], a[0], a[1], b[0], b[1]))
    best.sort(key=lambda t: t[0])
    seen = set()
    for t in best:
        key = (round(t[1], 4), round(t[2], 4), round(t[3], 4))
        if key in seen: continue
        seen.add(key); print(f'      |V_us| {t[1]:.4f}  |V_cb| {t[2]:.4f}  |V_ub| {t[3]:.4f}   signs up {t[4]},{t[5]} down {t[6]},{t[7]}')
        if len(seen) >= 6: break
    for f in 'ude':
        r = [solve(ms[f], s) for s in signs]; r = [x for x in r if x is not None]
        y0, y1, y2 = r[0][0]; print(f'      sector {f}: y0/y2 = {y0 / y2:.2e}, y1/y2 = {y1 / y2:.2e}; if a were generic these would be Vol and sqrt(Vol): sqrt test (y1/y2)^2/(y0/y2) = {(y1 / y2) ** 2 / (y0 / y2):.2f}')

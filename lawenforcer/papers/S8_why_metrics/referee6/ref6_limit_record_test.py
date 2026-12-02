# Referee 6, item (g)(1): the record's own test function (rv_posthoc.py, limit_plane: eps = 1e-4, rank threshold
# 1e-7*s[0], comparison tolerance 1e-3) applied to EXACT covariant structures on Lambda^2 + V_1 whose limit plane
# is known in closed form and does not depend on the direction of approach.
# py -3.11 ref6_limit_record_test.py
import numpy as np
eta = np.diag([1., -1, -1, -1])
lpairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
def l_tomat(c):
    m = np.zeros((4, 4))
    for x, (i, j) in zip(c, lpairs):
        m[i, j] += x; m[j, i] -= x
    return m
def l_tovec(m): return np.array([m[i, j] for (i, j) in lpairs])
def wedge(a, b): return l_tovec(np.outer(a, b) - np.outer(b, a))
def Pop(k): return np.array([wedge(k, (eta @ k) @ l_tomat(e)) for e in np.eye(6)]).T      # b -> k ^ i_k b
star = np.zeros((6, 6))
for a, (i, j) in enumerate(lpairs):
    for b, (m, n) in enumerate(lpairs):
        if len({i, j, m, n}) == 4:
            star[b, a] = np.linalg.det(np.eye(4)[[i, j, m, n]]) * eta[i, i] * eta[j, j]
assert np.allclose(star @ star, -np.eye(6))
def struct(theta, phi):
    # s * (projector onto (cos theta + sin theta star)(k ^ V_1) along a second 3-plane fixed by phi), plus Maxwell on V_1
    I2 = np.eye(2); Jm = np.array([[0., -1], [1, 0]]); D = np.diag([1., 0])
    img = np.array([np.cos(theta), np.sin(theta)]); ker = np.array([-np.sin(phi), np.cos(phi)])
    Mproj = np.outer(img, np.array([ker[1], -ker[0]])) / (img[0] * ker[1] - img[1] * ker[0])
    A = np.array([I2.ravel(), Jm.ravel(), D.ravel(), (Jm @ D).ravel()]).T
    x, y, z, w_ = np.linalg.solve(A, Mproj.ravel())
    def Pi(k):
        s = k @ eta @ k
        out = np.zeros((10, 10))
        out[:6, :6] = s * (x * np.eye(6) + y * star) + (z * np.eye(6) + w_ * star) @ Pop(k)
        out[6:, 6:] = np.outer(k, eta @ k)
        return out
    return Pi, max(abs(x), abs(y), abs(z), abs(w_))
def record_limit_plane(Pi, kn, rng):
    planes = []
    for _ in range(3):
        t = rng.normal(size=4)
        M = Pi(kn + 1e-4 * t)
        U, s, Vt = np.linalg.svd(M)
        r = int((s > 1e-7 * s[0]).sum())
        planes.append(U[:, :r])
    r0 = planes[0].shape[1]
    stable = all(p.shape[1] == r0 for p in planes) and all(
        np.linalg.matrix_rank(np.hstack([planes[0], p]), tol=1e-3) == r0 for p in planes[1:])
    return stable, [p.shape[1] for p in planes]
kn = np.array([1., 0, 0, 1.])
rng = np.random.default_rng(7)
print('exact structures, generic rank 4, rank 3 at null k; exact limit plane (cos th + sin th star)(k^V_1) + R k for every direction')
for dth in (0.5, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5):
    Pi, cmax = struct(0.7, 0.7 - np.pi / 2 + dth)
    k1 = rng.normal(size=4)
    idem = np.abs(Pi(k1) @ Pi(k1) - (k1 @ eta @ k1) * Pi(k1)).max() / np.abs(Pi(k1)).max()
    res = [record_limit_plane(Pi, kn, rng) for _ in range(300)]
    unstable = sum(not r[0] for r in res)
    ranks = sorted({tuple(r[1]) for r in res if not r[0]})[:3]
    print(f'  largest coefficient {cmax:9.2e}: record test says "limit depends on direction" in {unstable:3d}/300 calls; '
          f'idempotency residual {idem:.1e}; ranks seen in flagged calls {ranks}')
# the same structures with a threshold-free exact comparison: gap between planes from different directions at eps -> 0
def plane(Mx, r):
    u, s, vt = np.linalg.svd(Mx); return u[:, :r]
for dth in (0.5, 1e-3, 1e-5):
    Pi, cmax = struct(0.7, 0.7 - np.pi / 2 + dth)
    u = np.cos(0.7) * np.eye(6) + np.sin(0.7) * star
    lim = np.zeros((10, 4)); lim[:6, :3] = plane(u @ np.array([wedge(kn, e) for e in np.eye(4)]).T, 3); lim[6:, 3] = kn / np.linalg.norm(kn)
    worst = 0
    for _ in range(100):
        t = rng.normal(size=4)
        # image computed from the columns of Pi(k') restricted to its exact rank 4 by QR with pivoting-free SVD on normalised matrix
        Mx = Pi(kn + 1e-6 * t)
        worst = max(worst, np.linalg.norm(plane(Mx, 4) @ plane(Mx, 4).T - lim @ lim.T, 2))
    print(f'  largest coefficient {cmax:9.2e}: worst distance of im Pi(k + 1e-6 t) from the closed-form limit plane over 100 directions: {worst:.2e}')

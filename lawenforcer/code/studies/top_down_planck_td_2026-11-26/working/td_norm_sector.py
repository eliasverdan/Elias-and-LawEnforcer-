"""TD C2: the one-loop scalar flow on the norm sector, running UP (26 Nov 2026).
V = sum_{ij} lam_ij A_i A_j, A_i = |phi_i|^2 (n_i real components, block i), lam symmetric. The set of such potentials
is the general O(n_1) x ... x O(n_k)-invariant quartic, closed under the scalar-only one-loop flow. Derived here from
16pi^2 dV/dt = (1/2) tr (V'')^2:
   16pi^2 d lam_jl/dt = 8 sum_i n_i lam_ij lam_il + 16 (lam_jj + lam_ll) lam_jl + 32 lam_jl^2.
Check: one block gives 8(n+8) lam^2 (O(n) with V = lam (phi^2)^2).  Record's normalisation V = (lam_N/4)(phi.phi)^2
divides exponents by 4: equal weights n = 128 must give 544, 288 (rank 2), 24 (rank 4) after /4.
Tasks: (i) linearisation at the equal-weight ray (control against the record's 544/288/24);
(ii) all fixed rays (random-start Newton) and their UV stability (transverse e_i < kappa means relative deviations shrink
     running up); the UV attractor of the projective flow from random bounded starts;
(iii) leading-order-in-1/N Riccati check: generic lam_ij -> rank one at the pole; the weights are those of the null
     vector, i.e. set by the start, not universal.
Usage: py -3.11 td_norm_sector.py > td_norm_sector_output.txt"""
import numpy as np
from scipy.optimize import fsolve
from scipy.integrate import solve_ivp

rng = np.random.default_rng(20261126)


def beta(lam, n):
    out = 8 * lam @ np.diag(n) @ lam
    d = np.diag(lam)
    out += 16 * (d[:, None] + d[None, :]) * lam + 32 * lam ** 2
    return out


def sym_vec(lam):
    k = lam.shape[0]; iu = np.triu_indices(k); return lam[iu]


def vec_sym(v, k):
    lam = np.zeros((k, k)); iu = np.triu_indices(k); lam[iu] = v; return lam + lam.T - np.diag(np.diag(lam))


def jac(lam, n, h=1e-6):
    k = lam.shape[0]; v0 = sym_vec(lam); m = len(v0); J = np.zeros((m, m))
    for a in range(m):
        e = np.zeros(m); e[a] = h
        J[:, a] = (sym_vec(beta(vec_sym(v0 + e, k), n)) - sym_vec(beta(vec_sym(v0 - e, k), n))) / (2 * h)
    return J


def bounded(lam, n_samples=4000):
    """V >= 0 on the positive orthant of (A_i) (copositivity), sampled."""
    k = lam.shape[0]
    A = rng.dirichlet(np.ones(k), size=n_samples)
    A = np.vstack([A, np.eye(k)])
    return np.min(np.einsum('si,ij,sj->s', A, lam, A)) > 0


def analyse(name, n, labels):
    n = np.array(n, float); k = len(n)
    print("=" * 110)
    print(f"{name}: blocks {labels} n = {n.astype(int).tolist()}  (total {int(n.sum())})")
    # (i) equal ray
    lam_eq = np.ones((k, k))
    kap = beta(lam_eq, n)[0, 0]
    ev = np.sort(np.linalg.eigvals(jac(lam_eq, n)).real)[::-1]
    print(f"  equal-weight ray: kappa = {kap:.1f} (/4 = {kap / 4:.1f}); Jacobian eigenvalues /4: {np.round(ev / 4, 3).tolist()}")
    print(f"     relative-deviation exponents (e - kappa)/kappa: {np.round((ev - kap) / kap, 4).tolist()} (singlet = +1)")
    # (ii) fixed rays
    sols = []
    m = k * (k + 1) // 2
    for trial in range(3000):
        v0 = rng.normal(size=m)
        lam0 = vec_sym(v0, k)

        def F(x):
            lam = vec_sym(x[:-1], k)
            return np.concatenate([sym_vec(beta(lam, n)) - x[-1] * x[:-1], [x[:-1] @ x[:-1] - 1]])
        x0 = np.concatenate([v0 / np.linalg.norm(v0), [1000 * abs(rng.normal())]])
        x, info, ier, msg = fsolve(F, x0, full_output=True, xtol=1e-13)
        if ier != 1 or np.max(np.abs(F(x))) > 1e-9 or x[-1] <= 1e-6:
            continue
        v = x[:-1]
        lam = vec_sym(v, k)
        if not any(np.allclose(lam, s[0], atol=1e-7) for s in sols):
            sols.append((lam, x[-1]))
    print(f"  fixed rays with kappa > 0 (unit Euclidean norm in the upper-triangle coordinates): {len(sols)}")
    rows = []
    for lam, kp in sols:
        J = jac(lam, n)
        e = np.sort(np.linalg.eigvals(J).real)[::-1]
        # drop the singlet 2 kappa
        i2 = np.argmin(np.abs(e - 2 * kp)); et = np.delete(e, i2)
        uv_att = np.all(et < kp - 1e-9)
        ir_att = np.all(et > kp + 1e-9)
        bnd = bounded(lam)
        rows.append((kp, lam, et, uv_att, ir_att, bnd))
    rows.sort(key=lambda r: -r[0])
    for kp, lam, et, uv, ir, bnd in rows:
        d = np.diag(lam)
        w = np.sqrt(np.abs(d) / abs(d[0])) * np.sign(d) if d[0] != 0 else d
        corr = lam / np.sqrt(np.abs(np.outer(d, d)) + 1e-300)
        tag = ("UV-ATTRACTIVE" if uv else "") + (" IR-attractive" if ir else "") + ("" if (uv or ir) else " saddle")
        print(f"   kappa {kp:9.2f} {tag:16s} bounded={bnd!s:5s} diag/diag[0] = {np.round(d / d[0], 4).tolist() if d[0] != 0 else np.round(d, 4).tolist()}")
        print(f"        portal/sqrt(diag diag) = {np.round(corr[np.triu_indices(len(d), 1)], 4).tolist()};"
              f" transverse (e-kappa)/kappa = {np.round((et - kp) / kp, 4).tolist()}")
    # projective flow up from random bounded starts
    ends = []
    for trial in range(40):
        while True:
            L = rng.uniform(0.0, 1.0, size=(k, k)); L = (L + L.T) / 2
            if bounded(L, 500):
                break
        v = sym_vec(L); v /= np.linalg.norm(v)

        def proj(s, v):
            b = sym_vec(beta(vec_sym(v, k), n)); return b - (v @ b) * v
        sol = solve_ivp(proj, (0, 5.0), v, rtol=1e-10, atol=1e-12)
        ends.append(sol.y[:, -1])
    ends = np.array(ends)
    # cluster
    reps = []
    for e in ends:
        for r in reps:
            if np.linalg.norm(e - r[0]) < 1e-3:
                r[1] += 1; break
        else:
            reps.append([e, 1])
    print(f"  projective flow UP from 40 random bounded starts (s = 5 in units of 16pi^2/kappa... ): {len(reps)} end classes")
    for e, cnt in reps:
        lam = vec_sym(e, k); d = np.diag(lam)
        corr = lam / np.sqrt(np.abs(np.outer(d, d)) + 1e-300)
        print(f"    x{cnt:2d}: diag/diag[0] {np.round(d / d[0], 4).tolist()}  portal corr {np.round(corr[np.triu_indices(k, 1)], 4).tolist()}")
    return rows


def riccati_check(n, labels, ntr=5):
    """leading order in 1/N: d lam/dt = 8 lam D lam  =>  lam^{-1}(t) = lam0^{-1} - 8 D t; generic lam0 -> rank one at the pole.
    Then the same with the full beta: ratio of the second to the first eigenvalue of D^1/2 lam D^1/2 vs lam_max."""
    n = np.array(n, float); k = len(n); D = np.diag(n); Dh = np.sqrt(D)
    print("-" * 110)
    print(f"rank-one approach at the pole, blocks {labels}: second/first eigenvalue of D^1/2 lam D^1/2 vs its largest eigenvalue")
    for trial in range(ntr):
        while True:
            L = rng.uniform(0.05, 1.0, size=(k, k)); L = (L + L.T) / 2
            if bounded(L, 500) and np.all(np.linalg.eigvalsh(L) > -10):
                break
        L *= 0.01 / np.max(np.abs(L))
        def rhs(t, v): return sym_vec(beta(vec_sym(v, k), n))
        ev = lambda t, v: 1e4 - np.max(np.abs(v)); ev.terminal = True
        sol = solve_ivp(rhs, (0, 10), sym_vec(L), rtol=1e-11, atol=1e-14, events=ev, dense_output=True)
        out = []
        for lmax_target in (0.1, 1.0, 10.0, 100.0, 1000.0):
            # find t where max eigen of Dh lam Dh / n_tot-ish reaches target in lam units
            ts = np.linspace(0, sol.t[-1], 4000)
            for t in ts:
                lam = vec_sym(sol.sol(t), k)
                if np.max(np.abs(lam)) >= lmax_target:
                    M = Dh @ lam @ Dh; w = np.sort(np.abs(np.linalg.eigvalsh(M)))[::-1]
                    d = np.diag(lam); out.append((lmax_target, w[1] / w[0], d / d[0]))
                    break
        L0d = np.diag(L) / L[0, 0]
        print(f"  start diag/diag[0] {np.round(L0d, 3).tolist()}:")
        for lt, r, dd in out:
            print(f"     max|lam| = {lt:7.1f}: ratio {r:.3e}; weights^2 diag/diag[0] {np.round(dd, 4).tolist()}")


if __name__ == "__main__":
    analyse("record 128 content (Delta_R, Delta_L, Phi)", [60, 60, 8], ["R", "L", "Phi"])
    analyse("248 content (+ Sigma complex)", [60, 60, 8, 120], ["R", "L", "Phi", "Sigma"])
    analyse("260 content (+ Sigma + one sextet block)", [60, 60, 8, 120, 12], ["R", "L", "Phi", "Sigma", "X6"])
    riccati_check([60, 60, 8, 120], ["R", "L", "Phi", "Sigma"])
    print("\nBenchmark weights for comparison (Delta weight 1): Phi pF/lam_N = 0.3, Sigma pS/lam_N = 0.9; a perfect square has"
          " portal corr = 1 for every pair; R and L equal by parity.")

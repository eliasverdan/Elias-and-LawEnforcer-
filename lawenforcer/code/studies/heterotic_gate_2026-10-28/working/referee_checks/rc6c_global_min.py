"""Second referee, rc6c: claim 4 -- the global minimum of the K11 indicator over the (10,1,3) sphere, with many starts,
analytic gradients, a fine x grid near the threshold, and an orbit-invariant identification of the non-D5 minimiser.

Setting as in K11: g^2 = 0.5, f = g, n_f = 3, L = ln((5e17/4.43e13)^2), cos^4 th = ((1+sqrt x)/2)^2.
Starts per point: the six reference orbits, each with perturbations, plus NRAND random points; L-BFGS-B on the
homogeneous ratio I(psi)/|psi|^4 with its exact gradient.
"""
import sys
import time
import numpy as np
from scipy.optimize import minimize
import rc6_common as C

NRAND = int(sys.argv[1]) if len(sys.argv) > 1 else 120
rng = np.random.default_rng(2028)
np.set_printoptions(precision=4, suppress=True)


def run_min(ind, nrand=NRAND, rng=rng, keep=6):
    f = C.fixed_norm(ind.value_grad)
    starts = []
    for p in C.ORB.values():
        starts.append(p.copy())
        for sc in (0.03, 0.15, 0.4):
            q = p + sc * C.random_psi(rng)
            starts.append(q / np.linalg.norm(q))
    starts += [C.random_psi(rng) for _ in range(nrand)]
    results = []
    for s0 in starts:
        res = minimize(f, s0, jac=True, method="L-BFGS-B", options={"maxiter": 5000, "gtol": 1e-11, "ftol": 1e-15})
        psi = res.x / np.linalg.norm(res.x)
        results.append((res.fun, psi))
    results.sort(key=lambda t: t[0])
    return results


def describe(psi, rng=None):
    t = C.table(psi)
    d, _, sv = C.stabiliser(psi, tol=1e-5)
    m4, m2 = C.moment_norms(psi)
    kspec, gspec = C.colour_gram_spectrum(psi)
    vspec = np.sort(np.linalg.eigvalsh(C.vector_m2(psi)))[::-1]
    msv = np.sort(C.majorana_sv(psi))[::-1]
    return (f"V_D {t['VD']:.5f} (|mu4|^2 {m4:.4f}, |mu2|^2 {m2:.4f}); stab {d}; TrV4 {t['TV']:.4f}; S_F {t['SF']:.4f}; "
            f"TrS4 {t['TS']:.3f}\n          colour Gram spec {np.round(kspec, 4)}; triplet Gram spec {np.round(gspec, 4)}\n"
            f"          vector m^2 (nonzero) {np.round(vspec[vspec > 1e-6], 4)}\n          Majorana sv {np.round(msv[msv > 1e-6], 4)}")


def is_d5(psi):
    return C.table(psi)["VD"] > 1.25 - 1e-6


t0 = time.time()
print(f"rc6c  global minimum of the K11 indicator (g^2 0.5, f = g, n_f 3, L 18.66); {NRAND} random + 24 orbit starts")
summary = {}
for s, xs in ((0, (1.0, 0.8, 0.6, 0.5, 0.45, 0.4, 0.38, 0.36, 0.35, 0.34, 0.33, 0.32, 0.31, 0.3, 0.28, 0.25, 0.2, 0.1,
                   0.05, 0.0)),
              (1, (1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.05, 0.0))):
    for x in xs:
        ind = C.Indicator(x, s=s)
        res = run_min(ind)
        Id5 = ind(C.ORB["D5"])
        best_val, best_psi = res[0]
        # distinct low minima (by value)
        vals = [r[0] for r in res]
        n_at_best = sum(v < best_val + 1e-8 for v in vals)
        nd5 = sum(1 for v, p in res if is_d5(p))
        tag = "D5" if is_d5(best_psi) else "NOT D5"
        summary[(s, x)] = (best_val, Id5, tag, C.table(best_psi)["VD"])
        print(f"  s={s} x={x:.2f} (|B|/dm^2 {('%.3f' % (0.5 * np.sqrt(1 / x - 1))) if x > 0 else 'inf'}): I(D5) {Id5:+.5f}, "
              f"global min {best_val:+.5f} [{tag}, V_D {C.table(best_psi)['VD']:.4f}], reached by {n_at_best}/{len(res)} "
              f"starts; runs ending on D5: {nd5}", flush=True)
print(f"  ({time.time() - t0:.0f} s)")

# ---- identify the non-D5 minimiser at s = 0, x = 1 and x = 0.4
print("\nrc6c  the non-D5 global minimiser (s = 0):")
ID = {}
for x in (1.0, 0.6, 0.4):
    ind = C.Indicator(x, s=0)
    res = run_min(ind, nrand=60)
    psi = res[0][1]
    ID[x] = psi
    print(f"  x = {x}: I = {res[0][0]:+.5f}; " + describe(psi))
    ct, d = C.charge_test(psi, ntry=40)
    print(f"          charge test: min spectral distance of a Q-conjugate in the stabiliser = {ct:.2e} "
          f"({'charge KEPT' if ct < 1e-8 else 'charge BROKEN'}); stabiliser dim {d} (< 8: colour broken)")

# ---- candidate closed forms
print("\nrc6c  candidate closed forms for that orbit (compare TrV4, S_F, V_D, stabiliser):")
e = np.eye(4)
s2 = np.sqrt(2)
w, U = np.linalg.eigh(C.L3[2])
tp, t0v, tm = U[:, np.argmax(w)], U[:, np.argmin(np.abs(w))], U[:, np.argmin(w)]   # T3R = +1, 0, -1 eigenvectors
cands = {
    "rank-2 colour, real t": C.config(C.A2, C.t_real),
    "KB colour, t at V_D 1/4 (partly isotropic)": C.config(C.A4, np.cos(np.pi / 8) * (tp + tm) / s2
                                                          + np.sin(np.pi / 8) * (tp - tm) / s2),
}
# non-factorised: rank-one colour blocks attached to different SU(2)_R weights
def nf_conf(blocks):
    v = sum(np.kron(C.colour_of(A), t) for A, t in blocks)
    v = v / np.linalg.norm(v)
    return np.concatenate([v.real, v.imag])


cands["e3e3 (x) |+1> + e4e4 (x) |-1>"] = nf_conf([(np.outer(e[2], e[2]), tp), (np.outer(e[3], e[3]), tm)])
cands["e3e3 (x) |+1> + e4e4 (x) |0>"] = nf_conf([(np.outer(e[2], e[2]), tp), (np.outer(e[3], e[3]), t0v)])
cands["(e3e4+e4e3)/sqrt2 (x) |+1> + ... |-1>"] = nf_conf([((np.outer(e[2], e[3]) + np.outer(e[3], e[2])) / s2, tp),
                                                          ((np.outer(e[2], e[3]) + np.outer(e[3], e[2])) / s2, tm)])
cands["e3e3 (x) |+1> + e4e4 (x) |+1> + ... (rank-2 iso)"] = C.ORB["rank-2"]
cands["e1e1 |+1> + e2e2 |-1> + e3e3 |+1> + e4e4 |-1>"] = nf_conf([(np.outer(e[0], e[0]), tp), (np.outer(e[1], e[1]), tm),
                                                               (np.outer(e[2], e[2]), tp), (np.outer(e[3], e[3]), tm)])
cands["e3e3 |+1> + e4e4 |-1> (x) + e1e2-sym |0>"] = nf_conf([(np.outer(e[2], e[2]), tp), (np.outer(e[3], e[3]), tm),
                                                            ((np.outer(e[0], e[1]) + np.outer(e[1], e[0])) / s2, t0v)])
for n, p in cands.items():
    ind1 = C.Indicator(1.0, s=0)
    print(f"  {n}: I(x=1, s=0) {ind1(p):+.5f}; " + describe(p))

np.save("rc6c_minimiser_x1_s0.npy", ID[1.0])
print("\nrc6c DONE")

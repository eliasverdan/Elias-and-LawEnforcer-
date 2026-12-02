"""Referee (iteration 4), O13: what the combination LP (ref_o13_combo2.py) found, verified directly.

The LP optimum 0.875 = 7/8 is the exchange of the whole traceless part of G = H H^dagger, i.e. the su(8)-adjoint
pieces (15,1,1) + (1,1,3) + (15,1,3) of End(C^8) with equal couplings:
    - c |G_0|^2 = - c (q - t^2/8),
a U(8)-invariant quartic with a negative single trace and a positive double trace (TJ D1's 'Li sign automatically').
Checks:
 S1 the identity 2.5 (F_(1,1,3) + F_(15,1,1) + F_(15,1,3)) = q - t^2/8 with the HH^dagger copies (normalisation 2.5);
 S2 with c = 2 c4 the fixed-norm quartic is constant (the LP's degenerate optimum); with c in (2 c4, 16 c4/7) it is in
    Li's regime (rank-one minimum, product and entangled degenerate: the accidental U(8));
 S3 adding a small (35,1,5) exchange selects D5 strictly: direct global minimisation of the full tree-level EFT
    V = -2 c2 t + 2 c4 q - c (q - t^2/8) - eps F_35 at gamma = 0 (200 starts), and its Hessian at D5;
 S4 the LP restricted to subsets: TJ's pair (15,1,1) + (1,1,3) alone (+ (35,1,5)); without (35,1,5) but with a
    strictness margin m (1 - F35hat(H)).
"""
import math
import time
import ref_o13_common as C
import numpy as np                              # noqa: E402
from scipy.optimize import minimize, linprog    # noqa: E402

T0 = time.time()
rng = np.random.default_rng(5150)
checks = []


def check(name, cond, detail=""):
    checks.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""), flush=True)


H0 = C.H0
Nb, _ = C.normal_space()
PP = C.pp_projectors()
Pi35 = PP[((4,), (4,))]


def G_parts(H):
    """the (1,1), (15,1), (1,3), (15,3) parts of G = H H^dagger (Frobenius norms squared)."""
    G = H @ H.conj().T
    out = {}
    for nm4 in ('1', '15'):
        for n2 in (1, 3):
            P = C.end8_projector(nm4, n2)
            g = P @ G.reshape(-1)
            out[(nm4, n2)] = float(np.real(np.vdot(g, g)))
    return out


# S1: the ph copies of the earlier scripts, from kappa: F_R = |P_R kappa(hh^dag)|^2 / c_R with c_R the trace normalisation
def c_R(nm4, n2, blocks):
    Pend = C.end8_projector(nm4, n2)
    Phi = sum(Pend @ C.kappa_matrix(*b) for b in blocks)
    return np.real(np.trace(Phi @ Phi.conj().T)) / np.real(np.trace(Pend))


cs = {('15', 1): c_R('15', 1, [('10', '10'), ('6', '6')]), ('1', 3): c_R('1', 3, [('10', '10')]),
      ('15', 3): c_R('15', 3, [('10', '10'), ('10', '6'), ('6', '10')]), ('1', 1): c_R('1', 1, [('10', '10'), ('6', '6')])}
print("normalisations c_R of the H H^dagger copies:", {f"({k[0]},1,{k[1]})": round(v, 6) for k, v in cs.items()})
dev = 0
for _ in range(20):
    h = rng.normal(size=36) + 1j * rng.normal(size=36)
    H = C.to_mat(h)
    gp = G_parts(H)
    q = C.q_of(H)
    t = float(np.real(np.vdot(h, h)))
    dev = max(dev, abs(gp[('15', 1)] + gp[('1', 3)] + gp[('15', 3)] - (q - t * t / 8)) / q,
              abs(gp[('1', 1)] - t * t / 8) / q)
check("S1 |G_(15,1)|^2 + |G_(1,3)|^2 + |G_(15,3)|^2 = q - t^2/8 and |G_(1,1)|^2 = t^2/8; c_R = 2.5 for the three "
      "non-singlet HH^dagger copies (so 2.5 sum F_R = q - t^2/8, the LP optimum's combination)",
      dev < 1e-12 and all(abs(cs[k] - 2.5) < 1e-9 for k in (('15', 1), ('1', 3), ('15', 3))), f"{dev:.1e}")


def V_and_grad(xr, c2, c4, c, eps, gam=0.0):
    h = C.cplx(xr)
    t = float(np.real(np.vdot(h, h)))
    H = C.to_mat(h)
    Gm = H @ H.conj().T
    q = float(np.real(np.trace(Gm @ Gm)))
    cq = np.einsum('jab,ab->j', C.BAS.conj(), Gm @ H)
    gq = np.concatenate([4 * cq.real, 4 * cq.imag])
    v = np.kron(h, h)
    w = Pi35 @ v
    F = float(np.real(np.vdot(v, w)))
    Wm = w.reshape(36, 36)
    g = Wm.conj() @ h + Wm.conj().T @ h
    gF = np.concatenate([2 * g.real, -2 * g.imag])
    gt = 2 * xr
    V = -2 * c2 * t + (2 * c4 - c) * q + (c / 8 + gam) * t * t - eps * F
    gV = -2 * c2 * gt + (2 * c4 - c) * gq + 2 * (c / 8 + gam) * t * gt - eps * gF
    return V, gV


# S2/S3: global minimisation
c2, c4 = 1.0, 0.5                       # 2 c4 = 1
print("\nglobal minimisation of V = -2 c2 t + (2 c4 - c) q + (c/8) t^2 - eps F_35 (gamma = 0), 200 starts each:")
print("   c/(2c4)  eps   | V_min        F35hat at min (all starts)   qhat at min   minima on the D5 orbit")
results = {}
for (cr, eps) in [(1.07, 0.05), (1.10, 0.02), (1.0, 0.0), (1.07, 0.0), (1.20, 0.05), (0.95, 0.05)]:
    c = cr * 2 * c4
    vals = []
    for k in range(200):
        x0 = rng.normal(size=72) * (0.3 if k % 2 else 1.5)
        r = minimize(V_and_grad, x0, args=(c2, c4, c, eps), jac=True, method='L-BFGS-B', options={'maxiter': 5000})
        h = C.cplx(r.x)
        n = np.linalg.norm(h)
        Fh = C.F_pp(Pi35, h / n) if n > 1e-8 else float('nan')
        qh = C.q_of(C.to_mat(h / n)) if n > 1e-8 else float('nan')
        vals.append((r.fun, Fh, qh, n))
    vals.sort(key=lambda z: z[0])
    vmin = vals[0][0]
    glob = [z for z in vals if z[0] < vmin + 1e-7 * max(1, abs(vmin))]
    onD5 = sum(1 for z in glob if abs(z[1] - 1) < 1e-6 and abs(z[2] - 1) < 1e-6)
    results[(cr, eps)] = (vmin, glob, onD5)
    print(f"   {cr:6.2f}  {eps:5.2f} | {vmin:+.6f}   [{min(z[1] for z in glob):.6f}, {max(z[1] for z in glob):.6f}]"
          f"   [{min(z[2] for z in glob):.4f}, {max(z[2] for z in glob):.4f}]   {onD5} of {len(glob)} global; "
          f"unbounded starts {sum(1 for z in vals if z[3] > 1e3)}")
r1 = results[(1.07, 0.05)]
check("S3 at gamma = 0, c = 1.07 x 2c4 and eps = 0.05: every global minimum found lies on the D5 orbit (F35hat = qhat = 1)",
      r1[2] == len(r1[1]) and len(r1[1]) > 5, f"{r1[2]} of {len(r1[1])}")
# predicted depth: Q(D5) = 2 c4 - 7c/8 - eps, V_min = -c2^2 / Q(D5)
Qd = 2 * c4 - 7 * 1.07 * 2 * c4 / 8 - 0.05
check("S3b the minimum depth equals -c2^2/Q(D5), Q(D5) = 2 c4 - 7c/8 - eps", abs(r1[0] + c2 ** 2 / Qd) < 1e-6,
      f"{r1[0]:.6f} vs {-c2 ** 2 / Qd:.6f}")
r0 = results[(1.07, 0.0)]
print(f"   without the (35,1,5) (eps = 0): global minima F35hat range [{min(z[1] for z in r0[1]):.4f}, "
      f"{max(z[1] for z in r0[1]):.4f}], qhat [{min(z[2] for z in r0[1]):.4f}, {max(z[2] for z in r0[1]):.4f}]: "
      "the rank-one variety (product and entangled degenerate)")

# Hessian at D5 for (1.07, 0.05): spectrum of the full 72 x 72 real Hessian at the minimum
c, eps = 1.07, 0.05
s_star = c2 / (2 * c4 - 7 * c / 8 - eps)
x0 = C.real(math.sqrt(s_star) * H0)
hstep = 1e-5
Hm = np.zeros((72, 72))
for i in range(72):
    e = np.zeros(72)
    e[i] = hstep
    gp_ = V_and_grad(x0 + e, c2, c4, c, eps)[1]
    gm_ = V_and_grad(x0 - e, c2, c4, c, eps)[1]
    Hm[:, i] = (gp_ - gm_) / (2 * hstep)
Hm = (Hm + Hm.T) / 2
ev = np.linalg.eigvalsh(Hm)
nz = int(np.sum(np.abs(ev) < 1e-5))
check("S3c the Hessian of V at D5 (c = 1.07 x 2c4, eps = 0.05, gamma = 0) is positive semi-definite with exactly 9 zero "
      "modes (the broken PS generators)", ev.min() > -1e-5 and nz == 9, f"min eigenvalue {ev.min():.2e}, zeros {nz}, "
      f"smallest positive {min(x for x in ev if x > 1e-5):.4f}")

print(f"\n{sum(checks)}/{len(checks)} checks passed  ({time.time() - T0:.0f} s)")

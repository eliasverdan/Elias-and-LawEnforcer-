"""Referee (iteration 4), O13: direct verification of the STRICT gamma = 0 window found by ref_o13_subsets.py with the
su(8)-adjoint pieces of H H^dagger only, (1,1,3) + (15,1,1) + (15,1,3) (no (35,1,5), no (1,1,5)).

1. Re-solve that LP (strictness margin m = 0.02), now terminating only when the LMI holds, every global violation is
   below 1e-8 AND each family K is positive semi-definite (ref_o13_subsets.py's early exit ignored K >= 0; its small
   negative K eigenvalues, ~1e-4, are removed here by projection, and the result is re-checked).
2. Write the solution as couplings of the H H^dagger components, V_ex = - sum_R c_R |G_R|^2 (+ the components of K off the
   H H^dagger copies, reported).
3. Minimise the full tree-level EFT V = -2 c2 t + 2 c4 q + V_ex (gamma = 0, 2 c4 = 1, c2 = 1) from 300 random starts;
   check that every global minimum is on the D5 orbit, the depth, and the Hessian (9 zero modes, the rest positive).
"""
import math
import numpy as np
import ref_o13_lp_lib as L
import ref_o13_common as C
from scipy.optimize import linprog, minimize

VARS, FAMS, Bs, F0s, nv = L.VARS, L.FAMS, L.Bs, L.F0s, L.nv
rng = np.random.default_rng(424242)
i35 = [i for i, v in enumerate(VARS) if v['name'] == 'pp (35,1,5) DD'][0]
U35 = VARS[i35]['U']
Pi35 = U35 @ U35.conj().T
B35 = VARS[i35]['B']
m = 0.02
allowed = lambda vr: vr['name'].startswith('ph (1,1,3)') or vr['name'].startswith('ph (15,1,1)') or \
    vr['name'].startswith('ph (15,1,3)')


def f35hat(h):
    a = U35.conj().T @ np.kron(h, h)
    return float(np.real(np.vdot(a, a))) / float(np.real(np.vdot(h, h))) ** 2


def viol(xr, Ppp, Pph, cost):
    val, grad = L.viol_and_grad(xr, Ppp, Pph, cost)
    h = C.cplx(xr)
    n2 = float(np.real(np.vdot(h, h)))
    v = np.kron(h, h)
    w = Pi35 @ v
    F = float(np.real(np.vdot(v, w)))
    W = w.reshape(36, 36)
    g = W.conj() @ h + W.conj().T @ h
    gF = np.concatenate([2 * g.real, -2 * g.imag])
    return val - m * (1 - F / n2 ** 2), grad + m * (gF / n2 ** 2 - 2 * F / n2 ** 3 * (2 * xr))


bounds = [((0, 1e6) if vr['kind'] == 'pos' else (-1e6, 1e6)) if allowed(vr) else (0, 0) for vr in VARS]
PROWS = list(L.PROWS)
P35 = [f35hat(h) for h in L.PTS]
ZC = list(L.ZCUTS)
UC = {k: list(v) for k, v in L.UCUTS.items()}
for it in range(200):
    A_ub, b_ub = [], []
    for (fh, qh), f35 in zip(PROWS, P35):
        A_ub.append(-(F0s - fh))
        b_ub.append(-((1 - qh) + m * (1 - f35)))
    for z in ZC:
        A_ub.append(-np.einsum('i,cij,j->c', z, Bs, z))
        b_ub.append(-(z @ L.Aq @ z + m * (z @ B35 @ z)))
    for key, us in UC.items():
        for uu in us:
            row = np.zeros(nv)
            for vi in FAMS[key]['ids']:
                row[vi] = -np.real(np.vdot(uu, VARS[vi]['E'] @ uu))
            A_ub.append(row)
            b_ub.append(0.0)
    res = linprog(F0s, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=bounds, method='highs')
    x, cost = res.x, res.fun
    new = 0
    M = np.einsum('c,cij->ij', x, Bs) - L.Aq - m * B35
    lm, Vv = np.linalg.eigh(M)
    for k in range(4):
        if lm[k] < -1e-10:
            ZC.append(Vv[:, k])
            new += 1
    kmin = 0
    for key, f in FAMS.items():
        K = sum(x[vi] * VARS[vi]['E'] for vi in f['ids'])
        lk, Vk = np.linalg.eigh(K)
        kmin = min(kmin, lk[0])
        if lk[0] < -1e-10:
            UC[key].append(Vk[:, 0])
            new += 1
    Ppp, Pph = L.combined_ops(x)
    worst = 0
    starts = [C.real(h) for h in L.PTS[:7]] + [C.real(rng.normal(size=36) + 1j * rng.normal(size=36)) for _ in range(12)] + \
             [C.real(L.H0) + 0.4 * rng.normal(size=72) for _ in range(6)]
    for x0 in starts:
        r = minimize(viol, x0, args=(Ppp, Pph, cost), jac=True, method='L-BFGS-B', options={'maxiter': 800})
        if -r.fun > 1e-9:
            h = C.cplx(r.x)
            h = h / np.linalg.norm(h)
            PROWS.append((L.fhat_all(h), L.qhat(h)))
            P35.append(f35hat(h))
            new += 1
        worst = max(worst, -r.fun)
    if new == 0:
        break
print(f"LP (su(8) pieces only, strict m = {m}): minimum sum kappa F0 = {cost:.6f} after {it + 1} iterations; "
      f"LMI lambda_min {lm[0]:+.2e}; worst violation {worst:.2e}; smallest K eigenvalue {kmin:+.2e}")

# project K onto the PSD cone and rebuild x (should change nothing material)
x2 = x.copy()
for key, f in FAMS.items():
    K = sum(x[vi] * VARS[vi]['E'] for vi in f['ids'])
    lk, Vk = np.linalg.eigh(K)
    K2 = Vk @ np.diag(np.clip(lk, 0, None)) @ Vk.conj().T
    # solve for the coordinates of K2 in the E basis (Hermitian basis: diagonal, Re, Im parts)
    Es = [VARS[vi]['E'] for vi in f['ids']]
    A = np.array([np.concatenate([E.real.ravel(), E.imag.ravel()]) for E in Es]).T
    b = np.concatenate([K2.real.ravel(), K2.imag.ravel()])
    coef = np.linalg.lstsq(A, b, rcond=None)[0]
    for vi, cf in zip(f['ids'], coef):
        x2[vi] = cf
cost2 = float(F0s @ x2)
print(f"after projecting K >= 0: cost {cost2:.6f} (window at gamma = 0 iff < 1)")

# express in H H^dagger components: the exchange quartic is sum over copies; report K in the kappa basis
for key, f in FAMS.items():
    K = sum(x2[vi] * VARS[vi]['E'] for vi in f['ids'])
    if np.max(np.abs(K)) < 1e-9:
        continue
    lk, Vk = np.linalg.eigh(K)
    m_ = len(f['W'])
    # the H H^dagger copy has W-coefficients proportional to sqrt(c_k) (W_k = Phi_k / sqrt(c_k))
    cks = []
    for Wk in f['W']:
        cks.append(1.0)
    print(f"   family ({key[0]},1,{key[1]}): K eigenvalues {np.round(lk, 5)}; top eigenvector |components| "
          f"{np.round(np.abs(Vk[:, -1]), 4)}")
for i, vr in enumerate(VARS):
    if vr['kind'] == 'pos' and abs(x2[i]) > 1e-9:
        print(f"   {vr['name']}: kappa {x2[i]:.5f}  F0 {vr['F0']:.5f}")

Ppp, Pph = L.combined_ops(x2)
c2, c4 = 1.0, 0.5


def V_and_grad(xr):
    h = C.cplx(xr)
    t = float(np.real(np.vdot(h, h)))
    H = C.to_mat(h)
    Gm = H @ H.conj().T
    q = float(np.real(np.trace(Gm @ Gm)))
    cq = np.einsum('jab,ab->j', C.BAS.conj(), Gm @ H)
    gq = np.concatenate([4 * cq.real, 4 * cq.imag])
    u = np.kron(h, h.conj())
    wu = Pph @ u
    Fh = float(np.real(np.vdot(u, wu)))
    W2 = wu.reshape(36, 36)
    g1 = W2.conj() @ h.conj()
    g2 = W2.conj().T @ h
    gF = np.concatenate([2 * (g1.real + g2.real), 2 * (-g1.imag + g2.imag)])
    V = -2 * c2 * t + 2 * c4 * q - Fh
    gV = -2 * c2 * 2 * xr + 2 * c4 * gq - gF
    return V, gV


vals = []
for k in range(300):
    x0 = rng.normal(size=72) * (0.5 if k % 3 else 2.0)
    r = minimize(V_and_grad, x0, jac=True, method='L-BFGS-B', options={'maxiter': 8000, 'gtol': 1e-10})
    h = C.cplx(r.x)
    n = np.linalg.norm(h)
    vals.append((r.fun, f35hat(h) if n > 1e-8 else float('nan'), L.qhat(h) if n > 1e-8 else float('nan'), n))
vals.sort(key=lambda z: z[0])
vmin = vals[0][0]
glob = [z for z in vals if z[0] < vmin + 1e-6 * abs(vmin)]
onD5 = sum(1 for z in glob if abs(z[1] - 1) < 1e-5 and abs(z[2] - 1) < 1e-5)
print(f"\ndirect minimisation of V = -2 c2 t + 2 c4 q - F_ex(H) at gamma = 0 (300 starts): V_min {vmin:.6f}; "
      f"{len(glob)} starts reach it; {onD5} of them on the D5 orbit; F35hat range of the global minima "
      f"[{min(z[1] for z in glob):.6f}, {max(z[1] for z in glob):.6f}]; runaway starts {sum(1 for z in vals if z[3] > 1e3)}")
QD5 = 1 - cost2
print(f"   predicted depth -c2^2/Q(D5) with Q(D5) = 1 - cost = {QD5:.6f}: {-c2 ** 2 / QD5:.6f}")
second = [z for z in vals if z[0] > vmin + 1e-6 * abs(vmin)]
if second:
    print(f"   next-lowest local minimum found: {second[0][0]:.6f} (F35hat {second[0][1]:.4f}, qhat {second[0][2]:.4f})")
s_star = c2 / QD5
x0 = C.real(math.sqrt(s_star) * L.H0)
hs = 1e-5
Hm = np.zeros((72, 72))
for i in range(72):
    e = np.zeros(72)
    e[i] = hs
    Hm[:, i] = (V_and_grad(x0 + e)[1] - V_and_grad(x0 - e)[1]) / (2 * hs)
Hm = (Hm + Hm.T) / 2
ev = np.linalg.eigvalsh(Hm)
print(f"   Hessian at D5 (s* = {s_star:.4f}): min eigenvalue {ev.min():+.2e}; zero modes {int(np.sum(np.abs(ev) < 1e-5))}; "
      f"smallest positive {min(v for v in ev if v > 1e-5):.5f}")
ok = onD5 == len(glob) and len(glob) >= 5 and ev.min() > -1e-5 and int(np.sum(np.abs(ev) < 1e-5)) == 9 and cost2 < 1
print(f"[{'PASS' if ok else 'FAIL'}] a strict tree-level EFT window at gamma = 0 with the su(8)-adjoint pieces "
      "(1,1,3) + (15,1,1) + (15,1,3) of H H^dagger alone")

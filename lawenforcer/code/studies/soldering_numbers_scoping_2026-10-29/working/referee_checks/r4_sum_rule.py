"""Referee check r4: the C2 sum rule m^2(20',1,1) + m^2(1,3,3) = 4 c4 (a+b)^2, by brute-force Hessians.

For random SO(10)-invariant polynomials of degree <= 4 in p_k = tr Phi^k (all 11 couplings of SOL P7, multi-trace
included), find PS stationary points Phi0 = diag(a 1_6, -b 1_4) (a, b > 0) by Newton, build the full 55 x 55 Hessian
in a Frobenius-orthonormal basis of Sym^2(R^10) (kinetic (1/2) tr dPhi dPhi), and read the masses on the (20',1,1)
and (1,3,3) subspaces. Then repeat with SOL 3.3's barrier -beta log|det Phi| to see whether the rule survives.
"""
import math
from pathlib import Path
import numpy as np
from scipy.optimize import fsolve

OUT = Path(__file__).resolve().parent / 'r4_sum_rule_output.txt'
log = []
def p(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); log.append(s)
rng = np.random.default_rng(77004)
N = 10
basis = []
for i in range(N):
    for j in range(i, N):
        E = np.zeros((N, N))
        if i == j: E[i, i] = 1
        else: E[i, j] = E[j, i] = 1/math.sqrt(2)
        basis.append(E)
B = np.array(basis)                     # 55 x 10 x 10
def V_of(Phi, c, beta=0.0):
    p1, p2, p3, p4 = (np.trace(np.linalg.matrix_power(Phi, k)) for k in (1, 2, 3, 4))
    # c: [p1, p2, p1^2, p3, p1 p2, p1^3, p4, p1 p3, p2^2, p1^2 p2, p1^4]
    terms = [p1, p2, p1**2, p3, p1*p2, p1**3, p4, p1*p3, p2**2, p1**2*p2, p1**4]
    v = float(np.dot(c, terms))
    if beta:
        v -= beta*math.log(abs(np.linalg.det(Phi)))
    return v
def grad_eig(ab, c, beta):
    a, b = ab
    h = 1e-6
    out = []
    for idx in (0, 9):              # derivative along one eigenvalue in each block
        d = np.zeros(N); d[idx] = h
        Pp = np.diag([a]*6 + [-b]*4) + np.diag(d); Pm = np.diag([a]*6 + [-b]*4) - np.diag(d)
        out.append((V_of(Pp, c, beta) - V_of(Pm, c, beta))/(2*h))
    return out
def hessian(Phi, c, beta, h=1e-4):
    n = len(B); H = np.zeros((n, n))
    v0 = V_of(Phi, c, beta)
    for i in range(n):
        for j in range(i, n):
            vpp = V_of(Phi + h*B[i] + h*B[j], c, beta); vpm = V_of(Phi + h*B[i] - h*B[j], c, beta)
            vmp = V_of(Phi - h*B[i] + h*B[j], c, beta); vmm = V_of(Phi - h*B[i] - h*B[j], c, beta)
            H[i, j] = H[j, i] = (vpp - vpm - vmp + vmm)/(4*h*h)
    return H
# projectors onto (20',1,1): traceless symmetric in the 6-block; (1,3,3): traceless symmetric in the 4-block
def subspace(block):
    idx = range(6) if block == 6 else range(6, 10)
    vecs = []
    idx = list(idx)
    for x in range(len(idx)):
        for y in range(x, len(idx)):
            M = np.zeros((N, N)); M[idx[x], idx[y]] = M[idx[y], idx[x]] = 1
            vecs.append(np.array([np.sum(E*M) for E in B]))
    tr = np.zeros((N, N)); tr[idx, idx] = 1
    trv = np.array([np.sum(E*tr) for E in B])
    Vs = np.array(vecs).T
    Vs = Vs - np.outer(trv, trv@Vs)/(trv@trv)        # remove the block trace
    q, r = np.linalg.qr(Vs)
    keep = np.abs(np.diag(r)) > 1e-10
    return q[:, keep]
S20, S133 = subspace(6), subspace(4)
p(f'subspace dims: (20\',1,1) {S20.shape[1]}, (1,3,3) {S133.shape[1]}')
found = 0
for trial in range(400):
    c = rng.normal(size=11)
    if c[6] <= 0: c[6] = abs(c[6])          # c4 > 0 is necessary (L3); look for vacua there
    for beta in (0.0,):
        for start in range(6):
            ab0 = rng.uniform(0.2, 2.0, size=2)
            sol, info, ier, msg = fsolve(lambda x: grad_eig(x, c, beta), ab0, full_output=True)
            a, b = sol
            if ier != 1 or a <= 0.05 or b <= 0.05 or max(abs(np.array(grad_eig(sol, c, beta)))) > 1e-7:
                continue
            Phi0 = np.diag([a]*6 + [-b]*4)
            H = hessian(Phi0, c, beta)
            m20 = np.linalg.eigvalsh(S20.T@H@S20); m133 = np.linalg.eigvalsh(S133.T@H@S133)
            lhs = m20.mean() + m133.mean()
            rhs = 4*c[6]*(a + b)**2
            p(f'trial {trial}: a={a:.4f} b={b:.4f} c4={c[6]:+.4f}  m2(20\') = {m20.mean():+.5f} (spread {np.ptp(m20):.1e}), '
              f'm2(1,3,3) = {m133.mean():+.5f} (spread {np.ptp(m133):.1e}); sum {lhs:+.5f} vs 4c4(a+b)^2 {rhs:+.5f}; diff {lhs-rhs:+.1e}')
            found += 1
            break
    if found >= 6:
        break
# with the barrier: same potentials class, beta = 1
p('--- with the barrier -beta log|det Phi| (beta = 1, SOL 3.3) ---')
found = 0
for trial in range(400):
    c = rng.normal(size=11); c[6] = abs(c[6])
    beta = 1.0
    for start in range(6):
        ab0 = rng.uniform(0.2, 2.0, size=2)
        sol, info, ier, msg = fsolve(lambda x: grad_eig(x, c, beta), ab0, full_output=True)
        a, b = sol
        if ier != 1 or a <= 0.05 or b <= 0.05 or max(abs(np.array(grad_eig(sol, c, beta)))) > 1e-7:
            continue
        Phi0 = np.diag([a]*6 + [-b]*4)
        H = hessian(Phi0, c, beta)
        m20 = np.linalg.eigvalsh(S20.T@H@S20); m133 = np.linalg.eigvalsh(S133.T@H@S133)
        lhs = m20.mean() + m133.mean(); rhs = 4*c[6]*(a + b)**2
        gen = (a + b)**2*(4*c[6] + beta/(a*b)**2)
        p(f'barrier trial {trial}: a={a:.4f} b={b:.4f} c4={c[6]:+.4f}  sum {lhs:+.5f} vs 4c4(a+b)^2 {rhs:+.5f} '
          f'(diff {lhs-rhs:+.4f}); generalised rule (a+b)^2 [4c4 + beta/(ab)^2] = {gen:+.5f}, diff {lhs-gen:+.1e}')
        found += 1
        break
    if found >= 4:
        break
OUT.write_text('\n'.join(log) + '\n', encoding='utf-8')

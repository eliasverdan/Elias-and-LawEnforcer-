"""
Auditor F, check F8 (lower priority): the Clifford-contracted fibre curvature C_R = sum_ab eps_a eps_b Omega_ab Omega_ab
on the 32-dim spinor of Cl(V, G), V = Sym^2(R^4) at g = eta = diag(1,-1,-1,-1), DeWitt form at lambda = -1/2
(record: R_F = -9, |Riem|^2 = 27/2, tr C_R = -54, C_R = -(27/16) 1; RESULTS_2026-09-22_a6_curvature_splitting.md,
RA sec7 l.528-557).
Independent construction: curvature of the space of metrics GL(4)/O(1,3) with the DeWitt metric,
R(H,K)L = -(1/4)[[H,K],L] in H = g^-1 h (the lambda term only rescales the flat volume factor); spin lift sigma(A)
obtained by SOLVING [sigma, Gamma(v)] = Gamma(A v), tr sigma = 0 (no convention imported).
Control: a non-Casimir contraction (e.g. weighting one block) is not proportional to 1.
"""
import numpy as np
from itertools import combinations
OUT = []
def rep(s): print(s); OUT.append(s)
eta = np.diag([1., -1, -1, -1]); lam = -0.5
# basis of symmetric 4x4 matrices
B = []
for i in range(4):
    for j in range(i, 4):
        h = np.zeros((4,4)); h[i,j] = h[j,i] = 1.0; B.append(h)
B = np.array(B)
def G(h, k):
    H = np.linalg.inv(eta)@h; K = np.linalg.inv(eta)@k
    return np.trace(H@K) + lam*np.trace(H)*np.trace(K)
Gram = np.array([[G(a, b) for b in B] for a in B])
w, U = np.linalg.eigh(Gram)
rep(f"DeWitt inertia at lambda = -1/2: {int(np.sum(w>0))} positive, {int(np.sum(w<0))} negative")
# G-orthonormal basis, positive first
order = list(np.where(w > 0)[0]) + list(np.where(w < 0)[0])
E = [sum(U[k, a]*B[k] for k in range(10))/np.sqrt(abs(w[a])) for a in order]
eps = np.array([np.sign(G(e, e)) for e in E])
assert np.allclose([[G(a, b) for b in E] for a in E], np.diag(eps), atol=1e-12)
def coords(h):  # components in the orthonormal basis: h = sum c_a e_a, c_a = eps_a G(h, e_a)
    return np.array([eps[a]*G(h, E[a]) for a in range(10)])
def Rop(h, k, l):
    H, K, L = (np.linalg.inv(eta)@x for x in (h, k, l))
    C = H@K - K@H
    return eta @ (-(C@L - L@C)/4)
# R_abcd = G(R(e_a,e_b)e_c, e_d)
Rt = np.zeros((10,10,10,10))
for a in range(10):
    for b in range(10):
        for c in range(10):
            r = Rop(E[a], E[b], E[c])
            for d in range(10):
                Rt[a,b,c,d] = G(r, E[d])
# scalar curvature: R = sum eps_a eps_b R_{a b b a} with the convention R(X,Y)Z; Ric(Y,Z) = tr(X -> R(X,Y)Z)
Ric = np.einsum('abcd,a->bc', np.einsum('abcd->abcd', Rt), np.ones(10))  # placeholder, recomputed below
Ric = np.zeros((10,10))
for b in range(10):
    for c in range(10):
        Ric[b,c] = sum(eps[a]*Rt[a,b,c,a] for a in range(10))
Rs = sum(eps[b]*Ric[b,b] for b in range(10))
Riem2 = sum(eps[a]*eps[b]*eps[c]*eps[d]*Rt[a,b,c,d]**2 for a in range(10) for b in range(10) for c in range(10) for d in range(10))
rep(f"scalar curvature (sign of R(X,Y)Z convention: R = sum eps_a eps_b G(R(e_a,e_b)e_b,e_a)) = {sum(eps[a]*eps[b]*Rt[a,b,b,a] for a in range(10) for b in range(10)):.6f};  |Riem|^2 = {Riem2:.6f}")
# Clifford module Cl(6,4) on C^32 (same as F1_triple.py), Gamma_a for orthonormal e_a with Gamma_a^2 = eps_a
s0 = np.eye(2); s1 = np.array([[0,1],[1,0]],complex); s2 = np.array([[0,-1j],[1j,0]]); s3 = np.diag([1.,-1]).astype(complex)
def kron(*m):
    o = np.array([[1.0+0j]])
    for x in m: o = np.kron(o, x)
    return o
g6 = [kron(s1,s0,s0), kron(s2,s0,s0), kron(s3,s1,s0), kron(s3,s2,s0), kron(s3,s3,s1), kron(s3,s3,s2)]
g4 = [1j*kron(s1,s0), 1j*kron(s2,s0), 1j*kron(s3,s1), 1j*kron(s3,s2)]
chi6 = 1j*g6[0]@g6[1]@g6[2]@g6[3]@g6[4]@g6[5]
Gam = [np.kron(x, np.eye(4)) for x in g6] + [np.kron(chi6, x) for x in g4]
assert all(np.allclose(Gam[a]@Gam[a], eps[a]*np.eye(32)) for a in range(10))
def spin_lift(Amat):
    # Amat: 10x10 matrix of A in the orthonormal basis (A e_c = sum_d Amat[d,c] e_d); solve [S, Gam_c] = sum_d Amat[d,c] Gam_d
    rows = []; rhs = []
    I = np.eye(32)
    for c in range(10):
        Mc = np.kron(Gam[c].T, I) - np.kron(I, Gam[c])   # vec(S Gam_c - Gam_c S), column-major
        rows.append(Mc); rhs.append(sum(Amat[d, c]*Gam[d] for d in range(10)).ravel(order='F'))
    rows.append(np.eye(32).ravel(order='F')[None, :]); rhs.append(np.zeros(1))
    Ab = np.vstack(rows); bb = np.concatenate(rhs)
    sol, res, rk, sv = np.linalg.lstsq(Ab, bb, rcond=None)
    S = sol.reshape(32, 32, order='F')
    err = np.linalg.norm(Ab@sol - bb)
    return S, err
CR = np.zeros((32,32), dtype=complex); maxerr = 0
for a in range(10):
    for b in range(10):
        if a == b: continue
        Amat = np.array([[coords(Rop(E[a], E[b], E[c]))[d] for c in range(10)] for d in range(10)])
        S, err = spin_lift(Amat); maxerr = max(maxerr, err)
        CR += eps[a]*eps[b]*S@S
rep(f"spin-lift solve residual max {maxerr:.1e}")
c = np.trace(CR)/32
dev = np.linalg.norm(CR - c*np.eye(32))/np.linalg.norm(CR)
rep(f"C_R = {c.real:.6f} * 1 (+ {c.imag:.1e} i), relative deviation from a multiple of 1: {dev:.2e};  tr C_R = {np.trace(CR).real:.6f}; -(27/16) = {-27/16}")
rep(f"[{'PASS' if dev < 1e-9 and abs(c.real + 27/16) < 1e-9 else 'FAIL'}] C_R = -(27/16) 1_32")
# control: weight only pairs inside V_+ (a, b <= 5): not a Casimir, should not be proportional to 1
CRc = np.zeros((32,32), dtype=complex)
for a in range(6):
    for b in range(6):
        if a == b: continue
        Amat = np.array([[coords(Rop(E[a], E[b], E[cc]))[d] for cc in range(10)] for d in range(10)])
        S, _ = spin_lift(Amat); CRc += eps[a]*eps[b]*S@S
devc = np.linalg.norm(CRc - np.trace(CRc)/32*np.eye(32))/max(np.linalg.norm(CRc), 1e-30)
rep(f"[{'PASS' if devc > 1e-3 else 'FAIL'}] control: partial contraction over V_+ pairs only is not proportional to 1 (deviation {devc:.3f})")
with open(__file__.replace('.py','_output.txt'), 'w') as fh:
    fh.write("\n".join(OUT) + "\n")

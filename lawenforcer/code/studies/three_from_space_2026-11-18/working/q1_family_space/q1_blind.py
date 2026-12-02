# Q1, 19 Nov 2026 (sub-agent), second script. Run:  py -3.11 q1_blind.py > q1_blind_output.txt
# (1) the commutant of stab(k) in End(V) and the self-adjoint nilpotent X_k of order three that exists AT lam = -1/2;
# (2) the three-dimensional space Y = span{kk, eta, nn}: form, null flag, which group elements act on it;
# (3) item (f): commutants on the half-spin 16; (4) nilpotents of order three in the Clifford module at k.
import contextlib, io
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import q1_candidates as q
from q1_candidates import (eta, G, G10, sy, co, opV, rank, sig, gram, jordan_nilp, nullspace, Bv, k, n, m1, m2, u, ex, ey, ez,
                           Xgen, rho, RLOR, RROT, KALG, RSTABK, RPAIR, SO64, Vp, Vm, centraliser_dim, dot)

np.set_printoptions(precision=4, suppress=True, linewidth=150)
g10 = G10(-0.5)
print('K algebra G-skew (fixed construction):', all(np.allclose(A.T @ g10 + g10 @ A, 0) for A in KALG), ' dim', rank(np.array([A.flatten() for A in KALG])))
print('K preserves V+ :', all(rank(np.column_stack([Vp, A @ Vp])) == 6 for A in KALG))

print()
print('(1) commutant of stab(k) in End(V)')
kk = np.outer(k, k)
tr = lambda h: np.trace(eta @ h)
hk = lambda h: (eta @ k) @ h @ (eta @ k)
cands = {
    '1': opV(lambda h: h),
    'b: h -> tr(h) eta': opV(lambda h: tr(h) * eta),
    'c: h -> tr(h) kk': opV(lambda h: tr(h) * kk),
    'd: h -> h(k,k) eta': opV(lambda h: hk(h) * eta),
    'e: h -> h(k,k) kk': opV(lambda h: hk(h) * kk),
    'f: h -> k(.)(h k)': opV(lambda h: sy(k, h @ eta @ k)),
}
ALL = [np.eye(100).reshape(100, 10, 10)[i] for i in range(100)]
dimc = centraliser_dim(RSTABK, ALL)
print('  dim of the commutant:', dimc, ' ; the six operators 1,b,c,d,e,f commute with stab(k):',
      all(np.allclose(O @ R, R @ O) for O in cands.values() for R in RSTABK), ' and are independent:',
      rank(np.array([O.flatten() for O in cands.values()])) == 6)
for name, O in cands.items():
    print('    %-22s G_-1/2-self-adjoint: %s' % (name, np.allclose(g10 @ O, (g10 @ O).T)))
X = cands['d: h -> h(k,k) eta'] - cands['c: h -> tr(h) kk']
print('  X_k = d - c : h -> h(k,k) eta - tr(h) kk  =  eta G(kk,.) + kk G(eta,.)')
print('    G_-1/2-self-adjoint:', np.allclose(g10 @ X, (g10 @ X).T), ' rank X, X^2, X^3:', rank(X), rank(X @ X), rank(X @ X @ X),
      ' Jordan', sorted(jordan_nilp(X), reverse=True))
print('    X^2 = -4 kk G(kk,.):', np.allclose(X @ X, -4 * cands['e: h -> h(k,k) kk']))
for lam in (0.0, -0.25, -0.5, -1.0):
    gl = G10(lam)
    Xl = opV(lambda h: G(kk, h, lam) * eta + G(eta, h, lam) * kk)
    print('    general lam = %+.2f: X = eta G(kk,.) + kk G(eta,.): self-adjoint %s, G(eta,eta) = %+.1f, Jordan %s' % (
        lam, np.allclose(gl @ Xl, (gl @ Xl).T), G(eta, eta, lam), sorted(jordan_nilp(Xl), reverse=True)))
print('    commutes with: stab(k)', all(np.allclose(X @ R, R @ X) for R in RSTABK), '| boost along the axis', np.allclose(X @ RPAIR[0], RPAIR[0] @ X),
      '| all of Lorentz', all(np.allclose(X @ R, R @ X) for R in RLOR), '| K', all(np.allclose(X @ R, R @ X) for R in KALG))
bw = RPAIR[0] @ X - X @ RPAIR[0]
print('    [boost, X] = w X with w =', round(float(np.sum(bw * X) / np.sum(X * X)), 6), ' (exactly proportional:', rank(np.array([bw.flatten(), X.flatten()])) == 1, ')')
P = 2 * cands['f: h -> k(.)(h k)'] - 2 * cands['c: h -> tr(h) kk']
print('  P = g_k g_k^dagger = 2f - 2c: self-adjoint', np.allclose(g10 @ P, (g10 @ P).T), ' P^2 = 0:', np.allclose(P @ P, 0), ' [P,X] = 0:', np.allclose(P @ X, X @ P))
# all self-adjoint nilpotents in the commutant: structure of the self-adjoint part
SA = [cands['1'], cands['b: h -> tr(h) eta'], cands['e: h -> h(k,k) kk'], X, P]
print('  self-adjoint part of the commutant: dim', 6 - rank(np.array([(g10 @ O - (g10 @ O).T).flatten() for O in cands.values()])),
      ' spanned by 1, b, e, X, P:', all(np.allclose(g10 @ O, (g10 @ O).T) for O in SA) and rank(np.array([O.flatten() for O in SA])) == 5)

print()
print('(2) Y = span{kk, eta, nn}')
Y = [kk, eta, np.outer(n, n)]
gY = gram(Y)
print('  Gram (G_-1/2):', np.round(gY, 6).tolist(), ' signature (+,-,0):', sig(gY))
Ym = np.array([co(v) for v in Y]).T
XY = np.linalg.lstsq(Ym, X @ Ym, rcond=None)[0]
print('  X on Y (basis kk, eta, nn):', np.round(XY, 6).tolist(), ' Y invariant:', rank(np.column_stack([Ym, X @ Ym])) == 3, ' Jordan', jordan_nilp(XY),
      ' self-adjoint:', np.allclose(gY @ XY, (gY @ XY).T))
lY = gY @ np.array([1.0, 0, 0]); mY = gY @ np.array([0, 0.5, 0])
print('  with l = G(kk,.), m = G(eta/2,.): l null', abs(lY @ np.linalg.inv(gY) @ lY) < 1e-12, ', m.m =', round(float(mY @ np.linalg.inv(gY) @ mY), 6),
      ', l.m =', round(float(lY @ np.linalg.inv(gY) @ mY), 6))
print('  X = 2 g^-1 (l m + m l) on Y:', np.allclose(XY, 2 * np.linalg.inv(gY) @ (np.outer(lY, mY) + np.outer(mY, lY))))
print('  so on Y:  -G, l(.)m, l l  span the texture space with g = -G (signature (2,1)), m = the conformal mode, l = the longitudinal gauge direction kk')
print('  action of Lorentz generators on Y:')
for name, Xg in [('null rotation k^m1', Xgen(k, m1)), ('null rotation k^m2', Xgen(k, m2)), ('rotation about axis', Xgen(ex, ey)), ('boost along axis', Xgen(u, ez)),
                 ('rotation about x', Xgen(ey, ez)), ('boost along x', Xgen(u, ex))]:
    R = rho(Xg)
    img = R @ Ym
    print('    %-20s preserves Y: %-5s ; fixes kk: %-5s ; fixes eta: %-5s ; image of nn in Y: %s' % (
        name, rank(np.column_stack([Ym, img])) == 3, np.allclose(img[:, 0], 0), np.allclose(img[:, 1], 0), rank(np.column_stack([Ym, img[:, 2]])) == 3))
print('  associated graded of X_k (canonical, depends on k only): Im X^2 = R kk ; Im X / Im X^2 = [eta] ; V / ker X^2 = V / kk^perp.')
kX2 = nullspace(X @ X)
print('    ker X^2 = kk^perp:', kX2.shape[1] == 9 and np.allclose(co(kk) @ g10 @ kX2, 0), ' ; stab(k) acts trivially on Im X = span{kk, eta}:',
      all(np.allclose(R @ Ym[:, :2], 0) for R in RSTABK), ' ; and on V/ker X^2 (its dual pairing with kk): G(kk, R h) = 0 for all h:',
      all(np.allclose(co(kk) @ g10 @ R, 0) for R in RSTABK))
print('    boost weights on kk, eta, V/kk^perp: +2, 0, -2 ;  K acts on Y?  K-images of kk leave Y:',
      any(rank(np.column_stack([Ym, A @ Ym[:, 0]])) > 3 for A in KALG))
print('    components of kk, eta, nn along V+ and V-: ',
      [(round(float(np.linalg.norm(np.linalg.lstsq(np.column_stack([Vp, Vm]), co(v), rcond=None)[0][:6])), 3),
        round(float(np.linalg.norm(np.linalg.lstsq(np.column_stack([Vp, Vm]), co(v), rcond=None)[0][6:])), 3)) for v in Y])
# the one-parameter family between Y and W0
PT = np.outer(ex, ex) + np.outer(ey, ey)
t0 = sy(k, n) - PT
print('  helicity-0 part = hyperbolic plane{kk,nn} + plane{eta, k(.)n - P_T} with Gram', gram([eta, t0]).tolist(),
      ': m may be any unit vector of that (1,1) plane; eta (Lorentz-invariant) gives Y, its complement gives W0')

print()
print('(3) item (f): commutants on the half-spin module')
X2 = np.array([[0, 1], [1, 0]], complex); Y2 = np.array([[0, -1j], [1j, 0]]); Z2 = np.diag([1.0 + 0j, -1]); I2 = np.eye(2, dtype=complex)
def kron(*a):
    out = np.eye(1, dtype=complex)
    for x in a:
        out = np.kron(out, x)
    return out
Gam = []
for j in range(5):
    Gam.append(kron(*([Z2] * j + [X2] + [I2] * (4 - j))))
    Gam.append(kron(*([Z2] * j + [Y2] + [I2] * (4 - j))))
D = np.array([1.0] * 6 + [-1.0] * 4)
gam = [Gam[a] if D[a] > 0 else 1j * Gam[a] for a in range(10)]
print('  Clifford relations, signature (6,4):', all(np.allclose(gam[a] @ gam[b] + gam[b] @ gam[a], 2 * (D[a] if a == b else 0) * np.eye(32)) for a in range(10) for b in range(10)))
# G-orthonormal basis adapted to V+ + V-
def orthonormalise(Bs, sgn):
    Gs = Bs.T @ g10 @ Bs
    w, v = np.linalg.eigh(sgn * Gs)
    return Bs @ v / np.sqrt(w)
Qo = np.column_stack([orthonormalise(Vp, +1), orthonormalise(Vm, -1)])
print('  adapted basis: Q^T G Q = diag(+6,-4):', np.allclose(Qo.T @ g10 @ Qo, np.diag(D)))
Qi = np.linalg.inv(Qo)
def cl(h):
    v = Qi @ co(h)
    return sum(v[a] * gam[a] for a in range(10))
def lift(A):
    M = (Qi @ A @ Qo) @ np.diag(D)
    return 0.25 * sum(M[a, b] * gam[a] @ gam[b] for a in range(10) for b in range(10))
hh = sy(k, m1) + 0.3 * np.outer(n, n) + 0.2 * eta
print('  c(h)^2 = G(h,h):', np.allclose(cl(hh) @ cl(hh), G(hh, hh) * np.eye(32)))
A1, A2 = RLOR[0], RLOR[4]
print('  spin lift is a homomorphism: [S(A),S(B)] = S([A,B]):', np.allclose(lift(A1) @ lift(A2) - lift(A2) @ lift(A1), lift(A1 @ A2 - A2 @ A1)),
      ' ; [S(A), c(h)] = c(A h):', np.allclose(lift(A1) @ cl(hh) - cl(hh) @ lift(A1), sum((Qi @ A1 @ co(hh))[a] * gam[a] for a in range(10))))
chi = np.eye(32, dtype=complex)
for a in range(10):
    chi = chi @ Gam[a]
chi = chi / chi[0, 0]
idx = np.where(np.isclose(np.diag(chi).real, 1))[0]
print('  chirality diagonal:', np.allclose(chi, np.diag(np.diag(chi))), ' ; half-spin dimension', len(idx))
def half(M):
    return M[np.ix_(idx, idx)]
def comm_dim(gens, d=16):
    I = np.eye(d)
    M = np.vstack([np.kron(I, g_) - np.kron(g_.T, I) for g_ in gens])
    return d * d - rank(M)
L16 = {'so(6,4)': [half(lift(A)) for A in SO64], 'K = so(6)+so(4)': [half(lift(A)) for A in KALG], 'Lorentz (acting through V)': [half(lift(A)) for A in RLOR],
       'rotations': [half(lift(A)) for A in RROT], 'stab(k)': [half(lift(A)) for A in RSTABK], 'Lorentz and K': [half(lift(A)) for A in RLOR + KALG]}
for name, gens in L16.items():
    print('    complex dimension of the commutant of %-28s on the 16: %d' % (name, comm_dim(gens)))
print('  (rotations: 8, as in NOTE section 1; K: 2 = one scalar on each of (4,2,1), (4bar,1,2); so(6,4): 1.)')
print('  A family space needs a commutant containing M_3 or R[p]/(p^3): the K-commutant C + C is commutative and semisimple, no nilpotent, nothing of dimension 3.')

print()
print('(4) nilpotents of order three in the Clifford module at k (S8 Remark fib:rem:clifford)')
cs = [cl(sy(k, e)) for e in (k, n, m1, m2)]
print('  c(k(.)e) anticommute and square to zero:', all(np.allclose(a @ b + b @ a, 0) for a in cs for b in cs))
for (al, be) in [(1.0, 1.0), (1.0, 0.0), (0.0, 1.0)]:
    Om = al * cs[0] @ cs[1] + be * cs[2] @ cs[3]
    O16 = half(Om)
    print('  Omega = %.0f c(k(.)k)c(k(.)n) + %.0f c(k(.)m1)c(k(.)m2): on the 16: Omega^2 != 0: %s, Omega^3 = 0: %s, Jordan %s' % (
        al, be, not np.allclose(O16 @ O16, 0), np.allclose(O16 @ O16 @ O16, 0), sorted(jordan_nilp(O16), reverse=True)))
Om = cs[0] @ cs[1] + cs[2] @ cs[3]
rz, bz = lift(RPAIR[1]), lift(RPAIR[0])
cb = bz @ Om - Om @ bz
print('  Omega commutes with the rotation about the axis:', np.allclose(rz @ Om, Om @ rz), ' ; [boost, Omega] = w Omega, w =',
      np.round(np.sum(cb * Om.conj()) / np.sum(abs(Om) ** 2), 6), ' ; commutes with stab(k):', all(np.allclose(lift(R) @ Om, Om @ lift(R)) for R in RSTABK),
      ' ; with K:', all(np.allclose(lift(R) @ Om, Om @ lift(R)) for R in KALG))
print('  Omega is a bivector, an element of so(6,4) (the nilradical Lambda^2 N_k): it is SKEW for the invariant forms of the spinor module, not self-adjoint;')
print('  its three-step chain is  vacuum line -> two-ghost state -> four-ghost state  inside ONE 16: K-charged states, not a multiplicity.')

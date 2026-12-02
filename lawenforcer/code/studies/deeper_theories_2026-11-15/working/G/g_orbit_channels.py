"""
Agent G quick check (Scoping DT, 15 Nov 2026).
(1) For Majorana vevs H in Sym^2(C^8), C^8 = C^4 (x) C^2_R, compute PS moment-map norms |mu_4|^2, |mu_R|^2,
    Casimir expectations <C_4>, <C_R>, the dispersion <C> - |mu|^2, and the purity defect (sextet component of e e^T).
    Candidates: D5 (product line), E (maximally entangled line), spread (1_8), coherent sextet, real sextet,
    rank-2 decuplet.  Rankings under: V = -|mu|^2 (attractive adjoint channel), dispersion (einselection-type),
    and the gauge most-attractive-channel rule (MAC).
(2) Channel-weight arithmetic for (iv) and the decuplet-over-sextet ordering with so(10)=so(6,4) channels.
Normalisation: Hermitian generators with tr(T_a T_b) = delta_ab/2 on the fundamental (C(4) = 15/8, C(2) = 3/4).
"""
import numpy as np
import itertools

np.set_printoptions(precision=4, suppress=True)

def su_n_generators(n):
    gens = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex); m[i, j] = m[j, i] = 0.5; gens.append(m)
            m = np.zeros((n, n), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; gens.append(m)
    for k in range(1, n):
        m = np.zeros((n, n), complex)
        for i in range(k):
            m[i, i] = 1.0
        m[k, k] = -k
        m *= 1.0 / np.sqrt(2 * k * (k + 1))
        gens.append(m)
    return gens

T4 = [np.kron(t, np.eye(2)) for t in su_n_generators(4)]   # su(4) on C^8
TR = [np.kron(np.eye(4), t) for t in su_n_generators(2)]   # su(2)_R on C^8

def act(T, H):
    return T @ H + H @ T.T

def stats(H):
    H = H / np.sqrt(np.vdot(H, H).real)
    mu4 = np.array([np.vdot(H, act(T, H)).real for T in T4])
    muR = np.array([np.vdot(H, act(T, H)).real for T in TR])
    C4 = sum(np.vdot(act(T, H), act(T, H)).real for T in T4)
    CR = sum(np.vdot(act(T, H), act(T, H)).real for T in TR)
    # sextet component: project onto Lambda^2 C^4 (x) Lambda^2 C^2 part of Sym^2(C^8)
    Hr = H.reshape(4, 2, 4, 2)
    sext = 0.5 * (Hr - Hr.transpose(2, 1, 0, 3))   # antisym in colour indices => antisym in SU(2) too (H sym)
    sext_frac = np.vdot(sext, sext).real
    return dict(mu4=mu4 @ mu4, muR=muR @ muR, C4=C4, CR=CR, disp=C4 + CR - mu4 @ mu4 - muR @ muR,
                sext=sext_frac, rank=np.linalg.matrix_rank(H, tol=1e-9))

e = np.eye(4); u = np.eye(2)
def vec(c, r):
    return np.kron(e[c], u[r])

cands = {}
d5 = vec(3, 0); cands['D5 product line nu_R nu_R'] = np.outer(d5, d5)
E = (vec(3, 0) + vec(2, 1)) / np.sqrt(2); cands['E maximally entangled line'] = np.outer(E, E)
Ep = (np.sqrt(0.8) * vec(3, 0) + np.sqrt(0.2) * vec(2, 1)); cands['partly entangled line (0.8,0.2)'] = np.outer(Ep, Ep)
cands['spread 1_8'] = np.eye(8, dtype=complex)
A = np.outer(e[0], e[1]) - np.outer(e[1], e[0]); eps = np.array([[0, 1], [-1, 0]])
cands['coherent sextet (e1^e2)(x)eps'] = np.kron(A, eps).reshape(4, 2, 4, 2).transpose(0, 1, 2, 3).reshape(8, 8)
A2 = A + (np.outer(e[2], e[3]) - np.outer(e[3], e[2]))
cands['real sextet (e1^e2+e3^e4)(x)eps'] = np.kron(A2, eps)
d2 = np.kron(np.outer(e[3], e[3]) + np.outer(e[2], e[2]), np.outer(u[0], u[0]))
cands['rank-2 decuplet (e3e3+e4e4)(x)uu'] = d2

print("(1) Orbit statistics, normalised tr H^+H = 1")
print(f"{'candidate':38s} rank  |mu4|^2  |muR|^2   <C4>    <CR>    disp   sextet")
rows = []
for k, H in cands.items():
    # kron(A,eps) indexes (i a),(j b) correctly as kron does (i,j)x(a,b) -> need reorder
    if 'sextet' in k:
        Hm = np.einsum('ij,ab->iajb', A if 'coherent' in k else A2, eps).reshape(8, 8)
    else:
        Hm = H
    s = stats(Hm.astype(complex))
    rows.append((k, s))
    print(f"{k:38s} {s['rank']:3d}  {s['mu4']:7.4f}  {s['muR']:7.4f}  {s['C4']:6.3f}  {s['CR']:6.3f}  {s['disp']:6.3f}  {s['sext']:6.3f}")

print("\nRanking by V = -(|mu4|^2+|muR|^2)  (attractive adjoint channel; lowest first):")
for k, s in sorted(rows, key=lambda r: -(r[1]['mu4'] + r[1]['muR'])):
    print(f"   {k:38s} V = {-(s['mu4'] + s['muR']):7.4f}")
print("Ranking by dispersion <C>-|mu|^2 (einselection-type; lowest first):")
for k, s in sorted(rows, key=lambda r: r[1]['disp']):
    print(f"   {k:38s} disp = {s['disp']:7.4f}")

# MAC for (4bar,1,2) x (4bar,1,2): Delta C = C(pair) - 2 C(single)
C4f, C2f = 15 / 8, 3 / 4
print("\nMAC (gauge exchange, attractive if Delta C < 0):")
for name, c4, cR in [('(10,1,3)', 9 / 2, 2.0), ('(6,1,1)', 5 / 2, 0.0)]:
    print(f"   {name}: Delta C = {c4 + cR - 2 * (C4f + C2f):+.3f}")

print("\n(2) Channel weights (su4, su2L, su2R, boost); masses m = sum w_a C_a")
# PS reps with their so(10) home inside Sym^2(16) = 10 + 126:  (C_su4, C_L, C_R, C_so10)
reps = {'(1,2,2)_10': (0, 3 / 4, 3 / 4, 9 / 2), '(15,2,2)_126': (4, 3 / 4, 3 / 4, 25 / 2),
        '(6,1,1)_126': (5 / 2, 0, 0, 25 / 2), '(6,1,1)_RR(avg)': (5 / 2, 0, 0, (9 / 2 + 25 / 2) / 2),
        '(10,1,3)_126': (9 / 2, 0, 2, 25 / 2)}
def mass(w, r):
    c4, cL, cR, cso = reps[r]
    cb = cso - c4 - cL - cR
    return w[0] * c4 + w[1] * cL + w[2] * cR + w[3] * cb
pats = {'DeWitt (+,+,+,-)': (1, 1, 1, -1), 'anti-DeWitt (-,-,-,+)': (-1, -1, -1, 1),
        'anti-DeWitt, boost x1.05': (-1, -1, -1, 1.05), 'record example (-1,-1,-1,1.2)': (-1, -1, -1, 1.2),
        'anti-DeWitt + 0.1*majorant': (-0.9, -0.9, -0.9, 1.1), 'positive majorant (+,+,+,+)': (1, 1, 1, 1),
        'scalar-adjoint (-,-,-,-)': (-1, -1, -1, -1), 'su2R vs su4 (1,0,-2,0)': (1, 0, -2, 0)}
for name, w in pats.items():
    iv = mass(w, '(15,2,2)_126') - mass(w, '(1,2,2)_10')
    o1 = mass(w, '(6,1,1)_126') - mass(w, '(10,1,3)_126')
    o2 = mass(w, '(6,1,1)_RR(avg)') - mass(w, '(10,1,3)_126')
    ok = lambda x: 'OK ' if x > 1e-12 else ('deg' if abs(x) < 1e-12 else 'NO ')
    print(f"   {name:32s} (iv) m15-m1 = {iv:+.3f} {ok(iv)} | sextet-decuplet (126) = {o1:+.3f} {ok(o1)}"
          f" | (RR avg) = {o2:+.3f} {ok(o2)}")

print("\n(3) Row arithmetic for (ii): m(r,s) = -alpha*s - kappa*t(r)*s, t = T15 weight (quark +1, lepton -3), s = T3R")
import itertools as _it
def rows(alpha, kappa):
    out = {}
    for (rn, t), (sn, s) in _it.product([('quark', 1), ('lepton', -3)], [('up', 0.5), ('down', -0.5)]):
        out[f'{sn}-{rn}'] = -alpha * s - kappa * t * s
    return out
for a, k in [(1, 0), (0, 1), (0, -1), (1, 0.5), (1, 1), (1, 1.5), (-1, 0.5)]:
    r = rows(a, k)
    lowest = min(r, key=r.get)
    print(f"   alpha={a:+.1f} kappa={k:+.1f}: " + ", ".join(f"{n} {v:+.2f}" for n, v in r.items()) + f"  -> lowest {lowest}")

print("\n(4) Species scale Lambda_sp = Mbar_Pl / sqrt(N_sp)")
Mbar = 2.435e18
for label, N in [('minimal strict-K2 menu', 96 + 42 + 2 + 60 + 60 + 8 + 60 + 6), ('with complex (15,2,2), (6,1,1)', 96 + 42 + 2 + 60 + 60 + 8 + 120 + 12)]:
    L = Mbar / np.sqrt(N)
    print(f"   {label:34s} N = {N:4d}  Lambda_sp = {L:.3e} GeV = 10^{np.log10(L):.2f}")

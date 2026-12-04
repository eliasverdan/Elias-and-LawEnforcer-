"""rr1_chk_h.py -- CHK-H (added after the freeze; see REPORT_RR1.txt, deviations). 12 Nov 2026.

Horn 1 in its simplest form: the Majorana block sits on the fibre's own spinor module C^32 = S(V), and the operator
carries the vertical Clifford term Gamma^a p_a. Question: is a functional of (Gamma^a, D(H)) that is invariant under
Spin(6,4) acting jointly (so in particular under Pati-Salam, with PS rotating V) blind to the bit D5 / E?
  H1  V_W does not commute with the Gamma^a (so ITL s.2(b)'s argument does not apply to horn 1).
  H2  the quadratic vertical invariants q_+ = sum_{a in V+} tr(Gamma^a D Gamma^a D), q_- = same over V-, at D5 and E
      (run 2 predicted q_+(E) != 0; wrong; run 3 records that they vanish).
  H3  the quartic vertical invariants sum_a eta_a tr(Gamma^a D Gamma^a D^3), sum_a eta_a tr(Gamma^a D^2 Gamma^a D^2).
  H3b a direction-averaged trace on V+.
  H4  a fixed-momentum spectrum check: spec of (Gamma.p + D(H)) for a random p in V+ differs between D5 and E.
The finite space below is the block copied into rr1_chk_u.py from itl_checks.py. numpy only.
"""
import itertools
import sys
import numpy as np

rng = np.random.default_rng(20261112)
TOL = 1e-9
I2 = np.eye(2, dtype=complex)
s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)


def kr(*ms):
    out = ms[0]
    for m in ms[1:]:
        out = np.kron(out, m)
    return out


def close(a, b, tol=TOL):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b)))) < tol


def mx(a):
    return float(np.max(np.abs(a)))


def real_structures(G):
    n, dim, found = len(G), G[0].shape[0], {}
    for eta in (+1, -1):
        for r in range(n + 1):
            for T in itertools.combinations(range(n), r):
                C = np.eye(dim, dtype=complex)
                for a in T:
                    C = C @ G[a]
                Ci = np.linalg.inv(C)
                if all(close(C @ np.conj(G[a]) @ Ci, eta * G[a]) for a in range(n)):
                    found[eta] = (T, C)
                    break
            if eta in found:
                break
    return found


results = []


def line(tag, ok, detail):
    print(f"[{'PASS' if ok else 'FAIL'}] {tag}: {detail}")
    results.append(ok)
    return ok


# ------------------------------------------------------------------ the record's Cl(6,4) module (copied)
g6 = [kr(s1, I2, I2), kr(s2, I2, I2), kr(s3, s1, I2), kr(s3, s2, I2), kr(s3, s3, s1), kr(s3, s3, s2)]
chi6 = 1j * g6[0] @ g6[1] @ g6[2] @ g6[3] @ g6[4] @ g6[5]
g4 = [1j * kr(s1, I2), 1j * kr(s2, I2), 1j * kr(s3, s1), 1j * kr(s3, s2)]
chi4 = g4[0] @ g4[1] @ g4[2] @ g4[3]
I8, I4, N = np.eye(8), np.eye(4), 32
Gam = [np.kron(g, I4) for g in g6] + [np.kron(chi6, g) for g in g4]
chi_p = np.kron(chi6, I4)
chi_m = np.kron(I8, chi4)
gF = chi_p @ chi_m
T_C, C = real_structures(Gam)[+1]
Ci = np.linalg.inv(C)


def Jop(X):
    return C @ np.conj(X) @ Ci


def Jv(v):
    return C @ np.conj(v)


so6 = [np.kron(0.5 * g6[a] @ g6[b], I4) for a in range(6) for b in range(a + 1, 6)]
eps3 = [(1, 2, 3), (2, 3, 1), (3, 1, 2)]


def M4(a, b):
    return 0.5 * g4[a] @ g4[b] if a < b else -0.5 * g4[b] @ g4[a]


qA = [0.5 * (M4(j, k) + M4(0, i)) for (i, j, k) in eps3]
qB = [0.5 * (M4(j, k) - M4(0, i)) for (i, j, k) in eps3]
chi4L = (I4 + chi4) / 2
qL, qR = (qA, qB) if np.linalg.norm(chi4L @ qA[0] @ chi4L) > 1e-6 else (qB, qA)
suL = [np.kron(I8, q) for q in qL]
suR = [np.kron(I8, q) for q in qR]
PS = so6 + suL + suR

Pp, Pm = (np.eye(N) + chi_p) / 2, (np.eye(N) - chi_p) / 2
PLw, PRw = (np.eye(N) + chi_m) / 2, (np.eye(N) - chi_m) / 2
SECT = {'L': Pp @ PLw, 'R': Pp @ PRw, 'Lb': Pm @ PLw, 'Rb': Pm @ PRw}
sect_ok = (all(close(SECT[s] @ SECT[s], SECT[s]) for s in SECT) and close(sum(SECT.values()), np.eye(N))
           and close(Jop(SECT['R']), SECT['Rb']) and all(close(G @ SECT[s], SECT[s] @ G) for G in PS for s in SECT))


def basis_in(P):
    idx = np.where(np.abs(np.diag(P)) > 0.5)[0]
    assert close(P, np.diag(np.diag(P)))
    vs = []
    for i in idx:
        v = np.zeros(P.shape[0], complex)
        v[i] = 1.0
        vs.append(v)
    return vs


e4 = [np.asarray(v) for v in basis_in((I8 + chi6) / 2)]
e2R = [np.asarray(v) for v in basis_in((I4 - chi4) / 2)]
e2L = [np.asarray(v) for v in basis_in((I4 + chi4) / 2)]
rb = [np.kron(e4[I], e2R[t]) for I in range(4) for t in range(2)]      # r_(I,t), a = 2I + t   (sector R)
lb = [np.kron(e4[I], e2L[t]) for I in range(4) for t in range(2)]      # sector L
line('S0 setup', sect_ok and all(close(SECT['R'] @ r, r) for r in rb) and all(close(SECT['L'] @ v, v) for v in lb),
     'copied finite space: sectors PS-invariant, J: R -> Rb, r_a in R, l_a in L')

# matrix units of the Majorana block:  E[a][b] = |J r_a><r_b|   (R -> Rb)
E = [[np.outer(Jv(rb[a]), rb[b].conj()) for b in range(8)] for a in range(8)]


def Dmaj_const(H):
    M = sum(H[a, b] * E[a][b] for a in range(8) for b in range(8))
    return M + M.conj().T




nrm = 1.3
x = np.array([1.0, 0, 0, 0])
l_prod = np.kron(x, np.array([1.0, 0.0]))
l_ent = (np.kron(np.array([1.0, 0, 0, 0]), np.array([1.0, 0.0])) +
         np.kron(np.array([0, 1.0, 0, 0]), np.array([0.0, 1.0]))) / np.sqrt(2)
D5 = Dmaj_const(nrm * np.outer(l_prod, l_prod))
DE = Dmaj_const(nrm * np.outer(l_ent, l_ent))


def VW(W):
    u = sum(np.conj(W[b, d]) * np.outer(rb[b], rb[d].conj()) for b in range(8) for d in range(8))
    return u + Jop(u) + SECT['L'] + SECT['Lb']


Z = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
Q, Rr = np.linalg.qr(Z)
W = Q @ np.diag(np.diag(Rr) / np.abs(np.diag(Rr)))
V = VW(W)
nc = [mx(V @ G - G @ V) for G in Gam]
line('H1 V_W against the Clifford generators', min(nc) > 1e-2,
     f'max |[V_W, Gamma^a]| per generator between {min(nc):.3f} and {max(nc):.3f}: V_W commutes with none of the ten')


def qpm(D):
    qp = sum(np.trace(Gam[a] @ D @ Gam[a] @ D) for a in range(6))
    qm = sum(np.trace(Gam[a] @ D @ Gam[a] @ D) for a in range(6, 10))
    return complex(qp), complex(qm)


(qp5, qm5), (qpE, qmE) = qpm(D5), qpm(DE)
tr5, trE = float(np.trace(D5 @ D5).real), float(np.trace(DE @ DE).real)
# Run 2 predicted q_+(E) != 0 (a Fierz argument of mine); that was wrong: q is bilinear in M (not sesquilinear), and
# the (6,1,1) vector of a rank-one H is null. Run 3 records the quadratic result as it is and goes to quartic order.
line('H2 quadratic vertical invariants (all vanish)', max(abs(qp5), abs(qpE), abs(qm5), abs(qmE)) < 1e-10,
     f'tr D^2 = {tr5:.4f} (D5), {trE:.4f} (E). q_+ = sum_(a in V+) tr(Gamma^a D Gamma^a D) = {qp5.real:+.1e} (D5), '
     f'{qpE.real:+.1e} (E); q_- = {qm5.real:+.1e} (D5), {qmE.real:+.1e} (E): no separation at quadratic order')


def p6_frac(l):
    Hm = np.outer(l, l).reshape(4, 2, 4, 2)                      # H_(I t)(J s)
    A = (Hm - Hm.transpose(2, 1, 0, 3)) / 2                       # antisymmetrise in colour I <-> J
    A = (A - A.transpose(0, 3, 2, 1)) / 2                         # and in the weak index t <-> s
    return float(np.sum(np.abs(A) ** 2) / np.sum(np.abs(Hm) ** 2))


def quartics(D):
    D2 = D @ D
    out = {}
    for nm, rng_ in (('V+', range(6)), ('V-', range(6, 10))):
        sg = 1.0 if nm == 'V+' else -1.0                          # (Gamma^a)^2 = +1 on V+, -1 on V-
        out[nm + ' A1 = sum eta_a tr(G D G D^3)'] = float(np.real(sum(sg * np.trace(Gam[a] @ D @ Gam[a] @ D2 @ D)
                                                                      for a in rng_)))
        out[nm + ' A2 = sum eta_a tr(G D^2 G D^2)'] = float(np.real(sum(sg * np.trace(Gam[a] @ D2 @ Gam[a] @ D2)
                                                                       for a in rng_)))
    out['tr D^4'] = float(np.real(np.trace(D2 @ D2)))
    return out


q5, qE = quartics(D5), quartics(DE)
print()
print('H3  quartic vertical invariants (the order p^2 D^4 terms of tr f((Gamma.p + D)^2) after an average over p)')
for k in q5:
    print(f'      {k:34s} D5 {q5[k]:+10.5f}   E {qE[k]:+10.5f}   difference {qE[k] - q5[k]:+.5f}')
f5, fE = p6_frac(l_prod), p6_frac(l_ent)
sep = max(abs(qE[k] - q5[k]) for k in q5 if k != 'tr D^4')
line('H3 quartic vertical invariants', abs(q5['tr D^4'] - qE['tr D^4']) < 1e-10 and sep > 1e-3,
     f'tr D^4 equal at D5 and E (isospectral); the vertical quartics differ by up to {sep:.4f} (||H|| = {nrm}). '
     f'(6,1,1) fraction of H: {f5:.4f} at D5, {fE:.4f} at E')

# H3b: the momentum-averaged trace itself, with an SO(6)-invariant average over directions of p in V+
def avg_trace(D, radius, nsamp=400):
    tot = 0.0
    r2 = np.random.default_rng(7)
    for _ in range(nsamp):
        pv = r2.normal(size=6)
        pv = radius * pv / np.linalg.norm(pv)
        Op = sum(pa * Ga for pa, Ga in zip(pv, Gam[:6])) + D
        w = np.linalg.eigvalsh(Op @ Op)
        tot += float(np.sum(np.exp(-w)))
    return tot / nsamp


a5, aE = avg_trace(D5, 0.8), avg_trace(DE, 0.8)
line('H3b direction-averaged trace on V+', abs(a5 - aE) > 1e-4,
     f'E_p tr exp(-(Gamma.p + D)^2), |p| = 0.8, 400 directions (same sample for both): {a5:.6f} at D5, {aE:.6f} at E, '
     f'difference {aE - a5:+.2e}. A sample average, not an exact integral')

p = rng.normal(size=6)
Gp = sum(pa * Ga for pa, Ga in zip(p, Gam[:6]))                  # Hermitian (V+ generators square to +1)
s5 = np.sort(np.linalg.eigvalsh(Gp + D5))
sE = np.sort(np.linalg.eigvalsh(Gp + DE))
s0a, s0b = np.sort(np.linalg.eigvalsh(D5)), np.sort(np.linalg.eigvalsh(DE))
line('H4 fixed vertical momentum', close(s0a, s0b) and mx(s5 - sE) > 1e-3,
     f'spec D(H) equal at D5 and E (max dev {mx(s0a - s0b):.1e}); spec(Gamma.p + D(H)) for a random p in V+ differs by '
     f'up to {mx(s5 - sE):.4f}. With the vertical Clifford term the two points are no longer isospectral')

print()
print(f'{sum(results)}/{len(results)} checks pass')
sys.exit(0 if all(results) else 1)

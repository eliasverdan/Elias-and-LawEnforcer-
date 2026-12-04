"""Referee C, check 1 (structure) and the definition-robustness audit of the saved outputs.
Run from working/referee_C/:  python -E ref_structure.py > ref_structure_output.txt
Reads (read-only) ../../em/em_post.json. Saves ref_structure.npz for the other referee scripts."""
import json, itertools
import numpy as np
from scipy.optimize import minimize
import ref_lib as R

rng = np.random.default_rng(771)
S = R.build()
Bd, Bs, T4, T2 = S['Bd'], S['Bs'], S['T4'], S['T2']
print('== 1. generators ==')
c4 = sum(T @ T for T in T4); c2 = sum(T @ T for T in T2)
print('Casimir SU(4) on the 30: %.6f x 1 (dev %.1e); SU(2)_R: %.6f x 1 (dev %.1e)' % (
    c4[0, 0].real, np.abs(c4 - c4[0, 0] * np.eye(30)).max(), c2[0, 0].real, np.abs(c2 - c2[0, 0] * np.eye(30)).max()))
print('Hermitian:', max(np.abs(T - T.conj().T).max() for T in list(T4) + list(T2)),
      ' [T4,T2]=0:', max(np.abs(a @ b - b @ a).max() for a in T4 for b in T2))

irreps, SW, C4, C2 = R.two_particle(T4, T2)
print('\n== 2. PS irreps of C^30 x C^30 (c4, c2, exchange sign, dim) ==')
for r in sorted(irreps, key=lambda r: (-r['sw'], -r['c4'], -r['c2'])):
    print('   c4 %6.3f  c2 %6.3f  sw %+d  dim %4d' % (r['c4'], r['c2'], int(r['sw']), r['dim']))
sym = [r for r in irreps if r['sw'] > 0]
print('symmetric irreps: %d, total dim %d (Sym^2 C^30 = 465); antisymmetric: %d, total dim %d (435)' % (
    len(sym), sum(r['dim'] for r in sym), len(irreps) - len(sym), sum(r['dim'] for r in irreps if r['sw'] < 0)))
# irreducibility: each block is an irrep iff its dimension equals dim(SU(4) irrep) x dim(SU(2) irrep) for its Casimirs
order = [(12.0, 6.0), (12.0, 0.0), (6.0, 6.0), (6.0, 0.0), (8.0, 2.0)]          # (35,5),(35,1),(20',5),(20',1),(45,3)
names = ['(35,5)', '(35,1)', "(20',5)", "(20',1)", '(45,3)']
P = []
for (a, b) in order:
    m = [r for r in sym if abs(r['c4'] - a) < 1e-6 and abs(r['c2'] - b) < 1e-6]
    assert len(m) == 1, (a, b, len(m))
    P.append(m[0]['P'])
print('dims in the report order:', [int(round(np.trace(p).real)) for p in P], ' expected [175, 35, 100, 20, 135]')
# commutant dimension of PS on Sym^2(C^30): multiplicity-free <=> number of invariant quartics = number of blocks.
# independent test: a random PS-invariant Hermitian operator on Sym^2 (group-averaged over 400 random elements is too
# slow at 900x900; instead test that [C4,.] = [C2,.] = 0 forces block-scalar: each block has a single (c4,c2) pair and
# the SU(4) x SU(2) dimension formula matches).
print('=> 5 Bose-symmetric irreps, each once: 5 invariants of type Delta^2 Delta*^2. (Group theory: Sym^2(10x3) ='
      ' (35+20\')x(5+1) + (45,3).)')


def jvec(z):
    u = np.kron(z, z)
    return np.array([np.vdot(u, p @ u).real for p in P])


print('\n== 3. D5 and E ==')
e = np.eye(8)
vD5 = np.kron(np.eye(4)[3], np.eye(2)[0])
vE = (np.kron(np.eye(4)[0], np.eye(2)[0]) + np.kron(np.eye(4)[1], np.eye(2)[1])) / np.sqrt(2)
for nm, v in (('D5', vD5), ('E', vE)):
    H = np.outer(v, v)
    wd = np.sum(np.abs(np.einsum('ipq,pq->i', Bd.conj(), H)) ** 2); ws = np.sum(np.abs(np.einsum('ipq,pq->i', Bs.conj(), H)) ** 2)
    print('   %s: decuplet weight %.6f, sextet weight %.6f (sum %.6f)' % (nm, wd, ws, wd + ws))
zD5 = R.to_z(np.outer(vD5, vD5), Bd)
zE = R.to_z(np.outer(vE, vE), Bd); wE = np.vdot(zE, zE).real; zEh = zE / np.sqrt(wE)
xD5, xEh = jvec(zD5), jvec(zEh)
print('   x(D5) =', np.round(xD5, 6), '  x(Ehat) =', np.round(xEh, 6))
# general rank-one point v = cos(a) e1 up + sin(a) e2 down : sextet weight and decuplet image
print('   rank-one family v = cos(a) e1,up + sin(a) e2,dn : a, sextet weight s, x(decuplet part, unnormalised)')
fam = []
for a in np.linspace(0, np.pi / 4, 6):
    v = np.cos(a) * np.kron(np.eye(4)[0], np.eye(2)[0]) + np.sin(a) * np.kron(np.eye(4)[1], np.eye(2)[1])
    H = np.outer(v, v); z = R.to_z(H, Bd); s = 1 - np.vdot(z, z).real
    fam.append((s, jvec(z)))
    print('      %.4f  s = %.6f  J =' % (a, s), np.round(jvec(z), 6))

print('\n== 4. the record G-functions on the decuplet, in the J basis ==')


def gfun(z):
    H = R.to_H(z, Bd); G = H @ H.conj().T
    G4 = G.reshape(4, 2, 4, 2); t = np.trace(G).real
    A = np.einsum('iaja->ij', G4); Bm = np.einsum('iaib->ab', G4)
    A0 = A - t / 4 * np.eye(4); B0 = Bm - t / 2 * np.eye(2)
    G151 = np.kron(A0, np.eye(2)) / 2; G13 = np.kron(np.eye(4), B0) / 4
    G153 = G - t / 8 * np.eye(8) - G151 - G13
    n2 = lambda X: np.vdot(X, X).real
    return np.array([t * t, n2(G151), n2(G13), n2(G153)])


Z = rng.normal(size=(40, 30)) + 1j * rng.normal(size=(40, 30))
Jm = np.array([jvec(z) for z in Z]); Gm = np.array([gfun(z) for z in Z])
coef, res, rk, sv = np.linalg.lstsq(Jm, Gm, rcond=None)
print('   residual of the linear fit G = J . coef:', np.abs(Jm @ coef - Gm).max())
F = coef                                                    # columns: t^2, N151, N13, N153
for nm, col in zip(['t^2', 'N151', 'N13', 'N153'], F.T):
    print('   %-5s =' % nm, np.round(col, 6))
print('   rank of the four G-functions:', np.linalg.matrix_rank(F, 1e-9))
mu4 = sum(np.vdot(Z[0], T @ Z[0]).real ** 2 for T in T4); mu2 = sum(np.vdot(Z[0], T @ Z[0]).real ** 2 for T in T2)
g0 = gfun(Z[0]); print('   |mu_4|^2 / N151 = %.6f, |mu_R|^2 / N13 = %.6f' % (mu4 / g0[1], mu2 / g0[2]))
dims = np.array([175, 35, 100, 20, 135.0]); gmet = np.diag(dims)
u, s, vt = np.linalg.svd(F.T @ gmet); nh = vt[-1]
FS = F * np.array([1.0, -1.0, -1.0, -1.0])               # columns t^2, -N151, -N13, -N153 (V4 = gam t^2 - c1 N151 - ...)
Minv = np.linalg.inv(np.column_stack([FS, nh]))
etaA = Minv[1] + 0.5 * Minv[2] - 1.5 * Minv[3]
etaB = 4 * (xEh - xD5)
print('   eta_A = lam .', np.round(etaA, 6), '  [report: (-1.091575, -0.849817, -0.849817, 0.967033, 1.824176)]')
print('   eta_B = lam .', np.round(etaB, 6), '  [report: (-16/9, 0, 0, 4/9, 4/3)]')
alts = []
for r in range(5):
    ee = np.zeros(5); ee[r] = 1
    Mi = np.linalg.inv(np.column_stack([FS, ee])); alts.append(Mi[1] + 0.5 * Mi[2] - 1.5 * Mi[3])
alts = np.array(alts)
# referee's alternative definitions
# eta_C: the decuplet quartic restricted to the rank-one orbit WITHOUT renormalising the decuplet part:
#        4 [ V4(P_10 E) - V4(D5) ] = 4 [ (9/16) lam.x(Ehat) - lam.x(D5) ]
etaC = 4 * (wE ** 2 * xEh - xD5)
# eta_T: initial slope of lam.J along the rank-one family above in the sextet weight s (unnormalised), at D5
sarr = np.array([f[0] for f in fam]); Jarr = np.array([f[1] for f in fam])
etaT = (Jarr[1] - Jarr[0]) / (sarr[1] - sarr[0])
print('   eta_C (unnormalised decuplet part of E against D5) = lam .', np.round(etaC, 6))
print('   eta_T (slope in the sextet weight near D5, first step of the family) = lam .', np.round(etaT, 4))
print('   on t^2: eta_A %.4f eta_B %.4f eta_C %.4f ; on -4N151 (=-|mu_4|^2): %.4f %.4f %.4f ; on -8N13: %.4f %.4f %.4f' % (
    etaA @ F[:, 0], etaB @ F[:, 0], etaC @ F[:, 0], -4 * etaA @ F[:, 1], -4 * etaB @ F[:, 1], -4 * etaC @ F[:, 1],
    -8 * etaA @ F[:, 2], -8 * etaB @ F[:, 2], -8 * etaC @ F[:, 2]))

print('\n== 5. is there a PS-invariant quartic of type Delta^4 (not U(1)-neutral)? ==')
# triplet components: Delta^k_{IJ} = sum_ab H_{Ia,Jb} conj(S_k)_{ab}, S_k = sigma_k eps (symmetric 2x2); polarised det
sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
eps = np.array([[0, 1], [-1, 0]], complex)
Sk = [s_ @ eps for s_ in sig]
print('   S_k symmetric:', max(np.abs(s_ - s_.T).max() for s_ in Sk))


def f4(H):
    H4 = H.reshape(4, 2, 4, 2)
    Dl = [np.einsum('iajb,ab->ij', H4, np.linalg.inv(s_).T) for s_ in Sk]     # components: H = sum_k Delta^k x S_k
    # quartic form q(x) = det(sum x_k Delta^k); invariant = (Laplacian)^2 q. Fit the 15 coefficients.
    mons = [m for m in itertools.product(range(5), repeat=3) if sum(m) == 4]
    X = rng.normal(size=(40, 3))
    A = np.array([[np.prod(x ** np.array(m)) for m in mons] for x in X])
    b = np.array([np.linalg.det(sum(x[k] * Dl[k] for k in range(3))) for x in X])
    cf = np.linalg.lstsq(A, b, rcond=None)[0]
    # Laplacian^2 of x^a y^b z^c (a+b+c = 4): 24 for (4,0,0); 8 for (2,2,0) [d_x^2 d_y^2 x^2y^2 = 4, times 2]; else 0
    tot = 0
    for m, cc in zip(mons, cf):
        sm = sorted(m, reverse=True)
        if sm == [4, 0, 0]:
            tot += 24 * cc
        elif sm == [2, 2, 0]:
            tot += 8 * cc
    return tot


def rand_su(n):
    A = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); q, r = np.linalg.qr(A)
    q = q @ np.diag(np.diag(r) / np.abs(np.diag(r)))
    return q / np.linalg.det(q) ** (1.0 / n)


z = rng.normal(size=30) + 1j * rng.normal(size=30); H = R.to_H(z, Bd)
v0 = f4(H)
dev = []
for _ in range(4):
    g = np.kron(rand_su(4), rand_su(2)); dev.append(abs(f4(g @ H @ g.T) - v0))
ph = np.exp(0.3j)
print('   f4(H) = %.6f%+.6fi ; |f4(gHg^T) - f4(H)| over 4 random PS elements: %s' % (v0.real, v0.imag, np.array(dev)))
print('   f4(e^{i 0.3} H)/f4(H) = %s (expected e^{1.2 i} = %s): charge 4 under the phase of Delta' % (
    f4(ph * H) / v0, np.exp(1.2j)))
print('   f4(D5) = %.2e, f4(decuplet part of E) = %.2e' % (abs(f4(np.outer(vD5, vD5))), abs(f4(R.to_H(zE, Bd)))))
print('   => Re/Im f4 are PS-invariant quartics outside the 5 J_R (they carry phase charge 4). They vanish at D5 and E,')
print('      and do not enter Delta Delta* -> Delta Delta* or Delta Delta -> Delta Delta at tree level (contact).')

print('\n== 6. definition-robustness audit of the saved minimisers (em_post.json) ==')
post = json.load(open('../../em/em_post.json'))
Pst = np.array(P)


def sphere_opt(lam, sign, nstart=6):
    W = np.einsum('r,rab->ab', np.asarray(lam, float), Pst)
    def fg(v):
        zz = v[:30] + 1j * v[30:]; nz = np.vdot(zz, zz).real; u = np.kron(zz, zz); Wu = W @ u
        num = np.vdot(u, Wu).real; gz = 2.0 * (Wu.reshape(30, 30) @ zz.conj())
        gr = 2.0 * (gz / nz ** 2 - 2.0 * num / nz ** 3 * zz)
        return sign * num / nz ** 2, sign * np.concatenate([gr.real, gr.imag])
    best = np.inf
    for _ in range(nstart):
        z0 = rng.normal(size=30) + 1j * rng.normal(size=30)
        r = minimize(fg, np.concatenate([z0.real, z0.imag]), jac=True, method='L-BFGS-B', options={'maxiter': 3000, 'gtol': 1e-11})
        best = min(best, r.fun)
    return sign * best


nbad = 0; ndef = 0
print('   key, sign, eta_A(report) / eta_A(referee vector), eta_B, eta_C, [V4(D5) - gam], min and max over the unit sphere of V4 - gam t^2')
for k, dec in post['decision'].items():
    if dec['sign'] not in ('+', '-'):
        continue
    ndef += 1
    fr = post['merged'][k]['free']; lam = np.array(fr['lam'])
    eA, eB, eC = etaA @ lam, etaB @ lam, etaC @ lam
    al = alts @ lam
    signs = np.sign([eA, eB] + list(al))
    ok = np.all(signs == signs[0]) and abs(eA - fr['eta_A']) < 1e-4 * max(1, abs(eA))
    nbad += (not ok)
    gam = (Minv @ lam)[0]
    lam0 = lam - gam                                           # remove the t^2 part
    vmin, vmax = sphere_opt(lam0, +1), sphere_opt(lam0, -1)
    print('   %-16s %s  %+.4f / %+.4f  B %+.4f  C %+.4f  alts[%s]  V(D5)-gam %+.4f  min %+.4f  max %+.4f  %s' % (
        k, dec['sign'], fr['eta_A'], eA, eB, eC, ' '.join('%+.2f' % a for a in al), lam0[0], vmin, vmax,
        ('D5=MAX' if abs(lam0[0] - vmax) < 1e-5 * max(1, abs(vmax)) else ('D5=MIN' if abs(lam0[0] - vmin) < 1e-5 * max(1, abs(vmin)) else 'D5 neither'))))
print('   definite variants: %d; of these NOT sign-consistent over eta_A, eta_B and the 5 alternatives (referee vectors): %d' % (ndef, nbad))
np.savez('ref_structure.npz', P=Pst, F=F, Minv=Minv, etaA=etaA, etaB=etaB, etaC=etaC, alts=alts, xD5=xD5, xEh=xEh,
         T4=T4, T2=T2, Bd=Bd)

# Referee WL, script 1: independent recomputation of the Clifford-module claims of NOTE.md.
# Construction differs from wl_check.py: Cl(1,3) by Dirac matrices (chiral basis), Cl(6,4) on C^32 in the observer's
# polarisation basis of V = Sym^2 (5 traceless spatial + lapse-like | 3 shifts + conformal), graded tensor product.
# Modules are identified by WEIGHTS (characters), not by Casimirs.
# Run: py -3.11 ref1_clifford.py > ref1_clifford_output.txt
import itertools, numpy as np
from fractions import Fraction as Fr
np.set_printoptions(linewidth=160, suppress=True, precision=4)
s0 = np.eye(2, dtype=complex); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
def kron(*a):
    m = np.eye(1, dtype=complex)
    for x in a: m = np.kron(m, x)
    return m
def comm(a, b): return a @ b - b @ a
def acomm(a, b): return a @ b + b @ a

def run(eta_sign):
    """eta_sign = +1: eta = (+,-,-,-); -1: eta = (-,+,+,+)."""
    print('=' * 110)
    sgT = eta_sign * np.array([1.0, -1, -1, -1])
    eta = np.diag(sgT)
    print('eta =', sgT)
    # ---- V = Sym^2 with G_{-1/2}; observer basis
    def G(h, k): return np.trace(eta @ h @ eta @ k) - 0.5 * np.trace(eta @ h) * np.trace(eta @ k)   # eta^{-1} = eta
    def S(i, j):
        M = np.zeros((4, 4)); M[i, j] += 1; M[j, i] += 1; return M / (2 if i == j else 1)
    Vp = [S(1, 2), S(1, 3), S(2, 3), S(1, 1) - S(2, 2), S(1, 1) + S(2, 2) - 2 * S(3, 3), np.diag([1, 1 / 3, 1 / 3, 1 / 3])]
    Vm = [S(0, 1), S(0, 2), S(0, 3), eta.copy()]
    basis = Vp + Vm
    Gram = np.array([[G(a, b) for b in basis] for a in basis])
    off = Gram - np.diag(np.diag(Gram))
    print('observer basis G-orthogonal:', np.allclose(off, 0), '; signs of G on (5 TT-like, lapse | 3 shifts, conformal):', np.sign(np.diag(Gram)).astype(int))
    sgV = np.sign(np.diag(Gram))
    f = [b / np.sqrt(abs(Gram[i, i])) for i, b in enumerate(basis)]
    print('signature of G_{-1/2}:', (int((sgV > 0).sum()), int((sgV < 0).sum())), '  total on T+V:', (int((sgT > 0).sum() + (sgV > 0).sum()), int((sgT < 0).sum() + (sgV < 0).sum())))
    # ---- Cl(T): gamma^mu gamma^nu + gamma^nu gamma^mu = 2 eta^{mu nu}
    g0 = np.block([[np.zeros((2, 2)), np.eye(2)], [np.eye(2), np.zeros((2, 2))]]).astype(complex)
    gi = [np.block([[np.zeros((2, 2)), s], [-s, np.zeros((2, 2))]]) for s in (sx, sy, sz)]
    gT4 = [g0] + gi                                   # signature (+,-,-,-)
    if eta_sign < 0: gT4 = [1j * g for g in gT4]      # signature (-,+,+,+)
    for m in range(4):
        for n in range(4): assert np.allclose(acomm(gT4[m], gT4[n]), 2 * eta[m, n] * np.eye(4))
    g5 = np.diag([-1, -1, 1, 1]).astype(complex)      # chirality: upper block = left
    for g in gT4: assert np.allclose(acomm(g5, g), 0)
    # ---- Cl(V) on C^32 (Jordan-Wigner, positive directions first), Gamma_a^2 = sgV[a]
    JW = []
    for j in range(5):
        JW.append(kron(*([sz] * j + [sx] + [s0] * (4 - j)))); JW.append(kron(*([sz] * j + [sy] + [s0] * (4 - j))))
    gV32 = [JW[a] if sgV[a] > 0 else 1j * JW[a] for a in range(10)]
    chiV32 = kron(sz, sz, sz, sz, sz)
    # ---- graded tensor product on C^4 x C^32
    gam_T = [np.kron(g, np.eye(32)) for g in gT4]
    gam_V = [np.kron(g5, g) for g in gV32]
    gam = gam_T + gam_V
    sg = np.concatenate([sgT, sgV])
    for a in range(14):
        for b in range(14): assert np.allclose(acomm(gam[a], gam[b]), 2 * (sg[a] if a == b else 0) * np.eye(128))
    chiT = np.kron(g5, np.eye(32)); chiV = np.kron(np.eye(4), chiV32); chi = chiT @ chiV
    for a in range(14): assert np.allclose(acomm(chi, gam[a]), 0)
    print('14 generators anticommute correctly; total chirality = chiT chiV anticommutes with all of them')
    # ---- Cartan weights. Lorentz on theta only: J3 = rotation in the 1-2 plane, K3 = boost in 0-3.
    def biv(a, b): return gam[a] @ gam[b] / 2
    # internal Cartan: planes (0,1),(2,3),(4,5) in V_+, (6,7),(8,9) in V_-; all compact -> i * bivector has real eigenvalues +-1/2
    H = [1j * biv(4 + 2 * k, 5 + 2 * k) * (1 if sgV[2 * k] > 0 else 1) for k in range(5)]
    for h in H: assert np.allclose(h, h.conj().T) and np.allclose(h @ h, np.eye(128) / 4)
    J3T = 1j * biv(1, 2)                 # Hermitian, eigenvalues +-1/2
    K3T = biv(0, 3)                      # boost; Hermitian here
    assert np.allclose(J3T, J3T.conj().T)
    # chirality of the theta sector in terms of (j1, j2): A3 = (J3 + i K3')/2 etc. Decide which chiT eigenvalue is (1/2,0) by direct Casimir on C^4.
    Jr = [1j * biv(2, 3), 1j * biv(3, 1), 1j * biv(1, 2)]
    Kb = [1j * biv(0, 1), 1j * biv(0, 2), 1j * biv(0, 3)]      # with these, [J,J] = iJ, [J,K] = iK, [K,K] = -iJ (checked below)
    def lie_ok(J, K):
        ok = True
        for (a, b, c) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            ok &= np.allclose(comm(J[a], J[b]), 1j * J[c]) and np.allclose(comm(K[a], K[b]), -1j * J[c]) and np.allclose(comm(J[a], K[b]), 1j * K[c])
        return ok
    sK = 1
    if not lie_ok(Jr, Kb):
        Kb = [-k for k in Kb]; sK = -1
    if not lie_ok(Jr, Kb):
        Jr = [-j for j in Jr]
    print('theta-sector Lorentz generators obey so(1,3) relations:', lie_ok(Jr, Kb))
    A = [(j + 1j * k) / 2 for j, k in zip(Jr, Kb)]; B = [(j - 1j * k) / 2 for j, k in zip(Jr, Kb)]
    CA = sum(a @ a for a in A); CB = sum(b @ b for b in B)
    # ---- weight table on the total-parity half chi = +1
    # simultaneous diagonalisation: all of chiT, chiV, A3, B3, H1..H5 are diagonal in this basis? check
    ops = {'chiT': chiT, 'chiV': chiV, 'A3': A[2], 'B3': B[2], 'CA': CA, 'CB': CB}
    for k, h in enumerate(H): ops[f'H{k+1}'] = h
    alldiag = all(np.allclose(o, np.diag(np.diag(o))) for o in ops.values())
    print('all Cartan operators diagonal in the product basis:', alldiag)
    d = {k: np.real(np.diag(o)) for k, o in ops.items()}
    # physical charges. so(6): 4 of su(4) = spinor weights with H1H2H3 product sign fixed; B-L = -(2/3)(H1+H2+H3) on the module where
    # (+,+,+) is the lepton; so(4): T3L = (H4+H5)/2, T3R = (H4-H5)/2.
    def charges(i):
        h = [d[f'H{k+1}'][i] for k in range(5)]
        BL = -Fr(2, 3) * sum(Fr(x).limit_denominator(4) for x in h[:3])
        T3L = (Fr(h[3]).limit_denominator(4) + Fr(h[4]).limit_denominator(4)) / 2
        T3R = (Fr(h[3]).limit_denominator(4) - Fr(h[4]).limit_denominator(4)) / 2
        Y = T3R + BL / 2
        colour = 'singlet' if abs(BL) == 1 else ('3' if BL > 0 else '3bar')
        return colour, T3L, T3R, BL, Y, T3L + Y
    for half, lab in ((+1, 'chi_total = +1 (the selected half)'), (-1, 'chi_total = -1 (the other half)')):
        idx = [i for i in range(128) if round(np.real(chi[i, i])) == half]
        print(f'--- {lab}: dimension {len(idx)}')
        for ct in (-1, +1):
            sub = [i for i in idx if round(d['chiT'][i]) == ct]
            j1 = set(np.round(d['CA'][sub], 6)); j2 = set(np.round(d['CB'][sub], 6))
            cv = set(int(round(d['chiV'][i])) for i in sub)
            # multiset of (colour, |T3L| rep, Y)
            tab = {}
            for i in sub:
                if d['A3'][i] + d['B3'][i] > 0:          # one spin state per field component
                    c, t3l, t3r, bl, y, q = charges(i)
                    key = (c, 'L-doublet' if t3l != 0 else 'L-singlet', str(y))
                    tab[key] = tab.get(key, 0) + 1
            print(f'    theta-chirality {ct:+d}: dim {len(sub)}, Casimirs A^2 {j1}, B^2 {j2} -> (j1,j2) = ({"1/2" if 0.75 in j1 else "0"},{"1/2" if 0.75 in j2 else "0"}); chiV = {cv}')
            print('       field content (colour, weak, Y): multiplicity =', dict(sorted(tab.items())))
    print('   reference, LEFT-handed fields of one family: (3,L-doublet,1/6):6, (singlet,L-doublet,-1/2):2, (3bar,L-singlet,-2/3):3, (3bar,L-singlet,1/3):3, (singlet,L-singlet,1):1, (singlet,L-singlet,0):1')
    print('   its conjugate written as RIGHT-handed fields has colour and Y reversed.')
    # ---- diagonal Lorentz: Lorentz acts on V by h -> L h + h L^T (covariant symmetric tensors: h -> -(L^T h + h L) for covectors; use the
    # representation on Sym^2 T* induced from the vector action on T).
    def lor(mu, nu):                               # generator of so(eta) on T: (L)^a_b, eta L antisymmetric
        L = np.zeros((4, 4)); L[mu, nu] = sgT[nu]; L[nu, mu] = -sgT[mu]; return L
    def onV(L):                                    # on covariant symmetric tensors: h -> -(L^T h + h L)
        return np.array([[sgV[c] * G(f[c], -(L.T @ f[dd] + f[dd] @ L)) for dd in range(10)] for c in range(10)])   # (X)^c_d
    def lift(Xmat, gs, sgs):                       # spin lift of X in so(form): (1/4) sum_{c,d} X^c_d s_d g_c g_d
        n = len(gs)
        return sum(Xmat[c, dd] * sgs[dd] * gs[c] @ gs[dd] for c in range(n) for dd in range(n)) / 4
    def check_lift(Xmat, gs, sgs, Sop):            # [S, g_d] = sum_c X^c_d g_c
        return all(np.allclose(comm(Sop, gs[dd]), sum(Xmat[c, dd] * gs[c] for c in range(len(gs)))) for dd in range(len(gs)))
    pairsJ = ((2, 3), (3, 1), (1, 2)); pairsK = ((0, 1), (0, 2), (0, 3))
    ok = True; gensT = []; gensV = []
    for (a, b) in pairsJ + pairsK:
        L = lor(a, b)
        XT = -L.T                                  # action on covectors theta_mu ... use the vector action for theta^mu: X = L
        ST = lift(L, gam_T, sgT); ok &= check_lift(L, gam_T, sgT, ST)
        XV = onV(L); assert np.allclose(np.diag(sgV) @ XV + (np.diag(sgV) @ XV).T, 0)
        SV = lift(XV, gam_V, sgV); ok &= check_lift(XV, gam_V, sgV, SV)
        gensT.append(ST); gensV.append(SV)
    print('spin lifts verified by [S, gamma_d] = X^c_d gamma_c for both sectors:', ok)
    def content(gens, proj_idx):
        """(j1,j2) content from the weights of A3, B3 (characters), peeling highest weights."""
        Jd = [1j * g for g in gens[:3]]; Kd = [1j * g for g in gens[3:]]
        if not lie_ok(Jd, Kd): Kd = [-k for k in Kd]
        if not lie_ok(Jd, Kd): Jd = [-j for j in Jd]
        if not lie_ok(Jd, Kd): Kd = [-k for k in Kd]
        assert lie_ok(Jd, Kd)
        A3 = (Jd[2] + 1j * Kd[2]) / 2; B3 = (Jd[2] - 1j * Kd[2]) / 2
        P = np.zeros((128, len(proj_idx)));
        for k, i in enumerate(proj_idx): P[i, k] = 1
        a = P.T @ A3 @ P; b = P.T @ B3 @ P
        assert np.allclose(comm(a, b), 0)
        # joint eigenvalues: a and b are diagonalisable and commute; a need not be Hermitian (boost part), eigenvalues are real half-integers
        w, v = np.linalg.eig(a + np.sqrt(2) * b)
        wa = np.linalg.solve(v, a @ v).diagonal(); wb = np.linalg.solve(v, b @ v).diagonal()
        from collections import Counter
        cnt = Counter((round(2 * x.real) / 2, round(2 * y.real) / 2) for x, y in zip(wa, wb))
        assert max(abs(wa.imag).max(), abs(wb.imag).max()) < 1e-6
        out = {}
        while sum(cnt.values()) > 0:
            top = max((k for k, vv in cnt.items() if vv > 0), key=lambda t: (t[0] + t[1], t[0]))
            m = cnt[top]; out[top] = m
            for m1 in np.arange(-top[0], top[0] + 1):
                for m2 in np.arange(-top[1], top[1] + 1):
                    cnt[(m1, m2)] -= m
                    assert cnt[(m1, m2)] >= 0
        return out
    idxp = [i for i in range(128) if round(np.real(chi[i, i])) == 1]
    idxm = [i for i in range(128) if round(np.real(chi[i, i])) == -1]
    gd = [a + b for a, b in zip(gensT, gensV)]
    c_theta = content(gensT, idxp)
    c_diag = content(gd, idxp); c_diag_m = content(gd, idxm)
    c_psi = content(gensV, list(range(128)))
    print('(j1,j2): multiplicity, by characters')
    print('   Lorentz on theta only, selected half :', c_theta)
    print('   diagonal Lorentz, selected half      :', dict(sorted(c_diag.items())), ' total dim', sum(int((2 * a + 1) * (2 * b + 1)) * m for (a, b), m in c_diag.items()))
    print('   diagonal Lorentz, other half         :', dict(sorted(c_diag_m.items())))
    print('   psi sector alone on the 128          :', c_psi, '(each 16 of V is (3/2,1/2)+(1/2,3/2): integer spin 2+1+1+0... under rotations: 2,1 twice)')
    print('   largest j1+j2 in the selected half   :', max(a + b for (a, b) in c_diag))
    # rotation content of the diagonal action on the selected half
    from collections import Counter
    rot = Counter()
    for (a, b), m in c_diag.items():
        j = abs(a - b)
        while j <= a + b + 1e-9:
            rot[j] += m; j += 1
    print('   rotation-group spins in the selected half (spin: multiplicity):', dict(sorted(rot.items())))
    # ---- hermiticity
    nah = sum(1 for c in range(10) for dd in range(c + 1, 10) if np.allclose(gV32[c] @ gV32[dd], -(gV32[c] @ gV32[dd]).conj().T))
    print('anti-Hermitian bivectors of so(6,4) on C^32 (positive inner product):', nah, 'of 45')
    beta = np.eye(32, dtype=complex)
    for c in range(10):
        if sgV[c] < 0: beta = beta @ gV32[c]
    for ph in (1, 1j):
        Hh = ph * beta
        if np.allclose(Hh, Hh.conj().T):
            inv = all(np.allclose((gV32[c] @ gV32[dd]).conj().T @ Hh + Hh @ (gV32[c] @ gV32[dd]), 0) for c in range(10) for dd in range(c + 1, 10))
            herm = [np.allclose(gV32[c].conj().T @ Hh, s * Hh @ gV32[c]) for c in range(10) for s in (1,)]
            for s in (1, -1):
                ii = [i for i in range(32) if round(np.real(chiV32[i, i])) == s]
                ev = np.linalg.eigvalsh(Hh[np.ix_(ii, ii)])
                print(f'   so(6,4)-invariant Hermitian form (invariant {inv}; all ten Gamma_a self-adjoint for it: {all(herm)}) on the half-spin module chiV={s:+d}: signature',
                      (int((ev > 1e-9).sum()), int((ev < -1e-9).sum())))
    return gam, sg, chi, chiT, chiV

gam, sg, chi, chiT, chiV = run(+1)
run(-1)

# ======================= reality types =======================
print('=' * 110)
print('REALITY TYPES. For Cl(p,q) (p generators of square +1), p+q = 14, on C^128: antilinear J = U K with J g = s g J for all 14 generators.')
JW = []
for j in range(7):
    JW.append(kron(*([sz] * j + [sx] + [s0] * (6 - j)))); JW.append(kron(*([sz] * j + [sy] + [s0] * (6 - j))))
def reality(signs, label, split=None):
    g = [JW[a] if signs[a] > 0 else 1j * JW[a] for a in range(14)]
    chi_ = np.eye(128, dtype=complex)
    for x in g: chi_ = chi_ @ x
    c2 = (chi_ @ chi_)[0, 0]; chi_ = chi_ / np.sqrt(c2)
    res = []
    for which in ('imag', 'real'):
        U = np.eye(128, dtype=complex)
        for x in g:
            isreal = np.allclose(x.imag, 0)
            if (which == 'imag' and not isreal) or (which == 'real' and isreal): U = U @ x
        # J = U K : J x J^-1 = U conj(x) U^-1
        s = [None] * 14
        for a, x in enumerate(g):
            if np.allclose(U @ x.conj(), x @ U): s[a] = +1
            elif np.allclose(U @ x.conj(), -x @ U): s[a] = -1
        J2 = (U @ U.conj())[0, 0].real
        cc = +1 if np.allclose(U @ chi_.conj(), chi_ @ U) else (-1 if np.allclose(U @ chi_.conj(), -chi_ @ U) else None)
        res.append((s[0] if len(set(s)) == 1 else s, int(round(J2)), cc, U))
    p = int(sum(1 for x in signs if x > 0)); q = 14 - p
    print(f'{label}: Cl({p},{q}), p-q = {p - q} = {(p - q) % 8} mod 8')
    for (s, J2, cc, U) in res:
        print(f'     J with J g = {s:+d} g J : J^2 = {J2:+d}, J chi = {cc:+d} chi J')
    return g, chi_, res
def typ(res):
    out = []
    for (s, J2, cc, U) in res:
        if cc == +1: out.append('real (Majorana-Weyl)' if J2 == 1 else 'quaternionic (symplectic Majorana-Weyl only)')
        else: out.append('half-spin modules exchanged by J (complex, mutually conjugate)')
    return out
for (p, q) in ((7, 7), (9, 5), (5, 9), (3, 11), (11, 3)):
    # order: put the + signs first; the type depends only on (p,q)
    signs = [1] * p + [-1] * q
    g, ch, res = reality(signs, f'({p},{q})')
    print('     type of the half-spin modules of Spin(p,q):', typ(res))

# ======================= what the massless twisted Dirac equation needs =======================
print('=' * 110)
print('WEAKER REALITY CONDITION. The supercharge Q = theta^mu pi_mu contains the four base generators only, and the connection the internal')
print('bivectors only. A Majorana condition on the wave function needs an antilinear J with J^2 = +1, J chi_total = chi_total J,')
print('J g_mu = (one sign) g_mu J for the four base generators, and J commuting with the internal bivectors. It need NOT have one sign on all 14.')
for eta_sign, lab in ((+1, 'eta=(+,-,-,-), total (7,7)'), (-1, 'eta=(-,+,+,+), total (9,5)')):
    sgT = eta_sign * np.array([1, -1, -1, -1]); sgVv = np.array([1] * 6 + [-1] * 4)
    signs = list(sgT) + list(sgVv)
    g = [JW[a] if signs[a] > 0 else 1j * JW[a] for a in range(14)]
    def chir(gs):
        M = np.eye(128, dtype=complex)
        for x in gs: M = M @ x
        return M / np.sqrt((M @ M)[0, 0])
    cT, cV, cA = chir(g[:4]), chir(g[4:]), chir(g)
    Us = {}
    for which in ('imag', 'real'):
        U = np.eye(128, dtype=complex)
        for x in g:
            isreal = np.allclose(x.imag, 0)
            if (which == 'imag' and not isreal) or (which == 'real' and isreal): U = U @ x
        Us[which] = U
    print(lab)
    for nm, U in Us.items():
        for pre_n, pre in (('1', np.eye(128)), ('chiT', cT), ('chiV', cV)):
            W = pre @ U
            def sgn(x):
                if np.allclose(W @ x.conj(), x @ W): return '+'
                if np.allclose(W @ x.conj(), -x @ W): return '-'
                return '?'
            sT = ''.join(sgn(x) for x in g[:4]); sV = ''.join(sgn(x) for x in g[4:])
            J2 = (W @ W.conj())[0, 0]
            biv_ok = all(np.allclose(W @ (g[a] @ g[b]).conj(), (g[a] @ g[b]) @ W) for a in range(4, 14) for b in range(a + 1, 14))
            print(f'   J = {pre_n:4s}*U_{nm:4s} K: signs on base {sT}, on fibre {sV}; J^2 = {J2.real:+.0f}; commutes with chi_total: {sgn(cA) == "+"}; commutes with all 45 internal bivectors: {biv_ok}')
print('Reading: a J with J^2=+1, uniform on the base generators, commuting with the internal bivectors and with the total parity exists for BOTH')
print('conventions. With (7,7) it can be chosen uniform on all 14; with (9,5) the J^2=+1 ones have opposite signs on base and fibre generators.')

# ======================= time-reversal count =======================
print('=' * 110)
print('TIME REVERSAL (Fidkowski-Kitaev count). Classical worldline time reversal sends each real odd coordinate to +- itself; four choices')
print('T, T(-1)^{F_theta}, T(-1)^{F_psi}, T(-1)^F are symmetries when Q is linear in theta and the rest is bilinear in psi.')
print('nu = sum over Hermitian Majorana modes of the sign with which the antiunitary T acts = +-(t-s) +- (a-b) for eta of signature (t,s), G of (a,b).')
def nus(t, s, a, b): return sorted(set(((e1 * (t - s) + e2 * (a - b)) % 8) for e1 in (1, -1) for e2 in (1, -1)))
for (t, s) in ((1, 3), (3, 1)):
    print(f'  base ({t},{s}):', {(a, 10 - a): nus(t, s, a, 10 - a) for a in range(0, 11)})
print('  nu = 0 mod 8 for some choice  <=>  a - b = 2 mod 4  <=>  a even (rank ten)  <=>  the half-spin modules of Spin(a,b) are complex.')
for r in range(2, 19):
    okk = [(a, r - a) for a in range(0, r + 1) if 0 in nus(1, 3, a, r - a)]
    print(f'  rank {r:2d}: signatures (a,b) with a non-anomalous time reversal commuting with total parity:', okk if okk else 'none')

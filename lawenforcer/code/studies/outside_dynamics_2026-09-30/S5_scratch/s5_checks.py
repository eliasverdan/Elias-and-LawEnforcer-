"""s5_checks.py -- EXPLORATORY checks for the S5 purity-principle scoping (30 Sep 2026). Not a frozen test.

The Cl(10) Jordan-Wigner machinery is COPIED from SR/scripts/qs_U_purity.py (not imported: importing would re-run that
frozen test and rewrite SR/results/qs_U_purity.json). Conventions as there: V_+ = gammas 0..5, V_- = gammas 6..9,
G = R_n = diag(+1 x6, -1 x4), Q_E = 1; family 16 = (Cl6, Cl4) chiralities (+,+) and (-,-); carrier (4,1,2) = (-,-),
X = psi[idxC].reshape(4, 2) (rows: Cl(6)/colour-lepton index, columns: Cl(4)/SU(2)_R index).

A. Moment map / polar part (question b): is a carrier state the Fock vacuum of the polar part of its own so(10)
   moment map (Hartree-Fock self-consistency)?
B. Family structure of P_U (question d): SM-invariant symmetric Majorana forms on carrier (x) C^3; purity of Takagi
   vectors; PS stabiliser for common line / different lines / internally entangled heavy state.
C. Coherent SM + mirror superposition: purity and R_n (Krein) compatibility.
D. Carrier bilinear channel identities (heavy-exchange sum rules on the X arena) and the purity-gain / boundedness-cost
   ratios, checked against Test J's D1 windows.
E. Arithmetic: 4 pi w against Lambda.

Run (Codex 3.12 runtime), from SR/scripts:
  PYTHONIOENCODING=utf-8 python ../notes/outside_dynamics_2026-09-30/S5_scratch/s5_checks.py
"""
import sys, pathlib, math
from functools import reduce
HERE = pathlib.Path(__file__).resolve().parent
SR = HERE.parents[2]
sys.path.insert(0, str(SR / 'scripts' / '_deps'))
import numpy as np
from scipy.linalg import null_space, expm

rng = np.random.default_rng(20260930)
np.set_printoptions(precision=4, suppress=True, linewidth=140)
say = lambda *a: print(*a, flush=True)

# ------------------------------------------------------------------ Cl(10), copied from qs_U_purity.py
s0 = np.eye(2, dtype=complex); s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1.0, -1.0]).astype(complex)
kr = lambda *a: reduce(np.kron, a)
GE = []
for k in range(5):
    pre = [s3] * k; post = [s0] * (4 - k)
    GE.append(kr(*(pre + [s1] + post))); GE.append(kr(*(pre + [s2] + post)))
for a in range(10):
    for b in range(10):
        assert np.allclose(GE[a] @ GE[b] + GE[b] @ GE[a], 2 * (a == b) * np.eye(32))
Rn = np.diag([1.0] * 6 + [-1.0] * 4)
g7 = kr(s3, s3, s3, s0, s0); r5 = kr(s0, s0, s0, s3, s3)
d7, d5 = np.diag(g7).real, np.diag(r5).real
idx16 = np.where(d7 * d5 > 0)[0]
idxC = np.where((d7 < 0) & (d5 < 0))[0]
idxLp = np.where((d7 > 0) & (d5 > 0))[0]


def rho(X):
    return 0.25 * sum(X[a, b] * GE[a] @ GE[b] for a in range(10) for b in range(10) if X[a, b] != 0)


def asym(a, b):
    X = np.zeros((10, 10)); X[a, b] = 1.0; X[b, a] = -1.0; return X


PS = [asym(a, b) for a in range(6) for b in range(a + 1, 6)] + [asym(a, b) for a in range(6, 10) for b in range(a + 1, 10)]
rPS = [rho(X) for X in PS]


def fock_vacuum(J):
    Lm = np.eye(10) - 1j * J
    U, s, Vh = np.linalg.svd(Lm)
    Lb = U[:, :5]
    A = np.vstack([sum(Lb[a, k] * GE[a] for a in range(10)) for k in range(5)])
    ns = null_space(A, rcond=1e-9)
    return (ns[:, 0] if ns.shape[1] == 1 else None), ns.shape[1]


def std_J(flipP=False, flipM=False):
    J = np.zeros((10, 10))
    for k in range(5):
        sgn = -1.0 if ((k == 2 and flipP) or (k == 4 and flipM)) else 1.0
        J[2 * k + 1, 2 * k] = sgn; J[2 * k, 2 * k + 1] = -sgn
    return J


def embed(X):
    z = np.zeros(32, complex); z[idxC] = np.asarray(X, complex).ravel(); return z / np.linalg.norm(z)


def moment(psi):
    """covariance / so(10) moment map mu_ab = <psi| i Gamma_a Gamma_b |psi>, a != b (real antisymmetric)."""
    M = np.zeros((10, 10))
    for a in range(10):
        for b in range(a + 1, 10):
            v = float(np.real(psi.conj() @ (1j * GE[a] @ GE[b]) @ psi)); M[a, b] = v; M[b, a] = -v
    return M


def polar(M, tol=1e-9):
    U, s, Vt = np.linalg.svd(M)
    return (U @ Vt if s.min() > tol else None), s


def annihilator_dim(psi, gam):
    A = np.column_stack([g @ psi for g in gam])
    return null_space(A, rcond=1e-9)


psi_SM, _ = fock_vacuum(std_J(False, True))       # SM-type (carrier (4,1,2)) per qs_U_purity
psi_MI, _ = fock_vacuum(std_J(True, False))       # mirror-type ((4,2,1))
assert np.linalg.norm(psi_SM[idxC]) > 1 - 1e-9 and np.linalg.norm(psi_MI[idxLp]) > 1 - 1e-9

# ================================================================== A
say('================ A. moment map, polar part, Hartree-Fock self-consistency ================')
mu = moment(psi_SM)
say('A0 Fock vacuum of J_SM: |mu(psi) + J_SM| = %.1e  (covariance of a pure Gaussian state = -J in this convention)'
    % np.max(np.abs(mu + std_J(False, True))))


def hf_step(z):
    Jz, s = polar(-moment(z))
    if Jz is None:
        return None, s, None
    psi, nd = fock_vacuum(Jz)
    return psi, s, Jz


say('A1 Schmidt family X(t) = cos t E00 + sin t E11 in the carrier (t = 0: product/pure; t = pi/4: maximally entangled)')
say('     t      Schmidt s1^2   sing.vals of mu (sorted)                          |[J_z,R_n]|  overlap |<psi_Jz|z>|^2   fixed pt')
for t in [0.0, 0.05, 0.2, 0.5, 0.7, math.pi / 4, 1.0]:
    X = np.zeros((4, 2)); X[0, 0] = math.cos(t); X[1, 1] = math.sin(t)
    z = embed(X)
    psi, s, Jz = hf_step(z)
    if psi is None:
        say('  %5.3f   %6.4f        %s   polar part undefined (degenerate): no J' % (t, math.cos(t) ** 2, np.sort(s)))
        continue
    ov = abs(np.vdot(psi, z)) ** 2
    psi2, _, _ = hf_step(psi)
    fp = abs(np.vdot(psi2, psi)) ** 2 if psi2 is not None else float('nan')
    say('  %5.3f   %6.4f        %s   %.1e      %.6f              %.6f'
        % (t, max(math.cos(t) ** 2, math.sin(t) ** 2), np.sort(s), np.max(np.abs(Jz @ Rn - Rn @ Jz)), ov, fp))
say('A2 random carrier states: overlap with the Fock vacuum of the polar part of their own moment map vs s1^2')
mx = 0.0
for k in range(200):
    X = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2)); z = embed(X)
    sv = np.linalg.svd(z[idxC].reshape(4, 2), compute_uv=False)
    psi, s, Jz = hf_step(z)
    ov = abs(np.vdot(psi, z)) ** 2
    mx = max(mx, abs(ov - sv[0] ** 2))
    if k < 4:
        say('   draw %d: s1^2 = %.4f, overlap = %.4f, min/max sing.val of mu = %.4f, |s1^2-s2^2| = %.4f, psi pure-in-carrier %.4f'
            % (k, sv[0] ** 2, ov, s.min() / s.max(), abs(sv[0] ** 2 - sv[1] ** 2), np.linalg.norm(psi[idxC]) ** 2))
say('   max |overlap - s1^2| over 200 draws = %.1e  -> the HF map sends z to its dominant Schmidt product in one step;' % mx)
say('   z is a fixed point iff it is pure (D5). The polar part exists for every non-maximally-entangled z.')

# ================================================================== B
say('\n================ B. family structure of P_U ================')
cols = [np.concatenate([(r @ psi_SM).real, (r @ psi_SM).imag]) for r in rPS]
NS = null_space(np.array(cols).T, rcond=1e-9)
say('B0 vector stabiliser of psi_SM in ps: dim %d (expect 12, the SM)' % NS.shape[1])
T_SM = [sum(NS[i, k] * rPS[i] for i in range(21))[np.ix_(idxC, idxC)] for k in range(NS.shape[1])]
ell = psi_SM[idxC]
say('   |T ell| max = %.1e ; T anti-Hermitian: %s' % (max(np.linalg.norm(T @ ell) for T in T_SM),
                                                   all(np.allclose(T, -T.conj().T) for T in T_SM)))
T_PS = [r[np.ix_(idxC, idxC)] for r in rPS]


def sym_basis(n):
    B = []
    for p in range(n):
        for q in range(p, n):
            E = np.zeros((n, n), complex); E[p, q] = 1; E[q, p] = 1; B.append(E)
    return B


def asym_basis(n):
    B = []
    for p in range(n):
        for q in range(p + 1, n):
            E = np.zeros((n, n), complex); E[p, q] = 1; E[q, p] = -1; B.append(E)
    return B


def invariant_forms(gens, basis):
    rows = np.array([np.concatenate([(T.T @ E + E @ T).ravel() for T in gens]) for E in basis]).T
    ns = null_space(rows, rcond=1e-9)
    return ns


nf = 3
gens3 = [np.kron(T, np.eye(nf)) for T in T_SM]           # carrier index slow, family index fast
Bs1, Ba1 = sym_basis(8), asym_basis(8)
ns1s = invariant_forms(T_SM, Bs1); ns1a = invariant_forms(T_SM, Ba1)
say('B1 SM-invariant Majorana forms (T^T M + M T = 0) on one family: symmetric %d, antisymmetric %d' % (ns1s.shape[1], ns1a.shape[1]))
Bs3 = sym_basis(8 * nf)
ns3 = invariant_forms(gens3, Bs3)
say('   on 3 families, Sym^2(C^8 (x) C^3) (300 complex dims, includes Lambda^2 (x) Lambda^2): invariant dim %d'
    ' (expect 6 = conj(ell) conj(ell)^T (x) Sym^2(C^3))' % ns3.shape[1])
lb = ell.conj()
ok = True
for k in range(ns3.shape[1]):
    M = sum(ns3[i, k] * Bs3[i] for i in range(len(Bs3)))
    M4 = M.reshape(8, nf, 8, nf)
    F = np.einsum('i,iajb,j->ab', lb.conj(), M4, lb.conj()) / (np.linalg.norm(lb) ** 4)
    ok &= np.allclose(M4, np.einsum('i,j,ab->iajb', lb, lb, F), atol=1e-8)
say('   every invariant form equals conj(ell)conj(ell)^T (x) F with F symmetric: %s' % ok)
say('   -> the only SM-invariant 3-family Majorana matrices are M_R = w G (x) (line)^2 with G in Sym^2(C^3), ANY rank:')
say('      exactly Test BAU\'s parametrisation (M_R = w G). The family-antisymmetric channels [(6,1,3),(10,1,1)] (x) Lambda^2(C^3)')
say('      carry no SM singlet, so no SM-preserving correction can generate them (technically natural).')

# BAU-like heavy spectrum: best strict H1 pass M = (1.04e13, 1.04e14, 1.87e14) GeV, w = 1.1816e14 GeV
w = 1.1815567500730402e14
mvals = np.array([1.04e13, 1.04e14, 1.87e14]) / w
Q, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
G = Q @ np.diag(mvals) @ Q.T
H = np.kron(np.outer(lb, lb), G)
U, sv, Vh = np.linalg.svd(H)
say('B2 H = (line)^2 (x) G with G generic full rank, Takagi values/w = %s (BAU best strict H1 point):' % np.round(mvals, 4))
for k in range(3):
    A = U[:, k].reshape(8, nf); r = A @ A.conj().T; r /= np.trace(r).real
    say('   heavy state %d: mass/w %.4f ; internal marginal purity %.6f ; weight on the common line %.6f'
        % (k, sv[k], np.trace(r @ r).real, np.real(lb.conj() @ r @ lb) / np.linalg.norm(lb) ** 2))


def ps_stab_dim(Hm, n=nf):
    cols = []
    for T in T_PS:
        Tf = np.kron(T, np.eye(n)); D = Tf.T @ Hm + Hm @ Tf
        cols.append(np.concatenate([D.real.ravel(), D.imag.ravel()]))
    return null_space(np.array(cols).T, rcond=1e-9).shape[1]


# line-moving generators, chosen block by block (so(6) = indices 0..14, so(4) = 15..20) so that they act on the
# product line as A (x) 1 or 1 (x) B and keep it a product: the top right-singular vector of the off-line action.
def mover(block):
    V = np.column_stack([T_PS[i] @ ell - np.vdot(ell, T_PS[i] @ ell) * ell for i in block])
    U_, s_, Wt = np.linalg.svd(np.vstack([V.real, V.imag]))
    coef = np.zeros(21); coef[list(block)] = Wt[0]
    return coef, s_[0]


def Tof(coef):
    return sum(coef[i] * T_PS[i] for i in range(21))


cM, sM = mover(range(15, 21)); cP, sP = mover(range(0, 15))
say('   line-moving generators: so(4) block |off-line action| %.3f, so(6) block %.3f' % (sM, sP))
ellR = expm(0.9 * Tof(cM)) @ ell      # an SU(2)_R-rotated line (towards e^c)
ellC = expm(0.9 * Tof(cP)) @ ell      # a colour-lepton-rotated line
Fr = Q @ np.diag(mvals) @ Q.T
e = np.eye(nf)
H_common_full = np.kron(np.outer(lb, lb), Fr)
H_common_r1 = np.kron(np.outer(lb, lb), np.outer(e[2], e[2]))
H_diff = sum(mvals[k] * np.outer(np.kron(l.conj(), e[k]), np.kron(l.conj(), e[k])) for k, l in enumerate([ell, ellR, ellC]))
say('B3 unbroken PS algebra of the Majorana matrix (dim of {X in ps: T^T H + H T = 0}):')
say('   common line, G full rank: %d ; common line, G rank one: %d ; three families on three different lines: %d'
    % (ps_stab_dim(H_common_full), ps_stab_dim(H_common_r1), ps_stab_dim(H_diff)))
ellC90 = Tof(cP) @ ell
ellC90 = ellC90 - np.vdot(ell, ellC90) * ell; ellC90 /= np.linalg.norm(ellC90)
say('   B3b purity checks of the moved lines (carrier Schmidt s2/s1): ellR %.1e, ellC %.1e, ellC90 %.1e ; |<ell|ellC90>| = %.1e'
    % tuple([np.linalg.svd(l.reshape(4, 2), compute_uv=False)[1] / np.linalg.svd(l.reshape(4, 2), compute_uv=False)[0]
             for l in (ellR, ellC, ellC90)] + [abs(np.vdot(ell, ellC90))]))
H_two = sum(mvals[k] * np.outer(np.kron(l.conj(), e[k]), np.kron(l.conj(), e[k])) for k, l in enumerate([ell, ell, ellC]))
say('   two families on the SM line, one on a colour-rotated line: unbroken PS dim %d' % ps_stab_dim(H_two))
v = (np.kron(ell.conj() / np.linalg.norm(ell), e[0]) + np.kron(ellC90.conj(), e[1])) / math.sqrt(2)
H_ent = np.outer(v, v)
A = v.reshape(8, nf); r = A @ A.conj().T
H4 = H_ent.reshape(8, nf, 8, nf)
Hanti = (H4 - H4.transpose(2, 1, 0, 3) - H4.transpose(0, 3, 2, 1) + H4.transpose(2, 3, 0, 1)) / 4
say('B4 one heavy state entangled between internal line and family, v = (l1 (x) f1 + l2 (x) f2)/sqrt2 with l1 _|_ l2 pure:')
say('   internal marginal purity %.4f (P_U requires 1) ; Lambda^2(C^8) (x) Lambda^2(C^3) share of |H|^2 = %.4f ; unbroken PS dim %d'
    % (np.trace(r @ r).real / np.trace(r).real ** 2, np.linalg.norm(Hanti) ** 2 / np.linalg.norm(H_ent) ** 2, ps_stab_dim(H_ent)))

# ================================================================== C
say('\n================ C. coherent SM + mirror superposition ================')
Gp = [GE[a] if a < 6 else 1j * GE[a] for a in range(10)]      # Cl(V, G): Gamma'_a^2 = G_aa
for ph in [0.0, 0.7]:
    psi = (psi_SM + np.exp(1j * ph) * psi_MI) / math.sqrt(2)
    LE = annihilator_dim(psi, GE); LG = annihilator_dim(psi, Gp)
    say('C phase %.1f: annihilator dims: Euclidean %d, G-sense %d (5 = pure)' % (ph, LE.shape[1], LG.shape[1]))
    if LE.shape[1] == 5:
        M = np.column_stack([LE, LE.conj()])
        J = (M @ np.diag([1j] * 5 + [-1j] * 5) @ np.linalg.inv(M))
        say('   Euclidean J: |Im J| %.1e, J^2+1 %.1e, J^T J - 1 %.1e, |[J, R_n]| = %.3f  -> Q_E-compatible, NOT R_n-compatible'
            % (np.max(np.abs(J.imag)), np.max(np.abs(J @ J + np.eye(10))), np.max(np.abs(J.real.T @ J.real - np.eye(10))),
               np.max(np.abs(J.real @ Rn - Rn @ J.real))))
    if LG.shape[1] == 5:
        inter = np.linalg.matrix_rank(np.column_stack([LG, LG.conj()]), tol=1e-8)
        say('   G-sense: dim(L cap Lbar) = %d  (nonzero -> no complex structure on (V, G) at all)' % (10 - inter))

# ================================================================== D
say('\n================ D. carrier bilinear channels (heavy-exchange sum rules, X arena) ================')
worst = 0.0
for k in range(50):
    X = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
    t = np.trace(X.conj().T @ X).real; q = np.trace((X.conj().T @ X) @ (X.conj().T @ X)).real
    x = X.ravel(); Hx = np.outer(x, x).reshape(4, 2, 4, 2)
    H10 = (Hx + Hx.transpose(2, 1, 0, 3) + Hx.transpose(0, 3, 2, 1) + Hx.transpose(2, 3, 0, 1)) / 4
    H6 = (Hx - Hx.transpose(2, 1, 0, 3) - Hx.transpose(0, 3, 2, 1) + Hx.transpose(2, 3, 0, 1)) / 4
    rr = np.outer(x, x.conj())
    A4 = X @ X.conj().T; B2 = X.T @ X.conj()
    r151 = np.kron(A4 - t / 4 * np.eye(4), np.eye(2) / 2)
    r13 = np.kron(np.eye(4) / 4, B2 - t / 2 * np.eye(2))
    r153 = rr - t / 8 * np.eye(8) - r151 - r13
    pred = [(t * t + q) / 2, (t * t - q) / 2, (q - t * t / 4) / 2, (q - t * t / 2) / 4, 9 * t * t / 8 - 3 * q / 4]
    got = [np.linalg.norm(H10) ** 2, np.linalg.norm(H6) ** 2, np.linalg.norm(r151) ** 2, np.linalg.norm(r13) ** 2,
           np.linalg.norm(r153) ** 2]
    worst = max(worst, max(abs(g - p) / (t * t) for g, p in zip(got, pred)))
say('D1 identities, t = tr X^dag X, q = tr (X^dag X)^2 (max rel. error over 50 draws %.1e):' % worst)
say('   |H_(10,1,3)|^2 = (t^2+q)/2 ; |H_(6,1,1)|^2 = (t^2-q)/2 ; |rho_(15,1,1)|^2 = (q-t^2/4)/2 ;'
    ' |rho_(1,1,3)|^2 = (q-t^2/2)/4 ; |rho_(15,1,3)|^2 = 9t^2/8 - 3q/4')
say('   (sum rules: the three su(8)-adjoint pieces and the two Sym^2 pieces each sum to a fixed-norm constant)')
say('D2 heavy exchange -c|P_R|^2 in V4 = alpha t^2 + beta q: purity gain = -d(beta), boundedness cost = -d(alpha+beta),')
say('   efficiency r = gain/cost; a window (SM = fixed-norm minimum AND bounded along the SM line) needs r > beta/(alpha+beta).')
chan = {'(1,1,3)  [not in menu]': (1 / 4, 1 / 8), '(15,1,1) [not in menu]': (1 / 2, 3 / 8),
        '(10,1,3) [in menu]': (1 / 2, 1.0), '(15,1,3) [not in menu]': (-3 / 4, -3 / 8), '(6,1,1)  [in menu]': (-1 / 2, 0.0)}
L1 = (-0.036282, 0.139140)
L2 = (-0.5, 1.5)
for name, (gain, cost) in chan.items():
    r = gain / cost if cost != 0 else float('inf') * np.sign(gain)
    say('   %-24s gain %+.3f c, cost %+.3f c, r = %s ; L1 (needs %.3f): %s ; L2 (needs %.3f): %s'
        % (name, gain, cost, ('%.3f' % r) if np.isfinite(r) else ('-inf' if gain < 0 else 'inf'),
           L1[1] / sum(L1), 'window' if (gain > 0 and r > L1[1] / sum(L1)) else 'no window',
           L2[1] / sum(L2), 'window' if (gain > 0 and r > L2[1] / sum(L2)) else 'no window'))
say('   check against Test J D1: (1,1,3) window c_T in (beta, 2(alpha+beta)); (15,1,1) alone empty iff alpha <= -beta/4 '
    '(L1: alpha = -0.03628 < -beta/4 = %.5f -> empty), consistent.' % (-L1[1] / 4))

# ================================================================== E
say('\n================ E. arithmetic ================')
Lam = 1.3527e15
say('E1 w = %.4e GeV (DIP primary), 4 pi w = %.4e GeV, Lambda (MENU-LR two loops) = %.4e GeV, ratio 4 pi w / Lambda = %.3f'
    % (w, 4 * math.pi * w, Lam, 4 * math.pi * w / Lam))
say('E2 BAU best strict passes: H1 M = (1.04e13, 1.04e14, 1.87e14); H2 M = (6.3e4, 3.00e12, 4.8e13), (3.00e12, 7.2e13, 1.9e14) GeV;')
say('   m_R = M_WR = 4.518e13 GeV. Heavy states above m_R in the H1 best pass: %d of 3' % int(np.sum(np.array([1.04e13, 1.04e14, 1.87e14]) > 4.518e13)))
say('done')

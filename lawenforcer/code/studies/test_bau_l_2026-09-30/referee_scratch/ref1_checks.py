"""Referee r1 scratch checks for the Test BAU-L protocol (30 Sep 2026).  SYNTHETIC / unit-free inputs only:
no T0 Dirac mass with V_CKM, no asymmetry, no efficiency, no R value, no reconstruction at T0 inputs under the
doublet rules, no card F-L, no classification of recorded points.

A  the intrinsic-parity dependence of the P relation between the two Majorana terms (four-component identities)
B  the same on the holomorphic 6x6 (operator route, O(1)-hierarchy synthetic numbers): which sign of vt reproduces
   the light masses for eta = 1 and eta = i
C  the construction's total-space Pin lift (p3_parity_lr.py's Cl(7,7) = Cl(1,3) x Cl(6,4)): P_total^2, commutation
   with chirality and with a real structure; the fibre-only lift; the other signature conventions
D  vt < 0: the cancellation measure c_k = sqrt(1 + 4 |vt|/(w sigma_k^2)) for BOTH roots (frozen roots_batch)
E  indicative one-loop Landau-pole scale of a bidoublet Yukawa y(m_R)
F  the trilinear mu_Phi needed for a given X_L share (builder's D4 normalisation) and the V6-L window at large |vt|
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys
import math
import itertools
from functools import reduce

sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import numpy as np  # noqa: E402

out = []


def P_(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    out.append(s)


s0 = np.eye(2, dtype=complex)
s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)
Z2 = np.zeros((2, 2), complex)


def blk(a, b, c, d):
    return np.block([[a, b], [c, d]])


# ------------------------------------------------------------------------------------------------------------ A
P_('=== A. four-component identities: psi -> eta gamma^0 psi ===')
reps = {}
g0 = blk(s0, Z2, Z2, -s0)
gs = [blk(Z2, s, -s, Z2) for s in (s1, s2, s3)]
reps['Dirac'] = [g0] + gs
sig = [s0, s1, s2, s3]
sigb = [s0, -s1, -s2, -s3]
reps['Weyl'] = [blk(Z2, sig[m], sigb[m], Z2) for m in range(4)]
for name, G in reps.items():
    g5 = 1j * G[0] @ G[1] @ G[2] @ G[3]
    PL, PR = (np.eye(4) - g5) / 2, (np.eye(4) + g5) / 2
    C = 1j * G[2] @ G[0]
    Ci = np.linalg.inv(C)
    ok_c = max(np.abs(C @ g.T @ Ci + g).max() for g in G)
    id1 = np.abs(G[0].T @ C @ G[0] + C).max()                      # gamma0^T C gamma0 = -C
    id2 = np.abs(G[0] @ PL @ G[0] - PR).max()                      # gamma0 P_L gamma0 = P_R
    id3 = np.abs(PL.T @ C - C @ PL).max()                          # psi^T C P_L psi is a pure L-L bilinear
    P_('%s rep: |C g^T C^-1 + g| %.1e ; |g0^T C g0 + C| %.1e ; |g0 P_L g0 - P_R| %.1e ; |P_L^T C - C P_L| %.1e'
       % (name, ok_c, id1, id2, id3))
    for eta in (1.0, 1j):
        Pm = eta * G[0]
        maj = Pm.T @ (C @ PL) @ Pm                                  # image of the bilinear psi^T C P_L psi
        coef = np.trace(maj.conj().T @ (C @ PR)) / np.trace((C @ PR).conj().T @ (C @ PR))
        resid = np.abs(maj - coef * (C @ PR)).max()
        dirac = Pm.conj().T @ (G[0] @ PR) @ Pm                      # image of psibar P_R psi = psi^dag g0 P_R psi
        dcoef = np.trace(dirac.conj().T @ (G[0] @ PL)) / np.trace((G[0] @ PL).conj().T @ (G[0] @ PL))
        P_('   eta = %-5s: psi_L^T C psi_L -> (%+.3f%+.3fi) psi_R^T C psi_R (resid %.1e ; -eta^2 = %+.3f%+.3fi) ; '
           'psibar_L psi_R -> (%+.3f%+.3fi) psibar_R psi_L'
           % (eta, coef.real, coef.imag, resid, (-eta ** 2).real, (-eta ** 2).imag, dcoef.real, dcoef.imag))
P_('=> P-invariance of -(1/2)(a psi_L^T C psi_L + b psi_R^T C psi_R) + h.c. needs b = -eta^2 a; the Dirac term needs '
   'm_D = m_D^dag for every eta.  Test BAU barred dictionary: a = m_L^* (from -(1/2) nubar_L m_L nu_L^c), b = M_R '
   '(from -(1/2) nubar_R^c M_R nu_R), so m_L = -eta^2 M_R^* at the P-symmetric point: eta = +-i gives m_L = +M_R^* '
   '(the protocol), eta = +-1 gives m_L = -M_R^*.')

# ------------------------------------------------------------------------------------------------------------ B
P_('')
P_('=== B. holomorphic 6x6 with c_L = -eta^2 c_R^* e^{2 i beta} (units w_d = 1, O(1e-3) hierarchy, synthetic) ===')
rng = np.random.default_rng(424242)


def haar(r):
    Zm = (r.standard_normal((3, 3)) + 1j * r.standard_normal((3, 3))) / math.sqrt(2)
    Q, R_ = np.linalg.qr(Zm)
    d = np.diag(R_)
    return Q * (d / np.abs(d))[None, :]


wd = 1.0
wB = wd / math.sqrt(2)                      # w_BAU in these units (w_d = sqrt2 w_BAU)
res = {1.0: [], 1j: []}
for t in range(400):
    V = haar(rng)
    D = np.array([1e-4, 3e-4, 1e-3]) * np.exp(0.3 * rng.standard_normal(3))
    mDW = V.conj().T @ np.diag(D) @ V                       # Hermitian positive (S_u = +1), holomorphic = barred^*
    cR = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
    cR = (cR + cR.T) / 2
    beta = rng.uniform(0, 2 * math.pi)
    wLr = rng.uniform(3e-4, 3e-3) * (1 if rng.uniform() < 0.5 else -1)
    wL = wLr * np.exp(1j * beta)                           # P-aligned: e^{-i beta} w_L real
    for eta in (1.0, 1j):
        cL = -(eta ** 2) * cR.conj() * np.exp(2j * beta)
        MW = np.block([[cL * np.conj(wL) ** 2, mDW], [mDW.T, cR * wd ** 2]])
        light = np.sort(np.linalg.svd(MW, compute_uv=False))[:3]
        MR = (cR * wd ** 2).conj()                          # barred
        mD = mDW.conj()
        G = MR / wB
        tI = mD @ np.linalg.inv(MR) @ mD.T
        ratio = np.linalg.norm(abs(wLr / wd) ** 2 * MR) / np.linalg.norm(tI)
        if not (0.1 <= ratio <= 10):
            continue
        dev = {}
        for sgn in (-1, +1):
            vt = sgn * wB * abs(wLr / wd) ** 2
            mh = vt * G.conj() + mD @ np.linalg.inv(wB * G) @ mD.T
            dev[sgn] = float(np.max(np.abs(np.sort(np.linalg.svd(mh, compute_uv=False)) - light) / light))
        res[eta].append(dev)
for eta in (1.0, 1j):
    r_ = res[eta]
    P_('   eta = %-5s (%d draws, type-II/type-I in [0.1, 10]): vt = -w (w_L/w_d)^2 max dev %.2e (min %.2e) ; '
       'vt = +w (w_L/w_d)^2 max dev %.2e (min %.2e)'
       % (eta, len(r_), max(d[-1] for d in r_), min(d[-1] for d in r_), max(d[+1] for d in r_), min(d[+1] for d in r_)))
P_('   (deviations of ~1e-6 are the O(m_D^2/M_R^2) seesaw corrections of these O(1e-3) synthetic hierarchies)')
P_('=> vt = +eta^2 w_BAU (w_L/w_d)^2 for P-aligned vevs: the doublet sign is fixed by P^2 on the fermions.')
# B2: the scalar side.  eta = i (the construction's fermion parity, part C) with the two X-parities
#   P  : X_L -> e^{i b} X_R, X_R ->  e^{-i b} X_L   (P^2 = +1 on X; the protocol)  -> mu e^{-i b} real
#   P' : X_L -> e^{i b} X_R, X_R -> -e^{-i b} X_L   (P' = P o Z2^L, P'^2 = -1 on X) -> mu e^{-i b} imaginary
# In both, P-invariance of the two Majorana operators gives c_L = c_R^* e^{2 i b} (the X_R -> -X_R sign squares
# away); the tadpole w_L/w_d = -(mu_1 kappa + mu_2 kappa')/m_chi^2 with real kappa, kappa' (theta-bar = 0).
res2 = {'P': [], "P'": []}
for t in range(400):
    V = haar(rng)
    D = np.array([1e-4, 3e-4, 1e-3]) * np.exp(0.3 * rng.standard_normal(3))
    mDW = V.conj().T @ np.diag(D) @ V
    cR = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
    cR = (cR + cR.T) / 2
    beta = rng.uniform(0, 2 * math.pi)
    kap, kp = abs(rng.standard_normal()), rng.standard_normal()
    r1, r2_ = rng.standard_normal(), rng.standard_normal()
    for key, ph in (('P', 1.0), ("P'", 1j)):
        mu1, mu2 = ph * r1 * np.exp(1j * beta), ph * r2_ * np.exp(1j * beta)   # mu^* = mu a^* b for each parity
        wL = -(mu1 * kap + mu2 * kp) * rng.uniform(3e-4, 3e-3) / abs(mu1 * kap + mu2 * kp)  # tadpole direction
        cL = cR.conj() * np.exp(2j * beta)
        MW = np.block([[cL * np.conj(wL) ** 2, mDW], [mDW.T, cR * wd ** 2]])
        light = np.sort(np.linalg.svd(MW, compute_uv=False))[:3]
        MR = (cR * wd ** 2).conj()
        mD = mDW.conj()
        G = MR / wB
        tI = mD @ np.linalg.inv(MR) @ mD.T
        ratio = np.linalg.norm(abs(wL / wd) ** 2 * MR) / np.linalg.norm(tI)
        if not (0.1 <= ratio <= 10):
            continue
        dev = {}
        for sgn in (-1, +1):
            vt = sgn * wB * abs(wL / wd) ** 2
            mh = vt * G.conj() + mD @ np.linalg.inv(wB * G) @ mD.T
            dev[sgn] = float(np.max(np.abs(np.sort(np.linalg.svd(mh, compute_uv=False)) - light) / light))
        res2[key].append(dev)
for key in ('P', "P'"):
    r_ = res2[key]
    P_('   eta = i, X-parity %-2s (%d draws): vt = -w |w_L/w_d|^2 max dev %.2e (min %.2e) ; vt = +w |w_L/w_d|^2 max dev '
       '%.2e (min %.2e)' % (key, len(r_), max(d[-1] for d in r_), min(d[-1] for d in r_), max(d[+1] for d in r_),
                            min(d[+1] for d in r_)))
P_("=> sign(vt) = (P^2 on fermions) x (P^2 on X): the protocol's vt < 0 needs P^2 = -1 on fermions AND P^2 = +1 on X.")
# one flavour at the P point
Mv, dv = 1.0, 0.2
for s in (+1, -1):
    sv = np.sort(np.linalg.svd(np.array([[s * Mv, dv], [dv, Mv]], complex), compute_uv=False))
    P_('   one flavour at the P point (m_L = %+d M_R^*, M = 1, d = 0.2): masses %s' % (s, np.round(sv, 6)))
P_('   (M +- d for the protocol relation, a degenerate pair sqrt(M^2 + d^2) for the other: physically distinct)')

# ------------------------------------------------------------------------------------------------------------ C
P_('')
P_("=== C. the construction's Pin lift (p3_parity_lr.py construction, copied) ===")


def kron(*m):
    return reduce(np.kron, m)


def cliff(sg):
    n = len(sg)
    k = n // 2
    E = []
    for j in range(k):
        E.append(kron(*([s3] * j + [s1] + [s0] * (k - j - 1))))
        E.append(kron(*([s3] * j + [s2] + [s0] * (k - j - 1))))
    return [e if x > 0 else 1j * e for e, x in zip(E, sg)]


def chir(g):
    Gm = reduce(np.matmul, g)
    c = (Gm @ Gm)[0, 0]
    return Gm / np.sqrt(c)


def real_structure(gl):
    """C with C g^* C^-1 = eps g for every generator (product of the generators with g^* = g, or of those with
    g^* = -g); returns list of (C, eps, J^2)."""
    outc = []
    Rr = [g for g in gl if np.allclose(g.conj(), g)]
    Ii = [g for g in gl if np.allclose(g.conj(), -g)]
    assert len(Rr) + len(Ii) == len(gl)
    for S in (Rr, Ii):
        Cm = reduce(np.matmul, S) if S else np.eye(gl[0].shape[0], dtype=complex)
        Ci = np.linalg.inv(Cm)
        eps = [complex(np.trace(Cm @ g.conj() @ Ci @ np.linalg.inv(g)) / g.shape[0]) for g in gl]
        ok = all(np.allclose(Cm @ g.conj() @ Ci, e.real * g) for g, e in zip(gl, eps)) and \
            len({round(e.real) for e in eps}) == 1
        J2 = Cm @ Cm.conj()
        outc.append((Cm, round(eps[0].real) if ok else None, complex(J2[0, 0]) if np.allclose(J2, J2[0, 0] * np.eye(J2.shape[0])) else None))
    return outc


def total_lift(base_sig, fib_sig, label):
    gb = cliff(base_sig)
    Gb = chir(gb)
    gf = cliff(fib_sig)
    Phat = gf[6] @ gf[7] @ gf[8]
    n = gf[0].shape[0]
    G14 = [np.kron(x, np.eye(n)) for x in gb] + [np.kron(Gb, y) for y in gf]
    for a, b in itertools.combinations(range(14), 2):
        assert np.allclose(G14[a] @ G14[b] + G14[b] @ G14[a], 0)
    Gt = chir(G14)
    Pt = G14[1] @ G14[2] @ G14[3] @ G14[10] @ G14[11] @ G14[12]
    BGb = gb[1] @ gb[2] @ gb[3] @ Gb
    lam = np.trace(BGb @ np.linalg.inv(gb[0])) / 4
    P2 = Pt @ Pt
    p2 = complex(P2[0, 0]) if np.allclose(P2, P2[0, 0] * np.eye(P2.shape[0])) else None
    ph2 = Phat @ Phat
    rs = real_structure(G14)
    line = []
    for Cm, eps, J2 in rs:
        if eps is None:
            continue
        Ci = np.linalg.inv(Cm)
        jc = np.allclose(Cm @ Gt.conj() @ Ci, Gt)       # J commutes with the total chirality (Majorana-Weyl possible)
        jp = np.allclose(Cm @ Pt.conj() @ Ci, Pt)       # J commutes with P_total
        line.append('J^2 %+.0f, J Gamma = %s Gamma J, [J, P_total] = 0: %s'
                    % (J2.real if J2 is not None else float('nan'), '+' if jc else '-', jp))
    P_('%s: base %s fibre %s' % (label, base_sig, fib_sig))
    P_('   fibre-only lift Phat = g6 g7 g8: Phat^2 = %+.0f' % complex(ph2[0, 0]).real)
    P_('   spacetime factor B Gb = (g1 g2 g3) Gb = (%+.3f%+.3fi) gb0 (resid %.1e) ; P_total^2 = %s ; [P_total, Gamma_tot] = 0: %s'
       % (lam.real, lam.imag, np.abs(BGb - lam * gb[0]).max(), None if p2 is None else '%+.0f' % p2.real,
          np.allclose(Pt @ Gt, Gt @ Pt)))
    for s in line:
        P_('   real structure: ' + s)
    return p2


p_a = total_lift([1, -1, -1, -1], [1] * 6 + [-1] * 4, 'Cl(1,3) x Cl(6,4) (the construction, p3)')
p_b = total_lift([-1, 1, 1, 1], [-1] * 6 + [1] * 4, 'Cl(3,1) x Cl(4,6) (all signs flipped)')
p_c = total_lift([-1, 1, 1, 1], [1] * 6 + [-1] * 4, 'Cl(3,1) x Cl(6,4) (base flipped only: p - q = 4 mod 8)')
P_('=> with a total real structure commuting with the chirality (Majorana-Weyl, as in the construction) the Pin lift of '
   'the LR parity squares to -1 on spinors: imaginary intrinsic parity, eta^2 = -1, hence c_L = +c_R^* and vt < 0 '
   '(the protocol).  The fibre-only lift squares to +1; combined with a real spacetime factor (psi -> gamma^0 psi) '
   'it would give eta^2 = +1 and vt > 0.')

# ------------------------------------------------------------------------------------------------------------ D
P_('')
P_('=== D. vt < 0: cancellation measure of both roots (frozen roots_batch, synthetic sigma) ===')
import bau_common as B  # noqa: E402
w = B.IN['w']
r2 = np.random.default_rng(7)
worst = 0.0
for t in range(2000):
    sgm = np.sort(10 ** r2.uniform(-15, -6, 3))[None, :]
    avt = 10 ** r2.uniform(-14, math.log10(2.52e-10))
    for bits in itertools.product((0, 1), repeat=3):
        y, ok, cm = B.roots_batch(sgm, np.array([-avt + 0j]), w, bits)
        pred = np.sqrt(1 + 4 * avt / (w * sgm[0] ** 2))
        worst = max(worst, float(np.max(np.abs(cm[0] - pred) / pred)))
P_('   max rel dev of c_k from sqrt(1 + 4|vt|/(w sigma_k^2)) over 2000 x 8 synthetic branch points: %.1e' % worst)
P_('   => Delta = sqrt(1 + 4|vt|/(w sigma_1^2)) for every branch; not TUNED (Delta <= 10) iff |vt| <= 24.75 w sigma_1^2')

# ------------------------------------------------------------------------------------------------------------ E
P_('')
P_('=== E. indicative one-loop running of a bidoublet Yukawa y from m_R (NOT a protocol quantity) ===')
mR, Lam, MPl = 4.518e13, 1.3527e15, 2.435e18
g2 = 0.5408 ** 2


def run_y(y0, mu_end, a):
    """16 pi^2 dy/dt = y (a y^2 - c_g), c_g = (45/4 + 9/4 + 9/4) g^2 frozen at g(m_R) (crude); returns y(mu_end) or inf."""
    cg = (45 / 4 + 9 / 4 + 9 / 4) * g2
    t_end = math.log(mu_end / mR)
    y, t, h = y0, 0.0, t_end / 20000
    while t < t_end:
        y += h * y * (a * y * y - cg) / (16 * math.pi ** 2)
        t += h
        if y > 4 * math.pi:
            return math.inf
    return y


for a in (4.5, 7.0):
    for mu_end, nm in ((Lam, 'Lambda = 1.35e15'), (MPl, 'Mbar_Pl')):
        lo, hi = 0.1, 4.0
        for _ in range(60):
            mid = (lo + hi) / 2
            if math.isinf(run_y(mid, mu_end, a)):
                hi = mid
            else:
                lo = mid
        P_('   Yukawa coefficient a = %.1f: y(m_R) above %.2f reaches 4 pi below %s' % (a, lo, nm))
P_('   (a = 9/2 is the SM top coefficient; the PS bidoublet coefficient is larger; gauge terms frozen at m_R)')

# ------------------------------------------------------------------------------------------------------------ F
P_('')
P_('=== F. the trilinear needed for a given X_L share; the V6-L window at large |vt| ===')
wd_phys = math.sqrt(2) * B.IN['w']
mu_per_tan = 7.74e13 / math.sqrt(0.3 / 0.7)     # builder D4: mu = 7.74e13 GeV at sin^2 = 0.30, kappa_L = 1
for s2, nm in ((0.5, 'EW-DOMINATED threshold'), (0.7895447824474986, 'RV-YT1 threshold'),
               (0.9832525059135196, 'chart ceiling')):
    tn = math.sqrt(s2 / (1 - s2))
    P_('   sin^2 = %.4f (%s): tan theta = %.2f ; mu_Phi = %.2e GeV = %.2f kappa_L w_d (builder D4 normalisation, '
       'mu proportional to kappa_L tan theta)' % (s2, nm, tn, mu_per_tan * tn, mu_per_tan * tn / wd_phys))
for avt in (1e-12, 1e-11, 1e-10, 2.5e-10):
    for ws2 in (1e-13, 1e-12, 1e-11):
        c = ws2 / (2 * avt) - 1
        tmin = math.acos(min(max(c, -1), 1))
        P_('   V6-L: |vt| %.1e, w sigma_1^2 %.0e: window fraction %.3f (|arg vt - pi| <= %.3f rad)'
           % (avt, ws2, 1 - tmin / math.pi, math.pi - tmin))

open(__file__.replace('.py', '_output.txt'), 'w', encoding='utf-8').write('\n'.join(out) + '\n')

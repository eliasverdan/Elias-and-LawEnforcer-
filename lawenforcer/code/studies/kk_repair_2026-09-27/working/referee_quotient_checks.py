"""referee_quotient_checks.py -- adversarial referee checks of quotient_report.txt (27 Sep 2026). Exploratory.
Independent code (does not import the proposer's scripts, which overwrite their own outputs on import).

R1  SU(4) -> SU(3) x U(1)_{B-L} branching by Gelfand-Tsetlin interlacing; W_B = w^triality; invariant dims.
R2  Untwisted odd Phi spectrum on N3: lightest mode vs rho; tachyons after tuning the bidoublet massless.
R3  C3 (1,1,3) ordering (analytic formulas from the proposer's table, checked as inequalities).
R4  One-loop running: reproduce m_R (LR-Delta, LR-chi); then solve with gR(m_R) FREE (parity not imposed at m_R)
    for parity-asymmetric content: is the 'gL = gR consistency condition' real?
R5  Z3-invariant symmetric bilinears on the regular representation: number of independent Yukawa couplings.
R6  Twisted (SU(4)-breaking) threshold: scalar function tower (replicate), co-exact 1-form tower on S^5, and the
    helicity weights of massive vectors / spin-2 (b relative to a real scalar).
R7  Control numbers M12 a, M12 b on N3; seesaw numbers; hypercharge condition for N/U(1)_{p,q}.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, math, itertools
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, fsolve

OUT = str(_REPO / "code/studies/kk_repair_2026-09-27/working/referee_quotient_checks_output.txt")
out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)

# ------------------------------------------------------------------ R1 branching
def su3_dim(p, q): return (p + 1) * (q + 1) * (p + q + 2) // 2
def su3_C2(p, q): return (p * p + q * q + p * q + 3 * p + 3 * q) / 3.0
def su4_dim(l):
    l = list(l) + [0] * (4 - len(l))
    num = 1
    for i in range(4):
        for j in range(i + 1, 4):
            num *= (l[i] - l[j] + j - i)
    return num // 12   # prod (j-i) for n=4 = 1*2*3*1*2*1 = 12
def branch(lam):
    """components (p, q, B-L, triality) of SU(4) partition lam=(l1,l2,l3,0) under SU(3)xU(1)_{B-L}."""
    l1, l2, l3, l4 = list(lam) + [0] * (4 - len(lam))
    res = []
    for m1 in range(l2, l1 + 1):
        for m2 in range(l3, l2 + 1):
            for m3 in range(l4, l3 + 1):
                mu = m1 + m2 + m3
                res.append((m1 - m2, m2 - m3, 4 * mu / 3 - (l1 + l2 + l3), mu % 3))
    return res
IRR = {'6': (1, 1, 0), '10': (2, 0, 0), '15': (2, 1, 1), "20'": (2, 2, 0), '50': (3, 3, 0), '64': (3, 2, 1)}
say('R1  branching SU(4) -> SU(3) x U(1)_{B-L}; W_B = exp(2 pi i (B-L)) = w^triality')
for nm, lam in IRR.items():
    comps = branch(lam)
    d = sum(su3_dim(p, q) for p, q, _, _ in comps)
    inv = sum(su3_dim(p, q) for p, q, bl, t in comps if t == 0)
    # consistency: exp(2 pi i BL) == w^t
    ok = all(abs(np.exp(2j * np.pi * bl) - np.exp(2j * np.pi * t / 3)) < 1e-9 for p, q, bl, t in comps)
    say('   %-4s dim %2d (formula %2d)  triality-0 dim %2d  W_B=w^t consistent: %s  comps %s'
        % (nm, d, su4_dim(lam), inv, ok, [(p, q, round(bl, 3)) for p, q, bl, t in comps]))
# W_B on the 6 and freeness
w = np.exp(2j * np.pi / 3)
ev6 = [np.exp(2j * np.pi * bl) for p, q, bl, t in branch((1, 1, 0)) for _ in range(su3_dim(p, q))]
say('   W_B eigenvalues on the 6:', np.round(ev6, 4), ' eigenvalue 1 present:', any(abs(e - 1) < 1e-9 for e in ev6))
# fermion family characters
fam = {'Q': 1 / 3, 'L': -1.0, 'q^c': -1 / 3, 'l^c': 1.0}
say('   family characters W_B = exp(2 pi i (B-L)):', {k: int(round(np.angle(np.exp(2j * np.pi * v)) / (2 * np.pi / 3))) % 3 for k, v in fam.items()},
    ' (dims 6, 2, 6, 2 -> character sectors 1: 4 states, w: 6, w^2: 6)')

# ------------------------------------------------------------------ R2 Phi spectrum
def phi_modes(rho, kmax=9, lmax=9, parity=-1):
    """untwisted modes: S^5 (0,k,0)=partition (k,k,0,0) x S^3 (l/2,l/2); odd: (-1)^(k+l) = -1."""
    modes = []
    for k in range(kmax + 1):
        comps = [c for c in branch((k, k, 0)) if c[3] == 0]
        if not comps: continue
        for l in range(lmax + 1):
            if (-1) ** (k + l) != parity: continue
            m2 = k * (k + 4) + rho * rho * l * (l + 2)
            for p, q, bl, t in comps:
                modes.append((m2, k, l, (p, q), bl))
    return sorted(modes)
say('\nR2  untwisted odd Phi modes on N3 (m^2 a^2), lowest 6 at rho = 1.32716:')
for m in phi_modes(1.32716)[:8]:
    say('     m2 %7.3f  k=%d l=%d  SU3 %s  B-L %+.2f  (SU2^2 = (%d/2,%d/2))' % (m[0], m[1], m[2], m[3], m[4], m[2], m[2]))
say('   lightest untwisted odd Phi mode vs rho:')
crit = None
for rho in np.arange(0.5, 3.01, 0.05):
    ms = phi_modes(rho)
    lo = ms[0]
    isbid = (lo[1] == 0 and lo[2] == 1)
    if not isbid and crit is None: crit = rho
for rho in (0.5, 1.0, 1.3, 2.0, 2.6, 2.65, 2.7, 3.0):
    lo = phi_modes(rho)[0]
    say('     rho %.2f: lightest = k=%d l=%d SU3 %s (m2 %.3f); bidoublet at %.3f' % (rho, lo[1], lo[2], lo[3], lo[0], 3 * rho * rho))
say('   first rho (grid 0.05) where the bidoublet is NOT the lightest:', crit, '; analytic crossing with (10,1,1)+(10b,1,1) at 21: rho = sqrt7 =', math.sqrt(7))
say('   after tuning mu^2 = -3 rho^2 (bidoublet massless): tachyons at rho = 2.7:',
    [(m[1], m[2], m[3], round(m[0] - 3 * 2.7 ** 2, 2)) for m in phi_modes(2.7) if m[0] - 3 * 2.7 ** 2 < -1e-9])

# ------------------------------------------------------------------ R3 C3 ordering (formulas from the proposer's table)
say('\nR3  C3 untwisted odd: (1,1,3) at 9+4 rho^2 vs (1,2,2)+(8,2,2) at 8+3 rho^2 and (8,1,1)_{+-2} at 15:')
say('    9+4r^2 - (8+3r^2) = 1 + r^2 > 0 always; 9+4r^2 > 15 iff r > sqrt(3/2) =', round(math.sqrt(1.5), 4))
for r in (1.0, 1.2992, 1.32716):
    say('    rho %.4f: (1,1,3) %.3f, (1,2,2)+(8,2,2) %.3f, (8,1,1) 15' % (r, 9 + 4 * r * r, 8 + 3 * r * r))
say('    mass of (1,1,3) at 1/a = 5.017e17, rho = 1.2992: %.3e GeV' % (5.017e17 * math.sqrt(9 + 4 * 1.2992 ** 2)))

# ------------------------------------------------------------------ R4 one-loop running
MBAR = 2.435e18
Mt = 172.57
a1, a2, a3 = 58.689, 29.960, 9.256          # proposer's SM alpha^-1 at M_t (GUT-normalised U(1)), from the engine formulae
bSM = np.array([41 / 10, -19 / 6, -7.0])
def sm_at(mu):
    L = math.log(mu / Mt)
    return np.array([a1, a2, a3]) - bSM * L / (2 * math.pi)
def lr_b(content):
    # factors: SU3, SU2L, SU2R, U1~ (T15 = sqrt(3/8)(B-L)); gauge + 3 families
    b = np.array([-11.0, -22 / 3, -22 / 3, 0.0]) + np.array([4.0, 4.0, 4.0, 4.0])
    add = {'Phi': (0, 1 / 3, 1 / 3, 0), 'DR': (0, 0, 2 / 3, 1.5), 'DL': (0, 2 / 3, 0, 1.5),
           'chiR': (0, 0, 1 / 6, 0.25), 'chiL': (0, 1 / 6, 0, 0.25), 'TR': (0, 0, 1 / 3, 0), 'TL': (0, 1 / 3, 0, 0),
           'O822': (4.0, 8 / 3, 8 / 3, 0)}   # (8,2,2) complex: SU3 (1/3)*3*4 = 4; SU2 (1/3)*(1/2)*16 = 8/3
    for c in content: b = b + np.array(add[c])
    return b
def solve_lr(content, cKK=math.sqrt(6.0), parity_at_mR=True):
    b = lr_b(content)
    def cond(x):
        lmR, linva, dR = x                     # dR = alphaR^-1(m_R) - alpha2^-1(m_R)
        mR, inva = math.exp(lmR), math.exp(linva)
        s = sm_at(mR)
        aY = (5 / 3) * s[0]; aL = s[1]; aR = s[1] + dR
        at = 1.5 * (aY - aR)                   # alphaY^-1 = alphaR^-1 + (2/3) alpha~^-1
        L = math.log(inva / mR)
        A3 = s[2] - b[0] * L / (2 * math.pi); AL = aL - b[1] * L / (2 * math.pi)
        AR = aR - b[2] * L / (2 * math.pi); AT = at - b[3] * L / (2 * math.pi)
        g3 = math.sqrt(4 * math.pi / A3)
        e1 = A3 - AT
        e2 = g3 - cKK * inva / MBAR
        e3 = (AL - AR) if not parity_at_mR else dR
        return [e1, e2, e3], (A3, AL, AR, AT, g3)
    best = None
    for guess in ([math.log(1e7), math.log(5e17), 0.0], [math.log(1e9), math.log(5e17), 1.0], [math.log(1e11), math.log(5e17), -1.0]):
        sol, info, ier, msg = fsolve(lambda x: cond(x)[0], guess, full_output=True, xtol=1e-12)
        if ier == 1:
            best = sol; break
    if best is None: return None
    (e, (A3, AL, AR, AT, g3)) = cond(best)
    return dict(mR=math.exp(best[0]), inva=math.exp(best[1]), dR=best[2], AL=AL, AR=AR, A3=A3, b=b, res=max(abs(v) for v in e))
say('\nR4  one-loop running (SM -> LR at m_R -> alpha3 = alpha~ and g3 = sqrt6/(Mbar a) at 1/a)')
cases = {'LR-Delta (Phi+DR+DL)': ['Phi', 'DR', 'DL'], 'LR-chiT (Phi+chiR+chiL+TR+TL)': ['Phi', 'chiR', 'chiL', 'TR', 'TL'],
         'LR-chi (Phi+chiR+chiL)': ['Phi', 'chiR', 'chiL'], 'Phi+DR (asym)': ['Phi', 'DR'], 'Phi+chiR (asym)': ['Phi', 'chiR'],
         'Phi+DR+chiR (asym)': ['Phi', 'DR', 'chiR'], 'Phi only': ['Phi'], 'LR-Delta+(8,2,2)': ['Phi', 'DR', 'DL', 'O822']}
for nm, c in cases.items():
    r1 = solve_lr(c, parity_at_mR=True)
    r2 = solve_lr(c, parity_at_mR=False)
    s1 = ('m_R %.2e  1/a %.2e  alphaL^-1-alphaR^-1 at 1/a = %+.2f' % (r1['mR'], r1['inva'], r1['AL'] - r1['AR'])) if r1 else 'none'
    s2 = ('m_R %.2e  1/a %.2e  alphaR^-1-alphaL^-1 at m_R = %+.2f (res %.0e)' % (r2['mR'], r2['inva'], r2['dR'], r2['res'])) if r2 else 'none'
    say('   %-30s b=%s' % (nm, np.round(lr_b(c), 3)))
    say('        gR=gL imposed at m_R : %s' % s1)
    say('        gR=gL imposed at 1/a : %s' % s2)
# required b~-b3 for m_R = 4.5e13
s = sm_at(4.5e13); gap = 1.5 * ((5 / 3) * s[0] - s[1]) - s[2]
say('   gap alpha~^-1 - alpha3^-1 at 4.5e13 (1-loop) = %.3f ; equivalent threshold with minimal LR over ln(5e17/4.5e13) = 14 x %.2f/(2pi) = %.1f units'
    % (gap, math.log(5e17 / 4.5e13), 14 * math.log(5e17 / 4.5e13) / (2 * math.pi)))
say('   one-loop slope d ln m_R / d Delta = 2 pi/(22 - (b~-b3)_LR) = %.3f (LR-Delta), %.3f (LR-chi)' % (2 * math.pi / (22 - 14), 2 * math.pi / (22 - 11.5)))

# ------------------------------------------------------------------ R5 invariant bilinears on reg
rho_reg = np.diag([1, w, w * w])
basis = []
for i in range(3):
    for j in range(i, 3):
        B = np.zeros((3, 3), complex); B[i, j] = B[j, i] = 1; basis.append(B)
M = np.array([(rho_reg.T @ B @ rho_reg - B).ravel() for B in basis]).T
nsym = len(basis) - np.linalg.matrix_rank(M, tol=1e-10)
say('\nR5  Z3-invariant symmetric bilinear forms on the regular rep (1 + w + w^2): dimension', nsym,
    '-> independent Yukawa couplings: lepton (e0 e0) and quark (e1 e2) are independent unless the coupling is the cover-local one')

# ------------------------------------------------------------------ R6 twisted thresholds
def weights_tower(parts, which='T3-Tt'):
    """sum over triality-0 components of (T3 - T~) for the SU(4) irrep with partition parts."""
    d = 0.0; full = 0.0
    for p, q, bl, t in branch(parts):
        dim = su3_dim(p, q)
        val = dim * su3_C2(p, q) / 8.0 - dim * 3.0 / 8.0 * bl * bl
        full += val
        if t == 0: d += val
    return d, full
KMAX = 260
# functions on S^5: (k,k,0), eigenvalue k(k+4), antipode parity (-1)^k
F5 = [(weights_tower((k, k, 0))[0], k * (k + 4.0), (-1) ** k) for k in range(KMAX)]
# co-exact 1-forms on S^5: SO(6) (k,1,0) = SU(4) Dynkin (1,k-1,1) = partition (k+1,k,1), eigenvalue (k+1)(k+3), parity (-1)^(k+1)
V5 = [(weights_tower((k + 1, k, 1))[0], (k + 1.0) * (k + 3.0), (-1) ** (k + 1)) for k in range(1, KMAX)]
fullchk = max(abs(weights_tower((k + 1, k, 1))[1]) for k in range(1, 40)) + max(abs(weights_tower((k, k, 0))[1]) for k in range(40))
say('\nR6  SU(4) check (full-irrep T3 - T~ = 0) for function and 1-form harmonics up to k=40: max residual %.1e' % fullchk)
say('    first 1-form weights d_k (k=1..8):', [round(v[0], 3) for v in V5[:8]])
def K(tower, t, rho, parity, lmax=300):
    ls = np.arange(lmax); s3 = (ls + 1.0) ** 2 * np.exp(-t * rho * rho * ls * (ls + 2.0)); p3 = (-1.0) ** ls
    tot = 0.0
    for d, lam, p5 in tower:
        if d == 0: continue
        e = d * math.exp(-t * lam)
        if e == 0: continue
        if parity == 0: tot += e * s3.sum()
        else: tot += e * s3[(p5 * p3) == parity].sum()
    return tot
rho = 1.29
for name, tw in (('functions (scalar / A_mu / g_munu tower)', F5), ('co-exact 1-forms on S^5 x functions on S^3', V5)):
    say('    %s: small-t K_D: t=0.02 %.2e, t=0.05 %.2e' % (name, K(tw, 0.02, rho, 0), K(tw, 0.05, rho, 0)))
    for par, pn in ((0, 'both'), (1, 'even'), (-1, 'odd')):
        f = lambda t: K(tw, t, rho, par) / t
        z = quad(f, 5e-3, 1.5, limit=300)[0] + quad(f, 1.5, 40, limit=200)[0]
        say('      parity %-4s zeta_D\'(0) = %+.4f -> per real-scalar-weight tower delta alpha^-1 = %+.5f ; x(-21) massive vector %+.4f ; x(-115) massive spin-2 %+.4f'
            % (pn, z, z / 24 / math.pi, -21 * z / 24 / math.pi, -115 * z / 24 / math.pi))
# helicity weights: b propto sum over helicities (-1)^{2s} (1/12 - lambda^2) (per bosonic helicity)
hw = lambda hels: sum(1 / 12 - h * h for h in hels)
say('    helicity weights relative to a real scalar: massive vector %.1f, massive spin-2 %.1f, (Weyl fermion %.1f)'
    % (hw([1, 0, -1]) / hw([0]), hw([2, 1, 0, -1, -2]) / hw([0]), -2 * (1 / 12 - 0.25) / hw([0])))

# ------------------------------------------------------------------ R7 control / seesaw / hypercharge
for inva, ab in ((5.017e17, 1.2992), (4.804e17, 1.32716)):
    a = 1 / inva; b = a / ab
    for fac, lab in ((3, 'N3'), (1, 'N')):
        M12 = (fac * MBAR ** 2 / (math.pi ** 5 * a ** 5 * b ** 3)) ** 0.1
        say('R7  %s at 1/a=%.3e, a/b=%.4f: M12 a = %.3f, M12 b = %.3f, M12 * (pi a/3) = %.3f' % (lab, inva, ab, M12 * a, M12 * b, M12 * math.pi * a / 3))
say('    n for M12 b >= 1 on Z_n Hopf quotients (from N value 0.640): n >= %.0f' % ((1 / 0.640) ** 10))
v = 174.0
for MN in (1.7e6, 1.5e9, 2.5e10):
    say('    seesaw y=0.4: m_nu = %.2e GeV ; y needed for 0.05 eV: %.1e' % (0.16 * v * v / MN, math.sqrt(0.05e-9 * MN) / v))
say('    hypercharge on N/U(1)_{p,q}: q/p = -(2/3) rho^2: rho=1 %.4f, rho=sqrt2 %.4f, rho=1.32716 %.4f (6,-7 -> %.4f)'
    % (-2 / 3, -4 / 3, -(2 / 3) * 1.32716 ** 2, -7 / 6))

open(OUT, 'w', encoding='utf-8').write('\n'.join(out) + '\n')

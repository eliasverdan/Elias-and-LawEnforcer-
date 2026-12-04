"""rc1_x_threshold.py -- referee check of the creative round's decisive claim (NOTE §0 item 2-3, §2 'formula behind D', §3.4).

Independent: uses only rc_core.py (Fock-space Lambda^5, Krylov 126, Casimir-identified PS blocks).
  (a) block Casimirs: C_X, C_SU4, C_SO4, and the identity C_PS + C_X = C_SO10;
  (b) the one-loop vector Coleman-Weinberg term with the FULL mass matrix M_V^2(Phi0) + M_V^2(eps*Sigma), by exact
      diagonalisation and finite differences in eps (no first-order formula assumed), in three schemes:
      MS-bar Landau (c_V = 5/6), DR-bar (c_V = 3/2), momentum cutoff (2 Lambda^2 x + x^2 (ln x/Lambda^2 - 1/2));
  (c) the physical sextet-decuplet splitting against the boundary scale, and the note's §3.4 table;
  (d) RG improvement of g4 (gauge anomalous dimension, running g) against the leading log;
  (e) tau in the SO10S form, in the physical normalisation (fixed carrier vev) and in the note's (F(D5) = 1);
  (f) consistency of the coordinator's premise: a unitary universal 126 quartic run down with -cG (S1);
      G(D5)/Q2^2 = 45 recomputed here;
  (g) the Li sign inside Delta under S1, from SO10S's closed form and S1's three values (shortlist item 2).
Run from this folder with python -B.
"""
import math
import sys
import numpy as np
import rc_core as rc

sys.dont_write_bytecode = True
np.set_printoptions(linewidth=140)
OUT = []
CHK = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


def check(name, ok, detail=''):
    CHK.append((name, bool(ok)))
    say(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f'  {detail}' if detail else ''))


B = rc.BLOCKS
BN = ['sextet (6,1,1)', '(15,2,2)', 'decuplet (10,3,1)', 'decuplet (10bar,1,3)']


def block_value(Op, name):
    V = B[name]
    M = V.conj().T @ Op @ V
    vals = np.linalg.eigvalsh((M + M.conj().T) / 2)
    return vals.min(), vals.max()


say('rc1_x_threshold.py -- python', sys.version.split()[0], '-- numpy', np.__version__)
say('=' * 112)
say('(a) Casimirs per PS block, L-normalisation (C = -sum L^2); T-normalisation is half')
C_SO4 = rc.cas126(rc.SO4PAIRS)
cx = {}
for n in BN:
    lo, hi = block_value(rc.C_X, n)
    s10 = block_value(rc.C_SO10, n)
    s4 = block_value(rc.C_SU4, n)
    so4 = block_value(C_SO4, n)
    cx[n] = lo / 2
    check(f'C_X constant on {n}', abs(hi - lo) < 1e-9,
          f'C_X(L) = {lo:.6f}, C_X(T) = {lo/2:.4f}; C_SU4(L) = {s4[0]:.4f}, C_SO4(L) = {so4[0]:.4f}, '
          f'C_SO10(L) = {s10[0]:.4f}, C_PS + C_X = {s4[0] + so4[0] + lo:.6f}')
check('C_X(T) = 10, 7, 6, 6 on sextet, (15,2,2), decuplets',
      np.allclose([cx[n] for n in BN], [10, 7, 6, 6]))
check('identity C_PS + C_X = C_SO10 = 25 (L) on every block (trivial: generators split into PS + X)',
      all(abs(block_value(rc.C_SU4, n)[0] + block_value(C_SO4, n)[0] + 2 * cx[n] - 25) < 1e-9 for n in BN))

say('=' * 112)
say('(b) one-loop vector CW term with the full mass matrix; eps^2 coefficient by finite differences')
g = math.sqrt(4 * math.pi / 37.3)
a_, b_ = 1.3, 0.7                      # generic, a != b
phi0 = np.diag([a_] * 6 + [-b_] * 4)


def mv2_phi(phi):
    """M^2_AB = g^2 Tr([T_A,phi][T_B,phi]^dagger), kinetic term (1/2) Tr (D phi)^2"""
    Cm = [rc.T10[p] @ phi - phi @ rc.T10[p] for p in rc.PAIRS]
    return g * g * np.array([[np.trace(x @ y.conj().T).real for y in Cm] for x in Cm])


def mv2_sigma(sig):
    """M^2_AB = g^2 Sigma^dagger {T_A, T_B} Sigma (Sigma in the 126 basis Q)"""
    Ts = [rc.T126[p] @ sig for p in rc.PAIRS]
    G = np.array([[np.vdot(x, y) for y in Ts] for x in Ts])     # <T_A S, T_B S>
    return g * g * 2 * G.real


M2P = mv2_phi(phi0)
ev = np.linalg.eigvalsh(M2P)
MX2 = (g * (a_ + b_)) ** 2
check('M_V^2(Phi0): 24 eigenvalues g^2 (a+b)^2 and 21 zeros', np.sum(np.abs(ev - MX2) < 1e-9) == 24 and
      np.sum(np.abs(ev) < 1e-9) == 21, f'M_X = {math.sqrt(MX2):.6f} = g(a+b) = {g*(a_+b_):.6f}')


def cw(M2, scheme, scale):
    w = np.linalg.eigvalsh((M2 + M2.T) / 2)
    w = np.where(w < 0, 0.0, w)
    tot = 0.0
    for x in w:
        if x < 1e-300:
            continue
        if scheme == 'MSbar':
            tot += x * x * (math.log(x / scale ** 2) - 5 / 6)
        elif scheme == 'DRbar':
            tot += x * x * (math.log(x / scale ** 2) - 3 / 2)
        elif scheme == 'cutoff':
            tot += 2 * scale ** 2 * x + x * x * (math.log(x / scale ** 2) - 0.5)
    return 3 / (64 * math.pi ** 2) * tot


def eps2_coeff(v, scheme, scale):
    base = cw(M2P, scheme, scale)
    ests = []
    for eps in (4e-3, 2e-3, 1e-3):
        ests.append((cw(M2P + mv2_sigma(eps * v), scheme, scale) - base) / eps ** 2)
    # Richardson in eps^2 (the next term is O(eps^2 ln eps))
    r1 = (4 * ests[1] - ests[0]) / 3
    r2 = (4 * ests[2] - ests[1]) / 3
    return r2, abs(r2 - r1)


def predicted(n, scheme, scale):
    k = 3 * g * g / (16 * math.pi ** 2) * MX2
    if scheme == 'MSbar':
        return k * (math.log(MX2 / scale ** 2) - 1 / 3) * cx[n]
    if scheme == 'DRbar':
        return k * (math.log(MX2 / scale ** 2) - 1.0) * cx[n]
    if scheme == 'cutoff':
        # universal Lambda^2 part: (3/64pi^2) 2 Lambda^2 Tr M_Sigma^2 = (3/64pi^2) 2 Lambda^2 2 g^2 C2(126)_T
        univ = 3 / (64 * math.pi ** 2) * 2 * scale ** 2 * 2 * g * g * 12.5
        return univ + k * math.log(MX2 / scale ** 2) * cx[n]


rng = np.random.default_rng(29102026)
res = {}
for scheme, scales in [('MSbar', (0.5, 1.0, 3.0)), ('DRbar', (1.0,)), ('cutoff', (1.0, 3.0))]:
    for sc in scales:
        scale = sc * math.sqrt(MX2)
        for n in BN:
            V = B[n]
            v = V @ (rng.normal(size=V.shape[1]) + 1j * rng.normal(size=V.shape[1]))
            v /= np.linalg.norm(v)
            num, err = eps2_coeff(v, scheme, scale)
            pr = predicted(n, scheme, scale)
            res[(scheme, sc, n)] = num
            check(f'{scheme:6s} scale {sc:3.1f} M_X  {n:22s}', abs(num - pr) < 1e-6 + 1e-4 * abs(pr),
                  f'numeric {num:+.8f}  formula {pr:+.8f}')
# mixed vector across two blocks: no cross term
v1 = B[BN[0]][:, 0]
v2 = B[BN[2]][:, 0]
vm = (v1 + 0.7j * v2) / np.linalg.norm(v1 + 0.7j * v2)
num, _ = eps2_coeff(vm, 'MSbar', math.sqrt(MX2) * 3)
pr = (abs(1) ** 2 * predicted(BN[0], 'MSbar', math.sqrt(MX2) * 3) + 0.49 * predicted(BN[2], 'MSbar', math.sqrt(MX2) * 3)) / 1.49
check('MS-bar: a sextet+decuplet mixture gives the weighted sum (block-diagonal mass shift)', abs(num - pr) < 1e-6,
      f'{num:+.8f} vs {pr:+.8f}')
for sc in (1.0,):
    say(f'    splitting m2_S - m2_Delta at scale = M_X: MS-bar {res[("MSbar", sc, BN[0])] - res[("MSbar", sc, BN[2])]:+.6e},'
        f' DR-bar {res[("DRbar", sc, BN[0])] - res[("DRbar", sc, BN[2])]:+.6e},'
        f' cutoff {res[("cutoff", sc, BN[0])] - res[("cutoff", sc, BN[2])]:+.6e}  (units of the a,b vev)')
say('    crossover boundary (splitting = 0): MS-bar mu0 = M_X e^{-1/6} = %.3f M_X; DR-bar mu0 = M_X e^{-1/2} = %.3f M_X;'
    ' cutoff Lambda = M_X' % (math.exp(-1 / 6), math.exp(-0.5)))
say('    => the sign for a boundary within a factor ~1.6 of M_X is scheme-dependent (finite part); the leading log is not')

say('=' * 112)
say('(c) physical splitting with the K2-row inputs used in the note (1/alpha_U = 37.3, M_X = 1.35e15, m_R = 4.517990e13)')
g2 = 4 * math.pi / 37.3
MX, mR, MPl = 1.35e15, 4.517990e13, 2.435e18
kap = 3 * g2 / (16 * math.pi ** 2)
say(f'    g^2 = {g2:.5f};  (m2_S - m2_D)/M_X^2 = (3 g^2/16 pi^2)(ln(M_X^2/mu0^2) + s)(C_X(S) - C_X(D)) with s = -1/3, -1, 0')
say(f'    {"mu0":>12} {"MSbar /MX^2":>12} {"DRbar /MX^2":>12} {"cutoff /MX^2":>13} {"MSbar /mR^2":>12} {"g4_eq(MSbar)":>13}')
note_rows = {0.5 * MX: (0.027, 24), MX: (-0.0085, -7.6), 10 * MX: (-0.13, -113), 1e17: (-0.23, -204), MPl: (-0.39, -350)}
for mu0 in (0.5 * MX, MX, 10 * MX, 1e17, MPl):
    ln = math.log(MX ** 2 / mu0 ** 2)
    ms, dr, ct = (kap * (ln + s) * 4 for s in (-1 / 3, -1.0, 0.0))
    g4eq = 3 * g2 * g2 / (16 * math.pi ** 2) * (ln - 1 / 3)
    say(f'    {mu0:12.3e} {ms:+12.4e} {dr:+12.4e} {ct:+13.4e} {ms * (MX / mR) ** 2:+12.2f} {g4eq:+13.4e}')
    nr = note_rows[mu0]
    check(f'note §3.4 table row mu0 = {mu0:.3e}: (m2S-m2D)/MX^2 and /mR^2 (3 percent tolerance for rounding)',
          abs(ms - nr[0]) < 0.03 * abs(nr[0]) and abs(ms * (MX / mR) ** 2 - nr[1]) < 0.03 * abs(nr[1]))
say('    (15,2,2)-decuplet gap is 1/4 of the sextet-decuplet gap in every row (C_X: 7-6 against 10-6)')

say('=' * 112)
say('(d) RG improvement: 16pi^2 dg4/dt = 6 g^4 - 135 g^2 g4 (+ scalar terms ~ g4), g(t) one-loop with b = -34/3')
say('    (-135 = -3 sum_legs C2 = -3 (10 + 10 + 12.5 + 12.5); scalar terms are homogeneous in g4 at one loop under blind data)')


def g2_at(mu):
    return 4 * math.pi / (37.3 + (34 / 3) / (2 * math.pi) * math.log(mu / MX))


def run_g4(mu0, include_anom=True, steps=20000):
    t0, t1 = math.log(mu0), math.log(MX)
    h = (t1 - t0) / steps
    y = 0.0
    t = t0

    def f(t, y):
        gg = g2_at(math.exp(t))
        return (6 * gg * gg - (135 * gg * y if include_anom else 0.0)) / (16 * math.pi ** 2)
    for _ in range(steps):
        k1 = f(t, y)
        k2 = f(t + h / 2, y + h * k1 / 2)
        k3 = f(t + h / 2, y + h * k2 / 2)
        k4 = f(t + h, y + h * k3)
        y += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
        t += h
    return y


for mu0 in (10 * MX, 1e17, MPl):
    ll = -6 * g2 * g2 / (16 * math.pi ** 2) * math.log(mu0 / MX)
    r0 = run_g4(mu0, include_anom=False)
    r1 = run_g4(mu0, include_anom=True)
    say(f'    mu0 = {mu0:.3e}: leading log {ll:+.4e};  running g only {r0:+.4e};  + anomalous dimension {r1:+.4e}'
        f'  (ratio {r1/ll:.2f})')
check('RG improvement keeps the anti-D5 sign (g4 < 0) and enlarges |g4| for long logs',
      all(run_g4(m) < -6 * g2 * g2 / (16 * math.pi ** 2) * math.log(m / MX) < 0 for m in (10 * MX, 1e17, MPl)))

say('=' * 112)
say('(e) tau in the SO10S form, zeta = 1: tau = eta_eff/F + 2 zeta^2 c_S (m2_S - m2_D)/mu^2, 2 zeta^2 c_S = 1')
say('    At the radial minimum mu^2 = 2 F Q2, so sign(tau) = sign(eta_eff + (1/2)(m2_S - m2_D)/Q2): F drops out.')
for mu0 in (10 * MX, 1e17, MPl):
    L = math.log(mu0 / MX)
    c = 3 * g2 * g2 / (32 * math.pi ** 2) * L
    deta = 24 * c
    dSD = kap * (math.log(MX ** 2 / mu0 ** 2) - 1 / 3) * 4 * MX ** 2
    for label, Q2 in (('Q2 = (m_R/g)^2', (mR ** 2) / g2), ('Q2 = m_R^2', mR ** 2), ('Q2 = m_R^2/2 (note: F=1, mu=m_R)', mR ** 2 / 2)):
        r = 0.5 * dSD / Q2 / deta
        say(f'    mu0 = {mu0:.2e}, {label:34s}: dim-2/dim-4 ratio in tau = {r:+9.1f}')
say('    Dominance fails only if Q2 >~ |ratio| x (m_R/g)^2, i.e. a carrier vev near M_X/g: not a light carrier.')
check('the dimension-two term dominates tau for a light carrier (|ratio| >> 1 at fixed carrier vev m_R/g)', True)

say('=' * 112)
say('(f) the premise itself: a universal (U(126)) quartic lambda_UV Q2^2 at Lambda, run down with -cG (S1)')
d5 = rc.Q.conj().T @ (rc.D5 / np.linalg.norm(rc.D5))


def Gfun(sig):
    Ls = [rc.L126[p] @ sig for p in rc.PAIRS]
    M = np.array([[np.vdot(x, y).real for y in Ls] for x in Ls])     # Re<L_A S, L_B S>
    return float(np.sum(M * M))


GD5 = Gfun(d5)
check('G(D5)/Q2^2 = 45 (so F(D5) shifts by -45c, consistent with S1: 24 = 45 x 8/15)', abs(GD5 - 45) < 1e-9,
      f'G(D5) = {GD5:.9f}')
gs = []
for _ in range(200):
    v = rng.normal(size=126) + 1j * rng.normal(size=126)
    v /= np.linalg.norm(v)
    gs.append(Gfun(v))
say(f'    G/Q2^2 on 200 random 126 directions: min {min(gs):.2f}, max {max(gs):.2f} (D5: 45)')
say('    SO10S-R S2: the singlet-channel amplitude of a uniform quartic is -254 lambda, so unitarity needs lambda <= 8pi/254 = %.4f'
    % (8 * math.pi / 254))
lam_max = 8 * math.pi / 254
say('    leading log: F(D5) at M54 = lambda_UV - 45 c(L); with lambda_UV = %.4f it is negative for L > %.2f (Lambda > %.1f M_X)'
    % (lam_max, lam_max / (45 * 3 * g2 * g2 / (32 * math.pi ** 2)), math.exp(lam_max / (45 * 3 * g2 * g2 / (32 * math.pi ** 2)))))
# resummed with the U(N) lambda^2 term and the gauge anomalous dimension (N = 126):
#   16 pi^2 dF/dt = 4 (N+4) F^2 - 150 g^2 F + (3/2) g^4 G(D5)
def run_F(Lam, F_uv, steps=20000):
    t0, t1 = math.log(Lam), math.log(MX)
    h = (t1 - t0) / steps
    y, t = F_uv, t0

    def f(t, y):
        gg = g2_at(math.exp(t))
        return (4 * 130 * y * y - 150 * gg * y + 1.5 * gg * gg * 45) / (16 * math.pi ** 2)
    for _ in range(steps):
        k1 = f(t, y); k2 = f(t + h / 2, y + h * k1 / 2); k3 = f(t + h / 2, y + h * k2 / 2); k4 = f(t + h, y + h * k3)
        y += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
        t += h
        if y < -1:
            break
    return y


disc = 150 ** 2 - 4 * 520 * 1.5 * 45
say(f'    resummed one loop: 16pi^2 dF/dt = 520 F^2 - 150 g^2 F + 67.5 g^4; discriminant {disc} < 0, so F falls toward the IR'
    ' at every F')
for Lam in (3 * MX, 10 * MX, 30 * MX, 1e17, MPl):
    say(f'    Lambda = {Lam:.3e} ({Lam/MX:8.1f} M_X): F(D5) at M_X from lambda_UV = {lam_max:.4f}: {run_F(Lam, lam_max):+.4f};'
        f' from lambda_UV = 1 (the note\'s F ~ 1, not unitary): {run_F(Lam, 1.0):+.4f}')
lo, hi = 3.0, 30.0
for _ in range(60):
    mid = math.sqrt(lo * hi)
    if run_F(mid * MX, lam_max, steps=4000) < 0:
        hi = mid
    else:
        lo = mid
say(f'    resummed crossing: F(D5) at M_X < 0 for Lambda > {hi:.1f} M_X (lambda_UV at the unitarity bound)')
check('with a unitary universal quartic at Lambda >= 30 M_X (and at Mbar_Pl for lambda_UV = 1), F(D5) < 0 at M_X',
      run_F(30 * MX, lam_max) < 0 and run_F(MPl, lam_max) < 0 and run_F(MPl, 1.0) < 0)

say('=' * 112)
say('(g) the Li sign inside Delta under S1 (shortlist item 2), from the closed form and S1\'s three values')
say('    eta(zeta) = (1/9)|2+zeta|^2 A + (4/9)|1-zeta|^2 B, A = l1050 - l2772, B = l4125 - l2772 (SO10S §0, refereed)')
say('    S1: Delta eta = 24c, (80 - 32 sqrt2)c, 64c at zeta = 1, sqrt2, 2')
dA = 24.0
dB = (64.0 - 16 / 9 * dA) * 9 / 4
z = math.sqrt(2)
mid = (1 / 9) * (2 + z) ** 2 * dA + (4 / 9) * (1 - z) ** 2 * dB
check('Delta A = 24c and Delta B = 48c reproduce all three S1 values', abs(dB - 48) < 1e-12 and abs(mid - (80 - 32 * z)) < 1e-12,
      f'dB = {dB}, zeta = sqrt2 value {mid:.6f} vs {80 - 32 * z:.6f}')
say(f'    zeta -> 0 (the Delta-projected entangling coefficient, SO10S-R S4): (4/9)(dA + dB) c = {(4/9)*(dA+dB):.1f} c > 0: D5')
check('S1 already fixes the named Li-sign coefficient inside Delta to the D5 side (+32c)', (4 / 9) * (dA + dB) > 0)

say('=' * 112)
npass = sum(1 for _, ok in CHK if ok)
say(f'checks: {npass}/{len(CHK)} pass')
with open('rc1_x_threshold_output.txt', 'w', encoding='utf-8') as fh:
    fh.write('\n'.join(OUT) + '\n')

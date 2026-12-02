"""W3 C5: scales of scenarios A and B (protocol working/W3_PROTOCOL.txt, frozen 17d2daec...4ae6), and the post-hoc
check of the axial-type boost coupling (recorded below the marker as an addition, not part of the frozen C4).
RG code: the general product-group one- and two-loop gauge RGE of w2/w2_scales.py (copied; control: M_U at two loops
must reproduce 8.6331e14 GeV)."""
import sys, math, json
import numpy as np
from fractions import Fraction as F
from scipy.integrate import solve_ivp
sys.stdout.reconfigure(encoding='utf-8')
PI = math.pi; KK = 16 * PI * PI
def coefficients(groups, weyl, cscal):
    def S2(rep, a):
        prod = F(1)
        for b, (d, T, C) in enumerate(rep):
            if b != a: prod *= d
        return rep[a][1] * prod
    b = {}; B = {}
    for a, (na, CG, dG) in enumerate(groups):
        b[na] = F(11, 3) * CG - F(2, 3) * sum(m * S2(r, a) for r, m in weyl) - F(1, 3) * sum(m * S2(r, a) for r, m in cscal)
        B[na] = {}
        for c, (nc, CGc, dGc) in enumerate(groups):
            if c == a:
                val = -F(34, 3) * CG * CG + sum(m * S2(r, a) * (F(10, 3) * CG + 2 * r[a][2]) for r, m in weyl) \
                    + sum(m * S2(r, a) * (F(2, 3) * CG + 4 * r[a][2]) for r, m in cscal)
            else:
                val = sum(m * S2(r, a) * 2 * r[c][2] for r, m in weyl) + sum(m * S2(r, a) * 4 * r[c][2] for r, m in cscal)
            B[na][nc] = val
    return b, B
def rep4(r): return {'1': (1, F(0), F(0)), '4': (4, F(1, 2), F(15, 8)), '10': (10, F(3), F(9, 2))}[r]
def rep2(r): return {'1': (1, F(0), F(0)), '2': (2, F(1, 2), F(3, 4)), '3': (3, F(2), F(2))}[r]
PSg = [('4', F(4), 15), ('L', F(2), 3), ('R', F(2), 3)]
PSweyl = [([rep4('4'), rep2('2'), rep2('1')], 3), ([rep4('4'), rep2('1'), rep2('2')], 3)]
K1sc = [([rep4('10'), rep2('1'), rep2('3')], 1), ([rep4('10'), rep2('3'), rep2('1')], 1), ([rep4('1'), rep2('2'), rep2('2')], 1)]
b, B = coefficients(PSg, PSweyl, K1sc)
bv = np.array([float(b[x]) for x in '4LR']); Bm = np.array([[float(B[x][y]) for y in '4LR'] for x in '4LR'])
MR, G0, YT = 4.518000e13, (0.568090, 0.540755, 0.540755), 0.458480
def rhs(t, y, loops):
    g = y[:3]; yt = y[3]; g2 = g * g
    dg = -bv * g**3 / KK
    if loops == 2: dg = dg + g**3 * (Bm @ g2 - np.array([4.0, 4.0, 4.0]) * yt * yt) / KK**2
    dyt = yt * (4.5 * yt * yt - (45 / 4 * g2[0] + 9 / 4 * g2[1] + 9 / 4 * g2[2])) / KK
    return np.array([*dg, dyt])
def at(mu, loops):
    s = solve_ivp(rhs, (math.log(MR), math.log(mu)), [*G0, YT], args=(loops,), method='DOP853', rtol=1e-11, atol=1e-13)
    return s.y[:3, -1]
def MU(loops):
    ev = lambda t, y, loops: y[0] - y[1]; ev.terminal = True
    s = solve_ivp(rhs, (math.log(MR), math.log(1e19)), [*G0, YT], args=(loops,), method='DOP853', rtol=1e-11, atol=1e-13, events=[ev])
    return math.exp(s.t_events[0][0]), s.y_events[0][0][0]
out = {}
for loops in (1, 2):
    mu, gU = MU(loops); out[f'MU_{loops}loop'] = (mu, gU)
    print(f'M_U ({loops} loop) = {mu:.4e} GeV, g_U = {gU:.5f}' + ('   (control: record 8.6331e14)' if loops == 2 else ''))
# ---------------- Scenario A: involutive majorant ----------------
MUv, gU = out['MU_2loop']
f = MUv / gU
print(f'\nScenario A: M_b = M_U = {MUv:.3e} GeV; f = M_U/g_U = {f:.3e} GeV; cutoff 4 pi f = {4 * PI * f:.3e} GeV; '
      f'NDA 4 pi f/sqrt(24) = {4 * PI * f / math.sqrt(24):.3e} GeV; reduced Planck mass 2.435e18 GeV '
      f'(ratio {2.435e18 / (4 * PI * f):.0f})')
Mstar = (5.1e15, 6.5e15)
print(f'   proton decay: minimal boost coupling absent (C4); an axial-type boost coupling of relative strength r is allowed '
      f'(post-hoc, see below); Super-K needs r <~ M_b/M_* = {MUv / Mstar[1]:.3f} - {MUv / Mstar[0]:.3f}')
tau_mixed = 2.4e34 * (2.435e18 / 5.5e15)**4
print(f'   auxiliary mixed (6,1,1) exchange, effective scale ~ reduced Planck mass: tau_p ~ {tau_mixed:.1e} yr (scaling from '
      f'tau = 2.4e34 yr at 5.5e15 GeV)')
out['A'] = dict(M_b=MUv, g_U=gU, f=f, cutoff=4 * PI * f, NDA=4 * PI * f / math.sqrt(24), r_max=(MUv / Mstar[1], MUv / Mstar[0]),
                tau_mixed=tau_mixed)
# ---------------- Scenario B: one scale near the reduced Planck mass ----------------
print('\nScenario B: couplings at the breaking scale M and the block coefficients kappa_X = 1/g_X^2 (equal kappa = equal g):')
rowsB = []
for M in (1e17, 3e17, 1e18, 2.435e18):
    g4, gL, gR = at(M, 2)
    k6, k4 = 1 / g4**2, 1 / gL**2
    ratio = k6 / k4
    rowsB.append(dict(M=M, g4=g4, gL=gL, ainv4=4 * PI / g4**2, ainvL=4 * PI / gL**2, kappa6=k6, kappa4=k4, ratio=ratio,
                      b_over_c=math.sqrt(ratio)))
    print(f'   M = {M:.3e}: 1/alpha_4 = {4 * PI / g4**2:.2f}, 1/alpha_L = {4 * PI / gL**2:.2f}; kappa_6 = {k6:.3f}, '
          f'kappa_4 = {k4:.3f} (both in [0.1, 10]); kappa_6/kappa_4 = {ratio:.4f}; squashed majorant |b/c| = {math.sqrt(ratio):.4f}')
out['B'] = rowsB
# ---------------- post-hoc: the axial-type coupling psi^T C_- J Gamma^a Sigma((D_a theta) theta) psi ----------------
s1 = np.array([[0., 1.], [1., 0.]]); ep = np.array([[0., 1.], [-1., 0.]]); s3 = np.diag([1., -1.]); I2 = np.eye(2)
def kron(ms):
    r = np.array([[1.]])
    for m in ms: r = np.kron(r, m)
    return r
pos = [kron([s3] * k + [s1] + [I2] * (6 - k)) for k in range(7)]
neg = [kron([s3] * k + [ep] + [I2] * (6 - k)) for k in range(7)]
G = [pos[0], neg[0], neg[1], neg[2]] + pos[1:7] + neg[3:7]
eta = np.array([1, -1, -1, -1] + [1] * 6 + [-1] * 4, float)
Gs = np.eye(128)
for g in G: Gs = Gs @ g
w, U = np.linalg.eig(Gs); Sp = np.real(U[:, np.abs(w - 1) < 1e-8]); Sp, _ = np.linalg.qr(Sp)
Rr = lambda M: Sp.T @ M @ Sp
J = G[0] @ G[1] @ G[2] @ G[3]; G4 = G[10] @ G[11] @ G[12] @ G[13]
Cm = G[1] @ G[2] @ G[3] @ G[10] @ G[11] @ G[12] @ G[13]
mins_ax, mins_min = [], []
for a in range(4):
    Mp = Rr(Cm @ J @ (eta[a] * G[a])); K = Rr(Cm @ J @ (eta[a] * G[a]) @ G4)
    for A in range(4, 10):
        for Bb in range(10, 14):
            Sb = Rr(0.5 * G[A] @ G[Bb])
            N1 = Mp @ Sb; N2 = K @ Sb
            mins_ax.append(np.linalg.norm(0.5 * (N1 - N1.T))); mins_min.append(np.linalg.norm(0.5 * (N2 - N2.T)))
    for A in range(4, 10):
        for Bb in range(A + 1, 10):
            Sc = Rr(0.5 * G[A] @ G[Bb]); N = K @ Sc
            ref = np.linalg.norm(0.5 * (N - N.T))
print(f'\nPost-hoc: boost couplings, antisymmetric part (Grassmann-surviving) norm over 24 boosts x 4: '
      f'axial-type C_-J Gamma^a Sigma_b: min {min(mins_ax):.3f}, max {max(mins_ax):.3f}; minimal C_-J Gamma^a Gamma_(4) Sigma_b: '
      f'max {max(mins_min):.1e}; compact minimal coupling norm for comparison {ref:.3f}')
out['axial'] = dict(min=float(min(mins_ax)), max=float(max(mins_ax)), minimal_max=float(max(mins_min)), compact_ref=float(ref))
json.dump(out, open('w3_scales_output.json', 'w'), indent=1, default=float)

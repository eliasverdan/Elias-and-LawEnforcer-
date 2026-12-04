"""Referee check of Scoping PFR, own code (does not import the engine; reads only the record's json numbers).
Builds the Pati-Salam Weyl content of one family (psi_L = (4,2,1), psi^c = (4bar,1,2)) and the Yukawa structures
f (Delta_L, Delta_R in Sym^2 blocks), y (Phi, colour singlet LR block), s (Sigma, colour adjoint LR block) as real
components with canonical complex normalisation z = (a + i b)/sqrt2, then runs the general one-loop
(Machacek-Vaughn / Luo-Wang-Xiao) Yukawa beta and the one-loop gauge beta from the content (R, L, P, S, X).
Run: py -3.11 ref_pfr.py > ref_pfr_output.txt"""
import sys, math, json, pathlib, itertools
import numpy as np
from scipy.integrate import solve_ivp

HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
PI = math.pi; K16 = 16 * PI * PI
MR = 4.518e13
MPL = 2.435e18
G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}


def P(*a):
    print(*a, flush=True)


# ------------------------------------------------------------------ basis matrices
def sym_basis(n):
    """Frobenius-orthonormal real symmetric n x n basis."""
    out = []
    for i in range(n):
        for j in range(i, n):
            E = np.zeros((n, n))
            if i == j:
                E[i, i] = 1.0
            else:
                E[i, j] = E[j, i] = 1 / math.sqrt(2)
            out.append(E)
    return out


def su_n_basis(n):
    """Frobenius-orthonormal traceless Hermitian n x n basis (n^2 - 1)."""
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            E = np.zeros((n, n), complex); E[i, j] = E[j, i] = 1 / math.sqrt(2); out.append(E)
            E = np.zeros((n, n), complex); E[i, j] = -1j / math.sqrt(2); E[j, i] = 1j / math.sqrt(2); out.append(E)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1.0; d[k] = -k
        out.append(np.diag(d / np.linalg.norm(d)).astype(complex))
    return out


S4 = sym_basis(4); S2 = sym_basis(2)
E2 = []
for i in range(2):
    for j in range(2):
        E = np.zeros((2, 2)); E[i, j] = 1.0; E2.append(E)
I4 = np.eye(4)
L15 = su_n_basis(4)


def lr(D):
    M = np.zeros((16, 16), complex); M[:8, 8:] = D; M[8:, :8] = D.T
    return M


def ll(A):
    M = np.zeros((16, 16), complex); M[:8, :8] = A; return M


def rr(A):
    M = np.zeros((16, 16), complex); M[8:, 8:] = A; return M


def complexify(mats):
    """each complex basis element -> two real components (z = (a + i b)/sqrt2)."""
    out = []
    for E in mats:
        out.append(E / math.sqrt(2)); out.append(1j * E / math.sqrt(2))
    return out


trip = [np.kron(A, B) for A in S4 for B in S2]                    # (10,3) in Sym^2(4 x 2): 30
EF = complexify([ll(T) for T in trip]) + complexify([rr(T) for T in trip])   # Delta_L, Delta_R: 120 real
EY = complexify([lr(np.kron(I4, e)) for e in E2])                 # Phi (1,2,2): 8 real
ES = complexify([lr(np.kron(l, e)) for l in L15 for e in E2])     # Sigma (15,2,2): 120 real
STRUCT = {'f': np.array(EF), 'y': np.array(EY), 's': np.array(ES)}
NSC = sum(len(v) for v in STRUCT.values())

# ------------------------------------------------------------------ check 2: per-component traces
P('== Check 2: group factors (own construction) ==')
T = {}
for x, Ys in STRUCT.items():
    tr = np.real(np.einsum('aij,aij->a', Ys, Ys.conj()))
    T[x] = tr.mean()
    P(f'  {x}: {len(Ys)} real components; per-component Tr(Y Y^dag) = {tr.mean():.12f} (spread {tr.std():.1e})')
P(f'  T = {T}  (PFR: 0.5, 4, 1)')
# orthogonality of the three structures and completeness of Sym^2(16)
allY = np.concatenate([STRUCT[x] / np.sqrt(T[x]) for x in 'fys'])
G = np.real(np.einsum('aij,bij->ab', allY.conj(), allY))
P(f'  structures mutually orthogonal and orthonormal after 1/sqrt(T): max |G - 1| = {np.abs(G - np.eye(len(G))).max():.1e}')
# real dimension of Sym^2(16) = 272; ours 248 + 2 x 12 (LL and RR sextets) = 272
P(f'  real components: f {len(EF)} + y {len(EY)} + s {len(ES)} = {NSC}; + sextets 2 x 12 = {NSC + 24} (Sym^2(16): 272)')
# uniform coupling: S symmetric with Frobenius-canonical components -> c_x^2 T_x equal
P('  one U(16)-uniform Yukawa g psi^T S psi with canonical components of S: x = g/sqrt(T_x) per unit-trace component, '
  f'so c_f^2 : c_y^2 : c_s^2 = {1/T["f"]*T["y"]:.3f} : 1 : {1/T["s"]*T["y"]:.3f}; equal gamma = T_x c_x^2 -> Z ratio 1')

# ------------------------------------------------------------------ gauge content and b
CF4 = 15 / 8; CF2 = 3 / 4


def gauge_b():
    # real scalars: Delta_R (10,1,3), Delta_L (10,3,1), Phi (1,2,2), Sigma (15,2,2), X (6,1,1), all complex
    T4 = {'10': 3.0, '15': 4.0, '6': 1.0, '4': 0.5, '1': 0.0}; T2 = {'3': 2.0, '2': 0.5, '1': 0.0}
    cont = [('10', '1', '3'), ('10', '3', '1'), ('1', '2', '2'), ('15', '2', '2'), ('6', '1', '1')]
    dim4 = {'10': 10, '15': 15, '6': 6, '1': 1}; dim2 = {'3': 3, '2': 2, '1': 1}
    S4s = sum(2 * T4[a] * dim2[b] * dim2[c] for a, b, c in cont)
    SLs = sum(2 * T2[b] * dim4[a] * dim2[c] for a, b, c in cont)
    SRs = sum(2 * T2[c] * dim4[a] * dim2[b] for a, b, c in cont)
    SF4 = 3 * (0.5 * 2 + 0.5 * 2); SF2 = 3 * (0.5 * 4)          # Weyl, three families
    return {'4': 11 / 3 * 4 - 2 / 3 * SF4 - S4s / 6, 'L': 11 / 3 * 2 - 2 / 3 * SF2 - SLs / 6,
            'R': 11 / 3 * 2 - 2 / 3 * SF2 - SRs / 6}


B = gauge_b()
P(f'  gauge b (dg/dt = -b g^3/16pi^2): {B}  (engine: -1, -8.667, -8.667)')


def C2F(g):
    d = np.zeros(16)
    d[:8] = CF4 * g['4'] ** 2 + CF2 * g['L'] ** 2
    d[8:] = CF4 * g['4'] ** 2 + CF2 * g['R'] ** 2
    return np.diag(d)


NAMES = ('f', 'y', 's')
GRAM = {x: np.real(np.einsum('aij,aij->', STRUCT[x].conj(), STRUCT[x])) for x in NAMES}


def yuk_beta(g, fam):
    """16 pi^2 dx/dt for each family's (f, y, s); scalars indexed over all real components (one set of fields)."""
    Yf = [np.concatenate([cp[x] * STRUCT[x] for x in NAMES]) for cp in fam]     # (NSC, 16, 16) each
    Tab = sum(np.einsum('bij,aij->ab', Y.conj(), Y, optimize=True) for Y in Yf)  # Tr(Y^dag b Y^a), summed families
    Tab = 0.5 * (Tab + Tab.T).real                                                # Y2(S)_ab, kappa = 1/2 -> 2 kappa = 1
    C2 = C2F(g)
    out = []
    for cp, Y in zip(fam, Yf):
        Y2F = np.einsum('bji,bjk->ik', Y.conj(), Y, optimize=True)               # sum_b Y^dag b Y^b
        t1 = 0.5 * (np.einsum('ji,ajk->aik', Y2F, Y, optimize=True) + np.einsum('aij,jk->aik', Y, Y2F, optimize=True))
        Q = np.einsum('bij,bkl->ijkl', Y, Y, optimize=True)
        t2 = 2.0 * np.einsum('akj,ijkl->ail', Y.conj(), Q, optimize=True)        # Y^b Y^dag a Y^b
        t3 = np.einsum('ab,bij->aij', Tab, Y, optimize=True)
        t4 = -3.0 * (np.einsum('ij,ajk->aik', C2, Y, optimize=True) + np.einsum('aij,jk->aik', Y, C2, optimize=True))
        beta = t1 + t2 + t3 + t4
        d = {}; off = 0
        for x in NAMES:
            n = len(STRUCT[x]); bx = beta[off:off + n]; off += n
            d[x] = np.real(np.einsum('aij,aij->', STRUCT[x].conj(), bx)) / GRAM[x]
        out.append(d)
    return out


def pack(g, fam):
    return np.array([g['4'], g['L'], g['R']] + [fam[i][x] for i in range(3) for x in NAMES])


def unpack(v):
    g = {'4': v[0], 'L': v[1], 'R': v[2]}
    fam = [{x: v[3 + 3 * i + j] for j, x in enumerate(NAMES)} for i in range(3)]
    return g, fam


# speed: only family 3 has y, s; families 1, 2 have f only and f1, f2 << f3. Run full general formula anyway.
def rhs(t, v):
    g, fam = unpack(v)
    dfam = yuk_beta(g, fam)
    dg = {a: -B[a] * g[a] ** 3 / K16 for a in g}
    return pack(dg, [{x: d[x] / K16 for x in NAMES} for d in dfam])


def famfrom(fin, y3, s3):
    return [{'f': fin[i], 'y': y3 if i == 2 else 0.0, 's': s3 if i == 2 else 0.0} for i in range(3)]


def runup(fam0, top, mR=MR):
    return solve_ivp(rhs, (math.log(mR), math.log(top)), pack(G0, fam0), method='DOP853', rtol=1e-10, atol=1e-13,
                     dense_output=True)


# ------------------------------------------------------------------ C3-like validation against K1's stored mu_e values
k1 = json.loads((NOTES / 'gl_joint_nt4_2026-11-11' / 'gljn4' / 'out' / 'S2_c1_it1.json').read_text(encoding='utf-8'))
kf = k1['final']; mj = kf['majorana']; mue = float(kf['base']['GW']['mu_e'])
sv = runup(famfrom(k1['f_in'], kf['y'], kf['s']), mue)
g, fam = unpack(sv.sol(math.log(mue)))
dev = max(abs(fam[2]['f'] / mj['f_mu_e'][2] - 1), abs(fam[2]['y'] / mj['y_mu_e'] - 1), abs(fam[2]['s'] / mj['s_mu_e'] - 1),
          abs(g['R'] / mj['gR_mu_e'] - 1))
P(f'\n== Validation: K1 at mu_e {mue:.6e}: f3 {fam[2]["f"]:.9f} (rec {mj["f_mu_e"][2]:.9f}) y {fam[2]["y"]:.9f} '
  f'(rec {mj["y_mu_e"]:.9f}) s {fam[2]["s"]:.9f} (rec {mj["s_mu_e"]:.9f}) gR {g["R"]:.9f}; max rel dev {dev:.2e}')

# ------------------------------------------------------------------ H_b up-run
hb = json.loads((NOTES / 'benchmark_sextet_bs_2026-11-25' / 'working' / 'out' / 'S2H_H_b.json').read_text(encoding='utf-8'))
LB = float(hb['Lb']); FIN = hb['f_in']; Y3 = hb['s2']['final']['y']; S3 = hb['s2']['final']['s']
# gauge Landau pole of SU(2) (one loop) above m_R
tp = math.log(MR) + K16 / (2 * -B['L']) / G0['L'] ** 2
P(f'\nSU(2)_L,R one-loop Landau pole at {math.exp(tp):.3e} GeV ({tp - math.log(LB):.2f} e-folds above Lambda_b)')
TOPRUN = math.exp(tp - 0.05)
su = runup(famfrom(FIN, Y3, S3), TOPRUN)
P(f'run status {su.status}, max |coupling| {np.abs(su.y).max():.3f}')

T_ = T


def gam(fam):
    return {'D': T_['f'] * sum(c['f'] ** 2 for c in fam), 'P': T_['y'] * sum(c['y'] ** 2 for c in fam),
            'S': T_['s'] * sum(c['s'] ** 2 for c in fam)}


rows = {}
P('\n== Check 3: couplings (own running) ==')
for name, mu in (('m_R', MR), ('Lambda_b', LB), ('M_Pl', MPL)):
    g, fam = unpack(su.sol(math.log(mu)))
    gm = gam(fam)
    rows[name] = dict(g=g, fam=fam, gam=gm)
    P(f'  {name:9s} g4 {g["4"]:.5f} gL {g["L"]:.5f} | f3 {fam[2]["f"]:.6f} y3 {fam[2]["y"]:.6f} s3 {fam[2]["s"]:.7f} | '
      f'gamma D {gm["D"]:.5e} P {gm["P"]:.5e} S {gm["S"]:.5e}')

V = {}
for k, r in (('V1', 'm_R'), ('V2', 'Lambda_b')):
    gm = rows[r]['gam']; V[k] = ((gm['D'] / gm['P']) ** 2, (gm['D'] / gm['S']) ** 2)
ts = np.linspace(math.log(LB), math.log(MPL), 4001)
Gt = np.array([[gam(unpack(su.sol(t))[1])[k] for k in 'DPS'] for t in ts])
Iw = np.trapezoid(Gt, ts, axis=0)
V['V3'] = ((Iw[0] / Iw[1]) ** 2, (Iw[0] / Iw[2]) ** 2)
for k, r in (('V4', 'm_R'), ('V5', 'Lambda_b')):
    gm = rows[r]['gam']; V[k] = ((gm['P'] / gm['D']) ** 2, (gm['S'] / gm['D']) ** 2)
gl = rows['Lambda_b']['gam']
Z10 = 8 * gl['P'] / 20; Z126 = (120 * gl['D'] + 120 * gl['S']) / 252
V['V6'] = ((Z126 / Z10) ** 2, 1.0)
gL = rows['Lambda_b']['g']
C2s = {'D': (4.5, 0.0, 2.0), 'P': (0.0, 0.75, 0.75), 'S': (4.0, 0.75, 0.75)}   # own: C2(10)=9/2, C2(15)=4, C2(3)=2
Zg = {k: c[0] * gL['4'] ** 2 + c[1] * gL['L'] ** 2 + c[2] * gL['R'] ** 2 for k, c in C2s.items()}
V['V7'] = ((Zg['D'] / Zg['P']) ** 2, (Zg['D'] / Zg['S']) ** 2)
V['V8'] = ((Zg['P'] / Zg['D']) ** 2, (Zg['S'] / Zg['D']) ** 2)
P('\n  candidates (pF/lN, pS/lN):')
for k, v in V.items():
    P(f'    {k}: {v[0]:.6g}  {v[1]:.6g}')
P(f'  V1*V4 = {V["V1"][0] * V["V4"][0]:.12f}, V2*V5 = {V["V2"][0] * V["V5"][0]:.12f} (reciprocal by construction)')

# scale dependence of B-a
ts2 = np.linspace(math.log(MR), math.log(MPL), 9)
P('  B-a pF/lN along the run: ' + ', '.join(f'{math.exp(t):.2e}:{(gam(unpack(su.sol(t))[1])["D"] / gam(unpack(su.sol(t))[1])["P"]) ** 2:.5f}' for t in ts2))

# ------------------------------------------------------------------ B-b invariant check
P('\n== B-b invariant: d ln(f3^2/y3^2)/dt vs 2(gamma_D - gamma_P)/16pi^2 (fermion-loop scalar part only) ==')
for name in ('m_R', 'Lambda_b'):
    g, fam = rows[name]['g'], rows[name]['fam']
    d = yuk_beta(g, fam)[2]
    lhs = 2 * (d['f'] / fam[2]['f'] - d['y'] / fam[2]['y'])
    rhs_ = 2 * (rows[name]['gam']['D'] - rows[name]['gam']['P'])
    P(f'  {name}: 16pi^2 dln(f^2/y^2)/dt = {lhs:.6f}; 2(gD - gP) = {rhs_:.6f}; residual (vertex + leg terms) {lhs - rhs_:.3e}')
    # break-down: per-term
lnr = lambda t: math.log((unpack(su.sol(t))[1][2]['f'] / unpack(su.sol(t))[1][2]['y']) ** 2)
tt = np.linspace(math.log(MR), math.log(LB), 2001)
Gd = np.array([gam(unpack(su.sol(t))[1]) for t in tt], dtype=object)
intd = np.trapezoid([2 * (x['D'] - x['P']) / K16 for x in Gd], tt)
P(f'  integrated m_R -> Lambda_b: d ln(f3^2/y3^2) = {lnr(math.log(LB)) - lnr(math.log(MR)):.5f}; 2 int(gD - gP)/16pi^2 = {intd:.5f}')

# ------------------------------------------------------------------ check 4: induced fractions and logs
P('\n== Check 4: induction ==')
Lw = math.log(MPL / LB)
for k in 'DPS':
    gk = gl[k]
    frac = 2 * gk * Lw / K16
    Lfull = K16 / (2 * gk)
    # RG-improved (fermion part, running couplings): Z(LB)/Z(UV) = exp(2 int gamma dt / 16pi^2); fraction induced
    i_w = 2 * np.trapezoid(Gt[:, 'DPS'.index(k)], ts) / K16
    P(f'  {k}: leading-log dZ/Z over {Lw:.3f} e-folds = {frac:.4g}; L_full = {Lfull:.4g} e-folds; '
      f'with running couplings 2 int gamma/16pi^2 = {i_w:.4g}')
# up to the SU(2) Landau pole
ts3 = np.linspace(math.log(LB), math.log(TOPRUN), 6001)
Gt3 = np.array([[gam(unpack(su.sol(t))[1])[k] for k in 'DPS'] for t in ts3])
I3 = 2 * np.trapezoid(Gt3, ts3, axis=0) / K16
P(f'  up to the SU(2) Landau pole ({ts3[-1] - ts3[0]:.2f} e-folds): 2 int gamma/16pi^2 = D {I3[0]:.4g}, P {I3[1]:.4g}, '
  f'S {I3[2]:.4g}  (full induction needs 1)')
g_top, fam_top = unpack(su.sol(ts3[-1]))
P(f'  couplings near the pole: gL {g_top["L"]:.3f}, f3 {fam_top[2]["f"]:.4f}, y3 {fam_top[2]["y"]:.4f}')
# compositeness-consistent canonical Yukawas for a cutoff at M_Pl (leading log): T x^2 = 16pi^2/(2 L)
P(f'  full induction at M_Pl (leading log) would need T_x sum x^2 = 16pi^2/(2 x {Lw:.2f}) = {K16 / (2 * Lw):.3f}: '
  f'y3 = {math.sqrt(K16 / (2 * Lw) / T["y"]):.3f}, f3 = {math.sqrt(K16 / (2 * Lw) / T["f"]):.3f}, s3 = '
  f'{math.sqrt(K16 / (2 * Lw) / T["s"]):.3f} (K1 at Lambda_b: {rows["Lambda_b"]["fam"][2]["y"]:.3f}, '
  f'{rows["Lambda_b"]["fam"][2]["f"]:.3f}, {rows["Lambda_b"]["fam"][2]["s"]:.4f})')

# ------------------------------------------------------------------ C1 / W: wave-function-only running from a uniform Z at M_Pl
P('\n== C1 (wave-function running from Z10 = Z126 at M_Pl), gauge dependence: gamma = gamma_Y + (xi - 3) sum C2 g^2 ==')
GG = np.array([[sum(c * gv ** 2 for c, gv in zip(C2s[k], (gg['4'], gg['L'], gg['R']))) for k in 'DPS']
               for gg in (unpack(su.sol(t))[0] for t in ts)])
IG = np.trapezoid(GG, ts, axis=0); IY = np.trapezoid(Gt, ts, axis=0)
for xi in (0.0, 1.0, 3.0, 5.0):
    I = IY + (xi - 3.0) * IG
    # Z_x(Lambda_b)/Z_x(M_Pl) = exp(-2 int_{LB}^{MPl} gamma dt /16pi^2)?  Z grows towards the IR with positive gamma:
    # d ln Z/d ln mu = -2 gamma  ->  ln Z(LB) - ln Z(MPl) = +2 int gamma dt / 16pi^2
    lnZ = 2 * I / K16
    pF = math.exp(2 * (lnZ[0] - lnZ[1])); pS = math.exp(2 * (lnZ[0] - lnZ[2]))
    P(f'  xi = {xi}: Z126/Z10 = {math.exp(lnZ[0] - lnZ[1]):.4f} -> pF/lN = {pF:.4f}; Z_D/Z_S -> pS/lN = {pS:.4f}')

# ------------------------------------------------------------------ check 5: box
P('\n== Check 5: fermion box (own matrices) at Lambda_b couplings ==')
fl = rows['Lambda_b']['fam']


def Mfam(cp, comp):
    return sum(cp[x] * sum(c * STRUCT[x][i] for i, c in comp.get(x, {}).items()) for x in NAMES)


def unit_dir(x, mats):
    # mats: list of (real component index, coefficient); normalise to unit real norm
    v = np.array([c for _, c in mats]); v = v / np.linalg.norm(v)
    return {x: {i: c for (i, _), c in zip(mats, v)}}


# D5_R: Delta_R component along e4 e4 (colour 4 = lepton) x the nu^c nu^c isospin entry; index in EF list
def trip_index(A_ij, B_ij, block):
    a = [(i, j) for i in range(4) for j in range(i, 4)].index(A_ij)
    b = [(i, j) for i in range(2) for j in range(i, 2)].index(B_ij)
    k = a * 3 + b
    base = 0 if block == 'L' else 60
    return base + 2 * k        # real part


d5 = unit_dir('f', [(trip_index((3, 3), (0, 0), 'R'), 1.0)])
s8 = unit_dir('f', [(trip_index((c, c), (0, 0), 'R'), 1.0) for c in range(4)] +
              [(trip_index((c, c), (1, 1), 'R'), 1.0) for c in range(4)])
phu = unit_dir('y', [(0, 1.0)])
box = {}
for nm, dct in (('D5_R', d5), ('S8_R', s8), ('Phi_up', phu)):
    tot = 0.0
    for cp in fl:
        M = Mfam(cp, dct)
        H = M @ M.conj().T
        tot += np.real(np.trace(H @ H))
    box[nm] = tot / K16
P(f'  box rate per e-fold (per unit norm^4): {box}')
LD = K16 / (2 * gl['D'])
P(f'  at full induction of Delta (L = {LD:.1f}): V_box(D5_R) = {LD * box["D5_R"]:.5f}; / (lN/4 = 0.25) = '
  f'{LD * box["D5_R"] / 0.25:.4f}; analytic f3^2 (one family) = {fl[2]["f"] ** 2:.4f}; D5/S8 = {box["D5_R"] / box["S8_R"]:.3f}; '
  f'Phi_up/D5 = {box["Phi_up"] / box["D5_R"]:.2f}')
# PQ-type check: overall rephasing of every complex scalar (z -> e^{i a} z) leaves Tr(MM^dag)^2 invariant in our convention
rng = np.random.default_rng(3)
cfg = {x: {i: rng.normal() for i in range(len(STRUCT[x]))} for x in NAMES}
M0 = Mfam(fl[2], cfg); al = 0.7
M1 = M0 * np.exp(1j * al)   # all fields linear in z here -> M -> e^{ia} M
P(f'  overall scalar rephasing: Tr(MM+)^2 change {abs(np.trace((M1@M1.conj().T)@(M1@M1.conj().T)) - np.trace((M0@M0.conj().T)@(M0@M0.conj().T))):.1e}')

# ------------------------------------------------------------------ look-elsewhere
pv = np.array([V[k][0] for k in V])
span = math.log(pv.max() / pv.min())
p = math.log(0.33 / 0.18) / span
P(f'\n== Look-elsewhere: span ln {span:.3f}, p per value {p:.4f}, expected {8 * p:.3f}; hits '
  f'{int(((pv >= 0.18) & (pv <= 0.33)).sum())}; FLAGS hits {int(((pv >= 0.14) & (pv <= 0.44)).sum())}')
P('equal-gamma at Lambda_b:', gl['P'] / gl['D'], gl['S'] / gl['D'], gl['D'] / gL['4'] ** 2)
P('done')

# ------------------------------------------------------------------ addendum: lambda-linear (Landau-gamma) flow vs top scale
P('\n== Addendum: lambda-linear part of the quartic flow (= Landau-gauge gamma) from a featureless square at mu_top ==')
for top in (1.0e18, MPL, 1.22e19):
    tt4 = np.linspace(math.log(LB), math.log(top), 3001)
    GY = np.array([[gam(unpack(su.sol(t))[1])[k] for k in 'DPS'] for t in tt4])
    GGa = np.array([[sum(c * gv ** 2 for c, gv in zip(C2s[k], (gg['4'], gg['L'], gg['R']))) for k in 'DPS']
                    for gg in (unpack(su.sol(t))[0] for t in tt4)])
    lnZ = 2 * (np.trapezoid(GY, tt4, axis=0) - 3 * np.trapezoid(GGa, tt4, axis=0)) / K16
    P(f'  mu_top {top:.3e} ({math.log(top / LB):.2f} e-folds): pF/lN {math.exp(2 * (lnZ[0] - lnZ[1])):.4f}, '
      f'pS/lN {math.exp(2 * (lnZ[0] - lnZ[2])):.4f}')
P('done addendum')

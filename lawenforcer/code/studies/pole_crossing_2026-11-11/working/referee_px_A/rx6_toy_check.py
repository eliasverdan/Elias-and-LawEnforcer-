"""Referee A, check 4a: the draft's toy (working/toy/px_toy.py) against own group theory. No record code imported.
Own generators of SU(4) x SU(2)_L x SU(2)_R on Delta_R (10,1,3), Delta_L (10,3,1), Phi (1,2,2), Sigma (15,2,2),
realified. Checked:
 (a) dimensions, Casimirs, Dynkin indices, one-loop gauge b coefficients;
 (b) the average of Tr M_V^4 over the unit sphere of all real fields (exact formula and Monte Carlo) against the
     toy's closed formula; the block averages as well;
 (c) Tr M_V^4 on D5 against the toy's (6 g2^4 + 15 g4^4 + 12 g4^2 g2^2)/4;
 (d) the toy's Riccati coefficients (normalisations);
 (e) the toy's four runs, reproduced with an independent integration;
 (f) the toy's control (an exact B1 start at the pole): what the toy leaves out, estimated with the block model of
     rx_lib fed with the block-averaged gauge sources and anomalous dimensions computed here (B1 starts only).
"""
import math, itertools, sys
import numpy as np
from scipy.integrate import solve_ivp
import rx_lib as rx

PI = math.pi; K16 = 16 * PI * PI
np.set_printoptions(precision=5, linewidth=160)
rng = np.random.default_rng(7)


# ------------------------------------------------------------------------------------------- generators
def su_n(n):
    """Hermitian generators with tr(T_A T_B) = delta/2."""
    gens = []
    for i in range(n):
        for j in range(i + 1, n):
            S = np.zeros((n, n), complex); S[i, j] = S[j, i] = 0.5; gens.append(S)
            A = np.zeros((n, n), complex); A[i, j] = -0.5j; A[j, i] = 0.5j; gens.append(A)
    for k in range(1, n):
        Dg = np.zeros((n, n), complex)
        for i in range(k):
            Dg[i, i] = 1
        Dg[k, k] = -k
        gens.append(Dg / math.sqrt(2 * k * (k + 1)))
    return gens


T4 = su_n(4); T2 = su_n(2)


def sym2_rep(Ts, n):
    """generators on Sym^2(C^n): S -> T S + S T^T, in an orthonormal basis of symmetric matrices."""
    basis = []
    for i in range(n):
        for j in range(i, n):
            Bm = np.zeros((n, n), complex)
            if i == j:
                Bm[i, i] = 1
            else:
                Bm[i, j] = Bm[j, i] = 1 / math.sqrt(2)
            basis.append(Bm)
    d = len(basis)
    out = []
    for T in Ts:
        Dm = np.zeros((d, d), complex)
        for l, Bl in enumerate(basis):
            X = T @ Bl + Bl @ T.T
            for k, Bk in enumerate(basis):
                Dm[k, l] = np.vdot(Bk, X)
        out.append(Dm)
    return out, basis


def adj_rep(Ts):
    """adjoint: X -> [T, X], in the orthonormal basis sqrt2 T_A."""
    d = len(Ts); basis = [math.sqrt(2) * T for T in Ts]
    out = []
    for T in Ts:
        Dm = np.zeros((d, d), complex)
        for l, Bl in enumerate(basis):
            X = T @ Bl - Bl @ T
            for k, Bk in enumerate(basis):
                Dm[k, l] = np.vdot(Bk, X)
        out.append(Dm)
    return out, basis


def kron3(a, b, c):
    return np.kron(np.kron(a, b), c)


D10, B10 = sym2_rep(T4, 4); D3, B3 = sym2_rep(T2, 2); D15, B15 = adj_rep(T4)
I10 = np.eye(10); I3 = np.eye(3); I2 = np.eye(2); I15 = np.eye(15); I1 = np.eye(1)
Tbar2 = [-T.conj() for T in T2]                          # the conjugate doublet (Phi -> U_L Phi U_R^dag)


def field(name):
    """complex generators (15 + 3 + 3) of one multiplet: list of (factor, matrix)."""
    g = []
    if name == 'DR':        # (10, 1, 3)
        g += [('4', np.kron(D, I3)) for D in D10] + [('L', np.zeros((30, 30), complex))] * 3 + [('R', np.kron(I10, D)) for D in D3]
    elif name == 'DL':      # (10, 3, 1)
        g += [('4', np.kron(D, I3)) for D in D10] + [('L', np.kron(I10, D)) for D in D3] + [('R', np.zeros((30, 30), complex))] * 3
    elif name == 'Phi':     # (1, 2, 2): vec index (alpha, a)
        g += [('4', np.zeros((4, 4), complex))] * 15 + [('L', np.kron(T, I2)) for T in T2] + [('R', np.kron(I2, T)) for T in Tbar2]
    elif name == 'Sig':     # (15, 2, 2)
        g += [('4', kron3(D, I2, I2)) for D in D15] + [('L', kron3(I15, T, I2)) for T in T2] + [('R', kron3(I15, I2, T)) for T in Tbar2]
    return g


def realify(T):
    """delta z = i T z, z = (x + i y)/sqrt2 -> real antisymmetric generator on (x, y)."""
    A = T.real; Bm = T.imag
    return np.block([[-Bm, -A], [A, -Bm]])


def content(names):
    gens = [field(nm) for nm in names]
    dims = [2 * g[0][1].shape[0] for g in gens]
    off = np.concatenate([[0], np.cumsum(dims)]); n = off[-1]
    t = np.zeros((21, n, n)); fac = []
    for A in range(21):
        fac.append(gens[0][A][0])
        for k, g in enumerate(gens):
            t[A, off[k]:off[k + 1], off[k]:off[k + 1]] = realify(g[A][1])
    assert np.allclose(t, -t.transpose(0, 2, 1))
    return dict(names=names, t=t, fac=np.array(fac), dims=dims, off=off, n=int(n), gens=gens)


def casimirs(C):
    out = {}
    for k, nm in enumerate(C['names']):
        sl = slice(C['off'][k], C['off'][k + 1])
        for f in '4LR':
            sel = C['fac'] == f
            Cm = -np.einsum('Aab,Abc->ac', C['t'][sel][:, sl, sl], C['t'][sel][:, sl, sl])
            assert np.allclose(Cm, Cm[0, 0] * np.eye(Cm.shape[0]), atol=1e-10)
            out[(nm, f)] = float(Cm[0, 0])
    return out


def trMV4(C, phi, g2):
    """Tr M_V^4 = sum_AB (g_A g_B (t_A phi).(t_B phi))^2; g2 = dict factor -> g^2."""
    gv = np.array([math.sqrt(g2[f]) for f in C['fac']])
    U = (C['t'] @ phi) * gv[:, None]
    M = U @ U.T
    return float(np.sum(M * M)), M


def sphere_avg_exact(C, g2, blocks=None):
    """exact average of Tr M_V^4 over the unit sphere of all fields, and the block matrix of sources:
    with F = sum_AB g_A^2 g_B^2 (phi^T X_AB phi)^2, X_AB = sym(t_A^T t_B): Delta_a Delta_b F = 8 [tr_a X tr_b X + 2 |X_ab|^2]."""
    t = C['t']; n = C['n']; off = C['off']; nb = len(C['names'])
    gv2 = np.array([g2[f] for f in C['fac']])
    tot = 0.0; DD = np.zeros((nb, nb))
    for A in range(21):
        for Bq in range(21):
            X = t[A].T @ t[Bq]; X = 0.5 * (X + X.T)
            wgt = gv2[A] * gv2[Bq]
            tot += wgt * (np.trace(X) ** 2 + 2 * np.sum(X * X))
            for a in range(nb):
                sa = slice(off[a], off[a + 1])
                for b in range(nb):
                    sb = slice(off[b], off[b + 1])
                    DD[a, b] += wgt * 8 * (np.trace(X[sa, sa]) * np.trace(X[sb, sb]) + 2 * np.sum(X[sa, sb] ** 2))
    avg = tot / (n * (n + 2))
    # block sources: 16 pi^2 dLam_ab/dt contains S_ab = Lam_ab[(3/2) F]
    S = np.zeros((nb, nb))
    for a in range(nb):
        for b in range(nb):
            na, nb_ = C['dims'][a], C['dims'][b]
            S[a, b] = 1.5 * DD[a, b] / (2 * na * (na + 2) if a == b else 2 * na * nb_)
    return avg, S


# ------------------------------------------------------------------------------------------- (a)
print('(a) group data')
CA = content(['DR', 'DL', 'Phi']); CB = content(['DR', 'DL', 'Phi', 'Sig'])
for C, lab in ((CA, 'content A'), (CB, 'content B')):
    cas = casimirs(C)
    print(f'   {lab}: n = {C["n"]} real fields; blocks {dict(zip(C["names"], C["dims"]))}')
    for nm in C['names']:
        print(f'     C2({nm}) = (SU4 {cas[(nm, "4")]:.4f}, L {cas[(nm, "L")]:.4f}, R {cas[(nm, "R")]:.4f})')
    b = {}
    for f, CG in (('4', 4.0), ('L', 2.0), ('R', 2.0)):
        sel = C['fac'] == f
        S2S = -np.trace(np.einsum('Aab,Abc->ac', C['t'][sel], C['t'][sel])) / sel.sum()     # real scalars
        b[f] = -11 / 3 * CG + 2 / 3 * 6.0 + 1 / 6 * S2S
    print(f'     b (d alpha^-1/d ln mu = -b/2pi): SU4 {b["4"]:+.4f}, L {b["L"]:+.4f}, R {b["R"]:+.4f}'
          f'   [toy: {"-4.667, 3.667" if C is CA else "0.667, 8.667"} for (4, R)]')

# ------------------------------------------------------------------------------------------- (b), (c)
def toy_avg(with_sigma, g4sq, g2sq):
    """the toy's avg_trMV4, copied formula (hand-entered Casimirs and indices)."""
    C4 = {'10': 4.5, '15': 4.0, '1': 0.0}; T4_ = {'10': 3.0, '15': 4.0, '1': 0.0}; D4 = {'10': 10, '15': 15, '1': 1}
    C2 = {1: 0.0, 2: 0.75, 3: 2.0}; T2_ = {1: 0.0, 2: 0.5, 3: 2.0}
    f = [('10', 1, 3), ('10', 3, 1), ('1', 2, 2)] + ([('15', 2, 2)] if with_sigma else [])
    N = 0; I = dict.fromkeys('4LR', 0.0); sC2 = dict.fromkeys('4LR', 0.0); sC = dict.fromkeys('4LR', 0.0)
    cross = {'4L': 0.0, '4R': 0.0, 'LR': 0.0}
    for (r4, dl, dr) in f:
        d = 2 * D4[r4] * dl * dr; N += d
        c = {'4': C4[r4], 'L': C2[dl], 'R': C2[dr]}
        idx = {'4': T4_[r4] * dl * dr, 'L': T2_[dl] * D4[r4] * dr, 'R': T2_[dr] * D4[r4] * dl}
        for k in '4LR':
            I[k] += 2 * idx[k]; sC2[k] += d * c[k] ** 2; sC[k] += d * c[k]
        cross['4L'] += d * c['4'] * c['L']; cross['4R'] += d * c['4'] * c['R']; cross['LR'] += d * c['L'] * c['R']
    gs = {'4': g4sq, 'L': g2sq, 'R': g2sq}; CG = {'4': 4.0, 'L': 2.0, 'R': 2.0}; dimG = {'4': 15, 'L': 3, 'R': 3}
    tot = sum(gs[k] ** 2 * (dimG[k] * I[k] ** 2 + 2 * (sC2[k] - 0.25 * CG[k] * sC[k])) for k in '4LR')
    tot += 4 * cross['4L'] * gs['4'] * gs['L'] + 4 * cross['4R'] * gs['4'] * gs['R'] + 4 * cross['LR'] * gs['L'] * gs['R']
    return tot / (N * (N + 2)), N, sC


print('\n(b) the sphere average of Tr M_V^4 and (c) its value on D5')
SRC = {}
for C, lab, ws in ((CA, 'content A', False), (CB, 'content B', True)):
    for g4sq, g2sq in ((1.0, 1.0), (0.30, 0.35), (0.27, 0.341)):
        g2 = {'4': g4sq, 'L': g2sq, 'R': g2sq}
        ex, S = sphere_avg_exact(C, g2)
        ty, N, sC = toy_avg(ws, g4sq, g2sq)
        mc = np.mean([trMV4(C, v / np.linalg.norm(v), g2)[0] for v in rng.normal(size=(4000, C['n']))])
        print(f'   {lab}, g4^2 = {g4sq}, g2^2 = {g2sq}: exact {ex:.6f}, toy formula {ty:.6f} (ratio {ty / ex:.6f}), Monte Carlo {mc:.4f}')
        SRC[(lab, g4sq, g2sq)] = S
    # D5: Delta_R = (colour 4, isospin 1)^2, unit real norm
    k10 = [k for k, Bm in enumerate(B10) if abs(Bm[3, 3]) > 0.5][0]
    k3 = [k for k, Bm in enumerate(B3) if abs(Bm[0, 0]) > 0.5][0]
    phi = np.zeros(C['n']); phi[k10 * 3 + k3] = 1.0          # x-part of z_(44,11) in block DR (offset 0)
    for g4sq, g2sq in ((1.0, 1.0), (0.27, 0.341)):
        g2 = {'4': g4sq, 'L': g2sq, 'R': g2sq}
        val, M = trMV4(C, phi, g2)
        ev = np.linalg.eigvalsh(M); ev = ev[ev > 1e-12]
        toy = (6 * g2sq ** 2 + 15 * g4sq ** 2 + 12 * g4sq * g2sq) / 4
        print(f'   {lab}: Tr M_V^4 on D5 at (g4^2, g2^2) = ({g4sq}, {g2sq}): {val:.6f}; toy formula {toy:.6f}; '
              f'vector masses^2 (per unit field): {np.round(np.sort(ev), 5)} ({len(ev)} massive)')

# ------------------------------------------------------------------------------------------- (d)
print('\n(d) the toy\'s Riccati coefficients, singlet channel V = (lam/4)(phi.phi)^2:')
print('   16pi^2 dlam/dt = 2(n+8) lam^2 + 4 gam_avg lam + 6 <Tr M_V^4>:  b = (n+8)/(8pi^2), s = 3 <.>/(8pi^2), d = 4 gam_avg/(16pi^2)')
for C, lab, ws in ((CA, 'A', False), (CB, 'B', True)):
    cas = casimirs(C); n = C['n']
    g2 = {'4': 0.27, 'L': 0.341, 'R': 0.341}
    gam = {nm: -3 * sum(g2[f] * cas[(nm, f)] for f in '4LR') for nm in C['names']}
    gavg = sum(gam[nm] * d for nm, d in zip(C['names'], C['dims'])) / n
    ty, N, sC = toy_avg(ws, 0.27, 0.341)
    d_toy = -(3 / (4 * PI ** 2)) * (0.27 * sC['4'] / N + 0.341 * (sC['L'] + sC['R']) / N)
    print(f'   content {lab}: gam per block {dict((k, round(v, 4)) for k, v in gam.items())}; d = 4 gam_avg/16pi^2 = {4 * gavg / K16:.6f}; toy d = {d_toy:.6f}')
    print(f'      [the toy uses the dimension-weighted average; the decuplets alone have 4 gam/16pi^2 = {4 * gam["DR"] / K16:.4f}]')

# ------------------------------------------------------------------------------------------- (e)
print('\n(e) the toy\'s four runs, independent integration (same inputs: alpha^-1(4.5e13) = 38.5, 43.2; one-loop b)')
MBAR, MPL, M_R = 2.435e18, 1.2209e19, 4.5e13


def toy_run(C, ws, ktr, variant='toy'):
    cas = casimirs(C); n = C['n']
    b4 = {False: -14 / 3, True: 2 / 3}[ws]; bR = {False: 11 / 3, True: 26 / 3}[ws]
    def g2(mu):
        L = math.log(mu / M_R)
        return 4 * PI / (38.5 - b4 / (2 * PI) * L), 4 * PI / (43.2 - bR / (2 * PI) * L)
    bcoef = (n + 8) / (8 * PI ** 2)
    def coef(t):
        g4sq, g2sq = g2(ktr * math.exp(t))
        gg = {'4': g4sq, 'L': g2sq, 'R': g2sq}
        av, _, _ = toy_avg(ws, g4sq, g2sq)
        gam = {nm: -3 * sum(gg[f] * cas[(nm, f)] for f in '4LR') for nm in C['names']}
        gavg = sum(gam[nm] * d for nm, d in zip(C['names'], C['dims'])) / n
        d5 = (6 * g2sq ** 2 + 15 * g4sq ** 2 + 12 * g4sq * g2sq) / 4
        return 6 * av / K16, 4 * gavg / K16, 1.5 * (d5 - av) / K16, 4 * gam['DR'] / K16
    # linearised Riccati through the pole, plus the D5 excess c (V units)
    def rhs(t, u):
        y, yp, c = u
        s, d, ds, dD = coef(t)
        return [yp, d * yp - bcoef * s * y, ds]
    ev = lambda t, u: u[0]
    sol = solve_ivp(rhs, (0, -40), [1.0, 0.0, 0.0], method='DOP853', rtol=1e-12, atol=1e-15, dense_output=True, events=ev)
    tpole = sol.t_events[0][0]
    lam = lambda t: -sol.sol(t)[1] / (bcoef * sol.sol(t)[0])
    f = lambda t: lam(t) / 4 + sol.sol(t)[2]
    ts = np.linspace(tpole - 1e-6, tpole - 12, 24000)
    tw = None
    for a, b_ in zip(ts[:-1], ts[1:]):
        if f(a) > 0 >= f(b_):
            for _ in range(60):
                m = 0.5 * (a + b_)
                if f(m) > 0: a = m
                else: b_ = m
            tw = b_; break
    return tpole, tw, lam(tw) if tw else None


for C, ws, lab in ((CB, True, 'B'), (CA, False, 'A')):
    for ktr, kl in ((MBAR, 'reduced Planck'), (MPL, 'Planck')):
        tp, tw, lw = toy_run(C, ws, ktr)
        print(f'   content {lab}, start at the {kl} mass: pole after {-tp:.2f} e-folds at {ktr * math.exp(tp):.3e} GeV; D5 flat a further '
              f'{tp - tw:.2f} e-folds below, at {ktr * math.exp(tw):.3e} GeV ({ktr * math.exp(tw) / 4.5e13:.2f} x 4.5e13), lam_N there {lw:.3f}')
print('   [toy output: B 7.19, 1.844e15, 1.34, 4.851e14 (10.78 x); B 6.95, 1.174e16, 1.29, 3.234e15; A 9.91, 1.211e14, 2.61, 8.938e12 (0.20 x);')
print('    A 9.97, 5.713e14, 2.63, 4.121e13 (0.92 x)]')

# ------------------------------------------------------------------------------------------- (f)
print('\n(f) the toy\'s control: an exact B1 start at the pole, Lambda_b / mu*(D5 flat).')
print('   toy: 45.5 (B, start at the reduced Planck mass), 331 (A). Record: Lambda_b/M_WR = 27-29 (GL-S E2) and 28.9-33.7 (GL-W) for B,')
print('   163-201 for A (GL-C); B1T K-0: mu* = 5.32e13 GeV at Lambda_b = 1e16 GeV for A, i.e. Lambda_b/mu* = 188.')
print('   The record\'s ratio is to M_WR, the toy\'s to mu*. GL-W R9: mu* = 1.22-1.23 m_R at the centres, where M_WR is about 1.37 m_R:')
print('   M_WR/mu* is about 1.1, so the toy should be compared with about 32-37 (B) and 180-220 (A).')


def b1_control(C, lab, Lb, variant):
    """block model: blocks of the content, cubic 'axis' coupling in DR and DL as the D5 excess. B1 start lam_N = 1e4.
    variant: 'full' = block sources + block anomalous dimensions + D5 excess with its scalar-loop and gamma terms;
             'toy'  = singlet source and averaged gamma on every block entry, D5 excess source only (no feedback)."""
    cas = casimirs(C); nbk = len(C['names']); dims = C['dims']; n = C['n']
    ws = nbk == 4
    b4 = {False: -14 / 3, True: 2 / 3}[ws]; bR = {False: 11 / 3, True: 26 / 3}[ws]
    t_b = math.log(Lb)
    def g2(t):
        L = t - math.log(M_R)
        return 4 * PI / (38.5 - b4 / (2 * PI) * L), 4 * PI / (43.2 - bR / (2 * PI) * L)
    # sources are quadratic forms in (g4^2, g2^2): tabulate S = g4^4 S44 + g2^4 S22 + g4^2 g2^2 S42
    S44 = sphere_avg_exact(C, {'4': 1.0, 'L': 0.0, 'R': 0.0})
    S22 = sphere_avg_exact(C, {'4': 0.0, 'L': 1.0, 'R': 1.0})
    S11 = sphere_avg_exact(C, {'4': 1.0, 'L': 1.0, 'R': 1.0})
    av44, av22, av42 = S44[0], S22[0], S11[0] - S44[0] - S22[0]
    B44, B22, B42 = S44[1], S22[1], S11[1] - S44[1] - S22[1]

    class M(rx.BlockModel):
        def rhs(self, t, c):
            g4sq, g2sq = g2(t)
            gg = {'4': g4sq, 'L': g2sq, 'R': g2sq}
            gam = np.array([-3 * sum(gg[f] * cas[(nm, f)] for f in '4LR') for nm in C['names']])
            d5 = (6 * g2sq ** 2 + 15 * g4sq ** 2 + 12 * g4sq * g2sq) / 4
            if variant == 'full':
                self.S = g4sq ** 2 * B44 + g2sq ** 2 * B22 + g4sq * g2sq * B42
                self.gam = gam
                sg = 6 * d5 - self.S[0, 0]
                self.Sg = np.array([sg, sg]) / (1 - 3 / (dims[0] + 2))
                return rx.BlockModel.rhs(self, t, c)
            # 'toy': singlet channel only for the norm; the excess is driven by its source alone
            av = g4sq ** 2 * av44 + g2sq ** 2 * av22 + g4sq * g2sq * av42
            Lam, g = self.unpack(np.asarray(c))
            lam = Lam[0, 0]
            gavg = float(gam @ np.array(dims)) / n
            dl = 2 * (n + 8) * lam * lam + 4 * gavg * lam + 6 * av
            dL = np.full((self.K, self.K), dl, dtype=Lam.dtype)
            dg = np.zeros(self.K, dtype=Lam.dtype); dg[0] = dg[1] = 6 * (d5 - av)
            return self.pack(dL, dg) / K16
    m = M(dims, np.zeros((nbk, nbk)), cubic=[0, 1])
    c0 = 1e4 * m.cN()
    def ev(t, c):
        Lam, g = m.unpack(np.asarray(c)); return (Lam[0, 0] + g[0]).real
    ev.terminal = True; ev.direction = -1
    sol = solve_ivp(m.rhs, (t_b, t_b - 12), c0, method='LSODA', rtol=1e-10, atol=1e-13, events=ev)
    if not len(sol.t_events[0]):
        return None
    return math.exp(t_b - sol.t_events[0][0])


for C, lab, Lbs in ((CA, 'A', (1.0e16, 1.2e14)), (CB, 'B', (2.0e15, 1.84e15))):
    for Lb in Lbs:
        r_toy = b1_control(C, lab, Lb, 'toy'); r_full = b1_control(C, lab, Lb, 'full')
        print(f'   content {lab}, B1 start (lam_N = 1e4) at {Lb:.2e} GeV: Lambda_b/mu* = {r_toy:.1f} (the toy\'s approximations, block code), '
              f'{r_full:.1f} (block sources, block anomalous dimensions, excess with feedback)')
print('   [gauge couplings as the toy: one loop from alpha^-1 = 38.5, 43.2 at 4.5e13 GeV; no Yukawa terms in either variant]')

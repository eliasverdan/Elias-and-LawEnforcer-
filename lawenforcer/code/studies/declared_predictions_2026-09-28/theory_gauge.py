"""theory_gauge.py -- agent "theory", 28 Sep 2026 (declared-input predictions scoping; not a frozen test).

(1) Heavy vector masses when Pati-Salam SU(4)xSU(2)_LxSU(2)_R breaks to the SM through the nu_R-line vacuum of
    (a) the (4,1,2) carrier X_R (Test A/M "composite"/linear precursor), (b) the (10,1,3) carrier Delta_R, (c) the
    (10,1,3) with its parity partner (10,3,1) present without vev. Built from explicit generators; compared with
    pt_engine.heavy_spectrum.
(2) The parity scale m_R from SM data alone (1, 2, 3 SM loops), tree matching 1/g1^2 = 0.6/gR^2 + 0.4/g4^2,
    gR = gL = g2, g4 = g3.
(3) One-loop threshold sensitivity of m_R to states lighter than m_R.
(4) Order-of-magnitude defect numbers (monopole mass, string tension) with the gauge-fixed w.
Imports scripts/pt_engine.py read-only (its startup() hash check is not called; nothing is written outside this folder).
"""
import sys, math, pathlib, itertools
HERE = pathlib.Path(__file__).resolve().parent
SCRIPTS = HERE.parents[1] / 'scripts'
sys.path.insert(0, str(SCRIPTS))
import numpy as np
import pt_engine as E
from scipy.optimize import brentq

np.set_printoptions(precision=6, suppress=True, linewidth=150)
PI = math.pi


def su_n_gens(n):
    """Hermitian generators of su(n), Tr(T_a T_b) = delta/2."""
    g = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex); m[i, j] = m[j, i] = 0.5; g.append(m)
            m = np.zeros((n, n), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; g.append(m)
    for k in range(1, n):
        m = np.zeros((n, n), complex)
        for i in range(k):
            m[i, i] = 1.0
        m[k, k] = -k
        m *= 1.0 / math.sqrt(2 * k * (k + 1))
        g.append(m)
    return g


T4 = su_n_gens(4)          # index 14 is T15 = diag(1,1,1,-3)/(2 sqrt 6)
T2 = su_n_gens(2)          # (sigma_1, sigma_2, sigma_3)/2
I4, I2 = np.eye(4), np.eye(2)
# colour index 0,1,2 = quark colours, 3 = lepton; weak index 0 = T3 = +1/2 ('up', nu_R/u_R), 1 = down


def gens_on_C8():
    """Generators of su4 + su2_L + su2_R on C^4 (x) C^2_R (the (4,1,2) carrier). su2_L acts trivially."""
    G, lab, grp = [], [], []
    for a, t in enumerate(T4):
        G.append(np.kron(t, I2)); lab.append('su4_%d' % a); grp.append('4')
    for a, t in enumerate(T2):
        G.append(np.zeros((8, 8), complex)); lab.append('L_%d' % a); grp.append('L')
    for a, t in enumerate(T2):
        G.append(np.kron(I4, t)); lab.append('R_%d' % a); grp.append('R')
    return G, lab, grp


def gens_on_C8_Lcarrier():
    """(4,2,1) carrier: su2_L acts on the weak index, su2_R trivially."""
    G = []
    for t in T4:
        G.append(np.kron(t, I2))
    for t in T2:
        G.append(np.kron(I4, t))
    for t in T2:
        G.append(np.zeros((8, 8), complex))
    return G


def sym_basis_103():
    """Orthonormal (w.r.t. Re Tr A^dag B) basis of the (10,3) subspace of Sym^2(C^8): H_{(ia),(jb)} symmetric in
    i<->j and in a<->b separately. Returns list of 8x8 matrices and labels."""
    basis, labs = [], []
    def e(i, a):
        v = np.zeros(8, complex); v[2 * i + a] = 1.0; return v
    for i in range(4):
        for j in range(i, 4):
            for a in range(2):
                for b in range(a, 2):
                    M = np.zeros((8, 8), complex)
                    for (ii, jj) in {(i, j), (j, i)}:
                        for (aa, bb) in {(a, b), (b, a)}:
                            M += np.outer(e(ii, aa), e(jj, bb))
                    M = 0.5 * (M + M.T)
                    M /= math.sqrt(np.real(np.trace(M.conj().T @ M)))
                    basis.append(M); labs.append((i, j, a, b))
    return basis, labs


def sym_basis_61():
    """Orthonormal basis of the (6,1) subspace: antisymmetric in colour and antisymmetric in weak."""
    basis, labs = [], []
    eps = np.array([[0, 1], [-1, 0]], complex)
    for i in range(4):
        for j in range(i + 1, 4):
            C = np.zeros((4, 4), complex); C[i, j] = 1; C[j, i] = -1
            M = np.kron(C, eps)
            M /= math.sqrt(np.real(np.trace(M.conj().T @ M)))
            basis.append(M); labs.append((i, j))
    return basis, labs


def vec_mass_matrix(act, v, couplings):
    """M^2_ab = 2 g_a g_b Re <T_a v, T_b v>; act = list of callables returning T_a v."""
    tv = [f(v) for f in act]
    n = len(tv)
    M = np.zeros((n, n))
    for a in range(n):
        for b in range(a, n):
            M[a, b] = M[b, a] = 2 * couplings[a] * couplings[b] * np.real(np.vdot(tv[a], tv[b]))
    return M


def spectrum(M):
    ev, U = np.linalg.eigh(M)
    return ev, U


def classify(ev, U, lab, grp, tol=1e-9):
    """Group massive eigenstates by generator content."""
    out = []
    for k in range(len(ev)):
        if ev[k] < tol * max(1, ev.max()):
            continue
        w = U[:, k] ** 2
        s4 = sum(w[i] for i in range(len(w)) if grp[i] == '4')
        sR = sum(w[i] for i in range(len(w)) if grp[i] == 'R')
        # leptoquark generators: su4 off-diagonal entries (i,3), i = 0..2
        out.append((ev[k], s4, sR))
    return out


def main():
    print('theory_gauge.py  (agent theory, 28 Sep 2026)')
    print('pt_engine source:', (SCRIPTS / 'pt_engine.py'))
    G8, lab, grp = gens_on_C8()
    # LR central couplings at m_R (results/jl_fits.json, fits['LR|central'].yps_m): g4, gL, gR
    g4, gL, gR = 0.5680728925102076, 0.5407438527098557, 0.5407438527098557
    mR_LR = 45180312004869.72
    couplings = [g4] * 15 + [gL] * 3 + [gR] * 3

    # ---------------- (a) (4,1,2) carrier ----------------
    w = 1.0
    v412 = np.zeros(8, complex); v412[2 * 3 + 0] = w / math.sqrt(2)      # lepton colour, T3R = +1/2  (nu_R line)
    act = [(lambda x, T=T: T @ x) for T in G8]
    M412 = vec_mass_matrix(act, v412, couplings)
    ev, U = spectrum(M412)
    nz = sorted([e for e in ev if e > 1e-12])
    print('\n(a) carrier (4,1,2), <X_nu> = w/sqrt2, w = 1: massless', sum(ev <= 1e-12), ' massive', len(nz))
    print('    massive M (units of w):', np.round(np.sqrt(nz), 6))
    print('    engine: M_WR = gR w/2 = %.6f, M_X = g4 w/2 = %.6f, M_Zp = w sqrt(gR^2/4+3g4^2/8) = %.6f'
          % (gR / 2, g4 / 2, math.sqrt(gR ** 2 / 4 + 3 * g4 ** 2 / 8)))

    # ---------------- (b) (10,1,3) carrier ----------------
    B103, L103 = sym_basis_103()
    print('\n(b) dim (10,3) basis:', len(B103), '(expect 30)')
    def to_vec(H):
        return np.array([np.trace(Bk.conj().T @ H) for Bk in B103])
    def from_vec(c):
        return sum(ck * Bk for ck, Bk in zip(c, B103))
    enu = np.zeros(8, complex); enu[6] = 1.0
    H0 = (w / math.sqrt(2)) * np.outer(enu, enu)
    v103 = to_vec(H0)
    act103 = [(lambda x, T=T: to_vec(T @ from_vec(x) + from_vec(x) @ T.T)) for T in G8]
    M103 = vec_mass_matrix(act103, v103, couplings)
    ev3, U3 = spectrum(M103)
    nz3 = sorted([e for e in ev3 if e > 1e-12])
    print('    <Delta_nunu> = w/sqrt2 on the unit-norm e_nu e_nu^T: massless', sum(ev3 <= 1e-12), ' massive', len(nz3))
    print('    massive M (units of w):', np.round(np.sqrt(nz3), 6))
    print('    engine general: M_WR = gR w/sqrt2 = %.6f, M_X = g4 w/sqrt2 = %.6f, M_Zp = w sqrt(gR^2+1.5 g4^2) = %.6f'
          % (gR / math.sqrt(2), g4 / math.sqrt(2), math.sqrt(gR ** 2 + 1.5 * g4 ** 2)))

    # ratios, both carriers, at the LR-fit couplings
    r = g4 / gR
    print('\nRatios at m_R (LR central g4 = %.6f = g3(m_R), gL = gR = %.6f = g2(m_R)):' % (g4, gR))
    print('    M_X/M_WR = g4/gR = %.5f   (both carriers)' % r)
    print('    M_Zp/M_WR = sqrt(1 + 3/2 (g4/gR)^2) = %.5f  (4,1,2);  sqrt(2 + 3 (g4/gR)^2) = %.5f  (10,1,3)'
          % (math.sqrt(1 + 1.5 * r * r), math.sqrt(2 + 3 * r * r)))
    print('    M_Zp/M_X = %.5f (4,1,2); %.5f (10,1,3)' % (math.sqrt(1 + 1.5 * r * r) / r, math.sqrt(2 + 3 * r * r) / r))
    for name, cW in (('(4,1,2)', 0.5), ('(10,1,3)', 1 / math.sqrt(2))):
        wv = mR_LR / (gR * cW)
        print('    %-9s w = %.4e GeV; M_X = %.4e, M_Zp = %.4e GeV' % (name, wv, r * mR_LR,
              mR_LR * (math.sqrt(1 + 1.5 * r * r) if cW == 0.5 else math.sqrt(2 + 3 * r * r))))
    # hypercharge coupling of the massless combination
    gY = 1.0 / math.sqrt(1 / gR ** 2 + (2.0 / 3.0) / g4 ** 2)
    sw2 = gY ** 2 / (gY ** 2 + gL ** 2)
    print('    massless U(1): 1/gY^2 = 1/gR^2 + (2/3)/g4^2 -> gY(m_R) = %.5f, sin^2 thW(m_R) = %.5f (3/8 = 0.375 at g4 = gL)'
          % (gY, sw2))

    # ---------------- (c) parity partner (10,3,1) with no vev: vector masses unchanged -----------------
    print('\n(c) adding Delta_L in (10,3,1) with <Delta_L> = 0 does not change the vector mass matrix (vev-quadratic);')
    print('    with a type-II induced v_L the W_L mass gets M_WL^2 += gL^2 v_L^2 (x rep factor); rho-parameter bound')
    print('    v_L <~ few GeV (from memory; to be checked) is irrelevant here: v_L ~ beta v^2/w ~ 1e-9 GeV.')
    # W_L-W_R mixing estimate with bidoublet vevs (kappa_u, kappa_d): zeta ~ 2 kappa_u kappa_d / w^2 (triplet)
    ku, kd = 174.0, 3.0
    print('    W_L-W_R mixing zeta ~ 2 k_u k_d/(v_R^2) with k_u = 174, k_d = 3 GeV, v_R = w(10,1,3): %.1e' %
          (2 * ku * kd / (mR_LR / (gR / math.sqrt(2))) ** 2))

    # ---------------- (2) parity scale from SM data alone ----------------
    print('\n(2) parity scale m_R: root of 1/g1^2 - 0.6/g2^2 - 0.4/g3^2 = 0 (SM running from M_t, Buttazzo inputs)')
    inp = E.INPUTS
    cc = E.buttazzo_couplings(inp['Mt'], inp['Mh'], inp['alphas'], inp['MW'])
    y0 = [cc['g1'], cc['g2'], cc['g3'], cc['yt'], cc['lam']]
    t0 = math.log(inp['Mt'])
    res = {}
    for loops in (1, 2, 3):
        sol = E.integrate(E.sm_rhs, t0, math.log(1e17), y0, args=(loops, False), dense=True)
        def G(t):
            y = sol.sol(t)
            return 1 / y[0] ** 2 - 0.6 / y[1] ** 2 - 0.4 / y[2] ** 2
        tr = brentq(G, math.log(1e11), math.log(1e16))
        y = sol.sol(tr)
        res[loops] = (math.exp(tr), y)
        lam_mR = y[4]
        # instability scale
        ts = np.linspace(t0, tr, 4000)
        lam = np.array([sol.sol(t)[4] for t in ts])
        neg = np.where(lam < 0)[0]
        mu_inst = math.exp(ts[neg[0]]) if len(neg) else float('nan')
        print('    SM %d loop(s): m_R = %.4e GeV; g2 = %.6f, g3 = %.6f, y_t = %.5f, lambda(m_R) = %+.5f; lambda<0 from %.2e GeV'
              % (loops, math.exp(tr), y[1], y[2], y[3], lam_mR, mu_inst))
    mR2, y2 = res[2]
    print('    (Test LR record: m_R = 4.518e13 GeV with the model top Yukawa in the SM segment; K-J6: gL = gR = 0.540744)')

    # one-loop analytic sensitivity: G(mu) = G0 - (8.8/2pi) ln(mu/MZ) ; states of mass M < m_R
    print('\n(3) one-loop threshold sensitivity: a complex scalar multiplet of mass M < m_R shifts')
    print('    ln m_R -> [2pi G0 + dB ln(M/MZ)]/(8.8 + dB), dB = db1 - 0.6 db2 - 0.4 db3 (GUT-normalised b1).')
    bsm = (41 / 10, -19 / 6, -7.0)
    Bsm = bsm[0] - 0.6 * bsm[1] - 0.4 * bsm[2]
    MZ = 91.1876
    L0 = math.log(mR2 / MZ)
    G0 = Bsm * L0 / (2 * PI)
    def dB_complex(d3, T3, d2, T2, Y):
        # b_i contribution of one complex multiplet: (1/3) S2_i ; S2_1 = (3/5) Y^2 d3 d2
        db1 = (1 / 3) * 0.6 * Y * Y * d3 * d2
        db2 = (1 / 3) * T2 * d3
        db3 = (1 / 3) * T3 * d2
        return db1 - 0.6 * db2 - 0.4 * db3
    states = [('colour sextet (6,1,4/3)', dB_complex(6, 2.5, 1, 0, 4 / 3)),
              ('colour sextet (6,1,1/3)', dB_complex(6, 2.5, 1, 0, 1 / 3)),
              ('colour sextet (6,1,-2/3)', dB_complex(6, 2.5, 1, 0, -2 / 3)),
              ('all three sextets', dB_complex(6, 2.5, 1, 0, 4 / 3) + dB_complex(6, 2.5, 1, 0, 1 / 3)
               + dB_complex(6, 2.5, 1, 0, -2 / 3)),
              ('delta_R^{++} (1,1,-2)', dB_complex(1, 0, 1, 0, 2)),
              ('triplet (3,1,-1/3)', dB_complex(3, 0.5, 1, 0, -1 / 3)),
              ('triplet (3,1,-4/3)', dB_complex(3, 0.5, 1, 0, -4 / 3)),
              ('second doublet (1,2,1/2)', dB_complex(1, 0, 2, 0.5, 0.5)),
              ('colour-octet doublet (8,2,1/2)', dB_complex(8, 3.0, 2, 0.5, 0.5)),
              ('leptoquark doublet (3,2,7/6)', dB_complex(3, 0.5, 2, 0.5, 7 / 6)),
              ('leptoquark doublet (3,2,1/6)', dB_complex(3, 0.5, 2, 0.5, 1 / 6))]
    for name, dB in states:
        row = []
        for M in (1e4, 1e8, 1e12):
            Lnew = (2 * PI * G0 + dB * math.log(M / MZ)) / (Bsm + dB)
            row.append(math.exp(Lnew) * MZ / mR2)
        print('    %-32s dB = %+.4f ; m_R/m_R0 for M = 1e4, 1e8, 1e12 GeV: %s' %
              (name, dB, ', '.join('%.3f' % x for x in row)))

    # vector thresholds at m_R (BDM form as in pt_engine.v7_shifts): Delta ln m_R
    d1, d2, d3 = E.v7_shifts(g4, gR)
    dG = 4 * PI * (d1 - 0.6 * d2 - 0.4 * d3)   # shift of G = alpha1^-1 - .6 alpha2^-1 - .4 alpha3^-1 at m_R
    print('    finite vector thresholds (pt_engine.v7_shifts at the LR couplings): Delta(alpha^-1)_combination = %+.4f'
          ' -> Delta ln m_R ~ %+.4f (%.1f %%)' % (dG, 2 * PI * dG / Bsm, 100 * (math.exp(2 * PI * dG / Bsm) - 1)))

    # ---------------- (4) defects ----------------
    MPL = 1.22e19
    print('\n(4) defects (order of magnitude): monopole M ~ 4 pi M_X / g4^2 = %.2e GeV;' % (4 * PI * r * mR_LR / g4 ** 2))
    for name, cW in (('(4,1,2)', 0.5), ('(10,1,3)', 1 / math.sqrt(2))):
        wv = mR_LR / (gR * cW)
        print('    %-9s w = %.3e GeV, BPS-type string tension mu ~ pi w^2 -> G mu ~ %.1e' % (name, wv, PI * wv ** 2 / MPL ** 2))
    print('    (only the (10,1,3) carrier leaves an unbroken Z_2 = (-1)^{3(B-L)} -> topologically stable Z_2 strings;'
          ' see theory_symmetry.py)')
    print('\ndone')


if __name__ == '__main__':
    main()

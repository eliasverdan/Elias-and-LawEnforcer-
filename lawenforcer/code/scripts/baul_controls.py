"""baul_controls.py -- controls C0-C5 of Test BAU-L (protocol SR/RESULTS_2026-09-30_testBAU-L_doublet_leptogenesis.md,
sec. 4).  Run first: python baul_controls.py --run N (pre-freeze development: BAUL_DRY=1, output in
SR/notes/test_bau_l_2026-09-30/dry/).  Synthetic or unit-free inputs only, except C4, which re-evaluates recorded Test
BAU run-1 points with the frozen M_Delta band and chart (it reproduces recorded numbers and computes no doublet
quantity)."""
import math
import json
import time
import itertools
import multiprocessing

import baul_common as L
from baul_common import B, R, np, mp, say, hdr
import bau_controls as K          # the frozen Test BAU controls (K3 is re-run with the doublet overrides installed)

ALL_BITS = list(itertools.product((0, 1), repeat=3))
EXPECTED_AUDIT = {                # the pinned bau_common.py: every line that mentions these names (protocol sec. 1.6)
    'M_DELTA': (380, 1616),
    'MDelta': (782, 783),
    'eps_total(': (782, 1561, 1617),
    'f_ak(': (757, 783),
    'VT_HI': (375, 607, 615, 619, 631, 638),
    "IN['cap']": (223, 1552, 1606),
    'vt_chart(': (601, 1525),
    '_vt_mp(': (622, 656),
}


def seed(k):
    return L.S_CTRL_L + 10 * k


def rand_unitary(r):
    return B.haar_unitary(r)


def hier_dirac(r):
    V = rand_unitary(r)
    D = np.array([1e-3, 0.3, 80.0]) * np.exp(0.3 * r.normal(size=3))
    return V, D, V.conj().T @ np.diag(D) @ V


def synth_mhat(r, ml_lo=1e-3):
    ml = 10 ** r.uniform(math.log10(ml_lo), math.log10(0.023))
    mh, U, m = B.mhat_batch('NO', np.array([ml]), np.array([r.uniform(0, math.pi)]), np.array([r.uniform(0, math.pi)]),
                            np.array([0.47]), np.array([math.radians(212)]), B.OSC['NO'], 0.77)
    return mh[0]


def svals(A):
    return np.sort(np.linalg.svd(A, compute_uv=False))


def light_svals_mp(M, n=3, dps=100):
    with mp.workdps(dps):
        Mm = mp.matrix([[mp.mpc(complex(M[i, j])) for j in range(M.shape[1])] for i in range(M.shape[0])])
        E = mp.eighe(Mm * Mm.transpose_conj())[0]
        return [float(mp.sqrt(x)) for x in sorted(abs(mp.re(e)) for e in E)[:n]]


def mhat_bau(vt, G, mD):
    return vt * G.conj() + mD @ np.linalg.inv(L.W_BAU * G) @ mD.T


# ------------------------------------------------------------------------------------------------------------- C1 (d)
_S0 = np.eye(2, dtype=complex)
_S1 = np.array([[0, 1], [1, 0]], complex)
_S2 = np.array([[0, -1j], [1j, 0]], complex)
_S3 = np.array([[1, 0], [0, -1]], complex)
_Z2 = np.zeros((2, 2), complex)


def _blk(a, b, c, d):
    return np.block([[a, b], [c, d]])


def _kron(*m):
    out = m[0]
    for x in m[1:]:
        out = np.kron(out, x)
    return out


def _cliff(sg):
    """Gammas with g_a^2 = sg_a (Jordan-Wigner, as SR/notes/missing_ingredients_2026-09-22/working/stage2/p3_parity_lr.py)."""
    k = len(sg) // 2
    E = []
    for j in range(k):
        E.append(_kron(*([_S3] * j + [_S1] + [_S0] * (k - j - 1))))
        E.append(_kron(*([_S3] * j + [_S2] + [_S0] * (k - j - 1))))
    return [e if x > 0 else 1j * e for e, x in zip(E, sg)]


def _chir(g):
    G = g[0]
    for x in g[1:]:
        G = G @ x
    c = (G @ G)[0, 0]
    return G / np.sqrt(c)


def _scalar_of(M):
    """(c, residual): M = c I."""
    c = complex(M[0, 0])
    return c, float(np.max(np.abs(M - c * np.eye(M.shape[0]))))


def c1d():
    """C1 (d): the two discrete properties of the parity (referee r1, finding 1).  (i) four-component identities for
    psi -> eta gamma^0 psi, eta = 1 and i; (ii) the construction's Pin lift in Cl(1,3) x Cl(6,4) (p3_parity_lr.py):
    P_total^2 = -1, [P_total, Gamma] = 0, a real structure J with J^2 = +1, [J, Gamma] = [J, P_total] = 0; (iii) the
    operator route for the four combinations (P^2 on fermions, P^2 on X): the sign of vt that reproduces the light
    masses is (P^2 on fermions)(P^2 on X)."""
    out = {}
    # (i)
    reps = {'Dirac': [_blk(_S0, _Z2, _Z2, -_S0)] + [_blk(_Z2, s, -s, _Z2) for s in (_S1, _S2, _S3)],
            'Weyl': [_blk(_Z2, s, sb, _Z2) for s, sb in zip((_S0, _S1, _S2, _S3), (_S0, -_S1, -_S2, -_S3))]}
    dev_id, rows_i = 0.0, []
    for name, G in reps.items():
        g5 = 1j * G[0] @ G[1] @ G[2] @ G[3]
        PL, PR = (np.eye(4) - g5) / 2, (np.eye(4) + g5) / 2
        C = 1j * G[2] @ G[0]
        Ci = np.linalg.inv(C)
        dev_id = max(dev_id, max(float(np.max(np.abs(C @ g.T @ Ci + g))) for g in G),
                     float(np.max(np.abs(G[0].T @ C @ G[0] + C))), float(np.max(np.abs(G[0] @ PL @ G[0] - PR))),
                     float(np.max(np.abs(PL.T @ C - C @ PL))))
        for eta in (1.0, 1j):
            Pm = eta * G[0]
            maj = Pm.T @ (C @ PL) @ Pm
            coef = np.trace(maj.conj().T @ (C @ PR)) / np.trace((C @ PR).conj().T @ (C @ PR))
            dirac = Pm.conj().T @ (G[0] @ PR) @ Pm
            dcoef = np.trace(dirac.conj().T @ (G[0] @ PL)) / np.trace((G[0] @ PL).conj().T @ (G[0] @ PL))
            dev_id = max(dev_id, float(np.max(np.abs(maj - coef * (C @ PR)))), abs(coef - (-eta ** 2)),
                         abs(dcoef - 1.0))
            rows_i.append((name, str(eta), complex(coef), complex(dcoef)))
    oki = dev_id <= 1e-12
    say('C1 (d)(i) psi -> eta gamma^0 psi (Dirac and Weyl representations): C g^T C^-1 = -g, g0^T C g0 = -C, g0 P_L g0 = '
        'P_R; psi_L^T C psi_L -> -eta^2 psi_R^T C psi_R and psibar_L psi_R -> |eta|^2 psibar_R psi_L for eta = 1, i: max '
        'dev %.1e -> %s (so m_L = -eta^2 M_R^* at the P point: eta = +-i gives m_L = +M_R^*)'
        % (dev_id, 'PASS' if oki else 'FAIL'))
    out['i'] = dict(pass_=bool(oki), dev=dev_id, rows=rows_i)
    # (ii)
    gb = _cliff([1, -1, -1, -1])
    Gb = _chir(gb)
    gf = _cliff([1] * 6 + [-1] * 4)
    n = gf[0].shape[0]
    G14 = [np.kron(x, np.eye(n)) for x in gb] + [np.kron(Gb, y) for y in gf]
    acdev = max(float(np.max(np.abs(G14[a] @ G14[b] + G14[b] @ G14[a]))) for a in range(14) for b in range(a + 1, 14))
    Gt = _chir(G14)
    Pt = G14[1] @ G14[2] @ G14[3] @ G14[10] @ G14[11] @ G14[12]
    p2, p2res = _scalar_of(Pt @ Pt)
    comm = float(np.max(np.abs(Pt @ Gt - Gt @ Pt)))
    lam = complex(np.trace(gb[1] @ gb[2] @ gb[3] @ Gb @ np.linalg.inv(gb[0])) / 4)
    ph2, _ = _scalar_of(gf[6] @ gf[7] @ gf[8] @ gf[6] @ gf[7] @ gf[8])
    realg = [g for g in G14 if np.allclose(g.conj(), g)]
    imagg = [g for g in G14 if np.allclose(g.conj(), -g)]
    js = []
    for S in (realg, imagg):
        Cm = np.eye(G14[0].shape[0], dtype=complex)
        for g in S:
            Cm = Cm @ g
        Ci = np.linalg.inv(Cm)
        eps = [complex(np.trace(Cm @ g.conj() @ Ci @ np.linalg.inv(g)) / g.shape[0]) for g in G14]
        uniform = all(np.allclose(Cm @ g.conj() @ Ci, e.real * g) for g, e in zip(G14, eps)) and \
            len({round(e.real) for e in eps}) == 1
        j2, j2res = _scalar_of(Cm @ Cm.conj())
        js.append(dict(uniform=bool(uniform), J2=j2.real, J2res=j2res,
                       JG=bool(np.allclose(Cm @ Gt.conj() @ Ci, Gt)), JP=bool(np.allclose(Cm @ Pt.conj() @ Ci, Pt)),
                       JiP=bool(np.allclose(Cm @ (1j * Pt).conj() @ Ci, -(1j * Pt)))))
    okj = any(x['uniform'] and abs(x['J2'] - 1) <= 1e-12 and x['J2res'] <= 1e-12 and x['JG'] and x['JP'] and x['JiP']
              for x in js)
    okii = acdev <= 1e-12 and abs(p2 + 1) <= 1e-12 and p2res <= 1e-12 and comm <= 1e-12 and okj
    say('C1 (d)(ii) the construction\'s Pin lift (Cl(1,3) x Cl(6,4), P_total = g1 g2 g3 g10 g11 g12 of p3_parity_lr.py): '
        'Clifford relations %.1e ; P_total^2 = %+.0f (residual %.1e) ; [P_total, Gamma] %.1e ; spacetime factor '
        '(g1 g2 g3) Gb = (%+.0f%+.0fi) g0 ; fibre-only lift (g6 g7 g8)^2 = %+.0f ; real structures (J^2, [J, Gamma] = 0, '
        '[J, P_total] = 0, {J, i P_total} = 0, i.e. the J-compatible lift is unique up to sign and P^2 = -1 is forced): '
        '%s -> %s'
        % (acdev, p2.real, p2res, comm, lam.real, lam.imag, ph2.real,
           [(round(x['J2']), x['JG'], x['JP'], x['JiP']) for x in js], 'PASS' if okii else 'FAIL'))
    out['ii'] = dict(pass_=bool(okii), P2=p2.real, commutator=comm, spacetime_factor=lam, fibre_lift_sq=ph2.real,
                     real_structures=js)
    # (iii)
    r = np.random.default_rng(seed(1) + 5)
    cases = {}
    for p2f, p2x in ((-1, +1), (-1, -1), (+1, +1), (+1, -1)):
        rows = []
        for t in range(240):
            cR = r.normal(size=(3, 3)) + 1j * r.normal(size=(3, 3))
            cR = (cR + cR.T) / 2
            cR = cR * 10 ** r.uniform(12, 14) / (np.max(svals(cR)) * L.W_D ** 2)
            V, D, mDW = hier_dirac(r)
            beta = r.uniform(0, 2 * math.pi)
            ph = 1.0 if p2x > 0 else 1j            # mu_i e^{-i beta} real (P) or imaginary (P o Z2^L)
            mu1, mu2 = ph * r.normal() * np.exp(1j * beta), ph * r.normal() * np.exp(1j * beta)
            kap, kp = abs(r.normal()), r.normal()
            wdir = -(mu1 * kap + mu2 * kp)
            wL = wdir / abs(wdir) * math.sqrt(r.uniform(0.05, 0.95)) * L.V246
            cL = -p2f * cR.conj() * np.exp(2j * beta)          # P image with eta^2 = P^2 on the fermions
            MW = np.block([[cL * np.conj(wL) ** 2, mDW], [mDW.T, cR * L.W_D ** 2]])
            M_R, mD = (cR * L.W_D ** 2).conj(), mDW.conj()
            G = M_R / L.W_BAU
            ratio = np.linalg.norm(L.W_BAU * abs(wL / L.W_D) ** 2 * G) / np.linalg.norm(mD @ np.linalg.inv(M_R) @ mD.T)
            if not (0.1 <= ratio <= 10):
                continue
            phys = np.array(light_svals_mp(MW))
            pred = p2f * p2x * L.W_BAU * abs(wL / L.W_D) ** 2
            dp = float(np.max(np.abs(svals(mhat_bau(pred, G, mD)) - phys) / phys))
            da = float(np.max(np.abs(svals(mhat_bau(-pred, G, mD)) - phys) / phys))
            rows.append((dp, da))
            if len(rows) >= 25:
                break
        cases['%+d,%+d' % (p2f, p2x)] = dict(n=len(rows), dev=max(x[0] for x in rows), alt_min=min(x[1] for x in rows))
    okiii = all(c['n'] >= 20 and c['dev'] <= 1e-8 and c['alt_min'] > 1e-3 for c in cases.values())
    say('C1 (d)(iii) operator route for (P^2 on fermions, P^2 on X) = %s: vt = (P^2_F)(P^2_X) w_BAU |w_L/w_d|^2 reproduces '
        'the light masses to %s ; the opposite sign misses by >= %s ; the protocol\'s pair: fermions -1 (Pin lift, (ii)) '
        'with X-parity P (+1) -> vt < 0 (L-II), with P o Z2^L (-1) -> vt > 0 (L-II+) -> %s'
        % (list(cases), ['%.1e' % c['dev'] for c in cases.values()], ['%.3f' % c['alt_min'] for c in cases.values()],
           'PASS' if okiii else 'FAIL'))
    out['iii'] = dict(pass_=bool(okiii), cases=cases)
    return dict(pass_=all(v['pass_'] for v in out.values()), parts=out)


# ------------------------------------------------------------------------------------------------------------- C1
def c1():
    """C1 sign (synthetic, rng seed(1))."""
    r = np.random.default_rng(seed(1))
    out = {}
    # (a) reconstruction route
    n, tried, worst, alt_min = 0, 0, 0.0, np.inf
    while n < 50 and tried < 3000:
        tried += 1
        V, D, _ = hier_dirac(r)
        mh = synth_mhat(r)
        avt = 10 ** r.uniform(-12, math.log10(L.VT_EW))
        bits = ALL_BITS[int(r.integers(0, 8))]
        G, ok, vtu, cm = B.reconstruct_mp(mh, V, D, ('fixed', -avt), L.W_BAU, bits)
        if not ok:
            worst = np.inf
            break
        with mp.workdps(40):
            mD = B.dirac_mp(V, D)
            rho = (mp.mpf(2) * mp.mpf(L.W_BAU) * mp.mpf(avt)) / mp.mpf(L.W_D) ** 2      # (w_L/w_d)^2, w_L^2 = 2 w |vt|
            MR = G * mp.mpf(L.W_BAU)
            mL = rho * MR.conjugate()
            tI = mD * mp.inverse(MR) * mD.T
            tgt = B.mp_mat(mh)
            share = float(mp.mnorm(mL, 'F') / mp.mnorm(tgt, 'F'))
            if share < 0.1:
                continue
            dev = float(mp.mnorm(-(mL - tI) - tgt, 'F') / mp.mnorm(tgt, 'F'))
            dalt = float(mp.mnorm(-(-mL - tI) - tgt, 'F') / mp.mnorm(tgt, 'F'))
        n += 1
        worst = max(worst, dev)
        alt_min = min(alt_min, dalt)
    oka = n >= 50 and worst <= 1e-10 and alt_min > 1e-2
    say('C1 (a) Schur complement of M6 with m_L = (w_L/w_d)^2 M_R^* vs Test BAU mhat with vt = -w_L^2/(2 w_BAU) through '
        'the frozen mpmath reconstruction (%d draws with type-II share >= 0.1): max rel dev %.2e ; m_L = -(w_L/w_d)^2 '
        'M_R^* (vt = +w_L^2/(2 w_BAU)) misses by >= %.3f -> %s' % (n, worst, alt_min, 'PASS' if oka else 'FAIL'))
    out['a'] = dict(pass_=bool(oka), n=n, dev=worst, alt_min=alt_min)
    # (b) operator route: holomorphic dimension-five operators with P, light masses of the full 6x6
    kinds = {'real': [], 'complex': [], 'beta': []}
    for t in range(360):
        kind = ('real', 'complex', 'beta')[t % 3]
        cR = r.normal(size=(3, 3)) + 1j * r.normal(size=(3, 3))
        cR = (cR + cR.T) / 2
        cR = cR * 10 ** r.uniform(12, 14) / (np.max(svals(cR)) * L.W_D ** 2)
        V, D, mDW = hier_dirac(r)
        wabs = math.sqrt(r.uniform(0.05, 0.95)) * L.V246
        beta = 0.0
        if kind == 'real':
            wL = wabs * (1 if r.uniform() < 0.5 else -1)
        elif kind == 'complex':
            wL = wabs * np.exp(1j * r.uniform(0.3, 1.2))
        else:
            beta = r.uniform(0, 2 * math.pi)
            wL = wabs * np.exp(1j * beta) * (1 if r.uniform() < 0.5 else -1)
        cL = cR.conj() * np.exp(2j * beta)                  # P image (convention X_L -> e^{i beta} X_R)
        MW = np.block([[cL * np.conj(wL) ** 2, mDW], [mDW.T, cR * L.W_D ** 2]])
        M_R, mD = (cR * L.W_D ** 2).conj(), mDW.conj()      # barred
        G = M_R / L.W_BAU
        ratio = np.linalg.norm(L.W_BAU * abs(wL / L.W_D) ** 2 * G) / np.linalg.norm(mD @ np.linalg.inv(M_R) @ mD.T)
        if not (0.1 <= ratio <= 10):
            continue
        phys = np.array(light_svals_mp(MW))
        rec = {}
        for key, vt in (('corrected', -L.W_BAU * np.exp(-2j * beta) * (wL / L.W_D) ** 2),
                        ('conjugated', -L.W_BAU * (np.conj(wL) / L.W_D) ** 2),
                        ('plus', +L.W_BAU * np.exp(-2j * beta) * (wL / L.W_D) ** 2)):
            rec[key] = float(np.max(np.abs(svals(mhat_bau(vt, G, mD)) - phys) / phys))
        rec['vt'] = complex(-L.W_BAU * np.exp(-2j * beta) * (wL / L.W_D) ** 2)
        kinds[kind].append(rec)
    nmin = min(len(v) for v in kinds.values())
    dev_c = max(x['corrected'] for v in kinds.values() for x in v)
    plus_min = min(x['plus'] for v in kinds.values() for x in v)
    conj_min = min(x['conjugated'] for x in kinds['complex'] + kinds['beta'])
    conj_real = max(x['conjugated'] for x in kinds['real'])
    real_neg = all(abs(x['vt'].imag) <= 1e-12 * abs(x['vt']) and x['vt'].real < 0
                   for x in kinds['real'] + kinds['beta'])
    okb = nmin >= 20 and dev_c <= 1e-8 and plus_min > 1e-3 and conj_min > 1e-3 and conj_real <= 1e-8 and real_neg
    say('C1 (b) operator route (holomorphic c (F^c X_R)^2 + c^* (F X_L^*)^2, P image, light singular values of the full '
        '6x6 in mpmath; draws per kind real/complex/P-convention %s): vt = -w_BAU (w_L/w_d)^2 [e^{-2 i beta}] reproduces '
        'to %.2e ; the + sign misses by >= %.3f ; the conjugated form (w_L^*/w_d^*)^2 equals it for real ratios (%.1e) '
        'and misses complex ones by >= %.3f ; vt real negative for P-aligned vevs: %s -> %s'
        % ([len(v) for v in kinds.values()], dev_c, plus_min, conj_real, conj_min, real_neg, 'PASS' if okb else 'FAIL'))
    out['b'] = dict(pass_=bool(okb), n=[len(v) for v in kinds.values()], dev=dev_c, plus_min=plus_min,
                    conjugated_real=conj_real, conjugated_complex_min=conj_min, real_negative=bool(real_neg))
    # (c) invariances
    w_rep = w_conj = 0.0
    for t in range(200):
        V, D, mD = hier_dirac(r)
        G = r.normal(size=(3, 3)) + 1j * r.normal(size=(3, 3))
        G = (G + G.T) / 2 * 0.3
        rho = r.uniform(0.05, 0.95) * L.VT_EW / L.W_BAU
        MR = L.W_BAU * G
        mL = rho * MR.conj()
        light = mL - mD @ np.linalg.inv(MR) @ mD.T
        a = r.uniform(0, 2 * math.pi)
        mL2, MR2 = np.exp(-2j * a) * mL, np.exp(2j * a) * MR          # nu_L, nu_R -> e^{i a} (nu_L, nu_R)
        light2 = mL2 - mD @ np.linalg.inv(MR2) @ mD.T
        rho2 = np.mean(mL2 / MR2.conj())
        w_rep = max(w_rep, abs(rho2 - rho) / rho, float(np.max(np.abs(svals(light2) - svals(light)) / svals(light))))
        mL3, MR3, mD3 = mL.conj(), MR.conj(), mD.conj()                # conjugation of every coupling
        rho3 = np.mean(mL3 / MR3.conj())
        light3 = mL3 - mD3 @ np.linalg.inv(MR3) @ mD3.T
        w_conj = max(w_conj, abs(rho3 - rho) / rho, float(np.max(np.abs(svals(light3) - svals(light)) / svals(light))))
    tp_im, tp_pos, sp_cplx = 0.0, True, 0
    for t in range(400):
        beta = r.uniform(0, 2 * math.pi)
        mu1, mu2 = r.normal() * np.exp(1j * beta), r.normal() * np.exp(1j * beta)   # P: mu_i e^{-i beta} real
        kap, kp = abs(r.normal()), r.normal()
        m2 = 10 ** r.uniform(-0.5, 1.0)
        wl = -(mu1 * kap + mu2 * np.conj(kp)) / m2                 # minimum of m2 |x|^2 + 2 Re(x^* (mu1 kap + mu2 kp^*))
        rho = np.exp(-2j * beta) * wl ** 2
        tp_im = max(tp_im, abs(rho.imag) / abs(rho))
        tp_pos &= bool(rho.real > 0)
        kpc = kp * np.exp(1j * r.uniform(0.2, 1.0))                # a spontaneous phase (theta-bar != 0)
        wl2 = -(mu1 * kap + mu2 * np.conj(kpc)) / m2
        rho2 = np.exp(-2j * beta) * wl2 ** 2
        sp_cplx += abs(rho2.imag) / abs(rho2) > 1e-6
    okc = w_rep <= 1e-12 and w_conj <= 1e-12 and tp_im <= 1e-12 and tp_pos
    say('C1 (c) invariances: common lepton rephasing (m_L, M_R) -> (e^{-2ia} m_L, e^{2ia} M_R): rho and the light masses '
        'unchanged to %.1e ; conjugation of every coupling: %.1e ; the tadpole vev in a random P convention beta with '
        'relatively real bidoublet vevs: max |Im rho|/|rho| %.1e, Re rho > 0 at all 400: %s (recorded: a spontaneous '
        'bidoublet phase makes rho complex at %d of 400) -> %s'
        % (w_rep, w_conj, tp_im, tp_pos, sp_cplx, 'PASS' if okc else 'FAIL'))
    out['c'] = dict(pass_=bool(okc), rephasing=w_rep, conjugation=w_conj, tadpole_im=tp_im, tadpole_positive=bool(tp_pos),
                    spontaneous_complex=sp_cplx)
    say('C1 (a)-(c) check the block algebra, the charts of the sign and the tadpole GIVEN the declared relations (c_L = '
        'c_R^* e^{2 i beta}, mu e^{-i beta} real); (d) checks the two discrete properties behind them')
    out['d'] = c1d()
    return dict(pass_=all(v['pass_'] for v in out.values()), parts=out)


# ------------------------------------------------------------------------------------------------------------- C2
def c2():
    """C2 vertex (synthetic, rng seed(2))."""
    r = np.random.default_rng(seed(2))
    out = {}
    # (a) the wrapper equals the frozen vertex at y -> infinity and the explicit f = 1 sum
    worst_inf = worst_dir = 0.0
    for t in range(200):
        h = (r.normal(size=(3, 3)) + 1j * r.normal(size=(3, 3))) * 0.01
        M = np.sort(10 ** r.uniform(6, 15, 3))
        mII = (lambda X: (X + X.T) / 2)((r.normal(size=(3, 3)) + 1j * r.normal(size=(3, 3))) * 1e-11)
        e1, e2 = B.eps_parts(h[None], M[None], mII[None])
        dil = B.gauge_dilution(h[None], M[None])
        a = L.eps_total_f1(e1, e2, M[None], dil, B.IN['mR'])
        b = L._ORIG['eps_total'](e1, e2, M[None], dil, 1e12 * float(M.max()))
        c = dil[..., :, None] * (e1 + e2)
        sc = float(np.max(np.abs(c)))
        worst_inf = max(worst_inf, float(np.max(np.abs(a - b))) / sc)
        worst_dir = max(worst_dir, float(np.max(np.abs(a - c))) / sc)
    oka = worst_inf <= 1e-15 and worst_dir <= 1e-15
    say('C2 (a) the f = 1 wrapper vs the frozen vertex at M_Delta = 1e12 max M (y >= 1e24): %.1e ; vs dil (e^I + e^II): '
        '%.1e (200 synthetic draws, M in [1e6, 1e15] GeV) -> %s' % (worst_inf, worst_dir, 'PASS' if oka else 'FAIL'))
    out['a'] = dict(pass_=bool(oka), vs_limit=worst_inf, vs_direct=worst_dir)
    # (b) the bracket loses its M_Delta axis: single configuration vs three identical ones
    rows, okb = [], True
    keys = ('R_lo', 'R_hi', 'R_core_lo', 'R_core_hi', 'R_seq_lo', 'R_seq_hi', 'R_c', 'R_c_ph')
    n_done = 0
    for t in range(40):
        if n_done >= 6:
            break
        V, D, _ = hier_dirac(r)
        mh = synth_mhat(r)
        spec = ('R', -1, float(r.uniform()))
        bits = ALL_BITS[int(r.integers(0, 8))]
        hist = ('H1', 'H2')[n_done % 2]
        try:
            L.install('L', 'f1')
            e1 = B.exact_from_mhat(mh, V, D, spec, bits, hist, True, apply_cap=False)
            L.install('L', 'band')
            B.eps_total = L.eps_total_f1                  # f = 1 in each of the three band configurations
            e3 = B.exact_from_mhat(mh, V, D, spec, bits, hist, True, apply_cap=False)
        finally:
            L.restore()
        if not (e1.get('exists') and e1.get('accepted')):
            continue
        n_done += 1
        dev = max(abs(e1[k] - e3[k]) / max(abs(e3[k]), 1e-300) for k in keys)
        ok = (3 * e1['n_configs'] == e3['n_configs']) and dev <= 1e-12
        okb &= ok
        rows.append((hist, e1['n_configs'], e3['n_configs'], dev))
    okb &= n_done >= 6
    say('C2 (b) the bracket without the M_Delta axis (%d synthetic points, both histories): (history, configurations '
        'with f = 1, with the band and f = 1 in each, max rel dev of the R edges) = %s -> %s'
        % (n_done, [(h, a, b, '%.1e' % d) for h, a, b, d in rows], 'PASS' if okb else 'FAIL'))
    out['b'] = dict(pass_=bool(okb), rows=rows)
    # (c) static audit of the pinned frozen module
    src = (L.SR / 'scripts' / 'bau_common.py').read_text(encoding='utf-8').splitlines()
    found = {k: tuple(i for i, line in enumerate(src, 1) if k in line) for k in EXPECTED_AUDIT}
    okc = found == EXPECTED_AUDIT
    say('C2 (c) static audit of bau_common.py (pinned): the lines mentioning M_DELTA, MDelta, eps_total(, f_ak(, VT_HI, '
        "IN['cap'], vt_chart( and _vt_mp( are exactly the expected ones %s -> %s" % (found, 'PASS' if okc else 'FAIL'))
    out['c'] = dict(pass_=bool(okc), found=found)
    # (d) sanity run: Test BAU's K3 with the doublet overrides installed (K3 uses none of the overridden names)
    try:
        L.install('L', 'f1')
        k3 = K.k3()
    finally:
        L.restore()
    say('C2 (d) sanity run: Test BAU K3 (asymmetries, f_AK, dilution) with the overrides installed; K3 uses none of the '
        'overridden names, so this only shows that installing them breaks nothing -> %s' % ('PASS' if k3['pass_'] else 'FAIL'))
    out['d'] = dict(pass_=bool(k3['pass_']), k3=k3)
    return dict(pass_=all(v['pass_'] for v in out.values()), parts=out)


# ------------------------------------------------------------------------------------------------------------- C3
def _probe(spec):
    """Inside a worker: the state a job installs, the card's classes, and the restore."""
    name, vi, kind, kw, sizes, sgn, cap, chart = spec
    L.restore()
    try:
        L.install(chart, 'f1', cap)
        st = L.state()
        card = B.Card('probe', kind, history='H1', **kw)
        card.classes = [c for c in card.classes if c[1] == sgn]
        return dict(name=name, kind=kind, chart=chart, state=st, classes=sorted(c[0] for c in card.classes),
                    signs=sorted({c[1] for c in card.classes}))
    finally:
        L.restore()


def _after(_):
    return dict(restored=L.is_restored())


def c3(pool):
    """C3 charts and ceilings (synthetic, rng seed(3))."""
    r = np.random.default_rng(seed(3))
    out = {}
    lim = L.VT_CEIL
    # (a) the L-II chart for s = -1 reaches the ceiling and never exceeds it; double and mpmath agree; the ceiling is the
    #     y_t^PS = sqrt(4 pi) value and lies below vt_EW (1 - 1e-9)
    try:
        L.install('L', 'f1')
        us = np.array([0.0, 0.25, 0.5, 0.75, 1 - 1e-9, 1.0, 1.5])
        sig1 = 10 ** r.uniform(-14, -6, len(us))
        vt, ex, win, vmax = B.vt_chart('R', -1, us, None, sig1, B.IN['w'])
        top = float(np.max(np.abs(vt)))
        oka = bool(np.all(ex) and np.all(np.abs(vt) <= lim) and top >= lim * (1 - 1e-7) and np.all(vt.real < 0))
        mpdev = 0.0
        with mp.workdps(40):
            for u, s1, v in zip(us, sig1, vt):
                vm = B._vt_mp(('R', -1, float(u)), mp.mpf(float(s1)), mp.mpf(B.IN['w']))
                mpdev = max(mpdev, abs(complex(vm) - v) / abs(v))
                oka &= abs(complex(vm)) <= lim
        oka &= mpdev <= 1e-12
    finally:
        L.restore()
    yt_ceil = L.doublet_of(lim)['y_t_PS']
    below = lim < L.VT_EW * (1 - B.U_EPS)
    oka &= abs(yt_ceil / L.YT_PERT - 1) <= 1e-12 and below
    say('C3 (a) L-II chart: max |vt| %.10e GeV against vt_ceil %.10e (reached to 1e-7: %s) ; never above ; mpmath chart = '
        'double to %.1e ; y_t^PS at vt_ceil %.15f (sqrt(4 pi) %.15f) ; vt_ceil below vt_EW (1 - 1e-9): %s -> %s'
        % (top, lim, top >= lim * (1 - 1e-7), mpdev, yt_ceil, L.YT_PERT, below, 'PASS' if oka else 'FAIL'))
    out['a'] = dict(pass_=bool(oka), max_vt=top, ceiling=lim, mp_dev=mpdev, yt_at_ceiling=yt_ceil)
    # (b) s = -1: every branch exists (double at 2000 points, mpmath at 40)
    n_all, n_pts, mp_ok = 0, 0, 0
    try:
        L.install('L', 'f1')
        for t in range(2000):
            V, D, _ = hier_dirac(r)
            mh = synth_mhat(r, 1e-7)
            sig, UZ = B.z_takagi_batch(mh[None], V, D)
            vt, ex, win, vmax = B.vt_chart('R', -1, np.array([r.uniform()]), None, sig[:, 0], B.IN['w'])
            oks = [bool(B.roots_batch(sig, vt, B.IN['w'], bits)[1][0]) for bits in ALL_BITS]
            n_pts += 1
            n_all += all(oks) and bool(ex[0])
            if t < 40:
                G, okm, vtu, cm = B.reconstruct_mp(mh, V, D, ('R', -1, float(r.uniform())), B.IN['w'],
                                                   ALL_BITS[t % 8])
                mp_ok += bool(okm) and abs(vtu) <= lim
    finally:
        L.restore()
    okb = n_all == n_pts and mp_ok == 40
    say('C3 (b) s = -1 existence: all 8 branches at %d of %d synthetic points (double) ; mpmath reconstruction exists and '
        'stays within vt_ceil at %d of 40 -> %s' % (n_all, n_pts, mp_ok, 'PASS' if okb else 'FAIL'))
    out['b'] = dict(pass_=bool(okb), n=n_pts, all8=n_all, mp_ok=mp_ok)
    # (c) L-II+ (s = +1): ceiling min(vt_ceil, w sigma_1^2/4)
    bad_in = bad_out = bad_top = n_in = n_out = 0
    try:
        L.install('L', 'f1')
        for t in range(2000):
            V, D, _ = hier_dirac(r)
            mh = synth_mhat(r, 1e-7)
            sig, UZ = B.z_takagi_batch(mh[None], V, D)
            vt, ex, win, vmax = B.vt_chart('R', +1, np.array([r.uniform()]), None, sig[:, 0], B.IN['w'])
            edge = B.IN['w'] * sig[0, 0] ** 2 / 4
            if ex[0]:
                n_in += 1
                bad_top += abs(vt[0]) > min(lim, edge)
                bad_in += not all(bool(B.roots_batch(sig, vt, B.IN['w'], bits)[1][0]) for bits in ALL_BITS)
            if edge < lim:
                n_out += 1
                bad_out += any(bool(B.roots_batch(sig, np.array([edge * (1 + 1e-6) + 0j]), B.IN['w'], bits)[1][0])
                               for bits in ALL_BITS)
    finally:
        L.restore()
    okc = bad_in == 0 and bad_out == 0 and bad_top == 0 and n_in > 100 and n_out > 100
    say('C3 (c) L-II+ chart (s = +1): %d existing chart points, branch failures %d, above min(vt_ceil, w sigma_1^2/4) %d ; '
        '%d points with w sigma_1^2/4 below vt_ceil, branches existing just above that limit %d -> %s'
        % (n_in, bad_in, bad_top, n_out, bad_out, 'PASS' if okc else 'FAIL'))
    out['c'] = dict(pass_=bool(okc), n_in=n_in, bad_in=bad_in, bad_top=bad_top, n_out=n_out, bad_out=bad_out)
    # (d) round trips of the doublet quantities
    worst = 0.0
    for t in range(1000):
        avt = 10 ** r.uniform(-14, math.log10(lim))
        d = L.doublet_of(avt)
        worst = max(worst, abs(d['w_L'] ** 2 / (2 * L.W_BAU) - avt) / avt, abs(d['sin2'] - d['w_L'] ** 2 / L.V246 ** 2),
                    abs(L.W_BAU * (d['w_L'] / L.W_D) ** 2 - avt) / avt,
                    abs((1 - (L.MT_MR / (L.V174 * d['y_t_PS'])) ** 2) - d['sin2']) / max(d['sin2'], 1e-3),
                    abs(d['tan_theta'] ** 2 / (1 + d['tan_theta'] ** 2) - d['sin2']) / max(d['sin2'], 1e-3),
                    abs(d['mu_over_kLwd'] * math.sqrt(2) - d['tan_theta']) / max(d['tan_theta'], 1e-3))
    y_at = L.doublet_of(L.SIN2_YT1 * L.VT_EW)['y_t_PS']
    wd = 2 * B.M_WR / B.G_R
    okd = worst <= 1e-12 and abs(y_at - 1) <= 1e-12 and abs(wd / L.W_D - 1) <= 1e-15
    say('C3 (d) round trips w_L <-> |vt| <-> sin^2 theta <-> tan theta <-> y_t^PS <-> mu_Phi/(kappa_L w_d) and vt = '
        '-w_BAU (w_L/w_d)^2 = -w_L^2/(2 w_BAU): max dev %.1e ; y_t^PS at sin^2 = %.6f: %.15f ; w_d = 2 M_WR/g_R = sqrt2 '
        'w_BAU: %.1e -> %s' % (worst, L.SIN2_YT1, y_at, abs(wd / L.W_D - 1), 'PASS' if okd else 'FAIL'))
    out['d'] = dict(pass_=bool(okd), dev=worst, yt_at_threshold=y_at)
    # (e) worker plumbing
    specs = L.job_specs()
    probes = pool.map(_probe, specs)
    oke = True
    for spec, pr in zip(specs, probes):
        name, vi, kind, kw, sizes, sgn, cap, chart = spec
        st = pr['state']
        oke &= (st['VT_HI'] == {'L': L.VT_HI_L, 'U': L.VT_HI_L, 'Y': L.VT_HI_Y}[chart]
                and st['vt_chart'] == ('vt_chart_U' if chart == 'U' else 'vt_chart')
                and st['_vt_mp'] == ('_vt_mp_U' if chart == 'U' else '_vt_mp')
                and st['M_DELTA'] == [B.IN['mR']] and st['eps_total'] == 'eps_total_f1'
                and st['cap'] == cap and st['S_SCAN'] == L.S_SCAN_L)
        oke &= pr['classes'] == (list(range(8, 16)) if sgn > 0 else list(range(8))) and pr['signs'] == [sgn]
    aft = pool.map(_after, range(4 * L.NPROC))
    oke &= all(x['restored'] for x in aft)
    say('C3 (e) worker plumbing: each job installs its chart (L, U or Y), one M_Delta configuration with f = 1, its cap and '
        'the scan seeds, keeps the eight classes of its sign (V6-L: its eight branch classes), and restores the frozen '
        'state -> %s' % ('PASS' if oke else 'FAIL'))
    out['e'] = dict(pass_=bool(oke), probes=probes)
    # (f) V6-L chart (complex vt, Test BAU's V6 window) with the L-II ceiling
    n_pts, n_ok, bad_top, mpdev, win_min = 0, 0, 0, 0.0, 1.0
    try:
        L.install('L', 'f1')
        for t in range(2000):
            V, D, _ = hier_dirac(r)
            mh = synth_mhat(r, 1e-7)
            sig, UZ = B.z_takagi_batch(mh[None], V, D)
            uvt, uth = (np.array([1.0]) if t == 0 else np.array([r.uniform()])), np.array([r.uniform()])
            vt, ex, win, vmax = B.vt_chart('C', 0, uvt, uth, sig[:, 0], B.IN['w'])
            n_pts += 1
            bad_top += abs(vt[0]) > lim * (1 + 1e-12)
            win_min = min(win_min, float(win[0]))
            n_ok += all(bool(B.roots_batch(sig, vt, B.IN['w'], bits)[1][0]) for bits in ALL_BITS)
            if t < 40:
                with mp.workdps(40):
                    vm = B._vt_mp(('C', float(uvt[0]), float(uth[0])), mp.mpf(float(sig[0, 0])), mp.mpf(B.IN['w']))
                mpdev = max(mpdev, abs(complex(vm) - vt[0]) / abs(vt[0]))
    finally:
        L.restore()
    okf = n_ok == n_pts and bad_top == 0 and mpdev <= 1e-12
    say('C3 (f) V6-L chart (complex vt, Test BAU V6 window, |vt| <= vt_ceil): all 8 branches at %d of %d synthetic points ; '
        'above vt_ceil %d ; smallest window fraction %.2e ; mpmath chart = double to %.1e -> %s'
        % (n_ok, n_pts, bad_top, win_min, mpdev, 'PASS' if okf else 'FAIL'))
    out['f'] = dict(pass_=bool(okf), n=n_pts, all8=n_ok, bad_top=bad_top, window_min=win_min, mp_dev=mpdev)
    # (g) L-II-U chart: edge min(vt_ceil, 24.75 w sigma_1^2 (1 - 1e-9)); every chart point untuned (Delta <= 10)
    n_pts, n_ex, n_ok, bad_top, bad_tuned, reach, mpdev, mp_ok = 0, 0, 0, 0, 0, 0.0, 0.0, 0
    try:
        L.install('U', 'f1')
        for t in range(2000):
            V, D, _ = hier_dirac(r)
            mh = synth_mhat(r, 1e-7)
            sig, UZ = B.z_takagi_batch(mh[None], V, D)
            edge = min(lim, L.UNTUNED_K * B.IN['w'] * sig[0, 0] ** 2 * (1 - B.U_EPS))
            us = np.array([r.uniform(), 1 - 1e-9])
            vt, ex, win, vmax = B.vt_chart('R', -1, us, None, np.repeat(sig[:, 0], 2), B.IN['w'])
            n_pts += 1
            if not ex[0]:
                continue
            n_ex += 1
            bad_top += int(np.any(np.abs(vt) > edge * (1 + 1e-12)))
            reach = max(reach, 1 - abs(vt[1]) / edge)
            deltas = []
            ok8 = True
            for bits in ALL_BITS:
                y, okb_, cm = B.roots_batch(sig, vt[:1], B.IN['w'], bits)
                ok8 &= bool(okb_[0])
                deltas.append(float(np.max(cm[0])))
            n_ok += ok8
            bad_tuned += max(deltas) > B.TUNE
            if mp_ok < 40:
                with mp.workdps(40):
                    vm = B._vt_mp(('R', -1, float(us[0])), mp.mpf(float(sig[0, 0])), mp.mpf(B.IN['w']))
                if vm is not None:
                    mpdev = max(mpdev, abs(complex(vm) - vt[0]) / abs(vt[0]))
                    G, okm, vtu, cmm = B.reconstruct_mp(mh, V, D, ('R', -1, float(us[0])), B.IN['w'], ALL_BITS[t % 8])
                    mp_ok += bool(okm) and max(cmm) <= B.TUNE
    finally:
        L.restore()
    okg = n_ex > 100 and n_ok == n_ex and bad_top == 0 and bad_tuned == 0 and reach <= 1e-7 and mpdev <= 1e-12 and \
        mp_ok == 40
    say('C3 (g) L-II-U chart (vt < 0, edge min(vt_ceil, 24.75 w sigma_1^2 (1 - 1e-9))): %d existing of %d synthetic points, '
        'all 8 branches at %d, above the edge %d, TUNED %d, edge reached to %.1e ; mpmath chart = double to %.1e, mpmath '
        'reconstruction untuned at %d of 40 -> %s'
        % (n_ex, n_pts, n_ok, bad_top, bad_tuned, reach, mpdev, mp_ok, 'PASS' if okg else 'FAIL'))
    out['g'] = dict(pass_=bool(okg), n=n_pts, n_exist=n_ex, all8=n_ok, bad_top=bad_top, tuned=bad_tuned, reach=reach,
                    mp_dev=mpdev, mp_ok=mp_ok)
    # (h) L-II-Y chart: ceiling at the RV-YT1 threshold
    try:
        L.install('Y', 'f1')
        us = np.array([0.0, 0.5, 1 - 1e-9, 1.0, 1.5])
        sig1 = 10 ** r.uniform(-14, -6, len(us))
        vt, ex, win, vmax = B.vt_chart('R', -1, us, None, sig1, B.IN['w'])
        topy = float(np.max(np.abs(vt)))
        with mp.workdps(40):
            vms = [complex(B._vt_mp(('R', -1, float(u)), mp.mpf(float(s1)), mp.mpf(B.IN['w']))) for u, s1 in zip(us, sig1)]
    finally:
        L.restore()
    yts = [L.doublet_of(abs(v))['y_t_PS'] for v in vt]
    y_th = L.doublet_of(L.VT_YT1)['y_t_PS']
    okh = bool(np.all(ex) and topy <= L.VT_YT1 and topy >= L.VT_YT1 * (1 - 1e-7) and max(yts) <= 1.0 and
               abs(y_th - 1) <= 1e-12 and max(abs(a - b) / abs(b) for a, b in zip(vms, vt)) <= 1e-12)
    say('C3 (h) L-II-Y chart: max |vt| %.10e GeV against the RV-YT1 threshold %.10e (reached to 1e-7), largest y_t^PS '
        '%.12f, y_t^PS at the threshold %.15f, mpmath = double -> %s' % (topy, L.VT_YT1, max(yts), y_th,
                                                                          'PASS' if okh else 'FAIL'))
    out['h'] = dict(pass_=bool(okh), max_vt=topy, ceiling=L.VT_YT1, yt_max=max(yts))
    return dict(pass_=all(v['pass_'] for v in out.values()), parts=out)


# ------------------------------------------------------------------------------------------------------------- C4
C4_KEYS = ('R_lo', 'R_hi', 'R_core_lo', 'R_core_hi', 'R_seq_lo', 'R_seq_hi', 'R_core_seq_lo', 'R_core_seq_hi', 'R_c',
           'R_c_ph', 'avt', 'Delta', 'DL2_max', 'ml', 'Sigma', 'mbb', 'f_top')
C4_EXACT = ('accepted', 'exists', 'hierarchical', 'hierarchical_alt', 'DL2', 'n_configs', 'dominant', 'staged', 'tail',
            'relevant', 'cls', 'sgn', 'heavy_overlap', 'env_fallback')


def _num(x):
    if isinstance(x, str) and x in ('inf', '-inf', 'nan'):
        return float(x)
    return x


def _rel(a, b):
    """Relative deviation; 0 when both are the same non-finite value (or both NaN), inf when only one is finite or one
    is missing."""
    a, b = _num(a), _num(b)
    if a is None or b is None:
        return 0.0 if a is b else math.inf
    a, b = float(a), float(b)
    if math.isnan(a) or math.isnan(b):
        return 0.0 if (math.isnan(a) and math.isnan(b)) else math.inf
    if math.isinf(a) or math.isinf(b):
        return 0.0 if a == b else math.inf
    return abs(a - b) / max(abs(b), 1e-300)


def _c4_point(task):
    h, e = task
    L.restore()
    card = B.Card('T0-P(real)', 'R', history=h)
    cls = [c for c in card.classes if c[0] == int(e['cls'])][0]
    try:
        L.install(chart='BAU', vertex='band', cap=L.CAP, scan=True)       # the wrapper with the M_Delta band restored
        f = B.exact_eval(card, e['u'], cls)
        jp, jf, inf = B.fast_eval(card, np.asarray(e['u'], float)[None], cls, R._TABS)
    finally:
        L.restore()
    dev, mism = 0.0, []
    for k in C4_KEYS:
        if k in e or k in f:
            if (k in e) != (k in f):
                mism.append(k)
                continue
            dev = max(dev, _rel(f[k], e[k]))
    if ('M' in e) != ('M' in f):
        mism.append('M')
    elif 'M' in e:
        dev = max([dev] + [_rel(a, b) for a, b in zip(f['M'], e['M'])])
    for k in C4_EXACT:
        if (k in e or k in f) and B._jsonable(f.get(k)) != _num(e.get(k)):
            mism.append(k)
    rc = float(inf['R_central'][0]) if 'R_central' in inf else float('nan')
    fdev = max(_rel(float(jf[0]), e.get('J_fast')), _rel(float(jp[0]), e.get('J_fast_pass')),
               _rel(rc, e.get('R_fast_central', float('nan'))))
    return dict(history=h, cls=int(e['cls']), accepted=bool(e.get('accepted')), dev=dev, fast_dev=fdev, mism=mism)


def c4_sample():
    """All recorded strict passes of T0-P(real) (both histories) plus 12 seeded random accepted and 2 random
    non-accepted exact points per history."""
    run1 = json.loads(L.RUN1_JSON.read_text(encoding='utf-8'))
    r = np.random.default_rng(seed(4))
    tasks = []
    for h in ('H1', 'H2'):
        ex = [L._numeric(e) for e in run1['cards']['T0-P(real)|' + h]['exact']]
        strict = [e for e in ex if e.get('accepted') and all(L._ORIG['passes'](e))]
        rest = [e for e in ex if e.get('accepted') and not all(L._ORIG['passes'](e))]
        nacc = [e for e in ex if not e.get('accepted')]
        tasks += [(h, e) for e in strict]
        tasks += [(h, rest[i]) for i in sorted(r.choice(len(rest), size=min(12, len(rest)), replace=False))]
        if nacc:
            tasks += [(h, nacc[i]) for i in sorted(r.choice(len(nacc), size=min(2, len(nacc)), replace=False))]
    return tasks


def c4(pool):
    tasks = c4_sample()
    res = pool.map(_c4_point, tasks)
    n_strict = sum(1 for (h, e) in tasks if e.get('accepted') and all(L._ORIG['passes'](e)))
    worst = max(x['dev'] for x in res)
    fworst = max(x['fast_dev'] for x in res)
    mism = [x for x in res if x['mism']]
    ok = (n_strict == 31) and worst <= 1e-9 and fworst <= 1e-9 and not mism
    say('C4 inheritance: %d recorded run-1 exact points of T0-P(real) (the %d strict passes, both signs, and seeded random '
        'accepted and non-accepted points) re-evaluated through the wrapper with the M_Delta band and Test BAU\'s chart '
        'restored: exact records max rel dev %.1e, fast objectives max rel dev %.1e, field mismatches %d -> %s'
        % (len(tasks), n_strict, worst, fworst, len(mism), 'PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok), n=len(tasks), n_strict=n_strict, dev=worst, fast_dev=fworst,
                mismatches=[(x['history'], x['cls'], x['mism']) for x in mism])


# ------------------------------------------------------------------------------------------------------------- C5 (b)
def _fake(R_lo, R_hi, sin2, hier=True, Delta=1.0, DL2=False, sgn=-1, cls=0):
    avt = sin2 * L.VT_EW
    e = dict(accepted=True, exists=True, R_lo=R_lo, R_hi=R_hi, R_core_lo=R_lo, R_core_hi=R_hi, R_seq_lo=R_lo,
             R_seq_hi=R_hi, R_core_seq_lo=R_lo, R_core_seq_hi=R_hi, DL2=DL2, hierarchical=hier, hierarchical_alt=hier,
             Delta=Delta, heavy_overlap=0, avt=avt, sgn=sgn, cls=cls, ml=1e-3, Sigma=0.06, mbb=1e-3, delta=3.7, s23=0.47,
             thvt=math.pi, window=1.0, M=[1e10, 1e12, 1e13], dominant=1, u=[0.5] * 6)
    e['doublet'] = L.doublet_of(avt)
    return e


def _fake_job(label, exact, marginal=False, reasons=None, T_c=1e12):
    ex = [e for e in exact if e.get('accepted')]
    strict = [e for e in ex if all(B.passes(e))]
    res = dict(exact=exact, stats=[])
    lab_yt, dg_yt, rs_yt = L.label_yt1(res)
    summary = dict(label=label, label_RV_HIER10=label, label_RV_TUNE100=label, label_RV_SEQ=label, marginal=marginal,
                   theory_limited_reasons=reasons or [])
    extra = dict(kind='R', label_RV_YT1=lab_yt, RV_YT1_reasons=rs_yt, strict=L.strict_ranges(strict, T_c, 'R'))
    return dict(res=res, summary=summary, extra=extra)


def c5b():
    """C5 (b): the label logic on hand-made exact records (referee r1 finding 14; r2 findings 1-3, 5 and 8)."""
    checks = []
    Tc = {h: B.HISTORIES[h]['T_c'] for h in ('H1', 'H2')}

    def both(*comps):
        return {'H1': list(comps), 'H2': list(comps)}
    # EW-DOMINATED and CEILING (a card's own labels)
    pa = [_fake(5, 9, 0.6), _fake(5, 9, 0.7)]
    pb = [_fake(5, 9, 0.6), _fake(5, 9, 0.3)]
    pc = [_fake(5, 9, 0.96), _fake(5, 9, 0.9 * L.VT_CEIL / L.VT_EW + 1e-6)]
    va = L.card_verdict('X', _fake_job('PASS', pa), _fake_job('PASS', pa))
    vb = L.card_verdict('X', _fake_job('PASS', pb), _fake_job('FAIL', [_fake(0.01, 0.02, 0.5)]))
    vc = L.card_verdict('X', _fake_job('PASS', pc), _fake_job('PASS', pc))
    checks.append(('EW-DOMINATED true', va['ew_dominated'] is True))
    checks.append(('EW-DOMINATED false (mixed)', vb['ew_dominated'] is False))
    checks.append(('CEILING true (y_t > 2 or |vt| >= 0.9 vt_ceil)', vc['ceiling'] is True))
    checks.append(('CEILING false (interior pass)', va['ceiling'] is False))
    # TUNE-EDGE and the Delta <= 5 count (r2 finding 3)
    pe = [_fake(5, 9, 0.4, Delta=9.5), _fake(5, 9, 0.5, Delta=9.99)]
    pf = [_fake(5, 9, 0.4, Delta=9.5), _fake(5, 9, 0.5, Delta=4.0)]
    ve = L.card_verdict('X', _fake_job('PASS', pe), _fake_job('PASS', pe))
    vf = L.card_verdict('X', _fake_job('PASS', pf), _fake_job('PASS', pe))
    checks.append(('TUNE-EDGE true (every strict pass has Delta > 9)', ve['tune_edge'] is True))
    checks.append(('TUNE-EDGE false (a strict pass with Delta <= 9)', vf['tune_edge'] is False))
    checks.append(('count of strict passes with Delta <= 5', vf['strict']['H1']['n_delta_le_5'] == 1 and
                   ve['strict']['H1']['n_delta_le_5'] == 0 and ve['strict']['H1']['n_tune_edge'] == 2))
    # MARGINAL over two PASS histories
    vm1 = L.card_verdict('X', _fake_job('PASS', pa, marginal=True), _fake_job('PASS', pa, marginal=True))
    vm2 = L.card_verdict('X', _fake_job('PASS', pa, marginal=True), _fake_job('PASS', pa, marginal=False))
    checks.append(('MARGINAL when both PASS histories are marginal', vm1['marginal'] is True))
    checks.append(('not MARGINAL when one PASS history is not', vm2['marginal'] is False))
    # RV-YT1 of a card
    lab, dg, rs = L.label_yt1(dict(exact=[_fake(5, 9, 0.9)], stats=[]))
    checks.append(('RV-YT1 THEORY-LIMITED with yt first, no near-miss', lab == 'THEORY-LIMITED' and rs[:1] == ['yt']
                   and 'near-miss' not in rs))
    lab2, dg2, rs2 = L.label_yt1(dict(exact=[_fake(5, 9, 0.5)], stats=[]))
    checks.append(('RV-YT1 PASS at y_t^PS <= 1', lab2 == 'PASS'))
    # the L-II union: L-II + L-II-U + L-II-Y (r2 finding 1)
    lii = _fake_job('FINE-TUNED-ONLY', [_fake(5, 9, 0.9, Delta=30.0)])
    liu = _fake_job('PASS', [_fake(3, 6, 0.4, Delta=4.0)])
    liu_f = _fake_job('FAIL', [_fake(0.01, 0.02, 0.4, Delta=4.0)])
    liy_p = _fake_job('PASS', [_fake(3, 6, 0.7, Delta=6.0)])
    liy_f = _fake_job('FAIL', [_fake(0.01, 0.02, 0.5)])
    un = L.pooled_verdict(both(('L-II', lii), ('L-II-U', liu), ('L-II-Y', liy_f)), Tc)
    checks.append(('L-II union PASS from the untuned sub-scan', un['label']['primary'] == 'PASS'))
    uy = L.pooled_verdict(both(('L-II', lii), ('L-II-U', liu_f), ('L-II-Y', liy_p)), Tc)
    checks.append(('L-II union PASS from L-II-Y alone, with RV-YT1 PASS (never better than the union)',
                   uy['label']['primary'] == 'PASS' and uy['label_RV_YT1']['primary'] == 'PASS'
                   and {r['card'] for r in uy['strict_records']['H1']} == {'L-II-Y'}))
    un2 = L.pooled_verdict({'H1': [('L-II', _fake_job('FAIL', [_fake(0.01, 0.02, 0.5)])), ('L-II-U', _fake_job('EMPTY', [])),
                                   ('L-II-Y', _fake_job('EMPTY', []))],
                            'H2': [('L-II', _fake_job('FAIL', [_fake(0.01, 0.02, 0.5)])),
                                   ('L-II-U', _fake_job('FAIL', [_fake(0.01, 0.02, 0.3)])),
                                   ('L-II-Y', _fake_job('FAIL', [_fake(0.01, 0.02, 0.2)]))]}, Tc)
    checks.append(('union FAIL from FAIL and EMPTY components', un2['label']['H1'] == 'FAIL' and
                   un2['label']['primary'] == 'FAIL'))
    # RV-YT1 over the union: THEORY-LIMITED with 'yt' first when only y_t^PS > 1 passes exist
    lii_hi = _fake_job('PASS', [_fake(5, 9, 0.9)])
    liu_hi = _fake_job('PASS', [_fake(5, 9, 0.85)])
    liy_tl = _fake_job('THEORY-LIMITED', [_fake(0.5, 2, 0.5)], reasons=['configuration'])
    ry = L.pooled_verdict(both(('L-II', lii_hi), ('L-II-U', liu_hi), ('L-II-Y', liy_tl)), Tc)
    checks.append(('RV-YT1 of the union THEORY-LIMITED with yt first, no near-miss', ry['label']['primary'] == 'PASS'
                   and ry['label_RV_YT1']['H1'] == 'THEORY-LIMITED' and ry['RV_YT1_reasons']['H1'][:1] == ['yt']
                   and 'near-miss' not in ry['RV_YT1_reasons']['H1']))
    # pooled labels (r2 finding 2): the card's own label is recorded as a component
    v3own = _fake_job('FINE-TUNED-ONLY', [_fake(5, 9, 0.6, Delta=40.0)])
    pv3 = L.pooled_verdict(both(('V3-L', v3own), ('L-II', lii), ('L-II-U', liu), ('L-II-Y', liy_f)), Tc)
    checks.append(('V3-L pooled PASS from the L-II union, own label recorded', pv3['label']['primary'] == 'PASS'
                   and pv3['components']['V3-L']['H1'] == 'FINE-TUNED-ONLY'))
    ep = _fake(4, 8, 0.3, sgn=+1, cls=9)
    ep['thvt'] = 0.0
    pv6 = L.pooled_verdict(both(('V6-L', _fake_job('FAIL', [_fake(0.01, 0.02, 0.5, sgn=0)])),
                                ('L-II', _fake_job('FAIL', [_fake(0.01, 0.02, 0.5)])), ('L-II-U', liu_f),
                                ('L-II-Y', liy_f), ('L-II+', _fake_job('PASS', [ep]))), Tc, kind='C')
    checks.append(('V6-L pooled PASS from L-II+ alone', pv6['label']['primary'] == 'PASS'
                   and {r['card'] for r in pv6['strict_records']['H2']} == {'L-II+'} and pv6['strict']['H1']['vt'] is None))
    # the doublet-content label: parity and flags (r2 finding 8 (b))
    d1 = L.doublet_content(dict(label=dict(primary='FAIL')), dict(label=dict(primary='PASS')))
    d2 = L.doublet_content(dict(label=dict(primary='PASS')), dict(label=dict(primary='THEORY-LIMITED')))
    d3 = L.doublet_content(dict(label=dict(primary='PASS')), dict(label=dict(primary='PASS')))
    checks.append(('doublet content PASS under P o Z2^L', d1['label'] == 'PASS' and d1['parity'] == L.PARITY['L-II+']))
    checks.append(('doublet content PASS under P', d2['label'] == 'PASS' and d2['parity'] == L.PARITY['L-II']))
    checks.append(('doublet content PASS under both', d3['label'] == 'PASS' and d3['parity'] == 'both'))
    d4 = L.doublet_content(vc, dict(label=dict(primary='THEORY-LIMITED')))
    d5 = L.doublet_content(vc, va)
    checks.append(('doublet-content flags: those of the card that gives it; under both, those both carry',
                   d4['ceiling'] is True and d5['ceiling'] is False and d5['parity'] == 'both'))
    # best R_pass (r2 finding 5)
    t1 = _fake(3.0, 5.0, 0.5)
    t1['R_core_lo'] = 0.01                                       # tail dominated: R_pass 0.02
    t2 = _fake(8.0, 9.0, 0.5, DL2=True)                          # DL2: excluded
    t3 = _fake(7.0, 9.0, 0.5, Delta=30.0)                        # TUNED: excluded
    t4 = _fake(9.0, 9.5, 0.5, hier=False)                        # not HIERARCHICAL: excluded
    t5 = _fake(0.7, 2.0, 0.5)                                    # R_pass 0.7
    checks.append(('best R_pass = min(R_lo, 2 R_core_lo) at accepted, non-DL2, hierarchical, untuned points',
                   abs(L.best_r_pass([t1, t2, t3, t4, t5]) - 0.7) < 1e-15 and abs(L.best_r_pass([t1]) - 0.02) < 1e-15
                   and L.best_r_pass([t2, t3, t4]) is None))

    # card F-L counts, with a non-reproduced and a not-evaluated row
    def row(inside_L, passes, strict, yt1, reproduced=True):
        d = L.doublet_of((0.9 if inside_L else 0.99) * L.VT_EW)
        return dict(evaluated=True, reproduced=reproduced, doublet=d, passes_L=passes and inside_L,
                    strict_L=strict and inside_L, passes_yt1=yt1 and passes and inside_L)
    rows = [row(True, True, True, False), row(True, True, False, False), row(False, True, True, False),
            row(True, True, True, False, reproduced=False), dict(evaluated=False)]
    cnt = L.fl_counts(rows)
    checks.append(('F-L counts', cnt == dict(n=5, not_reproduced=1, not_evaluated=1, inside_edge=3, inside_L=2, passes=2,
                                            strict=1, passes_RV_YT1=0)))
    # strict ranges of the complex card record |vt| and arg vt (r1 finding 6)
    e6 = _fake(5, 9, 0.5, sgn=0)
    e6['thvt'] = 2.9
    s6 = L.strict_ranges([e6], 1e12, 'C')
    checks.append(('complex card records |vt| and arg vt', s6['vt'] is None and s6['thvt'] == (2.9, 2.9) and
                   abs(s6['avt'][0] - e6['avt']) == 0))
    bad = [c[0] for c in checks if not c[1]]
    ok = not bad
    say('C5 (b) label logic on hand-made records (%d cases: EW-DOMINATED, CEILING, TUNE-EDGE and the Delta count, '
        'MARGINAL, RV-YT1, the L-II union with L-II-Y, RV-YT1 of the union, the pooled labels of V3-L and V6-L, the '
        'doublet-content parity and flags, best R_pass, F-L counts, the complex-card record): failures %s -> %s'
        % (len(checks), bad, 'PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok), n=len(checks), failures=bad)


# ------------------------------------------------------------------------------------------------------------- C5
def c5(pool):
    """(a) Synthetic end-to-end pipeline (in-process): baul_common's job runner, labels, verdict line and card F-L on the
    synthetic texture at tiny sizes (all eight cards, both histories); (b) the label logic on hand-made records."""
    tasks = []
    for name, vi, kind, kw, sizes, sgn, cap, chart in L.job_specs():
        kw2 = dict(kw)
        kw2.update(L.synth_kw())
        for hist in ('H1', 'H2'):
            tasks.append((len(tasks), name, vi, kind, kw2, L.SIZES_TINY, sgn, cap, chart, hist))
    t0 = time.time()
    results, failed, checks = {}, [], []
    for idx, res, summary, extra, lines, secs in pool.imap_unordered(L.run_l_job, sorted(tasks, key=lambda t: -L.job_cost(t))):
        t = tasks[idx]
        if res is None:
            failed.append((t[1], t[9], lines[-1][:400]))
            continue
        results[idx] = dict(res=res, summary=summary, extra=extra)
        name, vi, sgn, cap, chart, hist = t[1], t[2], t[6], t[7], t[8], t[9]
        st = extra['state_during']
        ok = (extra['classes'] == set(range(8, 16) if sgn > 0 else range(8))
              and extra['seeds'] == L.expected_seeds(vi, sgn, hist)
              and extra['max_abs_vt'] <= L.CHART_CEIL[chart] * (1 + 1e-12)
              and extra['n_outside_ceiling'] == 0 and (chart != 'U' or extra['n_tuned_accepted'] == 0)
              and st['VT_HI'] == {'L': L.VT_HI_L, 'U': L.VT_HI_L, 'Y': L.VT_HI_Y}[chart]
              and st['vt_chart'] == ('vt_chart_U' if chart == 'U' else 'vt_chart') and st['eps_total'] == 'eps_total_f1'
              and st['M_DELTA'] == [B.IN['mR']] and st['cap'] == cap
              and all('doublet' in e for e in res['exact']) and all(e['sgn'] == sgn for e in res['exact']))
        checks.append((name, hist, bool(ok), len(res['exact']), round(secs)))
    wall = time.time() - t0
    line, fl_ok, V = '', False, None
    if not failed:
        V = L.assemble(tasks, results)
        FL = L.card_FL(synth=True, log=lambda *a: None)
        fl_ok = FL['counts'].get('n') == len(L.fl_points()) and FL['synthetic'] and \
            all('vt_recorded' not in x for x in FL['rows'])
        line = L.verdict_line(V, FL)
        json.dumps(B._jsonable(dict(V=V, FL=FL, jobs={i: v['extra'] for i, v in results.items()})))
    aft = pool.map(_after, range(4 * L.NPROC))
    restored = all(x['restored'] for x in aft)
    oka = (not failed) and all(c[2] for c in checks) and fl_ok and line.startswith('Test BAU-L: doublet content') \
        and restored
    say('C5 (a) synthetic end-to-end (%d jobs at sizes %s on the synthetic texture, %.0f s wall): failed %s ; per-job checks '
        '(name, history, ok, exact points, s) %s ; F-L synthetic rows ok (no recorded vt written) %s ; worker state '
        'restored %s -> %s' % (len(tasks), L.SIZES_TINY[:5], wall, failed, checks, fl_ok, restored,
                              'PASS' if oka else 'FAIL'))
    say('C5 synthetic verdict line (not a T0 result): %s' % line)
    b = c5b()
    ok = oka and b['pass_']
    say('C5 -> %s' % ('PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok), a=dict(pass_=bool(oka), failed=failed, checks=checks, wall_s=wall, line=line), b=b)


def main():
    ctx = L.startup('controls')
    controls = {}
    hdr('C0 pins, constants, seeds')
    controls['C0'] = dict(pass_=ctx['pins']['pass_'], pins=ctx['pins'])
    hdr('C1 the sign of the doublet type II')
    t = time.time()
    controls['C1'] = c1()
    say('[C1 %.0f s]' % (time.time() - t))
    hdr('C2 the type-II vertex without M_Delta')
    t = time.time()
    controls['C2'] = c2()
    say('[C2 %.0f s]' % (time.time() - t))
    mpc = multiprocessing.get_context('spawn')
    hdr('kappa tables (worker pool of %d)' % L.NPROC)
    with mpc.Pool(L.NPROC) as pool:
        tabs = B.build_tables(pool)
    with mpc.Pool(L.NPROC, initializer=R._init, initargs=(tabs,)) as pool:
        hdr('C3 the charts and their ceilings')
        t = time.time()
        controls['C3'] = c3(pool)
        say('[C3 %.0f s]' % (time.time() - t))
        hdr('C4 inheritance (recorded Test BAU run-1 points, M_Delta band restored)')
        t = time.time()
        controls['C4'] = c4(pool)
        say('[C4 %.0f s]' % (time.time() - t))
        hdr('C5 synthetic end-to-end pipeline and the label logic')
        t = time.time()
        controls['C5'] = c5(pool)
        say('[C5 %.0f s]' % (time.time() - t))
    allp = all(v['pass_'] for v in controls.values())
    hdr('controls: %s' % ('ALL PASS' if allp else 'FAILED: ' + ', '.join(k for k, v in controls.items()
                                                                          if not v['pass_'])))
    recs = {}
    for k, v in controls.items():
        recs[k] = {kk: vv for kk, vv in v.items() if kk != 'pass_'}
        recs[k]['pass'] = bool(v['pass_'])
    L.save(ctx, dict(all_pass=bool(allp), controls=recs))


if __name__ == '__main__':
    main()

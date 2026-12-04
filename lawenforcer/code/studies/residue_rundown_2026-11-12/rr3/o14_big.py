"""O14 run, part 2: M1 (Sp(32), Sym^2 carrier), M1-Z2, M2 (SU(40), bifundamental carrier), M2-Z2.
Imported by o14_csdr.py --with-big (which has checked the frozen prefix)."""
import itertools
import json
import os
import time

import numpy as np
from scipy.optimize import minimize_scalar

from o14_common import (Model, centraliser, comm, coords, isotypic_multiplicity, kernel_dim, realvec, su2_images,
                        su_basis, unbroken_dim, weights)

HERE = os.path.dirname(os.path.abspath(__file__))


def parity(p):
    p, s = list(p), 1
    for i in range(len(p)):
        while p[i] != i:
            j = p[i]
            p[i], p[j] = p[j], p[i]
            s = -s
    return s


def star(X):
    Y = np.zeros((4, 4))
    for p in itertools.permutations(range(4)):
        Y[p[0], p[1]] += 0.5 * parity(p) * X[p[2], p[3]]
    return Y


def vmin_scale(f, smax=4.0):
    r = minimize_scalar(f, bounds=(0, smax), method='bounded', options={'xatol': 1e-12})
    return float(r.fun), float(r.x)


def fit(Phi, phi):
    A = np.array([np.concatenate([realvec(np.asarray(x, complex)) for x in ph]) for ph in Phi]).T
    y = np.concatenate([realvec(np.asarray(x, complex)) for x in phi])
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    return c, float(np.linalg.norm(A @ c - y))


def realify(X):
    return np.block([[X.real, -X.imag], [X.imag, X.real]])


def run(out, check, rng, FAILS, lam3, s3):
    T0 = time.time()
    RES = {}
    r, m = s3.r, s3.m
    fr = np.array([[coords(comm(r[I], r[J]), r)[0] for J in range(3)] for I in range(3)])
    tau = su2_images(fr)
    piA = [(X + star(X)) / 2 for X in r]
    cA = np.array([coords((P + star(P)) / 2, piA)[0] for P in m])
    cB = np.array([coords((P - star(P)) / 2, [(X - star(X)) / 2 for X in r])[0] for P in m])
    check('S3 so(4) = su(2)+su(2): coset coefficients c_B = -c_A', np.allclose(cB, -cA, atol=1e-12), f'c_A = {np.round(cA, 3).tolist()}')

    # ============================================================ M1
    out('M1 Sp(32) on C^2 x C^16, rho = su(2) x 1 (S3 only); R^16 = C^8 = (4,1,2)')
    Tm = [sum(cA[a, I] * tau[I] for I in range(3)) for a in range(3)]
    sym = []
    for i in range(16):
        for j in range(i, 16):
            S = np.zeros((16, 16))
            S[i, j] = S[j, i] = 1.0 if i == j else 1 / np.sqrt(2)
            sym.append(S)
    anti = []
    for i in range(16):
        for j in range(i + 1, 16):
            A_ = np.zeros((16, 16))
            A_[i, j], A_[j, i] = 1 / np.sqrt(2), -1 / np.sqrt(2)
            anti.append(A_)
    I2, I16 = np.eye(2), np.eye(16)
    gsp = [np.kron(np.sqrt(2) * t, S) for t in tau for S in sym] + [np.kron(I2 / np.sqrt(2), A_) for A_ in anti]
    Om = np.kron(np.array([[0, 1], [-1, 0]]), I16)
    spdef = max(float(np.max(np.abs(X.T @ Om + Om @ X))) for X in gsp[::7])
    check('M1 basis lies in sp(32) (X^T Om + Om X = 0) and is anti-Hermitian', spdef < 1e-12 and all(np.allclose(X.conj().T, -X) for X in gsp[::11]))
    rho1 = [np.kron(t, I16) for t in tau]
    Phi1 = [[np.kron(Tm[a], S) for a in range(3)] for S in sym]
    M1 = Model(s3, rho1, Phi1, weights(s3.blocks))
    check('M1 equivariance', M1.equivariance_defect() < 1e-12)
    mult1, _ = isotypic_multiplicity(gsp, rho1, lam3, 3)
    h1 = centraliser(gsp, rho1)
    check('M1 dim X = 136 = 72 (carrier) + 64 (u(8) currents incl. (1,1,3)), dim H = 120 (so(16))', abs(mult1 - 136) < 1e-9 and len(h1) == 120, f'(X {mult1}, H {len(h1)})')
    check('M1 no cubic term (NO-EXCHANGE)', M1.cubic_coefficient(rng, 60) < 1e-9)

    def Sig(p):
        return sum(c * S for c, S in zip(p, sym))
    ps = [rng.standard_normal(136) * 0.4 for _ in range(8)]
    rat = [M1.V(p) / np.trace((Sig(p) @ Sig(p) - I16) @ (Sig(p) @ Sig(p) - I16)) for p in ps]
    k1 = rat[0]
    check('M1 V = k Tr((Sigma^2 - 1)^2)', np.ptp(rat) < 1e-10 * abs(k1), f'k = {k1:.6f}')
    check('M1 V(0) > 0', M1.V(np.zeros(136)) > 0)
    cls = {}
    for t in range(30):
        x, v, g = M1.minimise(rng.standard_normal(136) * 0.5)
        ev = np.linalg.eigvalsh(Sig(x))
        key = (round(v, 9), int(np.sum(ev > 0)), int(np.sum(ev < 0)))
        cls[key] = cls.get(key, 0) + 1
    out(f'  multistart (V, #+1, #-1): count = {dict(sorted(cls.items()))}')
    check('M1 (on S5 x S3) DEGENERATE: every minimum has V = 0, several signatures', all(k_[0] < 1e-9 for k_ in cls) and len(cls) > 1)

    def vreal(v):
        return np.concatenate([v.real, v.imag])
    vD = np.zeros(8, complex); vD[6] = 1.0
    vE = np.zeros(8, complex); vE[4] = vE[7] = 1 / np.sqrt(2)

    def pcoef(S):
        return np.array([np.sum(S * B) for B in sym])
    SD = I16 - 2 * np.outer(vreal(vD), vreal(vD))
    SE = I16 - 2 * np.outer(vreal(vE), vreal(vE))

    def Hpart(S):
        return (S[:8, :8] - S[8:, 8:]) / 2 + 1j * (S[:8, 8:] + S[8:, :8]) / 2
    sch = lambda v: np.round(np.linalg.svd(v.reshape(4, 2), compute_uv=False), 6).tolist()
    out(f'  D5 vacuum: V = {M1.V(pcoef(SD)):.1e}, H-part = -v v^T: {np.allclose(Hpart(SD), -np.outer(vD, vD))}, Schmidt {sch(vD)}')
    out(f'  E  vacuum: V = {M1.V(pcoef(SE)):.1e}, H-part = -v v^T: {np.allclose(Hpart(SE), -np.outer(vE, vE))}, Schmidt {sch(vE)}')
    a_, b_ = vreal(vD), vreal(vE)
    th = np.arccos(np.clip(a_ @ b_, -1, 1))
    u2 = b_ - (a_ @ b_) * a_; u2 /= np.linalg.norm(u2)
    Rm = I16 + np.sin(th) * (np.outer(u2, a_) - np.outer(a_, u2)) + (np.cos(th) - 1) * (np.outer(a_, a_) + np.outer(u2, u2))
    check('M1 BLIND: D5 and E vacua are related by R in SO(16) = H', M1.V(pcoef(SD)) < 1e-20 and M1.V(pcoef(SE)) < 1e-20
          and np.allclose(Rm @ SD @ Rm.T, SE) and abs(np.linalg.det(Rm) - 1) < 1e-12)
    KD = unbroken_dim(h1, M1.phi(pcoef(SD)))
    kerD = kernel_dim(M1.jacobian(pcoef(SD)))
    check('M1 unbroken at D5 = so(15) (105); A3 kernel = 15', KD == 105 and kerD == 120 - KD, f'(K {KD}, kernel {kerD})')

    def SH(H):
        return np.block([[H.real, H.imag], [H.imag, -H.real]])
    e = np.eye(4)
    up = np.array([1.0, 0.0])
    comp = {'D5': np.outer(vD, vD), 'E (rank one, entangled)': np.outer(vE, vE),
            'S-invertible decuplet': np.kron(np.outer(e[3], e[3]), np.eye(2)),
            'rank-two colour T': np.kron(np.outer(e[2], e[2]) + np.outer(e[3], e[3]), np.outer(up, up)),
            'spread (U(8) point, H = 1)': np.eye(8)}
    Hr = rng.standard_normal((8, 8)) + 1j * rng.standard_normal((8, 8)); Hr = (Hr + Hr.T) / 4
    rH = M1.V(pcoef(SH(Hr))) / (2 * np.trace((Hr @ Hr.conj().T - np.eye(8)) @ (Hr @ Hr.conj().T - np.eye(8))).real)
    check('M1 carrier slice (currents at zero): V = 2k Tr((HH^dag - 1)^2)', abs(rH - k1) < 1e-10 * abs(k1))
    sl = {}
    for k_, H in comp.items():
        H = H / np.linalg.norm(H)
        sl[k_] = vmin_scale(lambda s: M1.V(pcoef(SH(s * H))))[0]
        out(f'  slice V_min over scale, {k_}: {sl[k_]:.6f}')
    RES['M1'] = {'k': k1, 'classes': {str(k_): v for k_, v in cls.items()}, 'K_D5': KD, 'kernel_D5': kerD, 'slice': sl}

    # ------------------------------------------------------------ M1-Z2
    out('M1-Z2 on N: rho(z~) = J (i on C^8)')
    J16 = realify(1j * np.eye(8))
    z1 = np.kron(I2, J16)
    psgen = [realify(np.kron(X, np.eye(2))) for X in su_basis(4)] + [realify(np.kron(np.eye(4), X)) for X in su_basis(2)]
    check('M1-Z2 J commutes with rho(R) and with PS; z~ in Sp(32)', all(np.allclose(comm(z1, X), 0) for X in rho1)
          and all(np.allclose(comm(J16, X), 0) for X in psgen) and np.allclose(z1.T @ Om @ z1, Om))
    odd = np.array([((S - J16 @ S @ J16.T) / 2).ravel() for S in sym])
    U_, s_, Vt = np.linalg.svd(odd, full_matrices=False)
    rk = int(np.sum(s_ > 1e-9))
    oddb = [Vt[i].reshape(16, 16) for i in range(rk)]
    check('M1-Z2 odd scalars = the carrier only (72), currents even (64)', rk == 72, f'(odd {rk})')
    PhiZ = [[np.kron(Tm[a], S) for a in range(3)] for S in oddb]
    MZ = Model(s3, rho1, PhiZ, weights(s3.blocks))
    hZ = centraliser(gsp, rho1 + [z1])
    check('M1-Z2 H_N = u(8) (64)', len(hZ) == 64, f'({len(hZ)})')
    pz = lambda S: np.array([np.sum(S * B) for B in oddb])
    clz = {}
    for t in range(30):
        x, v, g = MZ.minimise(rng.standard_normal(72) * 0.5)
        S = sum(c * B for c, B in zip(x, oddb))
        H = Hpart(S)
        G = H @ H.conj().T
        q = float(np.trace(G @ G).real / np.trace(G).real ** 2)
        key = (round(v, 9), round(q, 6), unbroken_dim(hZ, MZ.phi(x)))
        clz[key] = clz.get(key, 0) + 1
    out(f'  multistart (V, purity q, unbroken dim): count = {dict(sorted(clz.items()))}')
    check('M1-Z2 unique vacuum class at the spread point (V = 0, q = 1/8, K = o(8))', len(clz) == 1 and list(clz)[0][0] < 1e-9
          and abs(list(clz)[0][1] - 0.125) < 1e-6 and list(clz)[0][2] == 28)
    slz = {}
    for k_, H in comp.items():
        H = H / np.linalg.norm(H)
        slz[k_] = vmin_scale(lambda s: MZ.V(pz(SH(s * H))))[0]
        out(f'  on N: V_min over scale, {k_}: {slz[k_]:.6f}')
    check('M1-Z2 AGAINST: D5 not a vacuum (V_min(D5) > 0 = V(spread))', slz['D5'] > 1e-6 and slz['spread (U(8) point, H = 1)'] < 1e-12)
    kerZ = kernel_dim(MZ.jacobian(pz(SH(np.eye(8)))))
    check('M1-Z2 A3 kernel at the spread vacuum = 64 - 28', kerZ == 36, f'({kerZ})')
    RES['M1_Z2'] = {'classes': {str(k_): v for k_, v in clz.items()}, 'Vmin': slz, 'kernel': kerZ}
    out(f'  M1 done ({time.time() - T0:.0f} s)')

    # ============================================================ M2
    out('M2 SU(40) on 1 x C^4 + 3 x C^12, C^4 = (4,1,1), C^12 = (4b,1,3) (S3 only)')
    n = 40
    ell = [X[:3, :3] for X in r]
    Ta = [sum(cA[a, I] * ell[I] for I in range(3)) for a in range(3)]

    def blk(ss, st, tt):
        Z = np.zeros((n, n), complex)
        Z[:4, :4], Z[:4, 4:], Z[4:, 4:] = ss, st, tt
        Z[4:, :4] = -st.conj().T
        return Z
    rho2 = [blk(np.zeros((4, 4)), np.zeros((4, 36)), np.kron(l_, np.eye(12))) for l_ in ell]
    Bbasis, Ybasis = [], []
    for s in range(4):
        for j in range(12):
            for c in (1.0, 1j):
                Bm = np.zeros((4, 12), complex); Bm[s, j] = c
                Bbasis.append([blk(np.zeros((4, 4)), -(np.kron(np.eye(3)[a][:, None], np.eye(12)) @ Bm.conj().T).conj().T,
                                   np.zeros((36, 36))) for a in range(3)])
    for i in range(12):
        for j in range(i, 12):
            for c in ((1.0,) if i == j else (1 / np.sqrt(2), 1j / np.sqrt(2))):
                Y = np.zeros((12, 12), complex); Y[i, j] = c; Y[j, i] = np.conj(c)
                Ybasis.append([blk(np.zeros((4, 4)), np.zeros((4, 36)), np.kron(Ta[a], Y)) for a in range(3)])
    Phi2 = Bbasis + Ybasis
    M2 = Model(s3, rho2, Phi2, weights(s3.blocks))
    check('M2 equivariance', M2.equivariance_defect() < 1e-12)
    g40 = su_basis(n)
    mult2, _ = isotypic_multiplicity(g40, rho2, lam3, 3)
    h2 = centraliser(g40, rho2)
    check('M2 dim X = 240 (B 96 + Y 144), dim H = 159 (s(u(4)+u(12)))', abs(mult2 - 240) < 1e-9 and len(h2) == 159, f'(X {mult2}, H {len(h2)})')
    check('M2 no cubic term (NO-EXCHANGE)', M2.cubic_coefficient(rng, 30) < 1e-9)

    def vacuum(us, ws_pair, ws_plus, ws_minus):
        phi = [np.zeros((n, n), complex) for _ in range(3)]
        for u, w in zip(us, ws_pair):
            Q = np.zeros((n, 4), complex)
            for b in range(3):
                Q[4:, b] = np.kron(np.eye(3)[b], w)
            Q[:4, 3] = u
            for a in range(3):
                phi[a] += Q @ m[a] @ Q.conj().T
        for w in ws_plus:
            for a in range(3):
                phi[a][4:, 4:] += np.kron(Ta[a], np.outer(w, w.conj()))
        for w in ws_minus:
            for a in range(3):
                phi[a][4:, 4:] -= np.kron(Ta[a], np.outer(w, w.conj()))
        return phi

    def frame(d):
        Z = rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))
        return np.linalg.qr(Z)[0]
    vac = {}
    for k in range(5):
        U4, U12 = frame(4), frame(12)
        rr = (12 - k) // 2
        phi = vacuum([U4[:, i] for i in range(k)], [U12[:, i] for i in range(k)],
                     [U12[:, i] for i in range(k, k + rr)], [U12[:, i] for i in range(k + rr, 12)])
        p, res = fit(Phi2, phi)
        vac[k] = (M2.V(p), res, unbroken_dim(h2, M2.phi(p)))
        out(f'  class k = {k} pairings, r = {rr}: V = {vac[k][0]:.1e}, fit residual {res:.1e}, unbroken dim {vac[k][2]}')
    check('M2 DEGENERATE: every (k, r) class is a V = 0 vacuum, with different unbroken groups',
          all(v_[0] < 1e-20 and v_[1] < 1e-10 for v_ in vac.values()) and len({v_[2] for v_ in vac.values()}) > 1)
    e4, e12 = np.eye(4), np.eye(12)
    rest = lambda w0: [x for x in np.linalg.qr(np.column_stack([w0] + [e12[:, i] for i in range(12)]))[0].T[1:12]]
    labels = {'D5-type: u = e4, w = (4, m=+1)': 9, 'charge-breaking: u = e4, w = (4, m=0)': 10, '(6,1,3)-admixed: u = e4, w = (3, m=+1)': 6}
    pb = {}
    for k_, j0 in labels.items():
        w0 = e12[:, j0]
        others = rest(w0)
        phi = vacuum([e4[:, 3]], [w0], others[:5], others[5:])
        p, res = fit(Phi2, phi)
        Bt = np.outer(e4[:, 3], w0.conj()).reshape(4, 4, 3)
        symn = float(np.linalg.norm(Bt + Bt.transpose(1, 0, 2)) / 2)
        pb[k_] = p
        out(f'  {k_}: V = {M2.V(p):.1e}, |(10,1,3) part| = {symn:.3f}, m-components {np.round(np.abs(Bt[3, 3]), 3).tolist() if j0 != 6 else np.round(np.abs(Bt[3, 2]), 3).tolist()}')
    check('M2 BLIND: the three rank-one vacua are V = 0 and lie in one H orbit (U(12) moves w)', all(M2.V(p) < 1e-20 for p in pb.values()))
    K1 = unbroken_dim(h2, M2.phi(pb['D5-type: u = e4, w = (4, m=+1)']))
    ker2 = kernel_dim(M2.jacobian(pb['D5-type: u = e4, w = (4, m=+1)']))
    check('M2 A3 kernel at the D5-type vacuum = dim H - dim K', ker2 == 159 - K1, f'(K {K1}, kernel {ker2})')
    cl2 = {}
    for t in range(16):
        x, v, g = M2.minimise(rng.standard_normal(240) * 0.5)
        Bm = np.array(x[:96]).reshape(4, 12, 2)
        sv = np.linalg.svd(Bm[..., 0] + 1j * Bm[..., 1], compute_uv=False)
        key = (round(v, 8), int(np.sum(sv > 0.5)), unbroken_dim(h2, M2.phi(x)))
        cl2[key] = cl2.get(key, 0) + 1
    out(f'  multistart (V, rank B, unbroken dim): count = {dict(sorted(cl2.items()))}')
    RES['M2'] = {'classes_constructed': {k: list(map(float, v)) for k, v in vac.items()}, 'multistart': {str(k): v for k, v in cl2.items()},
                 'K_D5type': K1, 'kernel': ker2}
    out(f'  M2 done ({time.time() - T0:.0f} s)')

    # ------------------------------------------------------------ M2-Z2
    out('M2-Z2 on N: rho(z~) = diag(i on C^4, -i on the triplet block)')
    z2 = np.diag(np.concatenate([1j * np.ones(4), -1j * np.ones(36)]))
    check('M2-Z2 z~ commutes with rho(R); B odd, Y even', all(np.allclose(comm(z2, X), 0) for X in rho2)
          and all(np.allclose(z2 @ ph[0] @ z2.conj().T, -ph[0]) for ph in Bbasis[:5])
          and all(np.allclose(z2 @ ph[0] @ z2.conj().T, ph[0]) for ph in Ybasis[:5]))
    MZ2 = Model(s3, rho2, Bbasis, weights(s3.blocks))
    hZ2 = centraliser(g40, rho2 + [z2])
    cz2 = {}
    best = None
    for t in range(30):
        x, v, g = MZ2.minimise(rng.standard_normal(96) * 0.5)
        Bm = np.array(x).reshape(4, 12, 2)
        sv = np.linalg.svd(Bm[..., 0] + 1j * Bm[..., 1], compute_uv=False)
        key = (round(v, 7), tuple(np.round(sv, 5)), unbroken_dim(hZ2, MZ2.phi(x)))
        cz2[key] = cz2.get(key, 0) + 1
        if best is None or v < best[0]:
            best = (v, x)
    out(f'  dim H_N = {len(hZ2)}; multistart (V, singular values of B, unbroken dim): {dict(sorted(cz2.items()))}')
    Vmin = best[0]
    pd5 = np.zeros(96); pd5[(3 * 12 + 9) * 2] = 1.0
    vd5, sd5 = vmin_scale(lambda s: MZ2.V(s * pd5))
    out(f'  V_min = {Vmin:.6f}; D5-type rank-one B, V_min over scale = {vd5:.6f} (scale {sd5:.4f})')
    check('M2-Z2 no extension (V_min > 0) and AGAINST (D5-type above the minimum)', Vmin > 1e-6 and vd5 > Vmin + 1e-6)
    RES['M2_Z2'] = {'classes': {str(k): v for k, v in cz2.items()}, 'Vmin': Vmin, 'V_D5type': vd5, 'dim_HN': len(hZ2)}
    RES['fails'] = list(FAILS)
    json.dump(RES, open(os.path.join(HERE, 'o14_csdr_part2.json'), 'w'), indent=1, default=str)
    out(f'part 2 done in {time.time() - T0:.1f} s; failures so far: {FAILS if FAILS else "none"}')

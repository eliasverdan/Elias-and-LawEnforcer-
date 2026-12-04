"""fps_run.py -- Test FPS (protocol RESULTS_2026-10-29_testFPS_sigma_fierz_pauli_window.md): every card, then the
decision of protocol sec. 3.

  python fps_run.py            a run of record (log and JSON in out/)
  FPS_DEV=1 python fps_run.py  the control cards W1 and W2 only (log in dev/; protocol sec. 6)
"""
import os, sys, math, time
from fractions import Fraction as Fr
from fps_common import startup, say, save_json
import numpy as np
import fps_engine as E

MODE = 'dev' if os.environ.get('FPS_DEV') == '1' else 'run'
RNG_SEED = 20261029


def rel(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return float(np.max(np.abs(a - b)) / max(np.max(np.abs(b)), 1e-300))


# ====================================================================================== W0
def card_W0():
    bl4 = [Fr(1, 3)] * 3 + [Fr(-1)]
    bl6 = [bl4[i] + bl4[j] for i in range(4) for j in range(i + 1, 4)]
    Q6 = sorted(x / 2 for x in bl6)
    Q122 = sorted(Fr(a, 2) + Fr(b, 2) for a in (1, -1) for b in (1, -1))
    c_ok = all((3 * x / 2).denominator == 1 for x in bl6 + [Fr(0)])       # exp(3 pi i x) = 1 iff 3x/2 integer
    ok = sorted(bl6) == [Fr(-2, 3)] * 3 + [Fr(2, 3)] * 3 and Q6 == [Fr(-1, 3)] * 3 + [Fr(1, 3)] * 3 \
        and Q122 == [Fr(-1), Fr(0), Fr(0), Fr(1)] and c_ok
    say(f'W0: B-L on the 6 = {sorted(str(x) for x in bl6)}; Q(6,1,1) = {[str(x) for x in Q6]}; '
        f'Q(1,2,2) = {[str(x) for x in Q122]}; c = +1 on both: {c_ok}; pass {ok}')
    return {'BL6': [str(x) for x in bl6], 'Q6': [str(x) for x in Q6], 'Q122': [str(x) for x in Q122],
            'c_plus': c_ok, 'pass': ok}


# ====================================================================================== W1
def Pi_tensor(q, m=1.):
    ql = q * E.ED
    P = E.ETA - np.outer(ql, ql) / m ** 2
    return 0.5 * (np.einsum('ac,bd->abcd', P, P) + np.einsum('ad,bc->abcd', P, P)) - np.einsum('ab,cd->abcd', P, P) / 3


def card_W1(rng):
    F = E.Field(2)
    B = F.basis
    errs = []
    for _ in range(5):
        q = rng.normal(size=4) * 1.5
        Ki = np.linalg.inv(F.K(q))
        q2 = E.sdot(q, q * E.ED)
        Pi = np.einsum('Imn,mnrs,Jrs->IJ', B, Pi_tensor(q), B) / (q2 - 1.)
        errs.append(rel(Ki, Pi))
    a_ok = max(errs) <= 1e-10
    say(f'W1(a): max rel |K^-1 - Pi/(q^2-m^2)| over 5 off-shell q = {max(errs):.2e} (tol 1e-10): {a_ok}')
    berr = {'sym': 0., 'transverse': 0., 'traceless': 0., 'orthonormal': 0., 'completeness': 0.}
    for _ in range(3):
        pm = rng.uniform(0.3, 3.)
        En = math.sqrt(pm * pm + 1)
        th, ph = rng.uniform(0, math.pi), rng.uniform(0, 2 * math.pi)
        Lam = E.Rz(ph) @ E.Ry(th)
        eps = F.pols(Lam, pm, En)                                   # (5, 4, 4) lower
        p = Lam @ np.array([En, 0, 0, pm])
        berr['sym'] = max(berr['sym'], np.abs(eps - np.transpose(eps, (0, 2, 1))).max())
        berr['transverse'] = max(berr['transverse'], np.abs(E.vm(p, eps)).max() / (np.abs(p).max()))
        berr['traceless'] = max(berr['traceless'], np.abs(E.tr2(eps)).max())
        G = np.array([[E.ddot2(np.conj(eps[i]), eps[j]) for j in range(5)] for i in range(5)])
        berr['orthonormal'] = max(berr['orthonormal'], np.abs(G - np.eye(5)).max())
        S = np.einsum('lab,lcd->abcd', eps, np.conj(eps))
        berr['completeness'] = max(berr['completeness'], rel(S, Pi_tensor(p)))
    b_ok = all(v <= 1e-12 for v in berr.values())
    say(f'W1(b): polarisation tensors, max errors {", ".join(f"{k} {v:.1e}" for k, v in berr.items())} (tol 1e-12): '
        f'{b_ok}')
    say('W1: the on-shell residue is the rank-5 positive projector Pi (no ghost); m^2 = 1 > 0 (no tachyon)')
    return {'a_max_rel': max(errs), 'b_errors': berr, 'pass': a_ok and b_ok}


# ====================================================================================== W2
def rand_c4(rng):
    return rng.normal(size=4) + 1j * rng.normal(size=4)


def rand_pol(rng, spin):
    if spin == 0:
        return complex(rng.normal() + 1j * rng.normal())
    if spin == 1:
        return rand_c4(rng)
    A = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    return (A + A.T) / 2


def card_W2a(rng):
    alpha = 0.7
    out, ok = {}, True
    one = np.ones(1, dtype=complex)
    I1 = np.eye(1, dtype=complex)
    for spin in (0, 1, 2):
        F = E.Field(spin)
        q = rng.normal(size=4)
        basis = [F.basis[i] for i in range(F.nb)]
        Kb = np.array([[E.multilinear(lambda c: E.L_bruteforce(spin, [(c[0], bi, -q, one)], [(c[1], bj, q, one)], [],
                                                                alpha), 2) for bj in basis] for bi in basis])
        eK = rel(F.K(q), Kb)
        Eb, Ee, e = rand_pol(rng, spin), rand_pol(rng, spin), rand_c4(rng)
        pb, p, k = rng.normal(size=4), rng.normal(size=4), rng.normal(size=4)
        brute3 = E.multilinear(lambda c: E.L_bruteforce(spin, [(c[0], Eb, pb, one)], [(c[1], Ee, p, one)],
                                                         [(c[2], e, k, I1)], alpha), 3)
        c0, c1 = F.C3(Eb, Ee, e, pb, p, k)
        e3 = abs(c0 + alpha * c1 - brute3) / max(abs(brute3), 1e-300)
        T1, T2 = rng.normal(size=(2, 2)) + 0j, rng.normal(size=(2, 2)) + 0j
        r, col = rng.normal(size=2) + 1j * rng.normal(size=2), rng.normal(size=2) + 1j * rng.normal(size=2)
        e1, e2, k1, k2 = rand_c4(rng), rand_c4(rng), rng.normal(size=4), rng.normal(size=4)
        brute4 = E.multilinear(lambda c: E.L_bruteforce(spin, [(c[0], Eb, pb, r)], [(c[1], Ee, p, col)],
                                                         [(c[2], e1, k1, T1), (c[3], e2, k2, T2)], alpha), 4)
        qa0, qa1 = F.Q4(Eb, Ee, e1, e2)
        qb0, qb1 = F.Q4(Eb, Ee, e2, e1)
        ana4 = (r @ T1 @ T2 @ col) * (qa0 + alpha * qa1) + (r @ T2 @ T1 @ col) * (qb0 + alpha * qb1)
        e4 = abs(ana4 - brute4) / max(abs(brute4), 1e-300)
        out[f'spin{spin}'] = {'K': eK, 'C3': e3, 'Q4': e4}
        ok = ok and max(eK, e3, e4) <= 1e-12
        say(f'W2(a): spin {spin}: rel. errors analytic vs brute force: K {eK:.1e}, cubic {e3:.1e}, '
            f'slot-ordered quartic {e4:.1e}')
    eps3 = np.zeros((3, 3, 3))
    for (a, b, c), s in (((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((0, 2, 1), -1), ((2, 1, 0), -1), ((1, 0, 2), -1)):
        eps3[a, b, c] = s
    legs = [(rand_c4(rng), rng.normal(size=4)) for _ in range(3)]
    d = np.eye(3)
    bym = E.multilinear(lambda c: E.L_ym_bruteforce([(c[i], legs[i][0], legs[i][1], d[i]) for i in range(3)], eps3), 3)
    aym = E.ym3(legs[0][0], legs[0][1], legs[1][0], legs[1][1], legs[2][0], legs[2][1])
    eym = abs(aym - bym) / abs(bym)
    out['ym3'] = eym
    ok = ok and eym <= 1e-12
    say(f'W2(a): Yang-Mills cubic, analytic vs brute force (su(2)): rel. error {eym:.1e}; pass {ok} (tol 1e-12)')
    out['pass'] = ok
    return out


def card_W2b(rng):
    F0 = E.Field(0)
    errs = []
    for _ in range(5):
        rs = rng.uniform(2.5, 20.)
        th = rng.uniform(0.2, 2.9, size=3)
        A1, A2, kin = E.amp_compton(F0, rs, th, kin=True)
        Me = (A1[0] + A2[0])[:, 0, 0]                            # (N, 2, 2)
        p1, k1, p2, k2, e1, e2 = kin['p1'], kin['k1'], kin['p2'], kin['k2'], kin['e1'], kin['e2']
        s = rs * rs
        u = E.sdot(p1 - k2, (p1 - k2) * E.ED)
        dot = lambda x, e: np.einsum('...m,...m->...', x, e)
        Mc = (dot(2 * p1 + k1, e1)[None, :, None] * dot((2 * p2 + k2)[:, None, :], e2)[:, None, :] / (s - 1)
              + dot((2 * p1 - k2)[:, None, :], e2)[:, None, :] * dot((2 * p2[:, None, :] - k1), e1[None, :, :])[:, :, None]
              / (u - 1)[:, None, None]
              - 2 * np.einsum('rm,m,tsm->trs', e1, E.ED, e2))
        A1, A2, kin = E.amp_annihilation(F0, rs, th, kin=True)
        Ma = (A1[0] + A2[0])[:, 0, 0]
        p1, p2, k1, k2, e3, e4 = kin['p1'], kin['p2'], kin['k1'], kin['k2'], kin['e3'], kin['e4']
        t = E.sdot(p1 - k1, (p1 - k1) * E.ED)
        u = E.sdot(p1 - k2, (p1 - k2) * E.ED)
        Mca = (dot((2 * p1 - k1)[:, None, :], e3)[:, :, None] * dot((2 * p2 - k2)[:, None, :], e4)[:, None, :]
               / (t - 1)[:, None, None]
               + dot((2 * p1 - k2)[:, None, :], e4)[:, None, :] * dot((2 * p2 - k1)[:, None, :], e3)[:, :, None]
               / (u - 1)[:, None, None]
               + 2 * np.einsum('trm,m,tsm->trs', e3, E.ED, e4))
        for Meng, Mcl in ((Me, Mc), (Ma, Mca)):
            mask = np.abs(Mcl) > 1e-8 * np.abs(Mcl).max()
            ratio = Meng[mask] / Mcl[mask]
            errs.append(max(np.abs(ratio - ratio[0]).max(), abs(abs(ratio[0]) - 1)))
            errs.append(float(np.abs(Meng[~mask]).max()) / np.abs(Mcl).max() if (~mask).any() else 0.)
    ok = max(errs) <= 1e-10
    say(f'W2(b): scalar Compton and annihilation vs closed form: max deviation of M_engine/M_closed from one '
        f'constant phase = {max(errs):.1e} (tol 1e-10): {ok}')
    return {'max_err': max(errs), 'pass': ok}


def poly_at(c, a):
    return c[0] + a * c[1] + a * a * c[2]


def card_W2c(rng):
    worst, ok = 0., True
    rows = []
    for spin in (0, 1, 2):
        F = E.Field(spin)
        for rs in (3., 10., 30.):
            th = rng.uniform(0.15, 3.0, size=5)
            for proc, fn in (('annihilation', E.amp_annihilation), ('compton', E.amp_compton)):
                A1p, A2p = fn(F, rs, th)
                W = {w: fn(F, rs, th, ward=w) for w in ('k1', 'k2')}
                for al in (-1., 0., 0.5, 2.):
                    ph = [poly_at(A1p, al), poly_at(A2p, al)]
                    scale = max(np.abs(ph[0]).max(), np.abs(ph[1]).max(), np.abs(ph[0] + ph[1]).max())
                    for w in ('k1', 'k2'):
                        a1, a2 = poly_at(W[w][0], al), poly_at(W[w][1], al)
                        r = max(np.abs(a1).max(), np.abs(a2).max(), np.abs(a1 + a2).max()) / scale
                        worst = max(worst, r)
                        rows.append((spin, rs, proc, al, w, r))
        for rs in (3., 10., 30.):
            _, (Z, Q) = E.amp_hh_s(F, rs, np.array([0.5]))
            for al in (-1., 0., 0.5, 2.):
                J = Z[0] + al * Z[1]
                c = np.abs(np.einsum('...r,r->...', J, Q)).max() / (np.abs(J).max() * np.abs(Q).max())
                rows.append((spin, rs, 'current', al, '-', c))
                worst = max(worst, c)
    ok = worst <= 1e-9
    bad = [r for r in rows if r[-1] > 1e-9]
    say(f'W2(c): Ward identities (A1, A2, A1+A2; spins 0,1,2; alpha in -1,0,0.5,2; sqrt s in 3,10,30) and current '
        f'conservation: worst relative violation {worst:.1e} (tol 1e-9): {ok}; failing rows {len(bad)}')
    for r in bad[:10]:
        say('   fail:', r)
    return {'worst': worst, 'n_fail': len(bad), 'pass': ok}


def growth_exponent(xs, ys):
    A = np.vstack([np.log(xs), np.ones(len(xs))]).T
    return float(np.linalg.lstsq(A, np.log(ys), rcond=None)[0][0])


def card_W2d():
    rs_list = np.logspace(2, 3, 11)
    th = np.array([math.pi / 2])
    F1, F0 = E.Field(1), E.Field(0)
    coef = []
    for rs in rs_list:
        A1, A2 = E.amp_annihilation(F1, rs, th)
        coef.append([(A1[i] + A2[i]).reshape(-1) for i in range(3)])
    kappas = np.round(np.arange(-3, 3.0001, 0.05), 10)
    ns = []
    for kp in kappas:
        ys = [np.abs(c[0] + kp * c[1] + kp * kp * c[2]).max() for c in coef]
        ns.append(growth_exponent(rs_list, ys))
    ns = np.array(ns)
    i = int(np.argmin(ns))
    n0 = float(ns[np.argmin(np.abs(kappas))])
    ys0 = []
    for rs in rs_list:
        A1, A2 = E.amp_annihilation(F0, rs, th)
        ys0.append(np.abs(A1[0] + A2[0]).max())
    nsc = growth_exponent(rs_list, ys0)
    ok = ns[i] <= 0.2 and n0 >= 1.7 and nsc <= 0.2
    say(f'W2(d): spin one, gamma gamma at theta = pi/2, sqrt s in [1e2, 1e3]: kappa* = {kappas[i]:+.2f} with '
        f'n = {ns[i]:.3f} (<= 0.2); n(kappa = 0) = {n0:.3f} (>= 1.7); scalar n = {nsc:.3f} (<= 0.2): {ok}')
    return {'kappa_star': float(kappas[i]), 'n_star': float(ns[i]), 'n_kappa0': n0, 'n_scalar': nsc, 'pass': ok}


def card_W2e():
    TH, WT = E.gl_nodes(200)
    worst = 0.
    pairs = [(l, m) for l in range(-4, 5) for m in (-2, 0, 2)] + [(l, m) for l in (-1, 0, 1) for m in (-1, 0, 1)]
    for (lam, mu) in pairs:
        Js = [J for J in range(13) if J >= max(abs(lam), abs(mu))]
        ds = {J: E.wigner_d(J, lam, mu, TH) for J in Js}
        for J in Js:
            for Jp in Js:
                v = np.sum(WT * ds[J] * ds[Jp])
                worst = max(worst, abs(v - (2 / (2 * J + 1) if J == Jp else 0)))
    orth_ok = worst <= 1e-10
    F2 = E.Field(2)
    A1, _ = E.amp_annihilation(F2, 5., TH)
    A = poly_at(A1, 0.5)                                           # (200, 5, 5, 2, 2)
    flat = A.reshape(200, -1)
    top = np.argsort(-np.abs(flat).max(axis=0))[:3]
    hin, hout = F2.hels, [1, -1]
    shape = A.shape[1:]
    th_test = np.array([0.3, 0.7, 1.1, 1.5, 1.9, 2.3, 2.7])
    A1t, _ = E.amp_annihilation(F2, 5., th_test)
    At = poly_at(A1t, 0.5).reshape(len(th_test), -1)
    rec_err = 0.
    for idx in top:
        a, b, r, s = np.unravel_index(idx, shape)
        lam, mu = hin[a] - hin[b], hout[r] - hout[s]
        rec = np.zeros(len(th_test), dtype=complex)
        for J in range(max(abs(lam), abs(mu)), 41):
            cJ = np.sum(WT * E.wigner_d(J, lam, mu, TH) * flat[:, idx])
            rec += (2 * J + 1) / 2 * cJ * E.wigner_d(J, lam, mu, th_test)
        rec_err = max(rec_err, np.abs(rec - At[:, idx]).max() / np.abs(flat[:, idx]).max())
    rec_ok = rec_err <= 1e-6
    say(f'W2(e): d-function orthogonality, worst error {worst:.1e} (tol 1e-10): {orth_ok}; reconstruction of the three '
        f'largest spin-2 gamma-gamma helicity amplitudes at sqrt s = 5 from J <= 40: {rec_err:.1e} (tol 1e-6): {rec_ok}')
    return {'orth_worst': worst, 'recon_err': rec_err, 'pass': orth_ok and rec_ok}


def reps():
    T2, T3, T4 = E.sun_generators(2), E.sun_generators(3), E.sun_generators(4)
    return {'U1': (np.ones((1, 1, 1), dtype=complex), None, 1.0),
            'SU2': (T2, T2, 0.5), 'SU3': (T3, T3, 0.5), 'SU4_6': (E.wedge2_rep(T4), T4, 1.0)}


def card_W2f(rng):
    out, ok = {}, True
    for name, (T, Tf, TR) in reps().items():
        chans, X, Y = E.colour_channels(T)
        if Tf is not None:
            f = E.structure_constants(Tf)
            comm = np.einsum('aij,bjk->abik', T, T) - np.einsum('bij,ajk->abik', T, T)
            e_comm = np.abs(comm - 1j * np.einsum('abc,cik->abik', f, T)).max()
            e_tr = np.abs(np.einsum('aij,bji->ab', T, T) - TR * np.eye(T.shape[0])).max()
        else:
            e_comm, e_tr = 0., 0.
        e_svd = 0.
        for _ in range(20):
            a1, a2 = complex(*rng.normal(size=2)), complex(*rng.normal(size=2))
            direct = np.linalg.norm(a1 * X + a2 * Y, 2)
            formula = math.sqrt(max(E.colour_norm2(np.array([a1]), np.array([a2]), chans)[0], 0))
            e_svd = max(e_svd, abs(direct - formula) / max(direct, 1e-300))
        schur = max(c['schur_residual'] for c in chans)
        good = e_comm <= 1e-12 and e_tr <= 1e-12 and e_svd <= 1e-10 and schur <= 1e-10
        ok = ok and good
        out[name] = {'comm': e_comm, 'trace': e_tr, 'svd': e_svd, 'schur': schur,
                     'channels': [(round(c['casimir'], 6), c['dim']) for c in chans]}
        say(f'W2(f): {name}: commutators {e_comm:.1e}, T(R) {e_tr:.1e}, channel formula vs SVD {e_svd:.1e}, '
            f'Schur residual {schur:.1e}; channels (casimir, dim) {out[name]["channels"]}: {good}')
    out['pass'] = ok
    return out


# ====================================================================================== W3
class Scan:
    def __init__(self):
        self.F = E.Field(2)
        self.TH, self.WT = E.gl_nodes(200)
        self.Dgg = E.dmatrix(self.F.hels, [1, -1], 12, self.TH) * self.WT     # (13, 5, 5, 2, 2, 200)
        self.Dhh = E.dmatrix(self.F.hels, self.F.hels, 1, self.TH)[1] * self.WT  # (5, 5, 5, 5, 200)
        self.cache_gg, self.cache_hh = {}, {}
        self.S = np.geomspace(2 * (1 + 1e-4), 2000., 400)
        self.nevals = 0

    def pw_gg(self, rs):
        key = float(rs)
        if key not in self.cache_gg:
            A1, A2 = E.amp_annihilation(self.F, rs, self.TH)
            beta = math.sqrt(max(1 - 4 / rs ** 2, 0))
            pref = math.sqrt(beta) / (32 * math.pi * math.sqrt(2))
            a1 = np.stack([np.einsum('jabrsn,nabrs->jabrs', self.Dgg, A1[p]) for p in range(3)]) * pref
            a2 = np.stack([np.einsum('jabrsn,nabrs->jabrs', self.Dgg, A2[p]) for p in range(3)]) * pref
            self.cache_gg[key] = (a1.reshape(3, -1), a2.reshape(3, -1))
            self.nevals += 1
        return self.cache_gg[key]

    def pw_hh(self, rs):
        key = float(rs)
        if key not in self.cache_hh:
            M, _ = E.amp_hh_s(self.F, rs, self.TH)
            beta = math.sqrt(max(1 - 4 / rs ** 2, 0))
            a = np.stack([np.einsum('abcdn,nabcd->abcd', self.Dhh, M[p]) for p in range(3)]) * beta / (32 * math.pi)
            self.cache_hh[key] = a.reshape(3, -1)
        return self.cache_hh[key]

    @staticmethod
    def Fval_gg(pw, chans, alphas):
        a1, a2 = pw
        al = np.asarray(alphas)[:, None]
        A1 = a1[0][None] + al * a1[1][None] + al ** 2 * a1[2][None]
        A2 = a2[0][None] + al * a2[1][None] + al ** 2 * a2[2][None]
        return np.sqrt(np.maximum(E.colour_norm2(A1, A2, chans), 0).max(axis=1))

    @staticmethod
    def Fval_hh(pw, TR, alphas):
        al = np.asarray(alphas)[:, None]
        A = pw[0][None] + al * pw[1][None] + al ** 2 * pw[2][None]
        return TR * np.abs(A).max(axis=1)

    def F_at(self, proc, rep, rs, alpha):
        if proc == 'gg':
            return float(self.Fval_gg(self.pw_gg(rs), rep['chans'], [alpha])[0])
        return float(self.Fval_hh(self.pw_hh(rs), rep['TR'], [alpha])[0])

    def F_grid(self, proc, rep, alphas):
        return np.array([(self.Fval_gg(self.pw_gg(s), rep['chans'], alphas) if proc == 'gg'
                          else self.Fval_hh(self.pw_hh(s), rep['TR'], alphas)) for s in self.S])   # (400, n_alpha)

    def EU(self, proc, rep, g, alpha, thr=0.5, Fcol=None):
        target = thr / g ** 2
        Fg = Fcol if Fcol is not None else self.F_grid(proc, rep, [alpha])[:, 0]
        hit = np.nonzero(Fg >= target)[0]
        if len(hit) == 0:
            return float('inf')
        i = int(hit[0])
        if i == 0:
            return float(self.S[0])
        lo, hi = float(self.S[i - 1]), float(self.S[i])
        while (hi - lo) / hi > 1e-4:
            mid = 0.5 * (lo + hi)
            if self.F_at(proc, rep, mid, alpha) >= target:
                hi = mid
            else:
                lo = mid
        return hi

    def EU_interp(self, Fgrid, g, thr=0.5):
        """Grid-interpolated E_U for every alpha column (used only to bracket the alpha scan)."""
        target = thr / g ** 2
        out = np.full(Fgrid.shape[1], np.inf)
        for c in range(Fgrid.shape[1]):
            hit = np.nonzero(Fgrid[:, c] >= target)[0]
            if len(hit) == 0:
                continue
            i = int(hit[0])
            if i == 0:
                out[c] = self.S[0]
                continue
            x0, x1 = math.log(self.S[i - 1]), math.log(self.S[i])
            y0, y1 = math.log(max(Fgrid[i - 1, c], 1e-300)), math.log(Fgrid[i, c])
            out[c] = math.exp(x0 + (math.log(target) - y0) * (x1 - x0) / (y1 - y0)) if y1 > y0 else self.S[i]
        return out


def golden_max(f, a, b, tol=1e-3):
    gr = (math.sqrt(5) - 1) / 2
    c, d = b - gr * (b - a), a + gr * (b - a)
    fc, fd = f(c), f(d)
    while b - a > tol:
        if fc >= fd:
            b, d, fd = d, c, fc
            c = b - gr * (b - a)
            fc = f(c)
        else:
            a, c, fc = c, d, fd
            d = a + gr * (b - a)
            fd = f(d)
    return (c, fc) if fc >= fd else (d, fd)


def best_alpha(scan, rep, g, Fgrid, agrid):
    est = scan.EU_interp(Fgrid, g)
    order = np.argsort(-est)[:5]
    cands = [(float(agrid[j]), scan.EU('gg', rep, g, float(agrid[j]))) for j in order]
    a0, e0 = max(cands, key=lambda x: x[1])
    a1, e1 = golden_max(lambda a: scan.EU('gg', rep, g, a), a0 - 0.01, a0 + 0.01)
    return (a1, e1) if e1 >= e0 else (a0, e0)


def part_W3(t0):
    scan = Scan()
    say(f'W3: precomputing gamma-gamma and hh(s) partial waves on the 400-point grid [{scan.S[0]:.6f}, {scan.S[-1]:.0f}]')
    for s in scan.S:
        scan.pw_gg(s)
        scan.pw_hh(s)
    say(f'W3: grid done ({time.time() - t0:.0f} s)')
    R = {}
    for name, (T, Tf, TR) in reps().items():
        chans, _, _ = E.colour_channels(T)
        R[name] = {'chans': chans, 'TR': TR}
    A3 = np.round(np.arange(-3, 3.0001, 0.01), 10)
    A10 = np.round(np.arange(-10, 10.0001, 0.01), 10)
    Fg = {name: scan.F_grid('gg', R[name], A3) for name in R}
    Fg10 = {}
    say(f'W3: F(sqrt s; alpha) grids done ({time.time() - t0:.0f} s)')
    big = (scan.S >= 100) & (scan.S <= 1000)

    memo = {}

    def solve(name, g):
        key = (name, round(g, 12))
        if key in memo:
            return memo[key]
        rep = R[name]
        a, eu = best_alpha(scan, rep, g, Fg[name], A3)
        ext = False
        if abs(a) >= 2.95:
            ext = True
            if name not in Fg10:
                Fg10[name] = scan.F_grid('gg', rep, A10)
            a, eu = best_alpha(scan, rep, g, Fg10[name], A10)
        res = {'rep': name, 'g': g, 'alpha_star': a, 'extended': ext, 'EU': eu,
               'EU_a1': scan.EU('gg', rep, g, a, thr=1.0), 'EU_alpha0': scan.EU('gg', rep, g, 0.0),
               'EU_hh': scan.EU('hh', rep, g, a)}
        Fa = scan.F_grid('gg', rep, [a, 0.0])
        Fh = scan.F_grid('hh', rep, [a, 0.0])
        res['n_gg_star'] = growth_exponent(scan.S[big], Fa[big, 0])
        res['n_gg_0'] = growth_exponent(scan.S[big], Fa[big, 1])
        res['n_hh_star'] = growth_exponent(scan.S[big], Fh[big, 0])
        res['n_hh_0'] = growth_exponent(scan.S[big], Fh[big, 1])
        memo[key] = res
        return res

    def gcol(mu):
        c = E.couplings(mu)
        return c['g3'] if mu < E.MR else c['g4']

    def gweak(mu):
        c = E.couplings(mu)
        return c['g2'] if mu < E.MR else c['gL']

    masses = sorted([10.0 ** k for k in range(3, 18)] + [E.MR])
    rows = []
    for m in masses:
        for comp in ('(6,1,1)', '(1,2,2)'):
            if comp == '(6,1,1)':
                name = 'SU3' if m < E.MR else 'SU4_6'
                g, g10 = gcol(m), gcol(10 * m)
            else:
                name = 'SU2'
                g, g10 = gweak(m), gweak(10 * m)
            r = solve(name, g)
            r10 = solve(name, g10)
            l3, l5 = (E.MPLB / m) ** (1 / 3), (E.MPLB / m) ** (1 / 5)
            row = {'component': comp, 'm_GeV': m, 'rep': name, 'g': g, 'alpha_star': r['alpha_star'],
                   'R': r['EU'], 'Lam3_over_m': l3, 'Lam5_over_m': l5, 'W': min(r['EU'], l3),
                   'R_mu10m': r10['EU'], 'R_alpha0': r['EU_alpha0'], 'R_a1': r['EU_a1'], 'R_hh': r['EU_hh']}
            rows.append(row)
            say(f'W3: {comp:8s} m = {m:9.3e} GeV  {name:5s} g = {g:.4f}  alpha* = {r["alpha_star"]:+.3f}  '
                f'R = {r["EU"]:.4f}  Lam3/m = {l3:9.2f}  W = {row["W"]:.4f}  | R(mu=10m) = {r10["EU"]:.4f}  '
                f'R(alpha=0) = {r["EU_alpha0"]:.4f}  R(|a|=1) = {r["EU_a1"]:.4f}  R_hh = {r["EU_hh"]:.4f}  '
                f'({time.time() - t0:.0f} s)')
    urows = []
    for m in [mm for mm in masses if mm < E.MR]:
        e = E.couplings(m)['e']
        r = solve('U1', e)
        urows.append({'m_GeV': m, 'e': e, 'R': r['EU'], 'alpha_star': r['alpha_star']})
        say(f'W3 (recorded): U(1) charge 1, bidoublet charged component, m = {m:9.3e}  e = {e:.4f}  '
            f'R = {r["EU"]:.4f}  alpha* = {r["alpha_star"]:+.3f}')
    table = []
    for name in R:
        for g in (0.3, 0.5, 0.7, 1.0, 1.3):
            r = solve(name, g)
            table.append(r)
            say(f'W3 (recorded, not pre-registered table): {name:5s} g = {g:.2f}  alpha* = {r["alpha_star"]:+.3f}  '
                f'E_U = {r["EU"]:.4f}  E_U(alpha=0) = {r["EU_alpha0"]:.4f}  E_U(|a|=1) = {r["EU_a1"]:.4f}  '
                f'E_U,hh = {r["EU_hh"]:.4f}  n_gg(alpha*, 0) = ({r["n_gg_star"]:.3f}, {r["n_gg_0"]:.3f})  '
                f'n_hh(alpha*, 0) = ({r["n_hh_star"]:.3f}, {r["n_hh_0"]:.3f})')
    say(f'W3: amplitude evaluations {scan.nevals}; done ({time.time() - t0:.0f} s)')
    return {'rows': rows, 'u1_rows': urows, 'table': table,
            'solutions': [v for v in memo.values()], 'nevals': scan.nevals}


# ====================================================================================== decision
def decide(controls, V, W3):
    if not all(c['pass'] for c in controls.values()):
        return {'verdict': 'INVALID', 'failed': [k for k, c in controls.items() if not c['pass']]}
    q = V['qualifier']
    Wmax = max(r['W'] for r in W3['rows'])
    win = [r for r in W3['rows'] if r['W'] >= 10]
    residue = 'WINDOW' if win else 'MODEL-BUILDING'
    # protocol sec. 3: CLOSED if SOLDERING-LOST; otherwise the residue grade (and V-UNEXPECTED: investigate first)
    sub = 'CLOSED' if q == 'SOLDERING-LOST' else residue + ' (V-UNEXPECTED: investigate before any reading)'
    best = max(W3['rows'], key=lambda r: r['W'])
    out = {'verdict': f'sub-door: {sub}; residue: {residue}', 'qualifier': q, 'sub_door': sub, 'residue': residue,
           'W_max': Wmax, 'W_max_at': {k: best[k] for k in ('component', 'm_GeV', 'rep', 'g', 'alpha_star', 'R')}}
    if win:
        out['window'] = [{k: r[k] for k in ('component', 'm_GeV', 'W')} for r in win]
    return out


def main():
    n, folder = startup(__file__, MODE)
    t0 = time.time()
    rng = np.random.default_rng(RNG_SEED)
    res = {'mode': MODE, 'run': n}
    controls = {}
    if MODE == 'run':
        res['W0'] = card_W0()
    controls['W1'] = card_W1(rng)
    controls['W2a'] = card_W2a(rng)
    controls['W2b'] = card_W2b(rng)
    controls['W2c'] = card_W2c(rng)
    controls['W2d'] = card_W2d()
    controls['W2e'] = card_W2e()
    controls['W2f'] = card_W2f(rng)
    res['controls'] = controls
    say(f'controls: {"ALL PASS" if all(c["pass"] for c in controls.values()) else "FAILURE"} ({time.time() - t0:.0f} s)')
    if MODE == 'dev':
        save_json(folder, f'fps_dev_run{n}.json', res)
        return
    import fps_vacuum as V
    res['V'] = V.part_V(say)
    say(f'Part V done ({time.time() - t0:.0f} s)')
    res['W3'] = part_W3(t0)
    res['decision'] = decide(controls, res['V'], res['W3'])
    say('DECISION:', res['decision'])
    say(f'run time {time.time() - t0:.0f} s')
    save_json(folder, f'fps_run_run{n}.json', res)


if __name__ == '__main__':
    main()

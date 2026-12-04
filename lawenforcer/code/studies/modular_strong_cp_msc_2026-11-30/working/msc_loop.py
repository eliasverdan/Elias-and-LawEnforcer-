"""Scoping MSC, step S3: the one-loop Yukawa term on the modular textures.

Scoping TB (N/theta_bar_scoping_2026-11-11/working/s3_project.py) projected tr[(M M^dag)^2] (16 pi^2 dV/dt contains
- tr[(M M^dag)^2]) on the 191 quartic invariants for HERMITIAN Dirac family matrices and F_L = conj(F), the parity-
symmetric case. In the modular model parity acts on tau as well, so at Re tau != 0 the Dirac matrices are not Hermitian
and F_L(tau) = F(tau) for real couplings. This script repeats the projection for general complex matrices (the
construction of the 48 x 48 matrix is copied from s3_project.py, which is not imported), and
 (a) controls: TB's identity coef_12 = -8 Im Tr(H Y S) in the Hermitian case; all-real matrices give zero;
 (b) the identity for general matrices (regression on Im Tr(H Y^dag S) and transposes), and which CP-odd elements that
     feed the light doublet's block are sourced;
 (c) structural: the CP-odd feeders on random modular textures (P and CP; P only);
 (d) size at data-like points: the quark sector of the texture fitted to SYNTHETIC hierarchical targets (the ranges
     of mf_common.synthetic_target; never the measured values), random texture Majorana matrices with largest singular
     value 0.41, leading log from zero at Lambda_b (L = 3.503, TB's), and the exact response of
     theta-bar = arg det(M_u M_d) through K1's 4 x 4 doublet block (TB's s2_hess_blocks.npz and K1 record).
Usage: python msc_loop.py [n_targets] > msc_loop_run1_output.txt ; writes msc_loop_output.json (refuses to overwrite)."""
import sys
import json
import math
import pickle
import pathlib
import itertools
import multiprocessing as mp
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
from scipy.optimize import least_squares
import msc_lib as L

N = HERE.parents[1]
W1 = N / 'gauge_loop_so77_2026-11-05' / 'w1'
GL = N / 'gl_mechanisms_2026-11-06'
J2 = N / 'gl_joint_nt2_2026-11-11'
TB = N / 'theta_bar_scoping_2026-11-11' / 'working'
VH = 174.104
LLOG = math.log(1.5e15 / 4.518e13)
K16 = 16 * math.pi ** 2
FMAX = 0.41
Z3 = np.zeros((3, 3), complex)


# ------------------------------------------------------------------------------------------------ data-like points
def synth_target(rng):
    """Quark part of mf_common.synthetic_target's ranges (generic hierarchies; not the measured values)."""
    lu = lambda a, b: math.exp(rng.uniform(math.log(a), math.log(b)))
    mt = rng.uniform(50, 150); mb = rng.uniform(0.5, 2.0)
    mc = mt * lu(1e-3, 1e-2); mu = mt * lu(1e-6, 1e-4)
    ms = mb * lu(1e-2, 5e-2); md = ms * lu(2e-2, 1e-1)
    return dict(mu=[mu, mc, mt], md=[md, ms, mb], s12=rng.uniform(0.1, 0.35), s23=lu(0.01, 0.08), s13=lu(1e-3, 1e-2),
                delta=rng.uniform(0.3, math.pi - 0.3) * rng.choice([-1, 1]))


def jtarget(t):
    c = lambda s: math.sqrt(1 - s * s)
    return c(t['s12']) * c(t['s23']) * c(t['s13']) ** 2 * t['s12'] * t['s23'] * t['s13'] * math.sin(t['delta'])


C0 = 1e-7


def unpack(x):
    cu, cd = C0 * np.sinh(x[0:5]), C0 * np.sinh(x[5:10])
    return cu, cd, complex(x[10], x[11])


def mats_from_x(x):
    """x parametrises the texture couplings of M_u / v and M_d / v directly (the map to Y_Phi, Y_Sigma is linear and
    invertible) and tau. Returns M_u, M_d (GeV) and Y_Phi, Y_Sigma."""
    cu, cd, tau = unpack(x)
    Mu, Md = L.tex(cu, tau), L.tex(cd, tau)
    h0, h1, h2, h3 = L.H_K1
    Ai = np.linalg.inv(np.array([[h0, L.KQ * h1], [h2, L.KQ * h3]]))
    Yp = Ai[0, 0] * Mu + Ai[0, 1] * Md
    Ys = Ai[1, 0] * Mu + Ai[1, 1] * Md
    return Mu * VH, Md * VH, Yp, Ys


def resid(x, t):
    try:
        Mu, Md, _, _ = mats_from_x(x)
        mu, md, s12, s23, s13, J = L.ckm(Mu, Md)
        r = list(np.log(mu / np.array(t['mu']))) + list(np.log(md / np.array(t['md'])))
        r += [math.log(s12 / t['s12']), math.log(s23 / t['s23']), math.log(s13 / t['s13'])]
        r.append((J - t['J']) / abs(t['J']))
        r = np.array(r) / 0.01
        if not np.all(np.isfinite(r)):
            raise ValueError
        return r
    except Exception:
        return np.full(10, 1e3)


LB = np.array([-math.asinh(50 / C0)] * 10 + [-0.5, 0.6])
UB = np.array([math.asinh(50 / C0)] * 10 + [0.5, 3.0])


def seed(t, rng):
    """Seesaw-type seed: m3 ~ |X|, a ~ sqrt(m1 m3), b ~ m2 (the texture's light block), random phases and factors."""
    tau = complex(rng.uniform(-0.5, 0.5), math.exp(rng.uniform(math.log(0.65), math.log(2.5))))
    A, B, C = L.forms(tau)
    x = np.zeros(12)
    for s, m in ((0, t['mu']), (5, t['md'])):
        m1, m2, m3 = (v / VH for v in m)
        X = m3 * np.exp(1j * rng.uniform(0, 2 * math.pi)) * math.exp(rng.normal(0, 0.2))
        de = np.linalg.solve(np.array([[B.real, C.real], [B.imag, C.imag]]), np.array([X.real, X.imag]))
        a = math.sqrt(m1 * m3) * math.exp(rng.normal(0, 0.7)) * rng.choice([-1, 1])
        b = m2 * math.exp(rng.normal(0, 0.9)) * rng.choice([-1, 1])
        g = m3 * math.exp(rng.uniform(math.log(0.01), math.log(0.6))) * rng.choice([-1, 1]) / abs(A)
        x[s:s + 5] = np.arcsinh(np.array([a, b, g, de[0], de[1]]) / C0)
    x[10], x[11] = tau.real, tau.imag
    return np.clip(x, LB + 1e-9, UB - 1e-9)


def fit_target(args):
    t, sd, nstart = args
    rng = np.random.default_rng(sd)
    best = None
    for _ in range(nstart):
        x0 = seed(t, rng)
        try:
            r = least_squares(resid, x0, args=(t,), bounds=(LB, UB), method='trf', x_scale='jac', max_nfev=250,
                              ftol=1e-12, xtol=1e-12, gtol=1e-12)
        except Exception:
            continue
        c = float(np.sum(r.fun ** 2))
        if best is None or c < best[0]:
            best = (c, r.x)
        if c < 1e-6:
            break
    return dict(target=t, cost=best[0], x=best[1].tolist())


# ------------------------------------------------------------------------------------------------ main
def main():
    sys.stdout.reconfigure(encoding='utf-8')
    OUT = HERE / 'msc_loop_output.json'
    assert not OUT.exists(), 'output exists; never overwrite'
    ntar = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    sys.path.insert(0, str(W1))
    from fields import Content
    from invariants import eval_pattern_batch, EPS

    basis = pickle.load(open(GL / 'glhe' / 'basis_191.pkl', 'rb')); K = len(basis)
    names = [''.join(f + ('~' if cj else '') for f, cj in b[0]) + ' ' + b[3] for b in basis]
    is_im = np.array([b[3] == 'im' for b in basis])
    C = Content(with_sigma=True)
    rng = np.random.default_rng(20261111)                    # TB's field points
    NP = 420
    pts = rng.normal(size=(NP, C.n))
    st = {}
    for f in ['R', 'L', 'P', 'S']:
        T = np.array([C.tensor(p, f) for p in pts]); st[(f, False)] = T; st[(f, True)] = T.conj()
    V0 = np.zeros((K, NP))
    for k, (slots, spec, neps, part) in enumerate(basis):
        v = eval_pattern_batch(st, tuple(slots), spec, neps); V0[k] = v.real if part == 're' else v.imag
    V0pinv = np.linalg.pinv(V0.T)
    I4 = np.eye(4)

    def blocks(phi):
        HR = C.tensor(phi, 'R').reshape(8, 8); HL = C.tensor(phi, 'L').reshape(8, 8)
        P = C.tensor(phi, 'P'); S = C.tensor(phi, 'S')
        Pt = EPS @ P.conj() @ EPS.T
        St = np.einsum('xy,ab,jiyb->ijxa', EPS, EPS, S.conj())
        D = [np.kron(I4, P.conj()), np.kron(I4, Pt.conj()),
             S.conj().transpose(0, 2, 1, 3).reshape(8, 8), St.conj().transpose(0, 2, 1, 3).reshape(8, 8)]
        return HL, HR, D
    BL = [blocks(p) for p in pts]

    def coef(Ys, F, FL):
        nf = F.shape[0]
        q = np.zeros(NP)
        for i, (HL, HR, D) in enumerate(BL):
            MLR = sum(np.kron(Y, Da) for Y, Da in zip(Ys, D))
            M = np.zeros((16 * nf, 16 * nf), complex)
            M[:8 * nf, :8 * nf] = np.kron(FL, HL.conj()); M[8 * nf:, 8 * nf:] = np.kron(F, HR)
            M[:8 * nf, 8 * nf:] = MLR; M[8 * nf:, :8 * nf] = MLR.T
            A = M @ M.conj().T
            q[i] = np.real(np.trace(A @ A))
        c = V0pinv @ q
        return c, float(np.linalg.norm(V0.T @ c - q) / np.linalg.norm(q))

    hb = np.load(TB / 's2_hess_blocks.npz')
    MuK, MdK, EK = hb['MuK'], hb['MdK'], hb['EK']
    feeds = [k for k in range(K) if is_im[k] and max(np.abs(MuK[k]).max(), np.abs(MdK[k]).max(), np.abs(EK[k]).max()) > 1e-12]
    print('CP-odd basis elements with a non-zero block in the doublet mass matrix (TB s2): ',
          [(k, names[k]) for k in feeds])
    K1 = json.load(open(J2 / 'gljn2' / 'out' / 'S2_c1_it1.json'))
    kb = K1['solved']['base'] if 'base' in K1.get('solved', {}) else K1['strict']['base']
    Mu0, Md0, E0 = (np.array(kb[n], complex) for n in ('Mu', 'Md', 'E'))

    def M4c(Mu, Md, E):
        return np.block([[Mu, E.conj()], [E.T, Md.T]])

    def light(M):
        w, U = np.linalg.eigh(M)
        return U[:, 0]
    h0v = light(M4c(Mu0, Md0, E0)); h0v = h0v * np.sign(h0v[0].real)
    print('K1 light doublet from the stored block:', np.round(h0v.real, 5).tolist(), ' max |Im| ', f'{np.abs(h0v.imag).max():.1e}')

    def theta_from(cm, Yp, Ys):
        """cm: couplings at m_R on the CP-odd elements; exact response through the light eigenvector."""
        dMu = np.tensordot(cm[feeds], MuK[feeds], axes=1); dMd = np.tensordot(cm[feeds], MdK[feeds], axes=1)
        dE = np.tensordot(cm[feeds], EK[feeds], axes=1)
        h = light(M4c(Mu0 + dMu, Md0 + dMd, E0 + dE))
        return L.wrap(L.theta_bar(Yp, Ys, h) - L.theta_bar(Yp, Ys, h0v))

    res = {}
    herm = lambda r: (lambda A: (A + A.conj().T) / 2)(r.normal(size=(3, 3)) + 1j * r.normal(size=(3, 3)))
    csym = lambda r: (lambda A: (A + A.T) / 2)(r.normal(size=(3, 3)) + 1j * r.normal(size=(3, 3)))
    gen = lambda r: r.normal(size=(3, 3)) + 1j * r.normal(size=(3, 3))

    # ---------------------------------------------------------------- (a) controls
    r = np.random.default_rng(7)
    Y, S, F = herm(r), herm(r), csym(r)
    c, rs = coef([Y, Z3, S, Z3], F, F.conj())
    H = F.conj().T @ F
    print(f'(a) TB control, Hermitian Y, S, complex F, F_L = conj F: fit residual {rs:.1e}; coef_12 = {c[12]:+.6f}, '
          f'-8 Im Tr(H Y S) = {-8 * np.imag(np.trace(H @ Y @ S)):+.6f}; CP-odd elements sourced: '
          f'{[int(k) for k in np.where(is_im & (np.abs(c) > 1e-9 * np.linalg.norm(c)))[0]]}')
    c, rs = coef([Y.real, Z3, S.real, Z3], F.real, F.real)
    print(f'    all real: CP-odd part / total = {np.linalg.norm(c[is_im]) / np.linalg.norm(c):.1e}')
    res['control_12'] = [float(c[12])]

    # ---------------------------------------------------------------- (b) identity for general matrices
    def cands(Y, S, F, FL):
        H, HL = F.conj().T @ F, FL.conj().T @ FL
        out = {'Im Tr(H Yd S)': np.imag(np.trace(H @ Y.conj().T @ S)),
               'Im Tr(H^T Yd S)': np.imag(np.trace(H.T @ Y.conj().T @ S)),
               'Im Tr(HL Y Sd)': np.imag(np.trace(HL @ Y @ S.conj().T)),
               'Im Tr(HL^T Y Sd)': np.imag(np.trace(HL.T @ Y @ S.conj().T))}
        return out
    r = np.random.default_rng(11)
    X, Cq = [], []
    for _ in range(24):
        Y, S, F, FL = gen(r), gen(r), csym(r), csym(r)
        cF, _ = coef([Y, Z3, S, Z3], F, FL); c0, _ = coef([Y, Z3, S, Z3], Z3, Z3)
        cd = cands(Y, S, F, FL)
        X.append(list(cd.values())); Cq.append(cF - c0)
    X, Cq = np.array(X), np.array(Cq); lab = list(cd.keys())
    print('(b) general complex Y, S (Phi and Sigma only), independent complex symmetric F, F_L; terms containing F:')
    res['identity'] = {}
    for k in np.where(is_im)[0]:
        if np.linalg.norm(Cq[:, k]) < 1e-9:
            continue
        a, *_ = np.linalg.lstsq(X, Cq[:, k], rcond=None)
        rr = np.linalg.norm(X @ a - Cq[:, k]) / np.linalg.norm(Cq[:, k])
        a[np.abs(a) < 1e-8] = 0
        tag = '  <- feeds the doublet block' if k in feeds else ''
        print(f'    {k:3d} {names[k]:12s} res {rr:.1e}: ' + ' '.join(f'{v:+.4f}*{l}' for v, l in zip(a, lab) if v != 0) + tag)
        res['identity'][int(k)] = dict(name=names[k], coef=a.tolist(), res=float(rr), feeds=bool(k in feeds))
    r = np.random.default_rng(12)
    c0, rs0 = coef([gen(r), Z3, gen(r), Z3], Z3, Z3)
    print(f'    Dirac-only part (F = 0), general complex Y, S: fit residual {rs0:.1e}; CP-odd elements sourced: '
          f'{[(int(k), names[k]) for k in np.where(is_im & (np.abs(c0) > 1e-9 * np.linalg.norm(c0)))[0]]}; '
          f'of these feeding the doublet block: {[int(k) for k in feeds if abs(c0[k]) > 1e-9 * np.linalg.norm(c0)]}')

    # ---------------------------------------------------------------- (c) structural, random textures
    r = np.random.default_rng(21)
    print('(c) random modular textures (couplings N(0,1), tau random), |sum over feeders| relative to the total norm:')
    for labc, cplx, re0 in (('P and CP (real couplings), Re tau != 0', False, False),
                            ('P and CP (real couplings), Re tau = 0', False, True),
                            ('P only (Hermitian Dirac couplings, complex Majorana couplings), Re tau = 0', True, True),
                            ('P only, Re tau != 0', True, False)):
        vals = []
        for _ in range(12):
            tau = complex(0 if re0 else r.uniform(-0.5, 0.5), r.uniform(0.7, 2.0))
            def rc_():
                cc = list(r.normal(size=5))
                if cplx:
                    cc[0] *= np.exp(1j * r.uniform(0, 6.283)); cc[2] *= np.exp(1j * r.uniform(0, 6.283))
                return cc
            Yp, Ys = L.tex(rc_(), tau), L.tex(rc_(), tau)
            cf = rc_()
            F = L.tex(cf, tau, majorana=True)
            FL = L.tex([np.conj(v) for v in cf], tau, majorana=True)       # P: f_L(tau) = conj(f_R(-tau*))
            c, _ = coef([Yp, Z3, Ys, Z3], F, FL)
            vals.append(np.linalg.norm(c[feeds]) / np.linalg.norm(c))
        print(f'    {labc:78s}: median {np.median(vals):.2e}, min {min(vals):.2e}, max {max(vals):.2e}')
        res.setdefault('structural', {})[labc] = [float(v) for v in vals]

    # ---------------------------------------------------------------- (d) data-like points
    trng = np.random.default_rng(20261130)
    targets = []
    for _ in range(ntar):
        t = synth_target(trng); t['J'] = jtarget(t); targets.append(t)
    with mp.Pool(max(1, min(10, mp.cpu_count() - 2))) as pool:
        fits = pool.map(fit_target, [(t, 1000 + i, 400) for i, t in enumerate(targets)], chunksize=1)
    good = [f for f in fits if f['cost'] < 1.0]              # every observable within about 1 per cent
    print(f'(d) synthetic hierarchical quark targets: {len(good)} of {ntar} fitted (sum of squared 1 % pulls < 1); '
          f'costs of the rest: {sorted(round(f["cost"], 1) for f in fits if f["cost"] >= 1.0)}')
    res['fits'] = fits
    rows = []
    r = np.random.default_rng(31)
    for f in good:
        x = np.array(f['x']); Mu, Md, Yp, Ys = mats_from_x(x)
        cu, cd, tau = unpack(x)
        A, B, Cc = L.forms(tau)
        Xu, Xd = cu[3] * B + cu[4] * Cc, cd[3] * B + cd[4] * Cc
        Xp, Xs = Yp[2, 2], Ys[2, 2]
        me = np.sort(np.linalg.svd(L.quark_masses(Yp, Ys, L.H_K1)[2], compute_uv=False)) * VH
        th0 = L.wrap(L.theta_bar(Yp, Ys, L.H_K1))
        ths, inv = [], []
        for _ in range(8):
            cf = np.exp(r.uniform(math.log(1e-3), 0.0, 5)) * r.choice([-1, 1], 5)
            F = L.tex(cf, tau, majorana=True)
            F *= FMAX / np.linalg.svd(F, compute_uv=False)[0]
            c, rs = coef([Yp, Z3, Ys, Z3], F, F)
            cm = np.where(is_im, c, 0.0) * LLOG / K16
            ths.append(theta_from(cm, Yp, Ys))
            inv.append(np.imag(np.trace(F.conj().T @ F @ Yp.conj().T @ Ys)))
        ths, inv = np.abs(ths), np.abs(inv)
        rows.append(dict(tau=[tau.real, tau.imag], theta_tree=th0, theta_med=float(np.median(ths)),
                         theta_min=float(ths.min()), theta_max=float(ths.max()), inv_med=float(np.median(inv)),
                         absY33=float(abs(Xp)), absS33=float(abs(Xs)),
                         sin33=float(abs(math.sin(np.angle(Xs) - np.angle(Xp)))), me=me.tolist(),
                         s23d=float(abs(cd[2] * A / Xd)), target=f['target']))
        print(f'    tau {tau.real:+.3f}{tau.imag:+.3f}i  tree {th0:+.1e}  |Y33| {abs(Xp):.3f} |S33| {abs(Xs):.4f} '
              f'|sin(arg S33 - arg Y33)| {rows[-1]["sin33"]:.3f}  |Im Tr(H Yd S)| med {np.median(inv):.2e}  '
              f'|theta-bar| min/med/max {ths.min():.1e} / {np.median(ths):.1e} / {ths.max():.1e}  '
              f'(M_e sing. values GeV {np.array2string(me, precision=3)})')
    if rows:
        med = np.array([q['theta_med'] for q in rows]); mn = np.array([q['theta_min'] for q in rows])
        print(f'    over {len(rows)} points x 8 Majorana draws: median of medians {np.median(med):.1e}; range of medians '
              f'{med.min():.1e} to {med.max():.1e}; smallest single value {mn.min():.1e}; '
              f'fraction of all draws below 1e-10: {np.mean([q["theta_min"] < 1e-10 for q in rows]):.2f} (by point minimum)')
    res['rows'] = rows
    json.dump(res, open(OUT, 'w'), indent=1, default=float)
    print('saved', OUT.name)


if __name__ == '__main__':
    main()

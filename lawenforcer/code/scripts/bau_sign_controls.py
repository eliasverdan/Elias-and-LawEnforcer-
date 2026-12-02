"""bau_sign_controls.py -- controls C0-C2 of Test BAU-S (frozen protocol SR/RESULTS_2026-09-30_testBAU-S_typeII_sign.md,
sec. 4).  Run first: python bau_sign_controls.py --run N."""
import math
import json
import multiprocessing

import bau_sign_common as S
from bau_sign_common import B, R, np, mp, say, hdr


def rand_unitary(r):
    X = r.normal(size=(3, 3)) + 1j * r.normal(size=(3, 3))
    Q, Rr = np.linalg.qr(X)
    return Q @ np.diag(np.diag(Rr) / abs(np.diag(Rr)))


def rand_sym(r):
    X = r.normal(size=(3, 3)) + 1j * r.normal(size=(3, 3))
    return (X + X.T) / 2


def hier_dirac(r):
    V = rand_unitary(r)
    D = np.array([1e-3, 0.3, 80.0]) * np.exp(0.3 * r.normal(size=3))
    return V, D, S.dirac(V, D)


def tr4_mp(G, mD, w, vt, dps=80):
    with mp.workdps(dps):
        M = mp.matrix(6, 6)
        for i in range(3):
            for j in range(3):
                M[i, j] = -mp.mpf(vt) * mp.mpc(complex(G[i, j])).conjugate()
                M[i, 3 + j] = mp.mpc(complex(mD[i, j]))
                M[3 + i, j] = mp.mpc(complex(mD[j, i]))
                M[3 + i, 3 + j] = mp.mpf(float(w)) * mp.mpc(complex(G[i, j]))
        H = M * M.transpose_conj()
        return mp.re(sum((H * H)[k, k] for k in range(6)))


def fd_c_eff(G, mD, w, Lam, Tb):
    """c_eff from central differences of the log-weighted potential at Lambda_beta = Lam (dps 160)."""
    with mp.workdps(160):
        A = np.block([[np.zeros((3, 3)), mD], [mD.T, w * G]])
        Am = mp.matrix([[mp.mpc(complex(A[i, j])) for j in range(6)] for i in range(6)])
        Gc = mp.matrix([[mp.mpc(complex(G[i, j])).conjugate() for j in range(3)] for i in range(3)])

        def Vcw(vt):
            M = Am.copy()
            for i in range(3):
                for j in range(3):
                    M[i, j] = -vt * Gc[i, j]
            E = mp.eighe(M * M.transpose_conj())[0]
            s = mp.mpf(0)
            for e in E:
                lam = abs(mp.re(e))
                if lam > 0:
                    s += lam ** 2 * (mp.log(mp.mpf(Lam) ** 2 / lam) + mp.mpf(1) / 2)
            return s / (32 * mp.pi ** 2)
        h = mp.mpf('1e-12')
        return float(-(Vcw(h) - Vcw(-h)) / (2 * h) / (4 * w * Tb))


def synth_point(r, sgn_any=True):
    """A reconstructed synthetic texture point (random D near (1e-3, 0.3, 80) GeV, random V, random light data, random
    vt of either sign and random branch) through the frozen reconstruction; None if it does not exist."""
    V, D, mD = hier_dirac(r)
    w = B.IN['w']
    ml = 10 ** r.uniform(-4, math.log10(0.023))
    mh, U, m = B.mhat_batch('NO', np.array([ml]), np.array([r.uniform(0, math.pi)]), np.array([r.uniform(0, math.pi)]),
                            np.array([0.47]), np.array([math.radians(212)]), B.OSC['NO'], 0.77)
    sig, UZ = B.z_takagi_batch(mh, V, D)
    sgn = 1 if r.uniform() < 0.5 else -1
    avt = 10 ** r.uniform(-13, math.log10(5e-10))
    if sgn > 0 and avt > w * sig[0, 0] ** 2 / 4:
        return None
    bits = tuple(int(x) for x in r.integers(0, 2, size=3))
    G, ok, cm = B.g_from_takagi(sig, UZ, V[None], D, np.array([sgn * avt]), w, bits)
    if not ok[0]:
        return None
    M, _, _ = B.heavy_basis_batch(G, mD[None], w)
    if not (np.isfinite(M).all() and M[0, 2] <= B.IN['cap'] and M[0, 0] > 0):     # Test BAU's acceptance cap
        return None
    return G[0], V, D, mD, sgn * avt


def c1():
    """C1 identities (synthetic): (a)-(f) of sec. 4."""
    r = np.random.default_rng(S.S_CTRL_S + 10)
    out = {}
    w = 1.2e14
    # (a)
    worst_im = worst_1 = worst_2 = 0.0
    for t in range(500):
        V = rand_unitary(r)
        D = np.exp(r.normal(size=3))
        G = rand_sym(r)
        mD = S.dirac(V, D)
        tr = S.tb_trace(G, mD)
        a = float(S.tb_of(G, V, D))
        ev, U = np.linalg.eigh(mD)
        sq = U @ np.diag(np.sqrt(ev)) @ U.conj().T
        fro = float(np.sum(abs(sq.T @ G @ sq) ** 2))
        worst_im = max(worst_im, abs(tr.imag) / abs(tr))
        worst_1 = max(worst_1, abs(tr.real - a) / a)
        worst_2 = max(worst_2, abs(fro - a) / a)
    oka = worst_im < 1e-12 and worst_1 < 1e-12 and worst_2 < 1e-12
    say('C1 (a) T_b real and = sum D_j D_k |(V* G V^dag)_jk|^2 = ||m_D^{T/2} G m_D^{1/2}||^2: max |Im|/|T_b| %.2e, '
        'rel dev %.2e, %.2e -> %s' % (worst_im, worst_1, worst_2, 'PASS' if oka else 'FAIL'))
    out['a'] = dict(pass_=oka, im=worst_im, dev_sum=worst_1, dev_fro=worst_2)
    # (b)
    worst = 0.0
    for t in range(20):
        V, D, mD = hier_dirac(r)
        G = rand_sym(r)
        h = 1e-30
        with mp.workdps(80):
            fd = (tr4_mp(G, mD, w, h) - tr4_mp(G, mD, w, -h)) / (2 * mp.mpf(h))
        an = -4 * w * float(S.tb_of(G, V, D))
        worst = max(worst, float(abs(fd - an) / abs(an)))
    okb = worst < 1e-8
    say('C1 (b) d Tr((M6 M6^dag)^2)/dvt at 0 = -4 w T_b (mpmath, 20 draws): max rel dev %.2e -> %s'
        % (worst, 'PASS' if okb else 'FAIL'))
    out['b'] = dict(pass_=okb, dev=worst)
    # (c)
    worst, allpos = 0.0, True
    for t in range(10):
        V, D, mD = hier_dirac(r)
        G = rand_sym(r)
        c = 0.05
        MDel = B.IN['mR'] * float(np.exp(r.uniform(-1.1, 1.1)))
        pred = 4 * c * w * float(S.tb_of(G, V, D)) / MDel ** 2
        with mp.workdps(80):
            def Vp(x):
                return c * tr4_mp(G, mD, w, x) + mp.mpf(MDel) ** 2 / 2 * x ** 2
            x = mp.mpf(0)
            for it in range(30):
                hh = mp.mpf('1e-22')
                d1 = (Vp(x + hh) - Vp(x - hh)) / (2 * hh)
                d2 = (Vp(x + hh) - 2 * Vp(x) + Vp(x - hh)) / hh ** 2
                x = x - d1 / d2
        worst = max(worst, abs(float(x) - pred) / abs(pred))
        allpos &= float(x) > 0
    okc = worst < 1e-6 and allpos
    say('C1 (c) minimiser of c Tr + (M_Delta^2/2) vt^2 = 4 c w T_b/M_Delta^2 at c = 0.05 (10 draws): max rel dev %.2e, '
        'all positive %s -> %s' % (worst, allpos, 'PASS' if okc else 'FAIL'))
    out['c'] = dict(pass_=okc, dev=worst, all_positive=bool(allpos))
    # (d)
    rows = []
    for t in range(10):
        V, D, mD = hier_dirac(r)
        G = rand_sym(r)
        rec = S.pf_record(3e-11, G, V, D, w=B.IN['w'])
        for Lam, cS in ((S.LAMBDA_U, rec['c_eff_Lambda']), (S.MBAR_PL, rec['c_eff_MPl'])):
            cfd = fd_c_eff(G, mD, B.IN['w'], Lam, rec['T_b'])
            rows.append((abs(cfd - cS) / max(abs(cfd), 1e-3), abs(rec['resp_check'] - 1)))
    okd = max(q[0] for q in rows) < 1e-6 and max(q[1] for q in rows) < 1e-9
    say('C1 (d) closed-form c_eff vs central differences of the log-weighted potential (10 draws x 2 Lambda_beta, dps '
        '160): max rel dev %.2e ; max |response check - 1| %.2e -> %s'
        % (max(q[0] for q in rows), max(q[1] for q in rows), 'PASS' if okd else 'FAIL'))
    out['d'] = dict(pass_=okd, dev=max(q[0] for q in rows), resp=max(q[1] for q in rows))
    # (e)
    good_max, alt_min, n = 0.0, np.inf, 0
    for t in range(600):
        V, D, mD = hier_dirac(r)
        ml = 10 ** r.uniform(-3, -1.7)
        mh, U, m = B.mhat_batch('NO', np.array([ml]), np.array([r.uniform(0, math.pi)]),
                                np.array([r.uniform(0, math.pi)]), np.array([0.47]), np.array([math.radians(212)]),
                                B.OSC['NO'], 0.77)
        sig, UZ = B.z_takagi_batch(mh, V, D)
        sgn = 1 if t % 2 else -1
        avt = 10 ** r.uniform(-11.5, -9.5)
        vt = sgn * avt
        if sgn > 0 and avt > w * sig[0, 0] ** 2 / 4:
            continue
        bits = [(0, 0, 0), (1, 1, 1), (0, 1, 0), (1, 0, 1)][t % 4]
        G, okk, cm = B.g_from_takagi(sig, UZ, V[None], D, np.array([vt]), w, bits)
        if not okk[0]:
            continue
        G = G[0]
        tI = mD @ np.linalg.inv(w * G) @ mD.T
        if np.linalg.norm(vt * G) / np.linalg.norm(mh[0]) < 0.1:
            continue
        n += 1
        good_max = max(good_max, np.max(abs(-vt * G.conj() - tI + mh[0])) / np.max(abs(mh[0])))
        alt_min = min(alt_min, np.max(abs(+vt * G.conj() - tI + mh[0])) / np.max(abs(mh[0])))
    oke = n >= 50 and good_max < 1e-5 and alt_min > 1e-2
    say('C1 (e) block form through the frozen reconstruction (%d draws with type-II share >= 0.1): max rel dev %.2e ; the '
        'alternative sign misses by >= %.2e -> %s' % (n, good_max, alt_min, 'PASS' if oke else 'FAIL'))
    out['e'] = dict(pass_=oke, n=n, dev=good_max, alt_min=alt_min)
    # (f)
    worst_L, n_pts, n_le0, cmin, n_negs, n_lt2d = 0.0, 0, 0, np.inf, 0, 0
    for t in range(40000):
        q = synth_point(r)
        if q is None:
            continue
        G, V, D, mD, vt = q
        Tb, s, Ls, M = S.closed_shares(G[None], mD[None], B.IN['w'])
        if n_pts % 15 == 0:
            Lm, rc, heavy = S.shares_mp(G, mD, B.IN['w'])
            worst_L = max(worst_L, abs(Lm - float(Ls[0])) / abs(Lm))
        cL = float(S.c_eff(float(Ls[0]), S.LAMBDA_U))
        n_pts += 1
        n_le0 += cL <= 0
        n_lt2d += cL < S.TWO_D
        cmin = min(cmin, cL)
        n_negs += float(np.min(s[0])) < 0
    okf = n_pts >= 1000 and worst_L < 1e-10
    say('C1 (f) closed-form heavy-basis shares vs the mpmath route (every 15th of %d capped reconstructed synthetic '
        'points): max rel dev in L_s %.2e -> %s ; recorded at this sample size: points with a negative share %d, with '
        'c_eff(Lambda) < 2d %d, <= 0 %d (min %.4f)' % (n_pts, worst_L, 'PASS' if okf else 'FAIL', n_negs, n_lt2d,
                                                       n_le0, cmin))
    out['f'] = dict(pass_=okf, n=n_pts, dev=worst_L, n_neg_share=n_negs, n_c_eff_lt2d=n_lt2d, n_c_eff_le0=n_le0,
                    c_eff_min=cmin)
    # (g)
    out['g'] = c1g()
    ok = all(v['pass_'] for v in out.values())
    return dict(pass_=bool(ok), parts=out)


def _ref_decide(vt, Tb, a, b):
    """Independent re-implementation of sec. 1.4 (written without calling the module's band or window code)."""
    d = 1.0 / (32 * math.pi ** 2)
    if not (math.isfinite(Tb) and Tb > 0 and math.isfinite(a) and math.isfinite(b)):
        return False, False
    lo = (a / 2 - d) if a >= 0 else (2 * a - d)
    hi = (2 * b + d) if b >= 0 else (b / 2 + d)
    w, mR = B.IN['w'], B.IN['mR']
    if vt > 0:
        sign = hi > 0
        cmin, cmax = max(lo, 0.0), max(hi, 0.0)
    elif vt < 0:
        sign = lo < 0
        cmin, cmax = max(-hi, 0.0), max(-lo, 0.0)
    else:
        return False, False
    wlo = 4 * cmin * w * Tb / (3 * mR) ** 2
    whi = 4 * cmax * w * Tb / (mR / 3) ** 2
    return sign, bool(sign and wlo <= abs(vt) <= whi)


def c1g():
    """C1 (g): the module's c_band and pf_decide against the independent re-implementation, on a table of cases that
    covers a > 2d, 0 <= a < 2d, a < 0 < b, b < -2d, vt of both signs at, inside and outside the windows, vt = 0, and
    T_b <= 0 or NaN."""
    d = 1.0 / (32 * math.pi ** 2)
    pairs = [(0.02, 0.07), (0.004, 0.05), (0.0, 0.0475), (1.9 * d, 0.05), (2.1 * d, 0.05), (-0.01, 0.04),
             (-0.06, -0.01), (-0.02, -0.007), (-0.02, -2.1 * d), (-0.02, -1.9 * d)]
    tbs = [1e4, 1e2, 1e-30, 0.0, -5.0, float('nan')]
    base = [0.0, 1e-14, 1e-12, 1e-11, 1e-10, 5e-10, 1e-9, 1e-8]
    n = dis = n_neg_acc = n_neg_rej = n_pos_acc = 0
    for a, b in pairs:
        lo, hi = S.c_band(a, b)
        for Tb in tbs:
            vts = set()
            for v in base:
                vts.update((v, -v))
            # window edges of both signs, just inside and just outside
            for sgn in (1, -1):
                if sgn > 0:
                    cmin, cmax = max(float(lo), 0.0), max(float(hi), 0.0)
                else:
                    cmin, cmax = max(-float(hi), 0.0), max(-float(lo), 0.0)
                if math.isfinite(Tb) and Tb > 0:
                    for edge in (4 * cmin * B.IN['w'] * Tb / (3 * B.IN['mR']) ** 2,
                                 4 * cmax * B.IN['w'] * Tb / (B.IN['mR'] / 3) ** 2):
                        if edge > 0:
                            vts.update((sgn * edge * (1 + 1e-9), sgn * edge * (1 - 1e-9)))
            for vt in sorted(vts):
                sok, pok, wlo, whi = S.pf_decide(np.array([vt]), np.array([Tb]), np.array([lo]), np.array([hi]))
                rs, rp = _ref_decide(vt, Tb, a, b)
                n += 1
                if bool(sok[0]) != rs or bool(pok[0]) != rp:
                    dis += 1
                if vt < 0 and rp:
                    n_neg_acc += 1
                if vt < 0 and not rp:
                    n_neg_rej += 1
                if vt > 0 and rp:
                    n_pos_acc += 1
    ok = dis == 0 and n_neg_acc > 0 and n_neg_rej > 0 and n_pos_acc > 0
    say('C1 (g) c_band/pf_decide vs an independent re-implementation of sec. 1.4 (%d cases): disagreements %d ; vt < 0 '
        'accepted %d, rejected %d ; vt > 0 accepted %d -> %s' % (n, dis, n_neg_acc, n_neg_rej, n_pos_acc,
                                                              'PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok), n=n, disagreements=dis, neg_accepted=n_neg_acc, neg_rejected=n_neg_rej,
                pos_accepted=n_pos_acc)


def _bin_probe(args):
    """Inside a worker: the bin override reaches Card.point and the scan's decade bookkeeping; the uncapped selector;
    the evaluator wrappers are installed during a job and restored after."""
    lo, hi = args
    S._restore()
    B.ML_MIN = lo
    B.ML_MAX = dict(S._ORIG_MLMAX, NO=hi)
    B._diverse_top = S._top_nocap
    B.fast_eval = S.wrapped_fast_eval
    B.exact_eval = S.wrapped_exact_eval
    S._MODE['rule'] = 'pf'
    try:
        card = B.Card('T0-P(real)', 'R', history='H1')
        u = np.zeros((3, card.dim))
        u[:, 0] = [0.0, 0.5, 1.0]
        p = card.point(u, card.classes[0])
        lm_lo = math.log10(B.ML_MIN)
        lm_hi = math.log10(B.ML_MAX[card.order])
        J = np.array([3.0, np.nan, 5.0, -np.inf, 4.0, 1.0])
        lm = np.full(6, math.log10(lo))
        top = B._diverse_top(J, lm, 3, 1)
        during = (B.fast_eval is S.wrapped_fast_eval and B.exact_eval is S.wrapped_exact_eval)
        return dict(ml=[float(x) for x in p['ml']], lm=(lm_lo, lm_hi), top=top,
                    classes=[(c[0], c[1]) for c in card.classes], during=bool(during))
    finally:
        S._restore()


def _after_probe(_):
    return dict(restored=bool(B.fast_eval is S._ORIG_FAST and B.exact_eval is S._ORIG_EXACT and
                              B._diverse_top is S._ORIG_TOP and B.ML_MIN == S._ORIG_MLMIN and
                              B.ML_MAX == S._ORIG_MLMAX and S._MODE['rule'] is None))


def _repro(task):
    h, u, cid, e = task
    S._restore()
    card = B.Card('T0-P(real)', 'R', history=h)
    cls = [c for c in card.classes if c[0] == cid][0]
    f = S._ORIG_EXACT(card, u, cls)
    p, g = B.passes(f)
    return dict(R_lo=f['R_lo'], R_hi=f['R_hi'], R_core_lo=f['R_core_lo'], R_c=f['R_c'], strict=bool(p and g))


def _decide_pair(task):
    """C2 (d): the fast rule on the double-precision chart and the exact rule on the mpmath reconstruction, same point."""
    seed, rule = task
    r = np.random.default_rng(seed)
    V = rand_unitary(r)
    D = np.array([1e-3, 0.3, 80.0]) * np.exp(0.3 * r.normal(size=3))
    card = B.Card('ctrl', 'R', history='H1', VLbase=V, D=D)
    cls = card.classes[int(r.integers(0, 16))]
    u = r.uniform(size=(1, card.dim))
    p = card.point(u, cls)
    G, ok, cm = B.g_from_takagi(p['sig'], p['UZ'], p['V'], card.D, p['vt'], B.IN['w'], cls[2])
    ok = ok & p['exists']
    if not ok[0]:
        return None
    M, _, _ = B.heavy_basis_batch(G, S.dirac(p['V'], card.D), B.IN['w'])
    if not (np.isfinite(M).all() and M[0, 2] <= B.IN['cap'] and M[0, 0] > 0):      # Test BAU's acceptance cap
        return None
    S._MODE['rule'] = rule
    try:
        fast = bool(S.fast_rule(card, p, G, ok)[0])
    finally:
        S._MODE['rule'] = None
    Gm, Vx, vt, _ = S.exact_G(card, u[0], cls)
    if Gm is None:
        return None
    rec = S.pf_record(vt, Gm, Vx, card.D)
    ex = rec['pf_consistent'] if rule == 'pf' else rec['sign_consistent']
    lo, hi = rec['window_abs_vt']
    a = abs(float(np.real(vt)))
    edge = min(abs(a - lo) / lo if lo > 0 else np.inf, abs(a - hi) / hi if hi > 0 else np.inf)
    return dict(fast=fast, exact=bool(ex), edge=edge, L_dev=rec['L_s_dev'], neg=float(np.real(vt)) < 0)


def c2(pool):
    out = {}
    # (a)
    card = B.Card('T0-P(real)', 'R', history='H1')
    ids = sorted((c[0], c[1]) for c in card.classes)
    oka = [c[0] for c in ids] == list(range(16)) and all((c[1] > 0) == (c[0] >= 8) for c in ids)
    aft = pool.map(_after_probe, range(S.NPROC))
    oka &= all(x['restored'] for x in aft)
    say('C2 (a) the cards scan all 16 classes (ids 8-15 = vt > 0): %s ; worker state restored after the probes: %s -> %s'
        % ([c[0] for c in ids] == list(range(16)), all(x['restored'] for x in aft), 'PASS' if oka else 'FAIL'))
    out['a'] = dict(pass_=bool(oka))
    # (b)
    run1 = json.loads(S.RUN1_JSON.read_text(encoding='utf-8'))
    tasks = []
    for h in ('H1', 'H2'):
        for e in S.recorded_strict(run1['cards']['T0-P(real)|' + h]):
            tasks.append((h, e['u'], int(e['cls']), e))
    res = pool.map(_repro, tasks)
    worst, flags = 0.0, True
    for (h, u, cid, e), f in zip(tasks, res):
        for k in ('R_lo', 'R_hi', 'R_core_lo', 'R_c'):
            worst = max(worst, abs(f[k] - e[k]) / max(abs(e[k]), 1e-300))
        flags &= f['strict']
    okb = (len(tasks) == 31) and worst < 1e-9 and flags
    say('C2 (b) reproduction of the 31 run-1 strict passes (both signs) with the frozen evaluator: %d points, max rel dev '
        '%.2e, all strict %s -> %s' % (len(tasks), worst, flags, 'PASS' if okb else 'FAIL'))
    out['b'] = dict(pass_=okb, n=len(tasks), dev=worst, all_strict=bool(flags))
    # (c)
    probe_bins = [S.BINS[0], S.BINS[4], S.BINS[9]]
    probes = pool.map(_bin_probe, probe_bins)
    okc = True
    for (lo, hi), pr in zip(probe_bins, probes):
        exp = [lo, math.sqrt(lo * hi), hi]
        dev = max(abs(a - b) / b for a, b in zip(pr['ml'], exp))
        okc &= dev < 1e-12 and abs(pr['lm'][0] - math.log10(lo)) < 1e-12 and abs(pr['lm'][1] - math.log10(hi)) < 1e-12
        okc &= pr['top'] == [2, 4, 0] and len(pr['classes']) == 16 and pr['during']
    aft = pool.map(_after_probe, range(S.NPROC))
    okc &= all(x['restored'] for x in aft)
    say('C2 (c) bin override in worker processes (bins %s): m_1 at log_m1 = 0, 1/2, 1 and the decade bookkeeping follow; '
        'uncapped selector %s ; wrappers installed during the job and restored after -> %s'
        % (probe_bins, probes[0]['top'], 'PASS' if okc else 'FAIL'))
    out['c'] = dict(pass_=bool(okc), probes=probes)
    # (d)
    seeds = [(S.S_CTRL_S + 20 * 1000 + k, 'pf' if k % 2 == 0 else 'sign') for k in range(6000)]
    rows = [x for x in pool.map(_decide_pair, seeds) if x is not None]
    tested = [x for x in rows if x['edge'] > 1e-6]
    mism = [x for x in tested if x['fast'] != x['exact']]
    Ldev = max([x['L_dev'] for x in rows], default=0.0)
    n_neg_ok = sum(1 for x in rows if x['neg'] and x['exact'])
    okd = len(tested) >= 300 and not mism and Ldev < 1e-10
    say('C2 (d) fast rule (double-precision chart) vs exact rule (mpmath reconstruction) on synthetic points: %d existing, '
        '%d away from a window edge, %d disagreements ; L_s closed form vs mpmath max rel dev %.2e ; recorded: vt < 0 points '
        'kept by the exact rule %d -> %s' % (len(rows), len(tested), len(mism), Ldev, n_neg_ok, 'PASS' if okd else 'FAIL'))
    out['d'] = dict(pass_=bool(okd), n=len(rows), n_tested=len(tested), mismatches=len(mism), L_dev=Ldev,
                    n_neg_kept=n_neg_ok)
    ok = all(v['pass_'] for v in out.values())
    return dict(pass_=bool(ok), parts=out)


def main():
    ctx = S.startup('controls')
    controls = {}
    hdr('C0 pins')
    controls['C0'] = dict(pass_=ctx['pins']['pass_'])
    hdr('C1 identities')
    controls['C1'] = c1()
    hdr('C2 plumbing')
    mpc = multiprocessing.get_context('spawn')
    with mpc.Pool(S.NPROC) as pool:
        controls['C2'] = c2(pool)
    allp = all(v['pass_'] for v in controls.values())
    hdr('controls: %s' % ('ALL PASS' if allp else 'FAILED: ' + ', '.join(k for k, v in controls.items()
                                                                          if not v['pass_'])))
    recs = {k: dict(pass_=v['pass_'], **{kk: vv for kk, vv in v.items() if kk != 'pass_'}) for k, v in controls.items()}
    for k in recs:
        recs[k]['pass'] = recs[k].pop('pass_')
    S.save(ctx, dict(all_pass=allp, controls=recs))


if __name__ == '__main__':
    main()

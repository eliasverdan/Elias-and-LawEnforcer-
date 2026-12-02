"""bau_sign_common.py -- Test BAU-S (frozen protocol SR/RESULTS_2026-09-30_testBAU-S_typeII_sign.md): pins, start-up,
the P_F rule for the type-II coefficient (T_b, the heavy-basis shares, the log coefficient c_eff, the two-sign
windows), run-time overrides of frozen Test BAU module names (S_SCAN, ML_MIN/ML_MAX, _diverse_top, and wrappers around
fast_eval and exact_eval), the job runner and card F.  The Test BAU scripts bau_common.py and bau_run.py are imported
unchanged (their sha256 is pinned)."""
import os
import sys
import json
import math
import time
import argparse
import platform
import pathlib
import traceback

import bau_common as B          # sets the environment pins and the power-throttling opt-out before numpy
import bau_run as R

np = B.np
mp = B.mp
say, hdr = B.say, B.hdr

SR = pathlib.Path(__file__).resolve().parent.parent
PROTO_S = SR / 'RESULTS_2026-09-30_testBAU-S_typeII_sign.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_S_SHA = '9fc88b12ac6b9d6c140edfc8e97d7fcb758fc0b6dd6b52351ea39a71229d55e9'
TESTBAU_PREFIX = '2b5fc90aca1f992b857e4c1970a43af24628e2d380ae4958330473521b582e63'
PINS = {'bau_common.py': '06afad6ebc9ebffaa7626c28e4bf336a99b8b211669e40dc9908d27cdcffc4da',
        'bau_controls.py': 'ea33a0eaf0dc0d581376a7ebaabbbec90e0251c08901f1418124d5e28e93b66d',
        'bau_run.py': 'ce055d4ab746a1c615e378dad5b8bf79baf051fec5ea78c45992e30827a91621'}
RUN1_JSON = SR / 'results' / 'bau_run_run1.json'
RUN1_SHA = 'bac736816bc79ae52d68735c11b1d58250c82f95a0a2cf911837d21cd82df886'
EDGE_JSON = SR / 'results' / 'bau_edge_run_run1.json'
EDGE_SHA = '16cdc30520afc52a46503fbcb09c578136394ba376a58b9b62b20a6515b6f598'

# ---- declared constants (protocol sec. 1.4, 2, 0.6) -------------------------------------------------------------
LAMBDA_U = 1.352709035781532e15            # DIP B2 MENU-LR two loops (dip_run.json B2.MENU-LR.rows.primary.Lambda)
MBAR_PL = 2.435e18
K_MULT = 2.0                               # multiplicative allowance on the leading-log coefficient
DELTA_ADD = 1.0 / (32 * math.pi ** 2)      # additive allowance (scheme constant): one unit of the log
MD_LO, MD_HI = B.IN['mR'] / 3.0, 3.0 * B.IN['mR']
TWO_D = 2 * DELTA_ADD                      # vt < 0 passes the sign test when 0 <= c_eff(Lambda) < 2d (sec. 1.4)
PREC_TOL = 1e-8                            # closed form vs mpmath L_s, and T_b vs its Frobenius form (sec. 1.4)
REPRO_TOL = 1e-9                           # card F reproduction of the recorded chart points (sec. 2)
M1_STAR = 4.249e-3                         # eV: Sigma m_nu = 64.2 meV at NuFIT 6.0 NO (DIP row D2)
SIGMA_D2 = 0.0642                          # eV
DPS_SHARE = 160
BINS = ((1e-7, 1e-3), (1e-3, 2e-3), (2e-3, 3e-3), (3e-3, 4e-3), (4e-3, M1_STAR), (M1_STAR, 5e-3), (5e-3, 6.5e-3),
        (6.5e-3, 8.5e-3), (8.5e-3, 1.2e-2), (1.2e-2, 2.3e-2))
N_BELOW = 5                                # bins 0-4 lie wholly below M1_STAR
S_SCAN_S = dict(A=20260930000000, B=20260930500000)
S_CTRL_S = 20260930900
NPROC = 8
PROFILE_SIZES = (14, 16, 4, 16, 2, ('A', 'B'))
OUT = pathlib.Path(os.environ.get('BAU_S_OUT', str(B.RESULTS)))
DRY = os.environ.get('BAU_S_DRY') == '1'

_ORIG_FAST = B.fast_eval
_ORIG_EXACT = B.exact_eval
_ORIG_TOP = B._diverse_top
_ORIG_MLMIN = B.ML_MIN
_ORIG_MLMAX = dict(B.ML_MAX)
_MODE = {'rule': None}                    # None (frozen evaluators), 'sign' or 'pf' (sign and size)

IMPLEMENTATION_CHOICES = [
    'the Test BAU scripts are imported unchanged; S_SCAN, ML_MIN, ML_MAX, _diverse_top, fast_eval and exact_eval are '
    'module names of bau_common set at run time inside the worker process for the duration of one job and restored '
    'afterwards',
    'fast_eval and exact_eval are wrapped, not edited: the wrapper calls the frozen function and then applies the rule of '
    'the card (sign only, or P_F sign and size); a rejected exact point keeps its frozen record with accepted = False and '
    'accepted_frozen = True',
    'the P_F decision uses the heavy-basis closed form (double precision) in both the fast and the exact path; the exact '
    'records also carry the mpmath route (dps 160, first-order perturbation theory of H = M6 M6^dag) and the deviation',
    'the profile start selector keeps the k best finite objectives with no per-decade cap',
    'jobs run in a pool of worker processes, longest first; results do not depend on the pool size or the order',
]


# ==================================================================================================================
# pins, start-up, records
# ==================================================================================================================


def s_prefix_hash():
    data = PROTO_S.read_bytes()
    n = data.count(MARKER)
    if n != 1:
        return None, n
    return B.hashlib.sha256(data[:data.index(MARKER) + len(MARKER)]).hexdigest(), n


def pins_check(log=say):
    """C0: this protocol's prefix, the Test BAU prefix, the Test BAU scripts, the two JSON records, Test BAU's K0."""
    h, n = s_prefix_hash()
    ok_s = (n == 1 and h == EXPECTED_S_SHA)
    log('C0 Test BAU-S prefix: marker occurrences %d ; sha256 %s ; expected %s -> %s'
        % (n, h, EXPECTED_S_SHA, 'MATCH' if ok_s else 'MISMATCH'))
    hb, nb = B.protocol_prefix_hash()
    ok_b = (nb == 1 and hb == TESTBAU_PREFIX == B.EXPECTED_PREFIX_SHA)
    log('C0 Test BAU prefix: %s -> %s' % (hb, 'MATCH' if ok_b else 'MISMATCH'))
    ok_f = True
    for f, sha in PINS.items():
        got = B.sha256_file(SR / 'scripts' / f)
        ok_f &= (got == sha)
        log('C0 %-16s sha256 %s -> %s' % (f, got, 'MATCH' if got == sha else 'MISMATCH'))
    ok_j = True
    for p, sha in ((RUN1_JSON, RUN1_SHA), (EDGE_JSON, EDGE_SHA)):
        got = B.sha256_file(p) if p.exists() else None
        ok_j &= (got == sha)
        log('C0 %-24s sha256 %s -> %s' % (p.name, got, 'MATCH' if got == sha else 'MISMATCH'))
    k0 = B.k0_check(log)
    ok = ok_s and ok_b and ok_f and ok_j and k0['pass']
    log('C0: %s' % ('PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok), s_prefix=h, testbau_prefix=hb, scripts_ok=bool(ok_f), json_ok=bool(ok_j),
                k0_pass=bool(k0['pass']))


def guard_out():
    """A dry run must not write into SR/results, and a real run must (protocol rule 7)."""
    if DRY and OUT.resolve() == B.RESULTS.resolve():
        print('ABORT: BAU_S_DRY=1 needs BAU_S_OUT outside SR/results', flush=True)
        sys.exit(5)
    if not DRY and OUT.resolve() != B.RESULTS.resolve():
        print('ABORT: a real run writes into SR/results only (unset BAU_S_OUT)', flush=True)
        sys.exit(5)


def startup(name):
    guard_out()
    ap = argparse.ArgumentParser(add_help=False)
    ap.add_argument('--run', type=int, default=1)
    args, _ = ap.parse_known_args(sys.argv[1:])
    run = args.run
    OUT.mkdir(exist_ok=True)
    log_path = OUT / ('bau_sign_%s_run%d_output.txt' % (name, run))
    if log_path.exists():
        print('ABORT: %s exists; failed runs are kept: rerun with a new --run N' % log_path, flush=True)
        sys.exit(3)
    fh = open(log_path, 'w', encoding='utf-8', newline='\n', buffering=1)
    sys.stdout = B._Tee(sys.stdout, fh)
    sys.stderr = B._Tee(sys.stderr, fh)
    hdr('Test BAU-S -- bau_sign_%s.py -- run %d -- started %s%s' % (name, run, time.strftime('%Y-%m-%d %H:%M:%S'),
                                                                   ' -- DRY RUN (pre-freeze)' if DRY else ''))
    say('log: %s' % log_path)
    say('python %s (%s) ; power throttling of this process off: %s' % (platform.python_version(), sys.executable,
                                                                        B.POWER_THROTTLING_OFF))
    pins = pins_check(say)
    shas = {}
    for f in (pathlib.Path(sys.argv[0]).resolve(), pathlib.Path(__file__).resolve()):
        shas[f.name] = B.sha256_file(f)
        say('source_sha256 %s = %s (recorded)' % (f.name, shas[f.name]))
    say('IMPLEMENTATION CHOICES: ' + ' | '.join(IMPLEMENTATION_CHOICES))
    if not pins['pass_'] and not DRY:
        B.abort('C0 fails at start-up: Test BAU-S: BROKEN')
    return dict(name=name, run=run, log_path=str(log_path), pins=pins, source_sha256=shas, t0=time.time())


def save(ctx, obj):
    rec = dict(obj)
    rec.update(run=ctx['run'], frozen_prefix_sha256=EXPECTED_S_SHA, testbau_prefix_sha256=TESTBAU_PREFIX,
               source_sha256=ctx['source_sha256'], pins=ctx['pins'], elapsed_s=time.time() - ctx['t0'],
               written=time.strftime('%Y-%m-%d %H:%M:%S'), dry_run=DRY)
    txt = json.dumps(B._jsonable(rec), indent=1)
    paths = [OUT / ('bau_sign_%s.json' % ctx['name']), OUT / ('bau_sign_%s_run%d.json' % (ctx['name'], ctx['run']))]
    for p in paths:
        p.write_text(txt, encoding='utf-8')
    say('JSON written: %s' % ', '.join(p.name for p in paths))


def require_controls(run):
    p = OUT / 'bau_sign_controls.json'
    if not p.exists():
        B.abort('bau_sign_controls.json not found: run bau_sign_controls.py --run %d first' % run)
    rec = json.loads(p.read_text(encoding='utf-8'))
    ok = (rec.get('run') == run and rec.get('frozen_prefix_sha256') == EXPECTED_S_SHA and rec.get('all_pass') is True
          and all(rec.get('controls', {}).get(k, {}).get('pass') is True for k in ('C0', 'C1', 'C2')))
    say('control gate (run %d): all_pass = %s' % (run, rec.get('all_pass')))
    if not ok and not DRY:
        B.abort('a control failed or is missing, or another run/prefix: Test BAU-S: BROKEN')
    return rec


# ==================================================================================================================
# the P_F rule (protocol sec. 1.3-1.4)
# ==================================================================================================================


def dirac(V, D):
    """m_D = V^dag D V (Hermitian, S_u = +1), V may be batched."""
    return np.einsum('...ji,j,...jk->...ik', np.conj(V), np.asarray(D, float), V)


def tb_of(G, V, D):
    """T_b = Re Tr(G* m_D* G m_D^dag) = sum_jk D_j D_k |(V* G V^dag)_jk|^2 (batched)."""
    X = np.einsum('...ij,...jk,...lk->...il', np.conj(V), G, np.conj(V))
    D = np.asarray(D, float)
    return np.sum(np.outer(D, D) * np.abs(X) ** 2, axis=(-2, -1))


def tb_trace(G, mD):
    return np.trace(np.conj(G) @ np.conj(mD) @ G @ np.conj(mD).T)


def closed_shares(G, mD, w):
    """Heavy-basis closed form (batched): wG = U diag(M) U^T, Q = U^T m_D U^*, T_b = sum M_i M_j Re(Q_ij^2)/w^2,
    s_i = M_i Re(sum_j M_j Q_ij^2)/(w^2 T_b), L_s = sum_i s_i ln M_i^2.  Returns (T_b, s, L_s, M)."""
    M, mDp, UM = B.heavy_basis_batch(G, mD, w)
    Q = np.einsum('...ji,...jk->...ik', UM, mDp)          # U^T (m_D U^*)
    X = M[..., :, None] * M[..., None, :] * Q ** 2
    Tb = np.real(X.sum(axis=(-2, -1))) / w ** 2
    with np.errstate(all='ignore'):
        s = np.real(X.sum(axis=-1)) / (w ** 2 * Tb[..., None])
        Ls = np.sum(s * np.log(np.where(M > 0, M, 1.0) ** 2), axis=-1)
    return Tb, s, Ls, M


def shares_mp(G, mD, w, dps=DPS_SHARE):
    """mpmath route: L_s from H = M6 M6^dag at vt = 0 with first-order perturbation theory, normalised by its own
    sum_k 2 lambda_k dlambda_k/dvt.  Returns (L_s, response check = sum_k 2 lambda_k dlambda_k / (-4 w T_b), heavy M)."""
    with mp.workdps(dps):
        M6 = mp.matrix(6, 6)
        for i in range(3):
            for j in range(3):
                M6[i, 3 + j] = mp.mpc(complex(mD[i, j]))
                M6[3 + i, j] = mp.mpc(complex(mD[j, i]))
                M6[3 + i, 3 + j] = mp.mpf(float(w)) * mp.mpc(complex(G[i, j]))
        E = mp.matrix(6, 6)
        for i in range(3):
            for j in range(3):
                E[i, j] = -mp.mpc(complex(G[i, j])).conjugate()
        H = M6 * M6.transpose_conj()
        dH = E * M6.transpose_conj() + M6 * E.transpose_conj()
        lam, Qv = mp.eighe(H)
        s2, sl = mp.mpf(0), mp.mpf(0)
        for k in range(6):
            v = Qv[:, k]
            dl = mp.re((v.transpose_conj() * dH * v)[0, 0])
            lk = mp.re(lam[k])
            s2 += 2 * lk * dl
            if lk > 0:
                sl += 2 * lk * mp.log(lk) * dl
        Tb = float(np.real(tb_trace(np.asarray(G, complex), np.asarray(mD, complex))))
        Ls = float(sl / s2)
        heavy = sorted(float(mp.sqrt(abs(mp.re(x)))) for x in lam)[3:]
        return Ls, float(s2 / (-4 * mp.mpf(float(w)) * mp.mpf(Tb))), heavy


def c_eff(Ls, Lam):
    return (np.log(Lam ** 2) - Ls) / (32 * math.pi ** 2)


def c_band(cL, cP):
    """The allowed coefficient interval over Lambda_beta in [Lambda, Mbar_Pl] with the allowances: a leading-log value
    c becomes [c/2 - d, 2c + d] (c >= 0) or [2c - d, c/2 + d] (c < 0), d = 1/(32 pi^2); cL <= cP (c_eff rises with
    Lambda_beta).  Vectorised."""
    cL = np.asarray(cL, float)
    cP = np.asarray(cP, float)
    lo = np.where(cL >= 0, cL / K_MULT, K_MULT * cL) - DELTA_ADD
    hi = np.where(cP >= 0, K_MULT * cP, cP / K_MULT) + DELTA_ADD
    return lo, hi


def pf_decide(vt, Tb, lo, hi, w=None):
    """Sign rule and P_F window (vectorised).  vt real.  Returns (sign_ok, pf_ok, window_lo, window_hi) with the window
    for |vt| on the point's own sign."""
    w = B.IN['w'] if w is None else w
    vt = np.asarray(np.real(vt), float)
    Tb = np.asarray(Tb, float)
    pos = vt > 0
    neg = vt < 0
    good = np.isfinite(Tb) & (Tb > 0) & np.isfinite(lo) & np.isfinite(hi)
    sign_ok = good & ((pos & (hi > 0)) | (neg & (lo < 0)))
    # own-sign interval of the coefficient magnitude
    cmin = np.where(pos, np.maximum(lo, 0.0), np.maximum(-hi, 0.0))
    cmax = np.where(pos, np.maximum(hi, 0.0), np.maximum(-lo, 0.0))
    wlo = 4 * cmin * w * Tb / MD_HI ** 2
    whi = 4 * cmax * w * Tb / MD_LO ** 2
    avt = np.abs(vt)
    pf_ok = sign_ok & (avt >= wlo) & (avt <= whi) & np.isfinite(Tb) & (Tb > 0)
    return sign_ok, pf_ok, wlo, whi


def pf_record(vt, G, V, D, w=None, with_mp=True):
    """The P_F record of one point (vt real, G double 3x3, V, D).  The decision uses the closed form; if the closed-form
    L_s differs from the mpmath route by more than PREC_TOL, or T_b from its Frobenius form, the point is decided with
    the mpmath L_s and the Frobenius T_b and flagged (sec. 1.4)."""
    w = B.IN['w'] if w is None else w
    mR = B.IN['mR']
    G = np.asarray(G, complex)
    V = np.asarray(V, complex)
    mD = dirac(V, D)
    Tb_c, s, Ls, M = closed_shares(G[None], mD[None], w)
    Tb, Ls, s, M = float(Tb_c[0]), float(Ls[0]), s[0], M[0]
    Tb_f = float(tb_of(G, V, D))
    fallback = False
    mp_part = {}
    if with_mp:
        Lm, rc, heavy = shares_mp(G, mD, w)
        Ldev = abs(Lm - Ls) / abs(Lm) if Lm != 0 else abs(Lm - Ls)
        Tdev = abs(Tb / Tb_f - 1.0) if Tb_f > 0 else np.inf
        mp_part = dict(L_s_mp=Lm, L_s_dev=Ldev, T_b_dev=Tdev, resp_check=rc)
        if not (Ldev <= PREC_TOL and Tdev <= PREC_TOL):
            fallback = True
            Ls, Tb = Lm, Tb_f
    cL, cP = float(c_eff(Ls, LAMBDA_U)), float(c_eff(Ls, MBAR_PL))
    lo, hi = c_band(cL, cP)
    lo, hi = float(lo), float(hi)
    vtr = float(np.real(vt))
    sok, pok, wlo, whi = pf_decide(np.array([vtr]), np.array([Tb]), np.array([lo]), np.array([hi]), w)
    rec = dict(T_b=Tb, T_b_frob=Tb_f, precision_fallback=fallback, shares=[float(x) for x in s],
               min_share=float(np.min(s)), c_eff_Lambda_lt_2d=bool(cL < TWO_D),
               M=[float(x) for x in M], L_s=Ls, c_eff_Lambda=cL, c_eff_MPl=cP, c_band=(lo, hi),
               sign_consistent=bool(sok[0]), pf_consistent=bool(pok[0]), window_abs_vt=(float(wlo[0]), float(whi[0])),
               c_at_mR=vtr * mR ** 2 / (4 * w * Tb) if Tb > 0 else None)
    if vtr != 0 and Tb > 0 and pok[0]:
        c_need = abs(vtr) / (4 * w * Tb)
        cmin = max(lo, 0.0) if vtr > 0 else max(-hi, 0.0)
        cmax = max(hi, 0.0) if vtr > 0 else max(-lo, 0.0)
        a = math.sqrt(cmin / c_need) if cmin > 0 else 0.0
        b = math.sqrt(cmax / c_need)
        rec['MDelta_implied'] = (max(a, MD_LO), min(b, MD_HI))
    else:
        rec['MDelta_implied'] = None
    if vtr > 0:
        rec['verdict'] = 'P_F-ALLOWED' if pok[0] else ('excluded by size' if sok[0] else 'excluded by sign')
    elif vtr < 0:
        rec['verdict'] = 'P_F-ALLOWED' if pok[0] else ('excluded by size' if sok[0] else 'excluded by sign')
    else:
        rec['verdict'] = 'vt = 0'
    rec.update(mp_part)
    return rec


def fast_rule(card, p, G, ok):
    """The card's rule in the fast path (closed form, double precision): True where the point is kept."""
    n = len(ok)
    keep = np.zeros(n, bool)
    if not ok.any():
        return keep
    w = B.IN['w']
    V = np.asarray(p['V'])
    mD = dirac(V, card.D)
    Gs = np.where(ok[:, None, None], G, np.eye(3)[None])
    with np.errstate(all='ignore'):
        Tb, s, Ls, M = closed_shares(Gs, mD, w)
        lo, hi = c_band(c_eff(Ls, LAMBDA_U), c_eff(Ls, MBAR_PL))
        sok, pok, wlo, whi = pf_decide(np.real(p['vt']), Tb, lo, hi, w)
    rule = pok if _MODE['rule'] == 'pf' else sok
    return ok & rule & np.isfinite(Tb) & (Tb > 0)


def wrapped_fast_eval(card, u, cls, tabs):
    Jp, Jf, info = _ORIG_FAST(card, u, cls, tabs)
    if _MODE['rule'] is None:
        return Jp, Jf, info
    p = card.point(u, cls)
    G, ok, cm = B.g_from_takagi(p['sig'], p['UZ'], p['V'], card.D, p['vt'], B.IN['w'], cls[2])
    ok = ok & p['exists'] & np.isfinite(Jf)
    keep = fast_rule(card, p, G, ok)
    Jp = np.where(keep, Jp, -np.inf)
    Jf = np.where(keep, Jf, -np.inf)
    return Jp, Jf, info


def exact_G(card, u, cls):
    p = card.point(np.atleast_2d(u), cls)
    G, ok, vt, cm = B.reconstruct_mp(p['mh'][0], p['V'][0], card.D, card.spec(p, 0, cls), B.IN['w'], cls[2])
    if not ok:
        return None, None, None, p
    Gd = np.array([[complex(G[i, j]) for j in range(3)] for i in range(3)])
    return Gd, p['V'][0], vt, p


def wrapped_exact_eval(card, u, cls):
    e = _ORIG_EXACT(card, u, cls)
    if not (e.get('exists') and e.get('accepted')):
        return e
    Gd, V, vt, p = exact_G(card, u, cls)
    if Gd is None:
        e['pf'] = None
        if _MODE['rule'] is not None:
            e['accepted_frozen'] = True
            e['accepted'] = False
        return e
    rec = pf_record(vt, Gd, V, card.D)
    e['pf'] = rec
    if _MODE['rule'] is not None:
        keep = rec['pf_consistent'] if _MODE['rule'] == 'pf' else rec['sign_consistent']
        if not keep:
            e['accepted_frozen'] = True
            e['accepted'] = False
    return e


def _top_nocap(J, lm, k, cap):
    """Profile start selector: the k largest finite J, no per-decade cap."""
    order = np.argsort(-np.where(np.isfinite(J), J, -np.inf))
    return [int(t) for t in order[:k] if np.isfinite(J[t])]


# ==================================================================================================================
# jobs
# ==================================================================================================================


def worker_init(tabs=None):
    R._init(tabs)
    B.S_SCAN = dict(S_SCAN_S)


def _restore():
    B.fast_eval = _ORIG_FAST
    B.exact_eval = _ORIG_EXACT
    B._diverse_top = _ORIG_TOP
    B.ML_MIN = _ORIG_MLMIN
    B.ML_MAX = dict(_ORIG_MLMAX)
    B.S_SCAN = dict(S_SCAN_S)
    _MODE['rule'] = None


def strict_extra(res, T_c):
    """Report for one job: counts (including the rule's rejections and c_eff(Lambda) <= 0 points), the strict passes'
    ranges and verdicts."""
    allx = res['exact']
    ex = [e for e in allx if e.get('accepted')]
    passing = [e for e in ex if B.passes(e)[0]]
    strict = [e for e in passing if B.passes(e)[1]]
    recs = [e.get('pf') for e in allx if e.get('pf')]
    out = dict(n_exact=len(allx), n_accepted=len(ex), n_passing=len(passing), n_strict=len(strict),
               n_rule_rejected=sum(1 for e in allx if e.get('accepted_frozen')),
               n_c_eff_Lambda_le_0=sum(1 for r in recs if r['c_eff_Lambda'] <= 0),
               n_c_eff_Lambda_lt_2d=sum(1 for r in recs if r['c_eff_Lambda'] < TWO_D),
               n_precision_fallback=sum(1 for r in recs if r.get('precision_fallback')),
               n_neg_share=sum(1 for r in recs if r['min_share'] < 0),
               L_s_dev_max=max([r.get('L_s_dev', 0.0) for r in recs], default=0.0),
               resp_check_dev_max=max([abs(r.get('resp_check', 1.0) - 1.0) for r in recs], default=0.0))
    if strict:
        b = max(strict, key=lambda e: e['R_lo'])
        out['best_strict'] = dict(R_lo=b['R_lo'], R_hi=b['R_hi'], cls=b['cls'], vt=b['sgn'] * b['avt'], ml=b['ml'],
                                  Sigma=b['Sigma'], mbb=b['mbb'], M=b['M'],
                                  z_dom=b['M'][b['dominant']] / T_c if b.get('dominant') is not None else None,
                                  pf=b.get('pf'))
        for k in ('ml', 'Sigma', 'mbb', 'delta', 's23'):
            out[k + '_range'] = (min(e[k] for e in strict), max(e[k] for e in strict))
        vts = [e['sgn'] * e['avt'] for e in strict]
        out['vt_range'] = (min(vts), max(vts))
        out['n_strict_vt_neg'] = sum(1 for v in vts if v < 0)
        md = [e['M'][e['dominant']] for e in strict if e.get('dominant') is not None]
        out['M_dom_range'] = (min(md), max(md)) if md else None
        out['z_dom_range'] = (min(m / T_c for m in md), max(m / T_c for m in md)) if md else None
        out['classes'] = sorted({int(e['cls']) for e in strict})
        pfs = [e.get('pf') or {} for e in strict]
        out['n_strict_pf_consistent'] = int(sum(1 for r in pfs if r.get('pf_consistent')))
        cs = [r['c_at_mR'] for r in pfs if r.get('c_at_mR') is not None]
        out['c_at_mR_range'] = (min(cs), max(cs)) if cs else None
    return out


def job_specs():
    """(name, variant index, draw index, card keywords, sizes, rule, bin)."""
    s = [('S', 0, 0, dict(), R.SIZES['primary'], 'pf', None),
         ('S-sign', 1, 0, dict(), R.SIZES['variant'], 'sign', None),
         ('V3-S', 2, 0, dict(free_osc=True), R.SIZES['variant'], 'pf', None),
         ('V4-S', 3, 0, dict(order='IO'), R.SIZES['variant'], 'pf', None)]
    for k, b in enumerate(BINS):
        s.append(('S-profile bin %d' % k, 4, k, dict(), PROFILE_SIZES, 'pf', b))
    return s


def run_s_job(task):
    """One card-history job of sec. 2 inside a worker process."""
    idx, name, vi, di, kw, sizes, rule, binr, hist = task
    t0 = time.time()
    lines = []
    try:
        B.S_SCAN = dict(S_SCAN_S)
        B.fast_eval = wrapped_fast_eval
        B.exact_eval = wrapped_exact_eval
        _MODE['rule'] = rule
        if binr is not None:
            B.ML_MIN = binr[0]
            B.ML_MAX = dict(_ORIG_MLMAX, NO=binr[1])
            B._diverse_top = _top_nocap
        card = B.Card('T0-P(real)', 'R', history=hist, **kw)
        res = B.run_card(card, R._TABS, 0, vi, di, sizes, log=lines.append)
        summary = R.summarise('%s %s' % (name, hist), res, log=lines.append)
        extra = strict_extra(res, card.T_c)
    except Exception:
        lines.append('JOB FAILED: ' + ' | '.join(traceback.format_exc().strip().splitlines()))
        return idx, None, None, None, lines, time.time() - t0
    finally:
        _restore()
    return idx, res, summary, extra, lines, time.time() - t0


# ==================================================================================================================
# card F (determination on recorded strict passes)
# ==================================================================================================================


def _numeric(e):
    e = dict(e)
    for k, v in list(e.items()):
        if isinstance(v, str) and v in ('inf', '-inf', 'nan'):
            e[k] = float(v)
    return e


def recorded_strict(card_rec):
    out = []
    for e in card_rec['exact']:
        e = _numeric(e)
        if e.get('accepted'):
            p, g = B.passes(e)
            if p and g:
                out.append(e)
    return out


def card_F(card_kw=None):
    """P_F verdicts of the recorded strict passes of Test BAU run 1 (T0-P(real)) and Test BAU-E E1, both signs, with a
    reproduction check of the chart point (heavy masses and m_1 against the record)."""
    card_kw = card_kw or {}
    run1 = json.loads(RUN1_JSON.read_text(encoding='utf-8'))
    edge = json.loads(EDGE_JSON.read_text(encoding='utf-8'))
    sources = [('run1 ' + h, run1['cards']['T0-P(real)|' + h], h) for h in ('H1', 'H2')]
    for key in sorted(edge['e1'].keys()):
        z, h = key.split('|')
        sources.append(('BAU-E z_tail %s %s' % (z, h), edge['e1'][key], h))
    out, worst_repro = {}, 0.0
    for label, rec, h in sources:
        rows = []
        for e in recorded_strict(rec):
            card = B.Card('T0-P(real)', 'R', history=h, **card_kw)
            cls = [c for c in card.classes if c[0] == int(e['cls'])][0]
            Gd, V, vtu, p = exact_G(card, e['u'], cls)
            row = dict(cls=int(e['cls']), vt=e['sgn'] * e['avt'], ml=e['ml'], Sigma=e['Sigma'], mbb=e['mbb'],
                       R_lo=e['R_lo'])
            if Gd is None:
                row['pf'] = None
                row['repro'] = None
            else:
                M, _, _ = B.heavy_basis_batch(Gd[None], dirac(V, card.D)[None], B.IN['w'])
                dev = max(float(np.max(np.abs(M[0] - np.array(e['M'])) / np.array(e['M']))),
                          abs(float(p['ml'][0]) - e['ml']) / e['ml'],
                          abs(float(np.real(vtu)) - row['vt']) / abs(row['vt']))
                worst_repro = max(worst_repro, dev)
                row['repro'] = dev
                row['pf'] = pf_record(vtu, Gd, V, card.D)
            rows.append(row)
        cnt = {}
        for r in rows:
            if not r.get('pf'):
                v = 'not reconstructed'
            elif r['repro'] is None or not (r['repro'] <= REPRO_TOL):
                v = 'not reproduced'
            else:
                v = r['pf']['verdict']
            cnt[v] = cnt.get(v, 0) + 1
        out[label] = dict(n_strict=len(rows), n_vt_pos=sum(1 for r in rows if r['vt'] > 0), verdicts=cnt, rows=rows)
    return out, worst_repro

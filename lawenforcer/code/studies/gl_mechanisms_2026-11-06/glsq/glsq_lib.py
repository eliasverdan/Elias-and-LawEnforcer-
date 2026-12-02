"""Test GL-SQ library (machinery only). Protocol: ../working/GLSQ_PROTOCOL.txt.

The perfect-square boundary: GL-HR's L1 family with sAF = sAS = sFS = 1 exactly,
  c0 = lA A^2 + lF F^2 + lS S^2 + 2 sqrt(lA lF) A F + 2 sqrt(lA lS) A S + 2 sqrt(lF lS) F S
     = (sqrt(lA) A + sqrt(lF) F + sqrt(lS) S)^2   (A, F, S = the Delta, Phi, Sigma norms; GL-HR's /4 convention),
with lA = lambda_N, lF = pF, lS = q pF, plus GL-HE's PQ-charged couplings (b84, b85, b86, b93 of the 191 basis).
PQ treatment = GL-HE's D2 chain: b86 = t x b86(A), b85 and b93 held at A's values, b84 solved for RG = 0
(scan + brentq on the (y, s) fixed point), then GL-HE's full C1-C4 record.

Everything physical is GL-HE's code (glhe_lib, read-only), imported unchanged; only the Majorana setting
(module attribute glhe_lib.ST, process-local) and the boundary are varied here. Nothing outside glsq/ is written."""
import sys, math, json, pathlib, hashlib, time
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent
GLMF = HERE.parent
sys.path.insert(0, str(GLMF / 'glhe'))
import glhe_lib as E                     # noqa: E402 (read-only)
G = E.G; gr = E.gr; RL = E.RL
NN = E.NN; KTOT = E.KTOT
MARKER = b'----- marker: everything above this line is frozen -----'
PROTO = GLMF / 'working' / 'GLSQ_PROTOCOL.txt'
WITNESS = GLMF / 'working' / 'GLSQ_FREEZE_WITNESS.txt'
A = json.load(open(GLMF / 'glhe' / 'out' / 'A.json'))
BA = {int(k): float(v) for k, v in A['b_nonzero'].items()}      # GL-HE A: 84, 85, 86, 93
YS_A = (A['y'], A['s'])
B84_GRID = (0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, -1.0, -3.0)   # x b84(A)


def proto_hash(path=PROTO):
    b = pathlib.Path(path).read_bytes()
    return hashlib.sha256(b[:b.index(MARKER) + len(MARKER)]).hexdigest()


def assert_frozen():
    w = WITNESS.read_text(encoding='utf-8')
    frozen = w.split('sha256 ')[1].split()[0]
    h = proto_hash()
    assert h == frozen, 'GLSQ protocol prefix changed'
    return h


def set_setting(fm, pat):
    E.ST = G.Setting(fm, pat)
    return E.ST


def bvec(b84, t86, b85=None, b93=None):
    b = np.zeros(KTOT - NN)
    b[84 - NN] = b84; b[86 - NN] = t86 * BA[86]
    b[85 - NN] = BA[85] if b85 is None else b85
    b[93 - NN] = BA[93] if b93 is None else b93
    return b


def c0(R, pt, b):
    """L1 boundary at pt (keys LN, pF, q, sAF, sAS, sFS) with PQ-charged part b (108) exactly."""
    c = np.array(R.c0_L1(pt['LN'], pt['pF'], pt['q'] * pt['pF'], pt['sAF'], pt['sAS'], pt['sFS']), float)
    c[NN:] = b
    return c


def square_residual(R, pt):
    """max |c0_L1 - (sqrt lA A + sqrt lF F + sqrt lS S)^2 expansion| (exact algebra check of the square)."""
    lA, lF, lS = pt['LN'], pt['pF'], pt['q'] * pt['pF']
    sq = (lA * R.A2 + lF * R.F2 + lS * R.S2 + 2 * math.sqrt(lA * lF) * R.AF + 2 * math.sqrt(lA * lS) * R.AS
          + 2 * math.sqrt(lF * lS) * R.FS)
    return float(np.abs(np.asarray(R.c0_L1(lA, lF, lS, 1.0, 1.0, 1.0)) - sq).max())


def solve_point(R, pt, log=None, nrand=16, seed=2027):
    """b84 scan + root + fixed point + full record. Returns a small summary dict."""
    set_setting(pt['fm'], pt['pat'])
    sig = pt['sig']; t86 = pt['t86']
    st = {'ys': YS_A}
    t0 = time.time()

    def RG(g):
        cc = c0(R, pt, bvec(g, t86))
        lf, r = E.fixed_point(R, cc, sig, *st['ys'])
        if lf is None:
            lf, r = E.fixed_point(R, cc, sig, *YS_A)
        if lf is None:
            return None, r
        st['ys'] = (lf['y'], lf['s'])
        return lf['RG'], 'ok'
    vals = []
    for f in B84_GRID:
        v, why = RG(f * BA[84])
        vals.append((f, None if v is None else float(v), why))
    out = dict(pt=pt, scan=vals, fail=None)
    pos = [(f, v) for f, v, _ in vals[:10] if v is not None]
    neg = [(f, v) for f, v, _ in vals[10:] if v is not None]
    brackets = []
    for seq in (sorted(pos), sorted(neg + ([(0.0, vals[0][1])] if vals[0][1] is not None else []))):
        for (f1, v1), (f2, v2) in zip(seq[:-1], seq[1:]):
            if v1 == 0.0:
                brackets.append((f1, f1))
            elif v1 * v2 < 0:
                brackets.append((f1, f2))
    # D1: the bracket nearest f = 1 (same sign as b84(A)); exact values, no rounding
    brackets.sort(key=lambda ab: min(abs(ab[0] - 1), abs(ab[1] - 1)))
    out['brackets'] = brackets
    if not brackets:
        out['fail'] = 'nobracket' if any(v is not None for _, v, _ in vals) else 'nosolve:' + vals[0][2]
        out['sec'] = round(time.time() - t0, 1)
        return out
    f1, f2 = brackets[0]
    st['ys'] = YS_A
    try:
        g = f1 * BA[84] if f1 == f2 else brentq(lambda x: RG(x)[0], f1 * BA[84], f2 * BA[84], xtol=1e-12, rtol=1e-12)
    except Exception as e:                       # noqa
        out['fail'] = 'root:' + str(e)[:60]; out['sec'] = round(time.time() - t0, 1); return out
    cc = c0(R, pt, bvec(g, t86))
    lf, r = E.fixed_point(R, cc, sig, *st['ys'], tol=1e-11)
    if lf is None:
        out['fail'] = 'fp-final ' + str(r); out['sec'] = round(time.time() - t0, 1); return out
    rec = E.full_record(R, cc, sig, lf['y'], lf['s'], 'sq', do_order=False)
    # ORDER (GL-HE's exact test) only where S3 and band hold, i.e. where it decides C1-C3 (cost ~15 min each)
    if rec.get('S3') and rec.get('band') and rec.get('Lh_min') is not None:
        gw = E.evaluate(R, cc, lf['y'], lf['s'], want_gw=True)['gw']
        ff, _ = gr.flat_first(R.S, gw['c_e'], nrand=nrand, seed=seed)
        rec['ORDER'] = dict(minV=float(ff['minV']), isD5=bool(ff['isD5']),
                            ok=bool(ff['isD5'] and ff['minV'] >= -1e-9 and rec['Lh_min'] > 0))
        rec['all'] = bool(rec['ORDER']['ok'] and rec['C4'])
    mt = rec.get('match', {})
    o = rec.get('ORDER') or {}
    out.update(b84=g, b86=t86 * BA[86], y=rec.get('y'), s=rec.get('s'), tb=rec.get('tb'), Enorm=rec.get('Enorm'),
               S3=rec.get('S3'), ORDER=dict(minV=o.get('minV'), isD5=o.get('isD5'), ok=o.get('ok')),
               Lh_min=rec.get('Lh_min'), band=rec.get('band'), MWR=rec.get('MWR_over_mR'),
               conv=(rec.get('GW') or {}).get('conv'), Mh=mt.get('Mh'), lam=mt.get('lam_mR'),
               stab=mt.get('stability'), C4=rec.get('C4'), all=rec.get('all'),
               iv=(rec.get('iv') or {}) if isinstance(rec.get('iv'), dict) else None)
    out['C123'] = bool(out['S3'] and out['ORDER'].get('ok') and out['band'])
    out['sec'] = round(time.time() - t0, 1)
    return out


clean = E.clean

"""Referee of Test GL-JN4: own tools. Nothing here imports the builder's gljn4 code.

Own: the tied / opposite-sign completion written out entry by entry (tied), the response of E(m_R) by finite
differences of my choice (forward or central, any step, any base point, any setting), the least squares, a
four-dimensional Newton that solves E(m_R) = target exactly, and a record that reads M_h through the GL-JN2
referee's library rg2_lib (own formulas on the engine's primitives; not the builder's functions).
NOT own: the engine (HE.evaluate, HE.light_fit, the runs), GL-HR's two functions that define the declared E at R6
(RL.light_eval, G.light_from), the GL-JN3 referee's Newton on (a, y, s) and parity matrices (rf3_lib), rg2_lib."""
import sys, math, json, pathlib
sys.dont_write_bytecode = True
import numpy as np

NN = 83
SRC = (84, 85, 86, 93)
PART = (125, 127, 128, 136)
HERE = pathlib.Path(__file__).resolve().parent
J4 = HERE.parents[1]
NOTES = HERE.parents[2]
J2 = NOTES / 'gl_joint_nt2_2026-11-11'
J3 = NOTES / 'gl_joint_nt3_2026-11-11'
GLMF = NOTES / 'gl_mechanisms_2026-11-06'
BOUT = J4 / 'gljn4' / 'out'


def load(p):
    return json.loads(pathlib.Path(p).read_text(encoding='utf-8'))


def tied(b4, sign=1.0):
    """the 108-vector of the four source coefficients (84, 85, 86, 93) with their partners:
    b125 = sign 0.5 b84, b127 = sign (b85 + b86), b128 = -sign b85, b136 = sign b93. sign 0: no partners."""
    b84, b85, b86, b93 = [float(x) for x in b4]
    b = np.zeros(191 - NN)
    b[84 - NN] = b84; b[85 - NN] = b85; b[86 - NN] = b86; b[93 - NN] = b93
    b[125 - NN] = sign * 0.5 * b84
    b[127 - NN] = sign * (b85 + b86)
    b[128 - NN] = -sign * b85
    b[136 - NN] = sign * b93
    return b


def col(i, sign):
    e = np.zeros(4); e[i] = 1.0
    return tied(e, sign)


def unit(j):
    b = np.zeros(191 - NN); b[j - NN] = 1.0
    return b


def vecE(E):
    return np.real(np.asarray(E)).reshape(-1)


def ev(HE, R, p, b108, y, s, gw=False):
    return HE.evaluate(R, HE.c0_L1(R, p, None if b108 is None else np.asarray(b108, float)), y, s, want_gw=gw)


def target_r6(HE, R, p, y, s, sig):
    """GL-HR's declared E (rank one, model G) at (y, s) on the model with zero charged couplings, in the Majorana
    setting HE.ST of the moment. The two GL-HR functions are used, not re-derived."""
    r = ev(HE, R, p, None, y, s)
    le = HE.RL.light_eval(np.real(r['Mu']), np.real(r['Md']), y, s, sig)
    LS, u0 = HE.G.light_from(R.hs, r['bl'], le['d'], math.atan(le['tb']), y, s)
    return np.real(LS['M4'][:2, 2:]), r


def response(HE, R, p, y, s, cols, eps, central=False, base=None, r0=None):
    """J[:, i] = d vec E(m_R) / d (coefficient of cols[i]) at the base 108-vector `base` (default zero); forward
    (E(base + eps u) - E(base)) / eps or central. Also D[k, i] = d c_k(m_R) / d coefficient."""
    base = np.zeros(191 - NN) if base is None else np.asarray(base, float)
    if r0 is None:
        r0 = ev(HE, R, p, base, y, s)
    J = np.zeros((4, len(cols))); D = np.zeros((191, len(cols)))
    for i, u in enumerate(cols):
        rp = ev(HE, R, p, base + eps * np.asarray(u), y, s)
        if central:
            rm = ev(HE, R, p, base - eps * np.asarray(u), y, s)
            J[:, i] = (vecE(rp['E']) - vecE(rm['E'])) / (2 * eps)
            D[:, i] = (np.asarray(rp['c_m']) - np.asarray(rm['c_m'])) / (2 * eps)
        else:
            J[:, i] = (vecE(rp['E']) - vecE(r0['E'])) / eps
            D[:, i] = (np.asarray(rp['c_m']) - np.asarray(r0['c_m'])) / eps
    return J, D, r0


def lsq(J, t):
    t = np.asarray(t, float).reshape(-1)
    sv = np.linalg.svd(J, compute_uv=False)
    b, *_ = np.linalg.lstsq(J, t, rcond=None)
    return b, sv, float(np.linalg.norm(J @ b - t) / np.linalg.norm(t))


def solve_E(HE, R, p, y, s, sign, target, b0, log=None, itmax=8, tol=1e-13):
    """four coefficients beta on the (tied, sign) vectors with E(m_R; L1 + sum beta_i u_i) = target EXACTLY at fixed
    (y, s) in the setting of the moment: Newton with a central-difference Jacobian at the current point."""
    t = np.asarray(target, float).reshape(-1)
    cols = [col(i, sign) for i in range(4)]
    b = np.array(b0, float)
    for it in range(itmax):
        r0 = ev(HE, R, p, tied(b, sign), y, s)
        res = vecE(r0['E']) - t
        if log:
            log(f'    solve_E it {it}: beta {b.tolist()} |res| {np.abs(res).max():.3e}')
        if np.abs(res).max() < tol:
            return b, True, r0
        J, _, _ = response(HE, R, p, y, s, cols, 2e-4 * max(1e-3, np.abs(b).max()) / 0.1, central=True,
                           base=tied(b, sign))
        b = b - np.linalg.solve(J, res)
    r0 = ev(HE, R, p, tied(b, sign), y, s)
    res = vecE(r0['E']) - t
    return b, bool(np.abs(res).max() < 1e-10), r0


def cm8(r):
    c = np.asarray(r['c_m'])
    return {str(k): float(c[k]) for k in SRC + PART}


def record(HE, R, RG2, p, b108, y, s, sig=1, log=None, modes=('proj',), full=False):
    """the engine's runs at the point, the light fit, and M_h through rg2_lib's own matching (M1, projected)."""
    r = ev(HE, R, p, b108, y, s, gw=True)
    lf = HE.light_fit(r['Mu'], r['Md'], r['E'], sig)
    gw = RG2.gw_own(R, r)
    m = RG2.matching(R, r, sig=sig, conv='M1', gw=gw, modes=modes)
    pr = m['modes']['proj']
    out = dict(y=y, s=s, dy=lf['y'] - y, ds=lf['s'] - s, RG=lf['RG'], tb=lf['tb'], gap=lf['gap'],
               M4_eig=lf['M4_eig'], E=np.real(r['E']).tolist(), Mu=np.real(r['Mu']).tolist(),
               Md=np.real(r['Md']).tolist(), c_mR=cm8(r), k=gw['M1']['k'], B=gw['M1']['B'], v=gw['M1']['v'],
               mu_e=gw['M1']['mu'], Mh=pr['Mh'], Mh_dK1=pr['Mh_dK1'], lam=pr['lam'], lam_dK1=pr['lam_dK1'],
               dK1=pr['dK1'], dl_1loop=pr['dl_1loop'], tree=m['tree']['dl'], K=m['plane']['K'], Lh=m['plane']['Lh'],
               two_field=m['two_field'], long_lived=pr['sm'].get('long_lived'), margin=pr['sm'].get('margin_min'))
    if 'exact' in modes:
        ex = m['modes']['exact']
        out['exact'] = dict(Mh=ex['Mh'], Mh_dK1=ex['Mh_dK1'], dl_spread=ex['dl_spread'], dK1_spread=ex['dK1_spread'])
    if log:
        log(f"    record: dy {out['dy']:+.2e} ds {out['ds']:+.2e} RG {out['RG']:+.3e} tan beta {out['tb']:.6f} k "
            f"{out['k']:.10f} M_h {out['Mh']:.6f} / {out['Mh_dK1']:.6f} long-lived {out['long_lived']} margin "
            f"{out['margin']:.5f} second doublet {out['gap']:.6f}")
    if full:
        return out, r, gw, m
    return out


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items() if not str(k).startswith('_')}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, np.ndarray):
        return clean(x.tolist())
    if isinstance(x, np.bool_):
        return bool(x)
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.floating):
        x = float(x)
    if isinstance(x, (complex, np.complexfloating)):
        return [float(x.real), float(x.imag)]
    if isinstance(x, float) and (x != x or x in (float('inf'), float('-inf'))):
        return repr(x)
    return x


def dump(path, obj):
    p = pathlib.Path(path)
    if p.exists():
        raise SystemExit('ABORT: %s exists' % p)
    tmp = p.with_suffix(p.suffix + '.part')
    tmp.write_text(json.dumps(clean(obj), indent=1), encoding='utf-8', newline='\n')
    tmp.rename(p)
    return p

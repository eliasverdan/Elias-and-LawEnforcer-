"""Test HPN (Higgs Parity numbers). Protocol: HPN_PROTOCOL.txt in this folder; witness: HPN_FREEZE_WITNESS.txt.

Usage:  python hpn.py controls     machinery only (may be run before the freeze)
        python hpn.py run          the registered runs (asserts the frozen prefix hash against the witness)

Engines, read-only:
- the record's two-step line machinery, taken by exec of the lines above the driver of
  N/obstruction_audit_2026-10-28/working/U_work/two_step_line_2loop.py (general one- and two-loop gauge
  coefficients, SM and left-right running, the crossing finder);
- the record's SM engine SR/scripts/pt_engine.py (Buttazzo et al. initial values at M_t; 1-, 2- and 3-loop RGEs).
Nothing is written outside this folder.
"""
import sys, math, json, hashlib, pathlib, time
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent
SR = HERE.parents[2]
sys.path.insert(0, str(SR / 'scripts'))
import pt_engine as pe

SRC = SR / "studies/obstruction_audit_2026-10-28/working/U_work/two_step_line_2loop.py"
_text = SRC.read_text(encoding='utf-8')
_cut = _text.index('# ---------------------------------------------------------------- driver')
ns = {'__name__': 'two_step_machinery'}
exec(compile(_text[:_cut], str(SRC), 'exec'), ns)

MARKER = b'----- marker: everything above this line is frozen -----'
PROTO = HERE / 'HPN_PROTOCOL.txt'
WITNESS = HERE / 'HPN_FREEZE_WITNESS.txt'
IN = pe.INPUTS
MT0, MH0, AS0, MW0 = IN['Mt'], IN['Mh'], IN['alphas'], IN['MW']
OPT = dict(rtol=1e-10, atol=1e-12, method='DOP853')

LINES = []
def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    LINES.append(s)


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def prefix_hash():
    data = PROTO.read_bytes()
    i = data.index(MARKER)
    return hashlib.sha256(data[:i + len(MARKER)]).hexdigest()


# ------------------------------------------------------------------ contents
qt = ns['qt']
CHI_R = (('1', '1', '2', qt(-1)), 1)
CHI_L = (('1', '2', '1', qt(-1)), 1)
def content(scalars):
    b, B = ns['coeffs'](ns['LRF'], ns['LR_FERM'], scalars)
    return dict(sc=scalars, b=b, B=B)
C_HP = content([CHI_R, CHI_L])                                   # Higgs Parity: two doublets, no bidoublet
C_DELTA = ns['CONTENTS']['LR-Delta (Phi + Delta_R + Delta_L)']   # the record's content (control)


def set_inputs(Mt, Mh=MH0, als=AS0, MW=MW0):
    c = pe.buttazzo_couplings(Mt, Mh, als, MW)
    ns['Mt'] = Mt
    ns['yt0'] = c['yt']; ns['g1_0'] = c['g1']; ns['g2_0'] = c['g2']; ns['g3_0'] = c['g3']
    return c


def unification_point(C, Mt=MT0, Mh=MH0, als=AS0, loops=2, d1=0.0, d2=0.0, yuk=True, bracket=(1e6, 4e13)):
    """(v_R, M_C, g, state at v_R): alpha3^-1 - alpha~^-1 = d1 and alpha3^-1 - alphaL^-1 = d2 at M_C."""
    set_inputs(Mt, Mh, als)
    keep = ns['YUK2_LR'].copy()
    if not yuk:
        ns['YUK2_LR'] = np.zeros(4)
    try:
        def F(lmR):
            mu, y = ns['crossing'](math.exp(lmR), C, loops=loops, delta=d1)
            if mu is None:
                return float('nan')
            return 4 * math.pi / y[0] ** 2 - 4 * math.pi / y[1] ** 2 - d2
        ls = np.linspace(math.log(bracket[0]), math.log(bracket[1]), 25)
        fs = [F(l) for l in ls]
        root = None
        for i in range(len(ls) - 1):
            if np.isfinite(fs[i]) and np.isfinite(fs[i + 1]) and fs[i] * fs[i + 1] <= 0:
                root = brentq(F, ls[i], ls[i + 1], xtol=1e-10)
                break
        if root is None:
            return None
        vR = math.exp(root)
        mu, y = ns['crossing'](vR, C, loops=loops, delta=d1)
        y0 = ns['to_lr'](ns['run_sm'](vR, loops))
        return dict(vR=vR, MC=mu, g=float(y[1]), g3=float(y[0]), gt=float(y[3]), gR_at_vR=float(y0[2]))
    finally:
        ns['YUK2_LR'] = keep


def lam_at(mu, Mt=MT0, Mh=MH0, als=AS0, loops=2):
    c = pe.buttazzo_couplings(Mt, Mh, als, MW0)
    y0 = [c['g1'], c['g2'], c['g3'], c['yt'], c['lam']]
    s = solve_ivp(pe.sm_rhs, (math.log(Mt), math.log(mu)), y0, args=(loops,), **OPT)
    return float(s.y[4, -1])


def mu_zero(Mt=MT0, Mh=MH0, als=AS0, loops=2, target=0.0):
    """lowest scale above M_t where lambda_SM = target; None if none below 1.22e19 GeV."""
    c = pe.buttazzo_couplings(Mt, Mh, als, MW0)
    y0 = [c['g1'], c['g2'], c['g3'], c['yt'], c['lam']]
    s = solve_ivp(pe.sm_rhs, (math.log(Mt), math.log(1.22e19)), y0, args=(loops,), dense_output=True, **OPT)
    ts = np.linspace(math.log(Mt), math.log(1.22e19), 4000)
    lv = np.array([s.sol(t)[4] - target for t in ts])
    k = np.where(np.sign(lv[:-1]) != np.sign(lv[1:]))[0]
    if not len(k):
        return None
    return math.exp(brentq(lambda t: s.sol(t)[4] - target, ts[k[0]], ts[k[0] + 1]))


def mt_pred(C, Mh=MH0, als=AS0, gauge_loops=2, lam_loops=2, kappa=1.0, delta=0.0, d1=0.0, d2=0.0, yuk=True,
            kappa_from_g=False):
    """top pole mass for which lambda_SM(kappa v_R^U) = delta, with v_R^U recomputed at each M_t."""
    def G(Mt):
        u = unification_point(C, Mt, Mh, als, gauge_loops, d1, d2, yuk)
        if u is None:
            return float('nan')
        k = (2.0 / u['gR_at_vR']) if kappa_from_g else kappa
        return lam_at(k * u['vR'], Mt, Mh, als, lam_loops) - delta
    grid = np.linspace(168.0, 177.0, 10)
    vals = [G(m) for m in grid]
    for i in range(len(grid) - 1):
        if np.isfinite(vals[i]) and np.isfinite(vals[i + 1]) and vals[i] * vals[i + 1] <= 0:
            mt = brentq(G, grid[i], grid[i + 1], xtol=1e-5)
            u = unification_point(C, mt, Mh, als, gauge_loops, d1, d2, yuk)
            return dict(Mt=mt, vR=u['vR'], MC=u['MC'], g=u['g'])
    return dict(Mt=None, grid=list(map(float, grid)), vals=[float(v) for v in vals])


def controls():
    say('TEST HPN controls,', time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))
    say('source sha256', SRC.name, sha(SRC))
    say('source sha256 pt_engine.py', sha(SR / 'scripts' / 'pt_engine.py'))
    say('source sha256 hpn.py', sha(__file__))
    ok = True
    # K1: the record's three-coupling point for its own content
    u = unification_point(C_DELTA)
    k1 = abs(u['vR'] / 3.236e10 - 1) < 2e-3 and abs(u['MC'] / 2.315e15 - 1) < 2e-3 and abs(u['g'] - 0.5385) < 1e-4
    say('K1 record content, two loops: v_R = %.4e, M_C = %.4e, g = %.4f  [record: 3.236e10, 2.315e15, 0.5385]  %s'
        % (u['vR'], u['MC'], u['g'], 'PASS' if k1 else 'FAIL'))
    ok &= k1
    # K2: the record's instability scale and quartic at the one-step scale
    mz = mu_zero()
    l45 = lam_at(4.518e13)
    k2 = abs(mz / 3.16e10 - 1) < 2e-2 and abs(l45 - (-0.0086)) < 1e-4
    say('K2 SM two loops: lambda = 0 at %.3e GeV [record: 3.2e10; 3.16e10]; lambda(4.518e13) = %.5f [record: -0.0086]  %s'
        % (mz, l45, 'PASS' if k2 else 'FAIL'))
    ok &= k2
    # K3: one-loop coefficients of the doublet content
    k3 = np.allclose(C_HP['b'], [-7, -19 / 6, -19 / 6, 4.5])
    say('K3 doublet content b =', np.round(C_HP['b'], 6), '[expected -7, -19/6, -19/6, 9/2]', 'PASS' if k3 else 'FAIL')
    say('   its two-loop matrix B =', np.round(C_HP['B'], 4).tolist())
    ok &= bool(k3)
    # K4: the root finder on a known target: the top mass for which lambda_SM vanishes at the one-step scale 4.518e13
    f = lambda m: lam_at(4.518e13, m)
    m4 = brentq(f, 168.0, 174.0, xtol=1e-6)
    k4 = abs(lam_at(4.518e13, m4)) < 1e-9
    say('K4 root finder: lambda_SM(4.518e13 GeV) = 0 at M_t = %.3f GeV (two loops)  %s' % (m4, 'PASS' if k4 else 'FAIL'))
    ok &= k4
    # K5: restoring the inputs
    set_inputs(MT0)
    u2 = unification_point(C_DELTA)
    k5 = abs(u2['vR'] / u['vR'] - 1) < 1e-9
    say('K5 inputs restored after K4: %s' % ('PASS' if k5 else 'FAIL'))
    ok &= k5
    say('CONTROLS', 'ALL PASS' if ok else 'FAILED')
    return ok


def run():
    h = prefix_hash()
    w = WITNESS.read_text(encoding='utf-8')
    assert h in w, 'protocol prefix hash is not the witnessed one'
    say('TEST HPN run,', time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))
    say('frozen prefix sha256', h, '(matches the witness)')
    say('source sha256 hpn.py', sha(__file__))
    out = {}
    def rec(name, r, extra=''):
        out[name] = r
        if r.get('Mt') is None:
            say('%-34s no root in 168-177 GeV %s' % (name, extra))
        else:
            say('%-34s M_t = %.3f GeV   v_R = %.3e   M_C = %.3e   g = %.4f %s' % (name, r['Mt'], r['vR'], r['MC'], r['g'], extra))
    # reported scales at the measured top mass
    for nm, C in (('doublet content', C_HP), ('record content', C_DELTA)):
        for lp in (2, 1):
            u = unification_point(C, loops=lp)
            out['point %s %d-loop' % (nm, lp)] = u
            say('unification point, %s, %d loop(s), M_t = %.2f: v_R = %.3e GeV, M_C = %.3e GeV, g = %.4f'
                % (nm, lp, MT0, u['vR'], u['MC'], u['g']) if u else 'unification point, %s, %d loop(s): none' % (nm, lp))
    for lp in (2, 3):
        z = mu_zero(loops=lp)
        zl = mu_zero(Mt=MT0 - IN['sMt'], loops=lp); zh = mu_zero(Mt=MT0 + IN['sMt'], loops=lp)
        out['mu_zero %d-loop' % lp] = dict(central=z, Mt_minus=zl, Mt_plus=zh)
        say('lambda_SM = 0 at %s GeV (%d loops); for M_t -/+ 0.29: %s / %s'
            % ('%.3e' % z if z else 'none', lp, '%.3e' % zl if zl else 'none', '%.3e' % zh if zh else 'none'))
    # the registered runs
    rec('PRIMARY', mt_pred(C_HP))
    rec('T1 gauge one loop', mt_pred(C_HP, gauge_loops=1))
    rec('T2 quartic three loops', mt_pred(C_HP, lam_loops=3))
    for a in (+0.43, -0.43):
        for b in (+0.43, -0.43):
            rec('T3 thresholds (%+.2f, %+.2f)' % (a, b), mt_pred(C_HP, d1=a, d2=b))
    rec('T4 read at 2 v_R / g_R', mt_pred(C_HP, kappa_from_g=True))
    rec('T5 boundary value -0.001', mt_pred(C_HP, delta=-0.001))
    rec('T6 no Yukawa term above v_R', mt_pred(C_HP, yuk=False))
    rec('P alpha_s + 0.0009', mt_pred(C_HP, als=AS0 + IN['salphas']))
    rec('P alpha_s - 0.0009', mt_pred(C_HP, als=AS0 - IN['salphas']))
    rec('P M_h + 0.11', mt_pred(C_HP, Mh=MH0 + IN['sMh']))
    rec('P M_h - 0.11', mt_pred(C_HP, Mh=MH0 - IN['sMh']))
    rec('REPORT record content', mt_pred(C_DELTA))
    # verdict by the frozen rule
    p = out['PRIMARY']
    if p.get('Mt') is None:
        say('VERDICT: HPN-VOID (no primary root)')
    else:
        names = [k for k in out if k.startswith(('T', 'P '))]
        shifts = {k: (out[k]['Mt'] - p['Mt']) if out[k].get('Mt') is not None else None for k in names}
        missing = [k for k, v in shifts.items() if v is None]
        dth = max(abs(v) for v in shifts.values() if v is not None)
        D = abs(p['Mt'] - MT0)
        bound = 2 * IN['sMt'] + dth
        say('shifts against PRIMARY (GeV):', {k: (round(v, 3) if v is not None else None) for k, v in shifts.items()})
        say('D = |M_t(pred) - %.2f| = %.3f GeV;  Delta_th = %.3f GeV;  bound = %.2f + Delta_th = %.3f GeV'
            % (MT0, D, dth, 2 * IN['sMt'], bound))
        if missing:
            word = 'HPN-VOID (variants without a root: %s)' % ', '.join(missing)
        elif D <= bound:
            word = 'HPN-AGREE'
        elif D <= 2 * bound:
            word = 'HPN-TENSION'
        else:
            word = 'HPN-MISS'
        if not missing and dth > 1.5:
            word += ' (BLUNT)'
        say('VERDICT:', word)
        out['verdict'] = dict(word=word, D=D, Delta_th=dth, bound=bound)
    (HERE / 'hpn_run.json').write_text(json.dumps(out, indent=1, default=float), encoding='utf-8')


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'controls'
    if mode == 'controls':
        controls()
    elif mode == 'run':
        run()
    else:
        raise SystemExit('controls | run')

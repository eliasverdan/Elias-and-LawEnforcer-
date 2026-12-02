"""sr0_run.py -- Test SR0 (RESULTS_2026-11-29_testSR0_benchmark_sumrule.md): M_e = x M_u + y M_d with (x, y) from the
benchmark's stored light state; zero continuous parameters. Writes results/sr0_runN_output.txt and .json."""
import sys
import json
import math
import hashlib
import pathlib
import argparse
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ty_common as T  # noqa: E402  (Test Y's engine: data_at, ckm_standard; its frozen state is not modified)
import numpy as np  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402
from scipy.stats import chi2 as chi2dist  # noqa: E402

SR = pathlib.Path(__file__).resolve().parent.parent
PROTO = SR / 'RESULTS_2026-11-29_testSR0_benchmark_sumrule.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = 'da3fce34e044f8c7060f949b1a965a2b94b01517faa9df69763fe08a791a6d82'
KQ = 1.0 / math.sqrt(12.0)
NOTES = SR / 'studies'
QK = ['u', 'c', 't', 'd', 's', 'b']
CK = ['ckm_s12', 'ckm_s23', 'ckm_s13', 'ckm_delta']
LK = ['e', 'mu', 'tau']
PASS_CUT, FAIL_CUT = 7.81, 16.27
N_START = 40


def prefix_sha():
    b = PROTO.read_bytes()
    assert b.count(MARKER) == 1
    return hashlib.sha256(b[:b.index(MARKER) + len(MARKER)]).hexdigest()


def find_state(o, want):
    if isinstance(o, dict):
        for k, v in o.items():
            if k == want[0]:
                if len(want) == 1:
                    return v
                r = find_state(v, want[1:])
                if r is not None:
                    return r
        for v in o.values():
            r = find_state(v, want)
            if r is not None:
                return r
    return None


def xy_from(tb, u, d):
    cb = 1.0 / math.sqrt(1.0 + tb * tb)
    sb = tb * cb
    a0, a1, b0, b1 = cb * u[0], cb * u[1], sb * d[0], sb * d[1]
    D = a0 * b1 - a1 * b0
    return 4.0 * b0 * b1 / D, -(a1 * b0 + 3.0 * a0 * b1) / D


def load_points():
    pts = {}
    rec = json.loads((NOTES / 'strip_predictions_sp_2026-11-28' / 'working' / 'out' / 'rec_Hb.json').read_text())
    st = rec['s2']['final']['lowE']
    pts['H_b'] = (st['tb'], st['u'], st['d'])
    k1 = json.loads((NOTES / 'gl_joint_nt2_2026-11-11' / 'gljn2' / 'out' / 'S2_c1_it1.json').read_text())
    st = k1['final']['yuk']
    pts['K1'] = (st['tb'], st['u'], st['d'])
    for f in sorted((NOTES / 'strip_predictions_sp_2026-11-28' / 'working' / 'out').glob('rec_f*.json')):
        st = json.loads(f.read_text())['s2']['final']['lowE']
        pts[f.stem[4:]] = (st['tb'], st['u'], st['d'])
    return pts


def model_lep(q, ck, su, sd, x, y):
    V = T.ckm_standard(*ck)
    Du = np.diag(np.array([su[0], su[1], 1.0]) * q[:3])
    Dd = np.diag(np.array([sd[0], sd[1], 1.0]) * q[3:]).astype(complex)
    Mu = V.conj().T @ Du @ V
    Me = x * Mu + y * Dd
    return np.sort(np.linalg.svd(Me, compute_uv=False))


def resid(p, val, sig, lsig, su, sd, x, y, lep):
    q = np.exp(p[:6])
    ck = p[6:10]
    sv = model_lep(q, ck, su, sd, x, y)
    r = [(q[i] - val[k]) / sig[k] for i, k in enumerate(QK)]
    r += [(ck[i] - val[k]) / sig[k] for i, k in enumerate(CK)]
    r += [(sv[i] - lep[i]) / lsig[i] for i in range(3)]
    return np.array(r)


def evaluate(val, sig, x, y, lep, lsig, rng):
    best = None
    pats = [((a, b), (c, d)) for a in (1, -1) for b in (1, -1) for c in (1, -1) for d in (1, -1)]
    per = []
    for su, sd in pats:
        bp = None
        for k in range(N_START):
            q0 = np.array([val[n] for n in QK])
            c0 = np.array([val[n] for n in CK])
            if k > 0:
                sc = rng.uniform(0.5, 2.0)
                q0 = q0 + sc * rng.normal(size=6) * np.array([sig[n] for n in QK])
                c0 = c0 + sc * rng.normal(size=4) * np.array([sig[n] for n in CK])
                q0 = np.maximum(q0, 1e-3 * np.array([val[n] for n in QK]))
            p0 = np.concatenate([np.log(q0), c0])
            try:
                r = least_squares(resid, p0, args=(val, sig, lsig, su, sd, x, y, lep), method='lm', max_nfev=4000)
            except Exception:
                continue
            c2 = float(np.sum(r.fun ** 2))
            if bp is None or c2 < bp[0]:
                bp = (c2, r.x, r.fun)
        per.append((bp[0], su, sd, bp[1], bp[2]))
        if best is None or bp[0] < best[0]:
            best = per[-1]
    per.sort(key=lambda t: t[0])
    return best, per


def label(c2):
    return 'PASS' if c2 <= PASS_CUT else ('MARGINAL' if c2 <= FAIL_CUT else 'FAIL')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--run', type=int, default=1)
    args = ap.parse_args()
    h = prefix_sha()
    out_txt = SR / 'results' / ('sr0_run%d_output.txt' % args.run)
    if EXPECTED_SHA == 'TO_BE_FROZEN' or h != EXPECTED_SHA:
        raise SystemExit('ABORT: protocol prefix %s does not match EXPECTED_SHA %s' % (h, EXPECTED_SHA))
    if out_txt.exists():
        raise SystemExit('ABORT: %s exists' % out_txt)
    lines = []

    def say(s):
        print(s, flush=True)
        lines.append(s)
    say('Test SR0 run %d ; frozen_prefix_sha256 %s ; sr0_run.py sha256 %s ; ty_common.py sha256 %s'
        % (args.run, h, T.sha_file(__file__), T.sha_file(pathlib.Path(T.__file__))))
    data = T.data_at(T.MR)
    val = dict(zip(T.OBS_NAMES, data['vals']))
    sig = dict(zip(T.OBS_NAMES, data['sig']))
    lep0 = np.array([val[k] for k in LK])
    lsig0 = np.array([sig[k] for k in LK])
    pts = load_points()
    xy = {k: xy_from(*v) for k, v in pts.items()}
    say('x, y at the stored light states:')
    for k, (x, y) in xy.items():
        say('  %-12s tanb %.6f  x %.6f  y %.6f' % (k, pts[k][0], x, y))
    rng = np.random.default_rng(20261129)
    out = dict(prefix=h, xy=xy, points={k: list(map(lambda z: z if not isinstance(z, list) else z, v))
                                        for k, v in pts.items()})

    def run_one(name, x, y, lep, lsig):
        best, per = evaluate(val, sig, x, y, lep, lsig, rng)
        c2, su, sd, p, f = best
        pl = 1.0 - chi2dist.cdf(c2, 3)
        pg = 1.0 - (1.0 - pl) ** 16
        c2_notau = float(np.sum(f[:10] ** 2) + f[10] ** 2 + f[11] ** 2)
        rec = dict(chi2=c2, label=label(c2), p_local=pl, p_global16=pg, signs_u=su, signs_d=sd,
                   lepton_pulls=f[10:].tolist(), nuisance_pulls=f[:10].tolist(), chi2_without_tau_term=c2_notau,
                   predicted_lepton_masses=model_lep(np.exp(p[:6]), p[6:10], su, sd, x, y).tolist(),
                   per_pattern=[dict(chi2=t[0], su=t[1], sd=t[2]) for t in per])
        say('%-22s chi2_min %.3f -> %s ; p_local %.2e ; p_global(16) %.2e ; signs u,c %s d,s %s' %
            (name, c2, rec['label'], pl, pg, su, sd))
        say('    lepton pulls e, mu, tau: %s ; max |nuisance pull| %.2f ; chi2 without the tau term %.3f'
            % (np.round(f[10:], 2).tolist(), float(np.max(np.abs(f[:10]))), c2_notau))
        say('    lepton masses at the best point (GeV): %s ; data %s'
            % (np.array2string(np.array(rec['predicted_lepton_masses']), precision=5), np.round(lep, 5).tolist()))
        return rec

    say('== primary: H_b')
    x, y = xy['H_b']
    out['primary'] = prim = run_one('H_b', x, y, lep0, lsig0)
    say('== reported: the other stored points')
    out['others'] = {k: run_one(k, *xy[k], lep0, lsig0) for k in xy if k != 'H_b'}
    say('== power controls (H_b)')
    ctrl = {}
    for nm, i, f in (('mu x0.5', 1, 0.5), ('mu x1.5', 1, 1.5), ('mu x2', 1, 2.0), ('e x0.5', 0, 0.5), ('e x2', 0, 2.0)):
        lep = lep0.copy()
        ls = lsig0.copy()
        lep[i] *= f
        ls[i] *= f
        order = np.argsort(lep)
        ctrl[nm] = run_one('PW ' + nm, x, y, lep[order], ls[order])
    out['power'] = ctrl
    n_pass = sum(1 for r in ctrl.values() if r['label'] == 'PASS')
    lab = prim['label']
    if lab == 'PASS' and n_pass >= 3:
        lab += ' [LOW-POWER]'
    out['verdict'] = lab
    say('TEST SR0 VERDICT (primary H_b): %s ; chi2_min %.3f ; power controls passing: %d of 5'
        % (lab, prim['chi2'], n_pass))
    out_txt.write_text('\n'.join(lines) + '\n', encoding='utf-8', newline='\n')
    (SR / 'results' / ('sr0_run%d.json' % args.run)).write_text(json.dumps(T._jsonable(out), indent=1),
                                                                 encoding='utf-8', newline='\n')


if __name__ == '__main__':
    main()

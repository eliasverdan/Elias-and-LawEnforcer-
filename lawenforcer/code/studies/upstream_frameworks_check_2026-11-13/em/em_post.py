"""Test EM post-processing: merge the two result files, apply the protocol's tolerance per variant, the sign table,
the one-parameter scans (protocol section 5), the closed-form check of the E2 minimiser, and the labelled EXPLORATORY
variant X1 (variants that ended 'bounded-below region not characterised' re-run with up to 80 cut rounds).
Output: em_post_output.txt (stdout), em_post.json."""
import json, time
import numpy as np
import em_lib as L
import em_solve as S

T0 = time.time()
rng = np.random.default_rng(2026111360)
import glob
A = json.load(open('em_main_results.json'))['variants']
V = dict(A)
dups = []
for fn in ['em_main_part2_results.json'] + sorted(glob.glob('em_run_declared_*.json')):
    for k, v in json.load(open(fn))['variants'].items():
        if k in V and V[k].get('status') == 'ok' and v.get('status') == 'ok':
            dups.append((k, V[k]['free']['val_opt'], v['free']['val_opt'], V[k]['free']['eta_A'], v['free']['eta_A']))
            continue
        V[k] = v
DECL = {k: v for k, v in V.items()}            # the declared-run results before merging
post = {'decision': {}, 'scan': {}, 'X1': {}, 'source': {}, 'merged': {}}
ANG = [f'{c:+.1f}' for c in L.COS_GRID] + ['avg']
# merge with the supplementary starts (EM_PROTOCOL_CORRECTIONS.txt C2): lower minimum wins, separately for the free
# and the constrained problem; values and depths re-evaluated on the evaluation sample from the chosen points.
SUP = {}
for fn in ['em_supp_results_C1.json', 'em_supp_results_C2.json'] + sorted(glob.glob('em_run_supp_*.json')):
    for k, v in json.load(open(fn))['variants'].items():
        if k not in SUP or SUP[k].get('status') != 'ok':
            SUP[k] = v
print('MERGE of declared-run and supplementary-run minima (E1). Selection on the EVALUATION sample (N = 2048), because')
print('some declared runs used a reduced optimisation sample: key, declared min, supplementary min (evaluation sample), source used (free/constrained)')
for k in sorted(set(SUP) | {q for q in V if '|E1|' in q}):
    dv, sv = V.get(k, {}), SUP.get(k, {})
    ch, meas, gp, a = k.split('|')
    g4, gR = L.G_POINTS[gp]
    angles = list(L.COS_GRID) if a == 'avg' else [float(a)]
    ev = S.engine(ch, 'eval', 2048)
    ps = lambda lam: S.per_sample(ch, angles, 1.0, gR / g4, np.array(lam), ev)
    cf = [(n, x, ps(x['free']['lam'])) for n, x in (('declared', dv), ('supp', sv)) if x.get('status') == 'ok']
    if not cf:
        continue
    cf.sort(key=lambda t: t[2].mean())
    if len(cf) == 2 and abs(cf[0][2].mean() - cf[1][2].mean()) < 1e-6:
        cf.sort(key=lambda t: t[0])              # same value: keep the declared-run minimiser
        src_f = 'both'
    else:
        src_f = cf[0][0]
    best, pm = cf[0][1], cf[0][2]
    p0 = ps(np.zeros(5))
    new = {'status': 'ok', 'free': dict(best['free']), 'rep': best['rep'], 'gauge_only_opt': best['gauge_only_opt'],
           'n_opt': best.get('n_opt', 1024)}
    new['free']['val_eval'] = [float(pm.mean()), float(pm.std() / np.sqrt(len(pm)))]
    new['gauge_only_eval'] = [float(p0.mean()), float(p0.std() / np.sqrt(len(p0)))]
    cc = [(n, x, ps(x['con']['lam'])) for n, x in (('declared', dv), ('supp', sv)) if 'lam' in x.get('con', {})]
    src_c = 'none'
    if cc:
        cc.sort(key=lambda t: t[2].mean())
        src_c = cc[0][0]
        new['con'] = dict(cc[0][1]['con'])
        dd = cc[0][2] - pm
        new['con']['val_eval'] = [float(cc[0][2].mean()), float(cc[0][2].std() / np.sqrt(len(dd)))]
        new['depth_eval'] = [float(dd.mean()), float(dd.std() / np.sqrt(len(dd)))]
        new['depth_opt'] = new['depth_eval'][0]
    else:
        new['con'] = {'status': 'no constrained minimum'}
    post['source'][k] = [src_f, src_c]
    fmt = lambda t: 'none' if t is None else f'{t:.6f}'
    dm = {n: p.mean() for n, x, p in cf}
    print(f"   {k:18s} {fmt(dm.get('declared'))}  {fmt(dm.get('supp'))}  {src_f}/{src_c}")
    V[k] = new
post['merged'] = V


def decide(k, v):
    if v.get('status') != 'ok':
        return 'ND', v.get('status', 'missing')
    fr = v['free']
    if fr['on_box']:
        return 'ND', 'infimum not attained (box)'
    if fr['n_same'] < 2:
        return 'ND', 'best value not reproduced by a second start'
    if 'depth_opt' not in v:
        return 'ND', 'constrained problem: ' + v['con'].get('status', '?')
    eta = fr['eta_A']
    if '|E1|' in k:
        d_eta = v['rep']['d_eta_A']
        dep, se = v['depth_eval']
        definite = abs(eta) > max(5 * d_eta, 1e-3) and dep > max(5 * se, 1e-6)
    else:
        definite = abs(eta) > 1e-6 and v['depth_opt'] > 1e-9 * v['gauge_only_opt']
    if not definite:
        return '0', 'eta = 0 or flat within tolerance'
    return ('+' if eta > 0 else '-'), ''


def robust(v):
    fr = v['free']
    s = [np.sign(fr['eta_A']), np.sign(fr['eta_B'])] + [np.sign(x) for x in fr['eta_alt']]
    return all(x == s[0] for x in s)


print('SIGN TABLE: sign of eta_A at the minimiser (protocol tolerance); * = sign not definition-robust; ND = not decided')
print('variant        ' + ' '.join(f'{a:>6s}' for a in ANG))
for ch in ('C1', 'C2'):
    for meas in ('E1', 'E2'):
        for gp in ('P1', 'P2'):
            row = []
            for a in ANG:
                k = f'{ch}|{meas}|{gp}|{a}'
                v = V.get(k, {})
                d, why = decide(k, v)
                star = '' if d in ('ND', '0') or robust(v) else '*'
                post['decision'][k] = {'sign': d, 'why': why, 'robust': (robust(v) if v.get('status') == 'ok' else None)}
                row.append(d + star)
            print(f'{ch} {meas} {gp}:   ' + ' '.join(f'{r:>6s}' for r in row))
print()
print('DETAIL per variant: min, gauge-only, value at eta_A = 0, depth, eta_A, eta_B, eta under the 5 alternative complements,')
print('                    (gam, c1, c3, c13, c5), starts agreeing, number of distinct local minima, min of V4 on the unit sphere')
for k in sorted(V, key=lambda s: (s.split('|')[0], s.split('|')[1], s.split('|')[2], ANG.index(s.split('|')[3]))):
    v = V[k]
    if v.get('status') != 'ok':
        print(f'{k:18s} STATUS: {v.get("status")}')
        continue
    fr = v['free']
    if '|E1|' in k:
        vm = f"{fr['val_eval'][0]:.5f}+-{fr['val_eval'][1]:.5f} (opt {fr['val_opt']:.5f})"
        g0 = f"{v['gauge_only_eval'][0]:.5f}"
        vc = f"{v['con']['val_eval'][0]:.5f}" if 'val_eval' in v.get('con', {}) else 'n/a'
        dp = f"{v['depth_eval'][0]:.3e}+-{v['depth_eval'][1]:.1e}" if 'depth_eval' in v else 'n/a'
        de = f" d_eta {v['rep']['d_eta_A']:.1e}"
    else:
        vm = f"{fr['val_opt']:.5f}"; g0 = f"{v['gauge_only_opt']:.5f}"
        vc = f"{v['con']['val_opt']:.5f}" if 'val_opt' in v.get('con', {}) else 'n/a'
        dp = f"{v['depth_opt']:.3e}" if 'depth_opt' in v else 'n/a'; de = ''
    print(f"{k:18s} min {vm} gauge-only {g0} at-eta0 {vc} depth {dp} eta_A {fr['eta_A']:+.4f}{de} eta_B {fr['eta_B']:+.4f} "
          f"alt [{', '.join(f'{x:+.2f}' for x in fr['eta_alt'])}] coef [{', '.join(f'{x:+.3f}' for x in fr['gam_c1_c3_c13_c5'])}] "
          f"same {fr['n_same']}/{fr['n_starts']} nmin {len(fr['mins'])} minV4 {fr['bb_min']:+.2e}")
    if len(fr['mins']) > 1:
        for m in fr['mins']:
            print(f"        local minimum: value {m['val']:.6f} ({m['count']} starts) eta_A {m['eta_A']:+.4f} eta_B {m['eta_B']:+.4f} "
                  f"coef [{', '.join(f'{x:+.3f}' for x in m['gam_c1_c3_c13_c5'])}]")
print()
print('duplicates (variants completed by two declared-mode scripts): key, min, min, eta_A, eta_A')
for d in dups:
    print('   %s  %.6f  %.6f  %+.4f  %+.4f' % d)

# closed form of the E2 minimiser in C1: V4* = gam t^2 + (1/4)(a_t - c) sum_G g_G^2 |mu_G|^2, |mu_4|^2 = 4 N151, |mu_R|^2 = 8 N13
print('\nE2, C1: minimiser against the closed form c1 = -(a_t - c) g4^2, c3 = -2 (a_t - c) gR^2, c13 = c5 = 0')
worst = 0.0
for gp in ('P1', 'P2'):
    g4, gR = L.G_POINTS[gp]; r2 = (gR / g4) ** 2
    for c in L.COS_GRID:
        co = V[f'C1|E2|{gp}|{c:+.1f}']['free']['gam_c1_c3_c13_c5']
        k = L.a_t(c) - c
        worst = max(worst, abs(co[1] + k), abs(co[2] + 2 * k * r2), abs(co[3]), abs(co[4]))
print(f'   largest deviation over 14 variants: {worst:.2e}; eta_A = -(a_t - c)(g4^2 + gR^2) = -(3 + c^2)/(1 - c) (g4^2 + gR^2)')
post['e2_c1_closed_form_dev'] = worst

# scans
F = S.ST['F']
print('\nSCANS at cos theta = 0, P1: lam = lam_c + s F[:,1] (c1 -> c1 + s; gam, c3, c13, c5 fixed); columns s, eta_A, measure, min of lam.x over stored cuts')
cuts = np.vstack([np.load(fn) for fn in glob.glob('em_*cuts*.npy')] + [S.ST['hull']])
for ch in ('C1', 'C2'):
    for meas in ('E1', 'E2'):
        key = f'{ch}|{meas}|P1|+0.0'
        v = V.get(key, {})
        if 'lam' not in v.get('con', {}):
            print(f'scan {key}: no constrained minimiser'); continue
        lc = np.array(v['con']['lam'])
        eng = S.engine(ch, 'eval', 2048) if meas == 'E1' else None
        rows = []
        for s in np.arange(-2.0, 2.0001, 0.25):
            lam = lc + s * F[:, 1]
            if meas == 'E1':
                val = float(S.per_sample(ch, [0.0], 1.0, 1.0, lam, eng).mean())
            else:
                val = float(S.make_obj('E2', ch, [0.0], 1.0, 1.0)(lam)[0])
            rows.append([float(s), float(S.ETA_A @ lam), val, float((cuts @ lam).min())])
        post['scan'][key] = rows
        print(f'scan {key}:')
        for r in rows:
            print('    %+.2f  %+.4f  %.6f  %+.4f' % tuple(r))

# EXPLORATORY X1
print('\nEXPLORATORY X1 (not a declared variant): variants with status "bounded-below region not characterised", E2 only, up to 80 cut rounds')
for k, v in V.items():
    if v.get('status') == 'bounded-below region not characterised' and '|E2|' in k:
        ch, meas, gp, a = k.split('|')
        g4, gR = L.G_POINTS[gp]
        angles = list(L.COS_GRID) if a == 'avg' else [float(a)]
        f = S.make_obj('E2', ch, angles, 1.0, gR / g4)
        starts = [np.zeros(5)] + list(rng.normal(size=(5, 5)) * 2.0)
        r = S.solve(f, cuts, starts, rng, tol_same=1e-10, max_rounds=80)
        if r['status'] == 'ok':
            cuts = r['cuts']
            d = S.describe(r['lam'])
            post['X1'][k] = {**d, 'val': r['val'], 'rounds': r['rounds'], 'bb_min': r['bb_min'], 'n_same': r['n_same']}
            print(f"   {k}: min {r['val']:.5f} (gauge only {f(np.zeros(5))[0]:.5f}) eta_A {d['eta_A']:+.4f} eta_B {d['eta_B']:+.4f} "
                  f"alt [{', '.join(f'{x:+.2f}' for x in d['eta_alt'])}] coef [{', '.join(f'{x:+.3f}' for x in d['gam_c1_c3_c13_c5'])}] "
                  f"cut rounds {r['rounds']} minV4 {r['bb_min']:+.1e} same {r['n_same']}/6")
        else:
            post['X1'][k] = {'status': r['status']}
            print(f'   {k}: {r["status"]} after 80 rounds')
json.dump(post, open('em_post.json', 'w'), indent=1)
print(f'\ndone ({time.time() - T0:.0f} s)')

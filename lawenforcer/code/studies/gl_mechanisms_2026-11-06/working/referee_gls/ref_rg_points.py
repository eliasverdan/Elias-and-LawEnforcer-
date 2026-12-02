"""Referee (GL-S), items 2, 4, 5, 6: own running (gauge + Yukawa up, quartics down), GW step and own sector analysis
at selected points, compared with GL-S's records for the same (Lambda_b, lambda_N, f_max, pattern, fit).
Usage: python ref_rg_points.py <set>   (sets below)  -> ref_rg_<set>.jsonl and printed table (ref_rg_<set>_output.txt)."""
import sys, json, math, time, glob, pathlib
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_lib as rl

SET = sys.argv[1]

def fitF(s2):
    d = rl.fit_general(s2, s2); d.update(family='F', sin2=s2); return d
def fitFp(s2):
    d = rl.fit_general(0.0, s2); d.update(family="F'", sin2=s2); return d

JOBS = {
    # (Lb, lambdaN, fmax, pattern, fit, inside_norm)
    'main': [(1e16, 0.6219327719, 0.5681, 'D', fitF(0.5), True),
             (1e16, 1.0, 0.5681, 'S', fitF(0.7), True),
             (1e16, 0.9761, 0.4, 'D', fitFp(0.5), True),
             (1e16, 0.7762, 0.5, 'D', fitF(0.1), True),
             (1e16, 1.0, 0.5681, 'D', fitF(0.7), True),
             (1e16, 0.6219327719, 0.5681, 'D', fitF(0.9), True)],
    'side': [(1e16, 30.0, 0.5681, 'D', fitF(0.5), True),
             (1e16, 30.0, 0.4, 'D', fitF(0.5), True),
             (1.5e15, 1.0, 0.5681, 'D', fitF(0.5), True),
             (1.0e15, 0.3, 0.4, 'D', fitF(0.5), True),
             (1e16, 1.0, 0.5681, 'S', fitF(0.5), False)],
    'e3': [(1e16, 1.0, 1e-3, 'H', fitF(0.3), True),
           (2.435e18, 1.0, 0.5681, 'D', fitF(0.7), True)],
    'gap': [(1e16, 0.6219327719, 0.5681, 'D', fitF(x), True) for x in (0.75, 0.8, 0.85, 0.88)]
           + [(1e16, 1.0, 0.5681, 'S', fitF(x), True) for x in (0.75, 0.8, 0.85)]
           + [(1e16, 0.9761, 0.4, 'D', fitF(x), True) for x in (0.8,)],
    'gap10': [(1e16, lN, fm, pat, fitF(x), True)
              for fm, pat, lent in ((0.4, 'D', 0.9761), (0.5, 'D', 0.7762), (0.5681, 'S', 0.9211110535),
                                    (0.5681, 'H', 0.9210431502), (0.5681, 'D', 0.6219327719))
              for lN in (lent, 1.0) for x in (0.75, 0.8)],
}

def gls_records():
    R = {}
    for f in glob.glob(str(rl.GLSDIR / 'gls_run_*.jsonl')):
        if 'stopped' in f:
            continue
        for l in open(f, encoding='utf-8'):
            try:
                r = json.loads(l)
            except json.JSONDecodeError:
                continue
            if 'fit' not in r or 'Lb' not in r:
                continue
            k = (r['Lb'], round(r['lambdaN'], 8), r['fmax'], r['pattern'], r['fit']['family'], r['fit']['sin2'],
                 r.get('sigma_inside_norm', True), r['set'])
            R[k] = r
    return R

REC = gls_records()
def find(Lb, lN, fm, pat, fit, inside):
    for s in ('E1', 'X1', 'E3', 'VOUT', 'E2'):
        k = (Lb, round(lN, 8), fm, pat, fit['family'], fit['sin2'], inside, s)
        if k in REC:
            return REC[k]
    return None

t0 = time.time()
M = rl.Model(with_sigma=True, beta_cache=HERE / 'ref_beta_sigma.pkl', verbose=False)
M.setup_sectors()
print(f'model ready in {time.time() - t0:.0f} s; stabiliser dim {M.stab_dim}; Y_up = {M.Yup:+.3f}; nu^c coupling by Y '
      f'{M.nu_coupling_by_Y}; sectors: ' + ', '.join(f'{k}:{v.shape[1]}' for k, v in sorted(M.secs.items())), flush=True)
out = open(HERE / f'ref_rg_{SET}.jsonl', 'w', encoding='utf-8')
for (Lb, lN, fm, pat, fit, inside) in JOBS[SET]:
    t1 = time.time()
    fam0 = [{'f': fm * rl.PATS[pat][i], 'y': (fit['y'] if i == 2 else 0.0), 's': (fit['s'] if i == 2 else 0.0)} for i in range(3)]
    su = M.run_up(fam0, Lb)
    rec = dict(Lb=Lb, lambdaN=lN, fmax=fm, pattern=pat, fit=fit, inside=inside, admissible=bool(su.admissible),
               maxc=su.maxc, yres=M.maxres)
    line = f"Lb {Lb:.3e} lN {lN} ({fm},{pat}) {fit['family']}({fit['sin2']}) y {fit['y']:.4f} s {fit['s']:+.4f} {'in' if inside else 'out'}: "
    if not su.admissible:
        rec['t_event'] = [float(math.exp(x)) for x in su.t_events[0]]
        line += f"INADMISSIBLE (sqrt(4pi) at mu = {rec['t_event']}) max coupling {su.maxc:.3f}"
    else:
        g_b, fam_b = M.unpack(su.sol(math.log(Lb)))
        rec['couplings_at_Lb'] = dict(g=g_b, fam3=fam_b[2])
        c0 = lN * (M.cN if inside else M.cN_RLP)
        sd = M.run_down(su, c0, Lb)
        G = M.gw(sd, su, Lb)
        if G is None:
            rec['GW'] = None
            line += 'no GW crossing'
        else:
            rec['GW'] = {k: G[k] for k in ('mustar', 'A', 'B', 'Bparts', 'v', 'MWR') if k in G}
            scales = {'mR': rl.MR, 'mustar': G['mustar'], '2mustar': min(2 * G['mustar'], Lb)}
            if 'v' in G:
                scales['v'] = min(G['v'], Lb)
            rec['analysis'] = {}
            for nm, mu in scales.items():
                c = sd.sol(math.log(mu)) if mu < Lb else sd.y[:, 0]
                A = M.analyze(c)
                rec['analysis'][nm] = dict(mu=mu, **{k: v for k, v in A.items()})
            a = rec['analysis']['mustar']
            line += (f"mu* {G['mustar']:.4e} B {G['B']:.5f} v {G.get('v', float('nan')):.4e} M_WR {G.get('MWR', float('nan')):.4e} | "
                     f"Dii {a['Delta_ii']:+.4e} Div {a['Delta_iv']:+.5f} col {a['col_key']} up {a['lam_up']:.5f} dn {a['lam_dn']:.5f} "
                     f"sph_nd {a['sph_nd_min']:+.4f} hol {a['hol']:.0e} | Div(2mu*) {rec['analysis']['2mustar']['Delta_iv']:+.5f} "
                     f"Div(v) {rec['analysis'].get('v', {}).get('Delta_iv', float('nan')):+.5f} Div(mR) {rec['analysis']['mR']['Delta_iv']:+.5f}")
    r = find(Lb, lN, fm, pat, fit, inside)
    if r is not None and r.get('admissible') and rec['admissible'] and rec.get('GW') and r.get('GW'):
        ga = r['analysis']['mustar']
        cmp = dict(MWR=(r['GW'].get('MWR'), rec['GW'].get('MWR')), mustar=(r['GW']['mustar'], rec['GW']['mustar']),
                   B=(r['GW']['B'], rec['GW']['B']),
                   Dii=(ga['Delta_ii'], rec['analysis']['mustar']['Delta_ii']),
                   Div=(ga['Delta_iv'], rec['analysis']['mustar']['Delta_iv']),
                   Div_v=(r['analysis'].get('v', {}).get('Delta_iv'), rec['analysis'].get('v', {}).get('Delta_iv')),
                   Div_mR=(r['analysis']['mR']['Delta_iv'], rec['analysis']['mR']['Delta_iv']),
                   Dii_mR=(r['analysis']['mR']['Delta_ii'], rec['analysis']['mR']['Delta_ii']),
                   y_Lb=(r['couplings_at_Lb']['fam3']['y'], rec['couplings_at_Lb']['fam3']['y']),
                   s_Lb=(r['couplings_at_Lb']['fam3'].get('s'), rec['couplings_at_Lb']['fam3'].get('s')),
                   g4_Lb=(r['couplings_at_Lb']['g']['4'], rec['couplings_at_Lb']['g']['4']),
                   sector=(r['analysis']['mustar']['lam_col_sector'], rec['analysis']['mustar']['col_key']))
        rec['vs_GLS'] = cmp
        line += '\n    vs GL-S (' + r['set'] + '): ' + '; '.join(
            f"{k} {a:.6e}/{b:.6e}" if isinstance(a, float) and isinstance(b, float) else f'{k} {a}/{b}' for k, (a, b) in cmp.items())
    elif r is not None and not r.get('admissible'):
        line += f"\n    vs GL-S ({r['set']}): GL-S inadmissible too (max coupling {r['max_coupling_uprun']:.3f})"
    elif r is None:
        line += '\n    (no GL-S record for this job)'
    rec['sec'] = round(time.time() - t1, 1)
    out.write(json.dumps(rec, default=lambda o: float(o) if isinstance(o, (np.floating, np.integer)) else str(o)) + '\n'); out.flush()
    print(line + f'  ({rec["sec"]} s)', flush=True)
print(f'done in {time.time() - t0:.0f} s')

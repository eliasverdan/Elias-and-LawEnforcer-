"""Test GL-HS verdicts (protocol ../working/GLHS_PROTOCOL.txt s.3; asserts the frozen prefix hash).
Reads out/B1_w*.jsonl, out/NB_w*.jsonl (primary) and out/SEC_w*.jsonl (secondary); applies the frozen rules.
Usage: python glhs_analyze.py -> glhs_analysis.json, glhs_analyze_run<N>_output.txt"""
import sys, math, json, glob, pathlib
from collections import defaultdict, Counter
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glhs_lib as G
FROZEN = G.assert_frozen()
LO_H, HI_H = G.SM_HIGGS


def load(pas):
    """all records of a pass; a record repeated by a restarted worker is kept once (same kind, setting, point,
    boundary, branch, model, tan b and (y, s))."""
    recs = []; seen = set()
    for f in sorted(glob.glob(str(HERE / 'out' / f'{pas}_w*.jsonl'))):
        for line in open(f, encoding='utf-8'):
            line = line.strip()
            if not line:
                continue
            r = json.loads(line)
            key = (r.get('kind'), r.get('setting'), r.get('point'), str(r.get('cfg')), r.get('sig'), r.get('model'),
                   str(r.get('tb_grid', r.get('tanb_fixed'))), round(r.get('y', 0) or 0, 9), round(r.get('s', 0) or 0, 9))
            if key in seen and r.get('kind') not in ('roots', 'family'):
                continue
            seen.add(key)
            recs.append(r)
    return recs


def higgs_word(Ms):
    if not Ms:
        return 'EMPTY', None
    lo, hi = min(Ms), max(Ms)
    over = hi >= LO_H and lo <= HI_H
    if over:
        return ('WINDOW-PREDICTS' if hi - lo <= 10.0 else 'WINDOW-ACCOMMODATES'), [lo, hi]
    return 'WINDOW-EXCLUDES', [lo, hi]


def iv_word(vals):
    if not vals:
        return 'NOT-SELF-CONSISTENT'
    if all(v > 0 for v in vals):
        return 'RIGHT'
    if all(v < 0 for v in vals):
        return 'WRONG'
    return 'MIXED'


def verdicts(recs, label):
    sols = [r for r in recs if r.get('kind') == 'solution']
    sc = [r for r in sols if r.get('self_consistent')]
    adm = [r for r in sols if r.get('admissible')]
    ob = [r for r in sc if r.get('ORDER') and r['ORDER'].get('ok') and r.get('band') and r.get('iv')]
    Ms = [r['match']['Mh'] for r in adm]
    MsP = [r['match']['Mh'] for r in adm if r['model'] == 'P']
    w, I = higgs_word(Ms); wP, IP = higgs_word(MsP)
    ivs = [r['iv']['Delta_iv_CW'] for r in ob]
    out = dict(label=label, n_solutions_refined=len(sols), n_self_consistent=len(sc), n_admissible=len(adm),
               n_sc_order_gw_band=len(ob), higgs=w, I=I, higgs_P=wP, I_P=IP, iv=iv_word(ivs),
               iv_values=[min(ivs), max(ivs)] if ivs else None,
               n_runaway=sum(1 for r in recs if r.get('kind') == 'runaway'))
    # why the self-consistent ones fail
    why = Counter()
    for r in sc:
        if r.get('admissible'):
            why['admissible'] += 1; continue
        if not r.get('GW') or r['GW'].get('MWR') is None or (r['GW'].get('B') or 0) <= 0:
            why['no GW vacuum'] += 1
        elif not r.get('band'):
            why['M_WR out of band'] += 1
        elif not (r.get('ORDER') and r['ORDER'].get('ok')):
            why['ORDER'] += 1
        elif r.get('match', {}).get('Mh') is None:
            why['no electroweak vacuum'] += 1
        else:
            why['electroweak vacuum short-lived'] += 1
    out['sc_failure_reasons'] = dict(why)
    fails = Counter(r.get('fail') for r in sols if not r.get('self_consistent'))
    out['non_sc_reasons'] = dict(fails)
    return out, sc, adm


R = {}
B1 = load('B1'); NB = load('NB'); SEC = load('SEC')
prim, scP, admP = verdicts(B1 + NB, 'PRIMARY (B1 + NB)')
R['primary'] = prim
R['B1_only'], scB1, admB1 = verdicts(B1, 'B1 only')
R['NB_only'], _, _ = verdicts(NB, 'NB only')
if SEC:
    R['secondary'], scS, admS = verdicts(SEC, 'SECONDARY (decoupled own windows)')

# survivor word (protocol s.3.4): B1, survivor points
surv = [r for r in scB1 if r.get('survivor_point')]
surv_ok = [r for r in surv if r.get('admissible') and r.get('twofield_mu_e', {}).get('D5_global')]
R['survivor'] = dict(word='SURVIVOR-SELF-CONSISTENT' if surv_ok else 'SURVIVOR-NOT-SELF-CONSISTENT',
                     n_sc_at_survivor_points=len(surv), n_admissible=sum(1 for r in surv if r.get('admissible')),
                     n_admissible_and_stable=len(surv_ok), n_near_F08=sum(1 for r in surv if r.get('near_F08')),
                     solutions=[dict(point=f"{r['setting']} {r['point']}", sig=r['sig'], model=r['model'], tb_grid=r['tb_grid'],
                                     y=r['y'], s=r['s'], tanb=r.get('tanb'), sigma_u=r.get('sigma_u'), d=r.get('d'),
                                     masses=r.get('masses_GeV'), band=r.get('band'), MWR=(r.get('GW') or {}).get('MWR'),
                                     ORDER=(r.get('ORDER') or {}).get('ok'), Mh=r.get('match', {}).get('Mh'),
                                     lam_mR=r.get('match', {}).get('lam_mR'), iv_CW=r.get('iv', {}).get('Delta_iv_CW'),
                                     twofield=r.get('twofield_mu_e', {}).get('D5_global'), near=r.get('near_F08'),
                                     admissible=r.get('admissible')) for r in surv])

# survivor reading (protocol s.3.4): the computed lowest states at F(0.8)'s own (y, |s|) and what a pure lowest state
# would give (GL-W's referee S2)
import numpy as np
F8 = G.gr.fit_F(0.8); y8, s8 = F8['y'], abs(F8['s'])
ref = []
for r in B1:
    if r.get('kind') != 'reference':
        continue
    wu0, wu1, cu, su = G.eig2(*[np.array(x) for x in r['Mu']]); wd0, wd1, cd, sd = G.eig2(*[np.array(x) for x in r['Md']])
    up_low = float(wu0) <= float(wd0)
    if up_low:
        m = dict(mt=abs(y8 * float(cu) + G.KQ * s8 * float(su)) * G.gr.V_EW, mb=0.0, mtau=0.0)
    else:
        m = dict(mt=0.0, mb=abs(y8 * float(cd) + G.KQ * s8 * float(sd)) * G.gr.V_EW,
                 mtau=abs(y8 * float(cd) + G.KL * s8 * float(sd)) * G.gr.V_EW)
    ref.append(dict(point=f"{r['setting']} {r['point']}", conv=r['conv'], MWR=r['MWR'], lowest='up' if up_low else 'down',
                    Delta_ii=float(wu0 - wd0), up_state_sigma_share=float(su ** 2), down_state_sigma_share=float(sd ** 2),
                    pure_lowest_state_masses_GeV=m))
R['survivor_reading_F08'] = ref
fitm = dict(mt=G.YT * G.gr.V_EW, mb=G.YB * G.gr.V_EW, mtau=G.YTAU * G.gr.V_EW)
R['data_masses_at_mR_GeV'] = fitm

# per point table (B1, NB)
tab = defaultdict(lambda: dict(nSC=0, nadm=0, runaway=False, search=None))
for r in B1 + NB:
    key = (r.get('setting'), r.get('point'), str(r.get('cfg')))
    if r.get('kind') == 'search':
        tab[key]['search'] = dict(nroots=r['nroots'], nrefined=r['nrefined'], adm_fraction=r['adm_fraction'],
                                  edge=r['domain_edge_admissible'], MWR_range=r['MWR_range'])
    if r.get('kind') == 'runaway':
        tab[key]['runaway'] = True
    if r.get('kind') == 'band_excluded':
        tab[key]['band_excluded'] = r.get('MWR_precheck')
    if r.get('kind') == 'solution':
        tab[key]['nSC'] += int(bool(r.get('self_consistent'))); tab[key]['nadm'] += int(bool(r.get('admissible')))
R['per_point'] = {' | '.join(map(str, k)): v for k, v in tab.items()}

# validation sample (interpolant vs exact)
val = [r for r in B1 + NB + SEC if r.get('kind') == 'solution' and r.get('validation')]
R['validation'] = dict(n=len(val), S1_agree=sum(1 for r in val if bool(r['interp']['S1']) == bool(r.get('S1'))),
                       max_dE=max([abs(r['interp']['E'] - r['Enorm']) for r in val if 'Enorm' in r] or [0.0]))
# GL-H plain-iteration control
it = [r for r in B1 if r.get('kind') == 'iter']
R['GLH_iteration'] = dict(n=len(it), outcomes=dict(Counter(str(r.get('fail')) for r in it)),
                          converged=[dict(point=f"{r['setting']} {r['point']}", model=r['model'], tanb_fixed=r['tanb_fixed'],
                                          **r['converged']) for r in it if r.get('converged')])
json.dump(G.clean(R), open(HERE / 'glhs_analysis.json', 'w'), indent=1)
for k in ('primary', 'B1_only', 'NB_only', 'secondary'):
    if k in R:
        print(k, json.dumps(G.clean(R[k])), flush=True)
print('survivor', json.dumps(G.clean({k: v for k, v in R['survivor'].items() if k != 'solutions'})), flush=True)
for s in R['survivor']['solutions']:
    print('  survivor-point SC solution', json.dumps(G.clean(s)), flush=True)
for x in R['survivor_reading_F08']:
    print('  F(0.8) reference state', json.dumps(G.clean(x)), flush=True)
print('  data masses at m_R (GeV)', json.dumps(G.clean(R['data_masses_at_mR_GeV'])), flush=True)
print('validation', R['validation'], flush=True)
print('GL-H iteration control', json.dumps(G.clean(R['GLH_iteration'])), flush=True)
for k, v in R['per_point'].items():
    print('  ', k, json.dumps(G.clean(v)), flush=True)

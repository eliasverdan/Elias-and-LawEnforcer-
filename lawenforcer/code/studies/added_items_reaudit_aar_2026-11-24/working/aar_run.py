"""Audit AA-R (PROTOCOL_AAR.txt): K1's limits (gljn4_eng.margin3: V0-V7 and the scale row) at stored solutions of
Check ST-E (mixing held) and Check IC (inert items), for the R-standing reading of class R.

Usage: py -3.11 aar_run.py <name> [<name> ...]
  control (run BEFORE the freeze; needs no witness): C1      (K1's own margin against GL-JN4's stored one)
  jobs (refuse to run without FREEZE_WITNESS_AAR.txt matching the protocol):
        E070 E080 E100 E110 E125 E140 KE03 KE3      Check ST-E's stored solutions (a, y, s, t84)
        O1 T2c T1b                                  Check IC's stored variants (their own directions)
Each job rebuilds the boundary from the stored solution, checks that margin3's V0 and M_WR/m_R equal the source
file's stored M_h with dK1 and k (1e-6 GeV, 1e-9), and stores the rows. Read-only imports of GL-JN4's engine, in
Check IC's path order. Writes only to working/out/ (AAR_*.json). No results are kept in this file.
"""
import hashlib, json, pathlib, sys, time
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
MARK = b'----- marker: everything above this line is frozen -----'
J1 = NOTES / 'gl_joint_nt_2026-11-10'; J2 = NOTES / 'gl_joint_nt2_2026-11-11'
J3 = NOTES / 'gl_joint_nt3_2026-11-11'; J4 = NOTES / 'gl_joint_nt4_2026-11-11'
GLMF = NOTES / 'gl_mechanisms_2026-11-06'
STE = NOTES / 'sigma_tie_st_2026-11-24' / 'working' / 'out'
IC = NOTES / 'inertness_checks_ic_2026-11-23' / 'working' / 'out'
for p in (J1 / 'working' / 'referee_gljn', J1 / 'gljn', J2 / 'gljn2', J2 / 'working' / 'referee_gljn2',
          J3 / 'working' / 'referee_gljn3', GLMF / 'glhe', J4 / 'gljn4'):
    sys.path.insert(0, str(p))
import numpy as np
import glhe_lib as HE
R = HE.make_HR('191')
import gljn4_common as C4
import gljn4_eng as E4
EN = E4.EN; NN = HE.NN
OUT = HERE / 'out'; OUT.mkdir(exist_ok=True)
SRC4 = [84, 85, 86, 93]
STE_JOBS = ('E070', 'E080', 'E100', 'E110', 'E125', 'E140', 'KE03', 'KE3')
IC_JOBS = ('O1', 'T2c', 'T1b')


def log(*a):
    print(time.strftime('%H:%M:%S', time.gmtime()), *a, flush=True)


def prefix():
    w = HERE.parent / 'FREEZE_WITNESS_AAR.txt'; pr = HERE.parent / 'PROTOCOL_AAR.txt'
    if not (w.exists() and pr.exists()):
        return None
    b = pr.read_bytes(); h = hashlib.sha256(b[:b.index(MARK)]).hexdigest()
    assert h in w.read_text(encoding='utf-8'), 'PROTOCOL_AAR changed'
    return h


K1 = C4.load(J4 / 'gljn4' / 'out' / 'S2_c1_it1.json')
FIN = E4._base_of(K1['final_boundary']); F_IN = [float(x) for x in K1['f_in']]
A = EN.point_A(R); SIG = A['sig']


def provenance():
    out = {}
    for m in list(sys.modules.values()):
        f = getattr(m, '__file__', None)
        if f and str(NOTES.parent) in str(pathlib.Path(f).resolve()):
            q = pathlib.Path(f).resolve()
            out[str(q.relative_to(NOTES.parent)).replace('\\', '/')] = hashlib.sha256(q.read_bytes()).hexdigest()
    return out


def src108(b4):
    v = np.zeros(HE.KTOT - NN)
    for j, x in zip(SRC4, b4):
        v[j - NN] = float(x)
    return v.tolist()


def build(name):
    """(lambda_N, boundary, stored M_h with dK1, stored k, source file)."""
    fb = dict(FIN); fb['p'] = dict(FIN['p']); fb['retuned'] = []
    if name == 'C1':
        return 1.0, fb, float(K1['final']['Mh_dK1']), float(K1['final']['MWR_over_mR']), 'S2_c1_it1.json'
    if name in STE_JOBS:
        f = STE / f'STE_{name}.json'; d = json.loads(f.read_text(encoding='utf-8'))
        sp = d['spec']; bd = d['boundary']
        fb['p'] = dict(pF=float(sp['pF']), q=float(sp['pS']) / float(sp['pF']), sAF=1.0, sAS=1.0, sFS=1.0)
        fb.update(t84=float(bd['t84']), sign=1.0, completed=True, a=float(bd['a']), y=float(bd['y']), s=float(bd['s']))
        return float(sp['lA']), fb, float(d['Mh_dK1']), float(d['k']), str(f.relative_to(NOTES)).replace('\\', '/')
    f = IC / f'IC_{name}.json'; d = json.loads(f.read_text(encoding='utf-8'))
    bd = d['boundary']
    fb.update(bhat_src=src108(bd['bhat_src4']), sign=float(bd['sign']), t84=1.0, a=float(bd['a']), y=float(bd['y']),
              s=float(bd['s']))
    return 1.0, fb, float(d['Mh_dK1']), float(d['k']), str(f.relative_to(NOTES)).replace('\\', '/')


def run(name):
    f = OUT / f'AAR_{name}.json'
    if f.exists():
        log(f'{f.name} exists'); return
    pre = prefix()
    assert name == 'C1' or pre is not None, 'jobs need the freeze witness'
    t0 = time.time()
    EN.restore_setting(); EN.set_majorana(F_IN); HE.LN = 1.0
    out = dict(name=name, prefix=pre, utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
               code=hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())
    try:
        lA, fb, mh0, k0, src = build(name)
        HE.LN = float(lA)
        m = json.loads(json.dumps(E4.margin3(R, fb, SIG, log, v47=('V4', 'V5', 'V6', 'V7'), do_scale=True),
                                  default=float))
        V = m['V']; row = [q['Mh_B_mu'] for q in m['scale']]
        out.update(src=src, lA=lA, boundary=dict(a=fb['a'], y=fb['y'], s=fb['s'], t84=fb.get('t84', 1.0),
                                                 sign=fb.get('sign', 1.0), p=fb['p']),
                   margin=m, V={k: V[k].get('Mh') for k in V},
                   scale_B_mu=[(q['x'], q['Mh_B_mu']) for q in m['scale']],
                   scale_B_held=[(q['x'], q['Mh_B_held']) for q in m['scale']],
                   dV0=abs(V['V0']['Mh'] - mh0), dk=abs(m['k'] - k0), stored_Mh_dK1=mh0, stored_k=k0,
                   N3R=bool(m.get('N3R')), N3R_inner=bool(m.get('N3R_inner')), N3R_outer=bool(m.get('N3R_outer')),
                   N3R_defined=bool(m.get('N3R_defined')),
                   ROW_IN=bool(all(C4.in_window(x, C4.MH_WINDOW) for x in row)))
        out['SAME_POINT'] = bool(out['dV0'] <= 1e-6 and out['dk'] <= 1e-9)
        out['STANDING_ROWS'] = bool(out['SAME_POINT'] and out['N3R'] and out['ROW_IN'])
        if name == 'C1':
            st = json.loads((J4 / 'gljn4' / 'out' / 'M_c1_it1.json').read_text(encoding='utf-8'))
            dV = {k: abs(V[k]['Mh'] - st['V'][k]['Mh']) for k in ('V0', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6', 'V7')}
            dS = [abs(a['Mh_B_mu'] - b['Mh_B_mu']) for a, b in zip(m['scale'], st['scale'])]
            out.update(dV=dV, dScale=dS, PASS=bool(max(dV.values()) <= 1e-6 and max(dS) <= 1e-6
                                                   and out['N3R'] == bool(st.get('N3R')) and out['STANDING_ROWS']))
    except Exception as e:
        import traceback
        out['error'] = repr(e); out['traceback'] = traceback.format_exc()
        log('ERROR', repr(e))
    finally:
        EN.restore_setting(); HE.LN = 1.0
    out['sec'] = round(time.time() - t0, 1)
    out['provenance'] = provenance()
    C4.dump(f, out)
    log(f"=== {name}: same point {out.get('SAME_POINT')} N3R {out.get('N3R')} row inside {out.get('ROW_IN')} "
        f"STANDING_ROWS {out.get('STANDING_ROWS')} PASS {out.get('PASS')} [{out['sec']} s]")


for nm in sys.argv[1:]:
    run(nm)

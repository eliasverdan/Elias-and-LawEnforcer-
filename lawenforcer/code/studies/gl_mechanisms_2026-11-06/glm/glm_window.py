"""GL-M C2/C3/C4 (protocol working/GLM_PROTOCOL.txt s.3): windows with Sigma inside the norm and the boost step at each
scenario-A point's M_b, at the strong limit lambda_N = 1e4.
Usage: python glm_window.py <SET> <worker> <nworkers>   -> glm_window_<SET>_w<worker>.jsonl (one JSON line per job;
resumes: jobs already in the file are skipped).
Sets:
  D  decisive: class-N Sigma points P_A (S1s = S2s), P_B (S3s), P_C (S4s) x 27 Majorana cases x F(0.5); one loop;
     windows at mu* and 2 mu*; for the five representative cases also lambda_N = 1e3 at both edges (P5).
  V  V-2L: the same jobs with two-loop PS gauge terms (C4 (i), (v)).
  F  fits: class-N points x 5 representative cases x F(0.7), F(0.8), F'(0.5).
  T  thresholds: c in {-3.1, -1.9, +3.5, 0} x (P_A, and S3s/S4s recomputed for that c) x 5 cases x F(0.5).
  B  the record's B2 points S1 (= S2), S3, S4 with the class-N step x 5 cases x F(0.5).
  C  W5's frozen form: M_WR at Lambda_b = Lambda_* of S1s, S2s, S3s, S4s (class N) x 27 cases x F(0.5), one and two
     loops, mu* and 2 mu*."""
import sys, math, json, hashlib, pathlib, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
PROTO = HERE.parent / 'working' / 'GLM_PROTOCOL.txt'
WIT = HERE.parent / 'working' / 'GLM_FREEZE_WITNESS.txt'
_b = PROTO.read_bytes(); _mk = b'----- marker: everything above this line is frozen -----'
H = hashlib.sha256(_b[:_b.index(_mk) + len(_mk)]).hexdigest()
assert H in WIT.read_text(encoding='utf-8'), 'GLM protocol prefix does not match the freeze witness'
import glm_rg as G

SET, WK, NW = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
SC = json.load(open(HERE / 'glm_scales_output.json'))
assert SC['protocol_sha256'] == H
LTOP = 1.0e17
LN = 1.0e4
FITS = {'F0.5': G.gr.fit_F(0.5), 'F0.7': G.gr.fit_F(0.7), 'F0.8': G.gr.fit_F(0.8), "F'0.5": G.gr.fit_Fp(0.5)}


def classN_points():
    pts = [dict(name='P_A', defs='S1s=S2s', M_b=SC['S1s']['M_b'], f=SC['S1s']['f'], c=G.C_CLASSN)]
    for nm, key in (('P_B', 'S3s'), ('P_C', 'S4s')):
        for i, r in enumerate(SC['N3'][f'{key}|c={G.C_CLASSN}']['roots']):
            pts.append(dict(name=nm + (f'.{i}' if i else ''), defs=key, M_b=r['M_b'], f=r['f'], c=G.C_CLASSN))
    return pts


def jobs_for(SET):
    J = []
    if SET in ('D', 'V'):
        for p in classN_points():
            for case in G.CASES27:
                J.append(dict(p, case=case, fit='F0.5', loops=2 if SET == 'V' else 1, conv=(case in G.REP5)))
    elif SET == 'F':
        for p in classN_points():
            for case in G.REP5:
                for fit in ('F0.7', 'F0.8', "F'0.5"):
                    J.append(dict(p, case=case, fit=fit, loops=1, conv=False))
    elif SET == 'T':
        for c in (-3.1, -1.9, G.C_COMPACT, 0.0):
            pts = [dict(name='P_A', defs='S1s=S2s', M_b=SC['S1s']['M_b'], f=SC['S1s']['f'], c=c)]
            for nm, key in (('P_B', 'S3s'), ('P_C', 'S4s')):
                for i, r in enumerate(SC['N3'][f'{key}|c={c}']['roots']):
                    pts.append(dict(name=nm + (f'.{i}' if i else ''), defs=key, M_b=r['M_b'], f=r['f'], c=c))
            for p in pts:
                for case in G.REP5:
                    J.append(dict(p, case=case, fit='F0.5', loops=1, conv=False))
    elif SET == 'B':
        for nm, v in SC['B2_points'].items():
            for case in G.REP5:
                J.append(dict(name='B2_' + nm, defs=nm, M_b=v['M_b'], f=v['f'], c=G.C_CLASSN, case=case, fit='F0.5',
                              loops=1, conv=False))
    elif SET == 'C':
        pts = [('S1s', SC['S1s']['M_b'], SC['S1s']['f'], SC['S1s']['Lambda_star']),
               ('S2s', SC['S2s']['M_b'], SC['S2s']['f'], SC['S2s']['Lambda_star'])]
        for key in ('S3s', 'S4s'):
            for i, r in enumerate(SC['N3'][f'{key}|c={G.C_CLASSN}']['roots']):
                pts.append((key + (f'.{i}' if i else ''), r['M_b'], r['f'], r['Lambda']))
        for nm, Mb, f, Lam in pts:
            for case in G.CASES27:
                for loops in (1, 2):
                    J.append(dict(name=nm, M_b=Mb, f=f, c=G.C_CLASSN, Lambda_star=Lam, case=case, fit='F0.5',
                                  loops=loops))
    else:
        raise SystemExit('unknown set')
    return J


def key_of(j):
    return json.dumps([j['name'], j.get('defs'), j['c'], j['case'], j['fit'], j['loops'], j.get('Lambda_star')])


S = G.GLM('sigma')
fout = HERE / f'glm_window_{SET}_w{WK}.jsonl'
done = set()
if fout.exists():
    for l in open(fout, encoding='utf-8'):
        try:
            done.add(json.loads(l)['key'])
        except (json.JSONDecodeError, KeyError):
            pass
out = open(fout, 'a', encoding='utf-8')
J = jobs_for(SET)
T0 = time.time()
print(f'set {SET}: {len(J)} jobs; worker {WK}/{NW}; protocol {H[:12]}...', flush=True)
for jn, j in enumerate(J):
    if jn % NW != WK or key_of(j) in done:
        continue
    t0 = time.time()
    fm, pat = j['case']
    fam = G.fam_for(fm, pat, FITS[j['fit']], S.names)
    su = S.run_up_thr(fam, LTOP, Mb=j['M_b'], db=j['c'] * G.T_IDX, loops=j['loops'])
    rec = dict(key=key_of(j), set=SET, protocol_sha256=H, **{k: v for k, v in j.items()},
               admissible=su.admissible, t_top=math.exp(su.t_top), maxcoupling=su.maxcoupling)
    gMb, famMb = S.couplings(su, min(max(j['M_b'], G.MR), math.exp(su.t_top)))
    rec['g_at_Mb'] = [gMb['4'], gMb['L'], gMb['R']]
    if SET == 'C':
        r = S.point(su, j['Lambda_star'], LN) if j['Lambda_star'] <= math.exp(su.t_top) else dict(error='above up-run')
        rec['point'] = {k: v for k, v in r.items() if k != 'cs'}
        m = r.get('MWR')
        rec['in_band'] = {str(k): bool(G.BAND[0] <= v <= G.BAND[1]) for k, v in m.items()} if m else None
        rec['sec'] = round(time.time() - t0, 1)
        out.write(json.dumps(rec, default=float) + '\n'); out.flush()
        print(f"C {j['name']} loops {j['loops']} {j['case']}: Lambda_* {j['Lambda_star']:.4e}, M_WR "
              f"{(m[1.0] / G.MR if m else float('nan')):.4f} m_R (2mu* {(m[2.0] / G.MR if m else float('nan')):.4f}); "
              f"cross {r.get('cross')}; {rec['sec']} s", flush=True)
        continue
    # D2: the readings (sets B, F, T) need only the mu* window; sets D and V also give the 2 mu* window (C4 (ii), (v))
    W = S.window(su, lN=LN, lo=1.0e14, hi=3.0e16, ngrid=13, mufacs=(1.0, 2.0) if SET in ('D', 'V') else (1.0,))
    rec['window'] = W
    words = {}
    for fac, wv in W['per_mu'].items():
        words[str(fac)] = G.compare(wv.get('L_lo'), wv.get('L_hi'), j['f'])
    rec['word'] = words
    if j.get('conv'):
        cv = {}
        wv = W['per_mu'][1.0]
        if isinstance(wv.get('L_lo'), float) and isinstance(wv.get('L_hi'), float):
            for nm, Lb in (('lo', wv['L_lo'] * math.exp(max(W.get('x_edge_offset', 2e-4), 0.01))), ('hi', wv['L_hi'])):
                a = S.point(su, Lb, 1e4); b = S.point(su, Lb, 1e3)
                if a.get('MWR') and b.get('MWR'):
                    cv[nm] = a['MWR'][1.0] / b['MWR'][1.0] - 1
                else:
                    cv[nm] = None
        rec['conv_1e4_1e3'] = cv
    rec['sec'] = round(time.time() - t0, 1)
    out.write(json.dumps(rec, default=float) + '\n'); out.flush()
    w1 = W['per_mu'][1.0]
    f = j['f']
    def fmt(x): return f'{x:.4e}' if isinstance(x, float) else str(x)
    w2 = W['per_mu'].get(2.0, {})
    print(f"{SET} {j['name']} c {j['c']:+.2f} loops {j['loops']} {j['case']} {j['fit']}: window "
          f"[{fmt(w1.get('L_lo'))}, {fmt(w1.get('L_hi'))}] (2mu*: hi {fmt(w2.get('L_hi'))}); "
          f"R [{1.357 * f:.4e}, {2.507 * f:.4e}] -> {words['1.0']} (2mu* {words.get('2.0')}); "
          f"conv {rec.get('conv_1e4_1e3')}; {rec['sec']} s", flush=True)
print(f'set {SET} worker {WK} done in {time.time() - T0:.0f} s', flush=True)

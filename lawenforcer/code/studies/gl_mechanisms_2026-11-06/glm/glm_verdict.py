"""GL-M verdict (protocol working/GLM_PROTOCOL.txt s.4): applies the frozen rules to the outputs of glm_scales.py,
glm_window.py (sets D, V, F, T, B, C) and glm_flat.py; prints the tables; writes glm_verdict_output.json.
It computes nothing new."""
import sys, math, json, hashlib, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
PROTO = HERE.parent / 'working' / 'GLM_PROTOCOL.txt'
WIT = HERE.parent / 'working' / 'GLM_FREEZE_WITNESS.txt'
_b = PROTO.read_bytes(); _mk = b'----- marker: everything above this line is frozen -----'
H = hashlib.sha256(_b[:_b.index(_mk) + len(_mk)]).hexdigest()
assert H in WIT.read_text(encoding='utf-8'), 'GLM protocol prefix does not match the freeze witness'
import glm_rg as G

MR = G.MR
ORDER = {'MEETS': 3, 'MARGINAL': 2, 'MISS-BELOW': 1, 'MISS-ABOVE': 1, 'NO-WINDOW': 0}
SC = json.load(open(HERE / 'glm_scales_output.json'))


def load(SET):
    recs = []
    for f in sorted(HERE.glob(f'glm_window_{SET}_w*.jsonl')):
        for l in open(f, encoding='utf-8'):
            try:
                recs.append(json.loads(l))
            except json.JSONDecodeError:
                pass
    return recs


def flat_status():
    st = {}
    for f in sorted(HERE.glob('glm_flat_w*.jsonl')):
        for l in open(f, encoding='utf-8'):
            r = json.loads(l)
            st.setdefault(r['name'], []).append(r)
    return st


FLAT = flat_status()


def dir_fails(name):
    return any(r.get('flat_first') is False for r in FLAT.get(name, []))


def best(words):
    if not words:
        return None
    top = max(ORDER[w] for w in words)
    cands = sorted({w for w in words if ORDER[w] == top})
    return cands[0] if len(cands) == 1 else 'MISS (mixed: ' + ', '.join(cands) + ')'


def edges(r, mu='1.0'):
    w = r['window']['per_mu'][mu]
    return w.get('L_lo'), w.get('L_hi')


def per_point(recs, mu='1.0', apply_dir=True):
    pts = {}
    for r in recs:
        nm = r['name']
        wd = r['word'][mu]
        if apply_dir and dir_fails(nm):
            wd = 'NO-WINDOW'
        pts.setdefault(nm, dict(M_b=r['M_b'], f=r['f'], c=r['c'], defs=r.get('defs'), words={}, rows=[]))
        pts[nm]['words'][tuple(r['case']) + (r['fit'],)] = wd
        lo, hi = edges(r, mu)
        pts[nm]['rows'].append((tuple(r['case']), r['fit'], lo, hi, wd))
    for nm, p in pts.items():
        ws = list(p['words'].values())
        p['word'] = best(ws)
        p['counts'] = {k: ws.count(k) for k in ORDER if ws.count(k)}
    return pts


def fmt(x):
    return f'{x:.4e}' if isinstance(x, float) else str(x)


def show(title, pts):
    print(f'\n== {title}')
    for nm in sorted(pts):
        p = pts[nm]
        f = p['f']; a, b = 1.357 * f, 2.507 * f
        los = [lo for _, _, lo, hi, _ in p['rows'] if isinstance(lo, float)]
        his = [hi for _, _, lo, hi, _ in p['rows'] if isinstance(hi, float)]
        rng = f'[{min(los):.4e} .. {max(los):.4e}] to [{min(his):.4e} .. {max(his):.4e}]' if los and his else 'n/a'
        miss = ''
        if his and max(his) < a:
            miss = f'; MISS-BELOW factor 1.357f/max L_hi = {a / max(his):.3f}'
        if los and min(los) > b:
            miss = f'; above R: min L_lo/(2.507f) = {min(los) / b:.3f}, /(3.545f) = {min(los) / (3.545 * f):.3f}'
        print(f"{nm} ({p.get('defs')}, c {p['c']:+.2f}): M_b {p['M_b']:.4e} ({p['M_b'] / MR:.3f} m_R), f {f:.4e}, "
              f"R [{a:.4e}, {b:.4e}], Rs [{1.919 * f:.4e}, {3.545 * f:.4e}]")
        print(f"    windows: L_lo {rng}{miss}")
        print(f"    word: {p['word']}; counts {p['counts']}; direction fails: {dir_fails(nm)}")
        p['miss_note'] = miss


OUT = dict(protocol_sha256=H)
# ---------------- points (M-1)
print('M-1 points (class N): S1s = S2s:', fmt(SC['S1s']['M_b']), 'f', fmt(SC['S1s']['f']))
for key in ('S3s', 'S4s'):
    print(f"   {key}: roots", [fmt(r['M_b']) for r in SC['N3'][f'{key}|c={G.C_CLASSN}']['roots']] or 'NO-POINT')
existing = ['P_A'] + [nm for nm, key in (('P_B', 'S3s'), ('P_C', 'S4s')) if SC['N3'][f'{key}|c={G.C_CLASSN}']['roots']]
OUT['existing_points'] = existing

# ---------------- decisive (D)
D = load('D')
PD = per_point(D, '1.0')
show('DECISIVE (set D, class N, F(0.5), lambda_N = 1e4, mu*)', PD)
conv = [abs(v) for r in D for v in (r.get('conv_1e4_1e3') or {}).values() if v is not None]
print(f"\nP5 convergence |M(1e4)/M(1e3) - 1| at the window edges (five cases x points): max {max(conv) if conv else None}"
      f" over {len(conv)} values; missing {sum(1 for r in D for v in (r.get('conv_1e4_1e3') or {}).values() if v is None)}")
OUT['P5_max_conv'] = max(conv) if conv else None


def overall(pts):
    names = {}
    for nm in pts:
        base = nm.split('.')[0]
        names.setdefault(base, []).append(pts[nm]['word'])
    meets = {b: any(w == 'MEETS' for w in ws) for b, ws in names.items()}
    ex = [b for b in ('P_A', 'P_B', 'P_C') if b in existing]
    nmeet = sum(1 for b in ex if meets.get(b))
    if nmeet == 0:
        return 'COINCIDENCE-FAILS', meets
    if nmeet == len(ex):
        return 'ALL-MEET', meets
    return 'PARTIAL', meets


ov, meets = overall(PD)
V = load('V')
PV1 = per_point(V, '1.0'); PD2 = per_point(D, '2.0'); PV2 = per_point(V, '2.0')
show('C4 (i) V-2L, mu*', PV1); show('C4 (ii) one loop, 2 mu*', PD2); show('C4 (v) V-2L, 2 mu*', PV2)
ovs = {k: overall(p)[0] for k, p in (('(i)', PV1), ('(ii)', PD2), ('(v)', PV2))}
robust = all(v == ov for v in ovs.values())
final = {'COINCIDENCE-FAILS': 'COINCIDENCE-FAILS', 'PARTIAL': 'PARTIAL',
         'ALL-MEET': 'COINCIDENCE-HOLDS' if robust else 'PARTIAL'}[ov]
marg = [nm for nm, p in PD.items() if p['word'] == 'MARGINAL']
print(f"\nOVERALL (frozen rules): baseline {ov} -> {final}; variants {ovs}; ROBUST {robust}; MARGINAL points {marg}")
OUT['decisive'] = {nm: dict(word=p['word'], counts=p['counts'], M_b=p['M_b'], f=p['f'], miss=p.get('miss_note'))
                   for nm, p in PD.items()}
OUT['overall'] = dict(baseline=ov, variants=ovs, robust=robust, final=final, marginal=marg)

# ---------------- variants: fits, thresholds, B2 points
for SET, title in (('F', 'fits F(0.7), F(0.8), F\'(0.5), five cases, class N'),
                   ('T', 'threshold variants (points recomputed), five cases, F(0.5)'),
                   ('B', "the record's B2 points with the class-N step, five cases, F(0.5)")):
    R = load(SET)
    if not R:
        print(f'\n== {title}: no records'); continue
    if SET == 'T':
        for c in sorted({r['c'] for r in R}):
            P = per_point([r for r in R if r['c'] == c], '1.0', apply_dir=False)
            show(f'{title}: c = {c:+.2f}', P)
            OUT[f'T_c={c}'] = {nm: dict(word=p['word'], counts=p['counts'], M_b=p['M_b'], f=p['f']) for nm, p in P.items()}
    elif SET == 'F':
        for fit in sorted({r['fit'] for r in R}):
            P = per_point([r for r in R if r['fit'] == fit], '1.0')
            show(f'{title}: {fit}', P)
            OUT[f'F_{fit}'] = {nm: dict(word=p['word'], counts=p['counts']) for nm, p in P.items()}
    else:
        P = per_point(R, '1.0', apply_dir=False)
        show(title, P)
        OUT['B2'] = {nm: dict(word=p['word'], counts=p['counts'], M_b=p['M_b'], f=p['f']) for nm, p in P.items()}

# ---------------- W5's frozen form (set C)
Cr = load('C')
if Cr:
    print("\n== W5's frozen form: M_WR at Lambda_b = Lambda_* (lambda_N = 1e4)")
    res = {}
    for loops in (1, 2):
        for mu in ('1.0', '2.0'):
            per = {}
            for r in [x for x in Cr if x['loops'] == loops]:
                inb = (r.get('in_band') or {}).get(mu, False)
                per.setdefault(tuple(r['case']), {})[r['name']] = bool(inb)
            words = {}
            for case, d in per.items():
                n = sum(d.values())
                words[case] = 'COVERS' if n == len(d) else ('OVERLAPS' if n else 'MISSES')
            bw = max(words.values(), key=lambda w: {'COVERS': 2, 'OVERLAPS': 1, 'MISSES': 0}[w])
            res[f'loops{loops}|mu{mu}'] = dict(best=bw, counts={k: list(words.values()).count(k) for k in
                                                                ('COVERS', 'OVERLAPS', 'MISSES')})
            print(f"   loops {loops}, mu factor {mu}: best per-case word {bw}; counts {res[f'loops{loops}|mu{mu}']['counts']}")
    for nm in sorted({r['name'] for r in Cr}):
        ms = [r['point']['MWR']['1.0'] / MR for r in Cr if r['name'] == nm and r['loops'] == 1 and r['point'].get('MWR')]
        nocross = sum(1 for r in Cr if r['name'] == nm and r['loops'] == 1 and not r['point'].get('cross'))
        lam = [r['Lambda_star'] for r in Cr if r['name'] == nm][0]
        print(f"   {nm}: Lambda_* {lam:.4e}: M_WR/m_R (one loop, mu*) {min(ms) if ms else None} .. {max(ms) if ms else None};"
              f" no crossing above m_R in {nocross} cases")
    b = res['loops1|mu1.0']['best']
    rob = all(v['best'] == b for k, v in res.items() if k in ('loops2|mu1.0', 'loops1|mu2.0', 'loops2|mu2.0'))
    w5w = {'COVERS': 'COINCIDENCE-HOLDS' if rob else 'COVERS but FRAGILE', 'OVERLAPS': 'PARTIAL',
           'MISSES': 'COINCIDENCE-FAILS'}[b]
    print(f"   W5's frozen form: {b} -> {w5w} (robust {rob})")
    OUT['W5_form'] = dict(res, word=w5w, robust=rob)

json.dump(OUT, open(HERE / 'glm_verdict_output.json', 'w'), indent=1, default=str)
print('\nverdict written', flush=True)

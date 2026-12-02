"""Referee BV, static checks (no engine): read-only.
 1. PROTOCOL_BV prefix sha256 against FREEZE_WITNESS_BV.
 2. bv_lib's functions against computation CB's cb_run (AST, docstrings stripped); bv_flow against cb_beta2 / cb_v3
    (source text with the hs argument normalised).
 3. The label and Q2-Q4 re-scored from the out/*.json with my own code.
 4. Derived numbers quoted in NOTE.md (spreads, ratios, scalon masses, (b) vacua, linearised (b) shift, r2 shifts,
    K^2/B, da0/dln mu, x = 4 profile).
Writes only referee_bv/ref_bv_static_output.txt (stdout redirect) and referee_bv/out_static.json."""
import ast
import hashlib
import json
import math
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent            # .../working/referee_bv
W = HERE.parent                                           # .../working
BV = W.parent
NOTES = BV.parent
CBW = NOTES / 'scalon_stiffness_two_loop_2026-11-22' / 'working'
OUT = W / 'out'
WIN = (122.2, 128.2)
res = {}

# 1. protocol hash
MARK = b'----- marker: everything above this line is frozen -----'
b = (BV / 'PROTOCOL_BV.txt').read_bytes()
h = hashlib.sha256(b[:b.index(MARK)]).hexdigest()
wit = (BV / 'FREEZE_WITNESS_BV.txt').read_text(encoding='utf-8')
ncr = b.count(bytes([13]))
print(f'1. protocol prefix sha256 {h}; in witness: {h in wit}; CR bytes {ncr}')
res['protocol_hash_ok'] = h in wit


# 2. AST comparison
def funcs(path):
    tree = ast.parse(pathlib.Path(path).read_text(encoding='utf-8'))
    out = {}
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            n2 = node
            if n2.body and isinstance(n2.body[0], ast.Expr) and isinstance(getattr(n2.body[0], 'value', None), ast.Constant) \
                    and isinstance(n2.body[0].value.value, str):
                n2.body = n2.body[1:]
            out[node.name] = ast.dump(n2, include_attributes=False)
        elif isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            out[node.targets[0].id] = ast.dump(node.value, include_attributes=False)
    return out


fb = funcs(W / 'bv_lib.py')
fc = funcs(CBW / 'cb_run.py')
cmp = {}
for name in ('Vc', 'set_vacuum', 'd2h', 'vacuum_and_tuning_1', 'NoVacuum', 'vac_fit', 'SCAN', 'scan_vacuum',
             'vacuum_and_tuning_2', 'TS', 'formula_b', 'one_loop', '_CACHE'):
    cmp[name] = (name in fb and name in fc and fb[name] == fc[name])
print('2a. bv_lib vs cb_run (AST identical, docstrings stripped): ' + ', '.join(f'{k} {v}' for k, v in cmp.items()))
# one_loop: show the textual difference
src_b = (W / 'bv_lib.py').read_text(encoding='utf-8')
src_c = (CBW / 'cb_run.py').read_text(encoding='utf-8')


def seg(src, name):
    i = src.index(f'def {name}(')
    j = src.find('\ndef ', i + 1)
    k = src.find('\nclass ', i + 1)
    ends = [e for e in (j, k) if e > 0]
    return src[i:min(ends) if ends else len(src)]


import difflib   # noqa: E402
d = list(difflib.unified_diff(seg(src_c, 'one_loop').splitlines(), seg(src_b, 'one_loop').splitlines(), lineterm='', n=0))
print('    one_loop diff (cb_run -> bv_lib):')
for line in d:
    print('      ' + line)
res['ast_identical'] = cmp

# bv_flow vs cb_beta2 / cb_v3: normalise 'hs, ' argument and module prefixes
src_f = (W / 'bv_flow.py').read_text(encoding='utf-8')
src_2 = (CBW / 'cb_beta2.py').read_text(encoding='utf-8')
src_3 = (CBW / 'cb_v3.py').read_text(encoding='utf-8')


def body(src, name):
    s = seg(src, name)
    lines = s.splitlines()
    # drop the def line and docstring lines
    out = []
    in_doc = False
    for ln in lines[1:]:
        t = ln.strip()
        if t.startswith('"""'):
            if not (t.count('"""') == 2 and len(t) > 3):
                in_doc = not in_doc
            continue
        if in_doc:
            continue
        out.append(ln.rstrip())
    return out


for nm, src_ref in (('flow', src_2), ('V1_full', src_2), ('strM4', src_3)):
    a_ = body(src_f, nm); b_ = body(src_ref, nm)
    # normalise: bv_flow defines S/C locally from hs
    a_ = [x for x in a_ if x.strip() not in ('S = hs.S; C = hs.C',)]
    dd = [x for x in difflib.unified_diff(b_, a_, lineterm='', n=0) if not x.startswith(('---', '+++', '@@'))]
    print(f'2b. bv_flow.{nm} vs CB: {"identical body" if not dd else "differences:"}')
    for x in dd:
        print('      ' + x)

# 3. re-scoring
def load(n):
    f = OUT / n
    return json.loads(f.read_text(encoding='utf-8')) if f.exists() else None


def inw(m):
    return m is not None and WIN[0] <= m <= WIN[1]


score = {}
for cand in (1, 2):
    run = load(f'bv_run_K{cand}.json'); bt = load(f'bv_btreat_K{cand}.json')
    rows = {round(r['x'], 6): r for r in run['scales']}
    brows = {round(r['x'], 6): r for r in bt['rows']}
    r1 = rows[1.0]
    one1 = r1['one']['Mh']; two1 = r1['two'].get('Mh'); vac1 = r1['two'].get('vacuum')
    b05 = brows[0.5]; b2 = brows[2.0]
    if not (inw(one1) and vac1 and inw(two1)):
        lab = 'BV-FAILS'
    elif b05['vacuum'] and b2['vacuum'] and inw(b05['Mh_b']) and inw(b2['Mh_b']):
        lab = 'BV-HOLDS'
    else:
        lab = 'BV-SHIFTS'
    lamA = {x: rows[x]['two'].get('lam') for x in rows}
    lamB = {0.5: b05['lam_b'], 1.0: r1['two']['lam'], 2.0: b2['lam_b']}
    lam1 = {x: rows[x]['one']['lam'] for x in rows}
    mh = lambda d: {x: d[x] for x in d}
    sp = lambda d, xs: max(d[x] for x in xs) - min(d[x] for x in xs)
    xs3 = (0.5, 1.0, 2.0)
    MhA = {x: rows[x]['two'].get('Mh') for x in rows}
    MhB = {0.5: b05['Mh_b'], 1.0: r1['two']['Mh'], 2.0: b2['Mh_b']}
    Mh1 = {x: rows[x]['one']['Mh'] for x in rows}
    MhR = {x: rows[x]['record']['Mh_B_mu'] for x in rows}
    s = dict(label=lab, x1=dict(one=one1, two=two1, vac=vac1), b05=b05['Mh_b'], b2=b2['Mh_b'],
             spread_lam=dict(one=sp(lam1, xs3), a=sp(lamA, xs3), b=sp(lamB, xs3)),
             spread_Mh=dict(record_Bmu=sp(MhR, xs3), one=sp(Mh1, xs3), a=sp(MhA, xs3), b=sp(MhB, xs3)),
             Q2=r1['one']['lam'] - r1['record']['lam_B_held'], Q2_Bmu=r1['one']['lam'] - r1['record']['lam_B_mu'],
             Q3=r1['size_at_one_loop_vacuum']['V2_over_V1'], Q4=[bool(rows[x]['two'].get('vacuum')) for x in sorted(rows)],
             cb_two_scale=dict(a=abs(lamA[2.0] - lamA[1.0]), b=abs(lamB[2.0] - lamB[1.0])),
             margin_low=min(MhB[x] for x in xs3) - WIN[0], margin_low_a=min(MhA[x] for x in xs3) - WIN[0])
    # B, v, scalon mass
    sc = {}
    for x in sorted(rows):
        r = rows[x]; mu = r['mu']
        o = r['one']; t = r['two']
        e = dict(B1=o['B_eff'], v1=o['s0'] * mu, ms1=math.sqrt(8 * o['B_eff']) * o['s0'] * mu)
        if t.get('vacuum'):
            e.update(B2=t['B_eff'], v2=t['s0'] * mu, ms2=math.sqrt(8 * t['B_eff']) * t['s0'] * mu,
                     dB=t['B_eff'] / o['B_eff'] - 1, vr=t['s0'] / o['s0'],
                     V2_at_2loop_vac=t.get('V2_at_vacuum'))
        if x in (0.5, 2.0):
            bb = brows[x]
            e.update(Bb=bb['B'], vb=bb['s0'] * mu, msb=math.sqrt(8 * bb['B']) * bb['s0'] * mu)
        elif x == 1.0:
            e.update(Bb=t['B_eff'], vb=t['s0'] * mu, msb=math.sqrt(8 * t['B_eff']) * t['s0'] * mu)
        sc[x] = e
    s['per_scale'] = sc
    rng = lambda key: (min(sc[x][key] for x in xs3), max(sc[x][key] for x in xs3))
    s['ranges'] = {k: rng(k) for k in ('B1', 'B2', 'Bb', 'v1', 'v2', 'vb', 'ms1', 'ms2', 'msb')}
    score[f'K{cand}'] = s
    print(f'3. K{cand}: label {lab}; x=1 one {one1:.4f} two {two1:.4f}; (b) x=0.5 {b05["Mh_b"]:.4f}, x=2 {b2["Mh_b"]:.4f}; '
          f'lowest (b) margin {s["margin_low"]:.3f} GeV, (a) {s["margin_low_a"]:.3f}')
    print(f'   lambda spreads (0.5-2): one {s["spread_lam"]["one"]:.5f}  (a) {s["spread_lam"]["a"]:.5f}  (b) {s["spread_lam"]["b"]:.5f}; '
          f'M_h spreads: record B(mu) {s["spread_Mh"]["record_Bmu"]:.3f}, one {s["spread_Mh"]["one"]:.3f}, (a) {s["spread_Mh"]["a"]:.3f}, (b) {s["spread_Mh"]["b"]:.3f}')
    print(f'   Q2 {s["Q2"]:+.6f} (vs B(mu) {s["Q2_Bmu"]:+.6f}); Q3 {s["Q3"]:+.3e}; Q4 {s["Q4"]}; CB two-scale (x=1,2) spreads (a) {s["cb_two_scale"]["a"]:.5f} (b) {s["cb_two_scale"]["b"]:.5f}')
    for x in sorted(sc):
        e = sc[x]
        print(f'   x {x}: B1 {e["B1"]:.6f}' + (f' B2 {e["B2"]:.6f} ({100 * e["dB"]:+.1f} %) vac ratio {e["vr"]:.4f}' if 'B2' in e else '')
              + (f' Bb {e["Bb"]:.6f}' if 'Bb' in e else '') + f'; v1 {e["v1"]:.4e}' + (f' v2 {e["v2"]:.4e}' if 'v2' in e else '')
              + (f' vb {e["vb"]:.4e}' if 'vb' in e else '') + f'; m_scalon 1 {e["ms1"]:.4e}' + (f' 2 {e["ms2"]:.4e}' if 'ms2' in e else '')
              + (f' b {e["msb"]:.4e}' if 'msb' in e else '') + (f'; V2 at 2-loop vac {e["V2_at_2loop_vac"]:+.4e}' if e.get('V2_at_2loop_vac') is not None else ''))
    for k, (lo, hi) in s['ranges'].items():
        print(f'   range over x = 0.5-2 of {k}: {lo:.5g} - {hi:.5g} (ratio {hi / lo:.3f})')
res['score'] = score

# 4. derived numbers
bt1 = load('bv_btreat_K1.json'); e4 = load('bv_btreat_K1_ext4.json'); run1 = load('bv_run_K1.json')
b2c = bt1['stage1']['beta2_plane']; b4c = e4['stage1']['beta2_plane']
L2, L4 = math.log(2), math.log(4)
print('4. extraction coefficients x_ext=2: ' + ', '.join(f'{k} {b2c[k]:+.4e}' for k in ('s4', 's3h', 's2h2', 'sh3', 'h4'))
      + f'; resid {bt1["stage1"]["fit_resid_rel"]:.2e}; n_used {bt1["stage1"]["n_used"]}; tachyon-free {bt1["stage1"]["tachyon_free"]}')
print('   x_ext=4: ' + ', '.join(f'{k} {b4c[k]:+.4e}' for k in ('s4', 's3h', 's2h2', 'sh3', 'h4'))
      + f'; resid {e4["stage1"]["fit_resid_rel"]:.2e}; ratios ' + ', '.join(f'{k} {b4c[k] / b2c[k]:.3f}' for k in ('s4', 's2h2', 'h4')))
beta0 = {k: 2 * b2c[k] - b4c[k] for k in ('s4', 's2h2', 'h4')}
slope = {k: (b4c[k] - b2c[k]) / (L4 - L2) for k in ('s4', 's2h2', 'h4')}
print('   linear extrapolation of beta2 to m_R: ' + ', '.join(f'{k} {beta0[k]:+.4e}' for k in beta0)
      + '; slope per e-fold ' + ', '.join(f'{k} {slope[k]:+.4e}' for k in slope))
for x in (0.5, 2.0):
    Lx = math.log(x)
    r0 = {k: b2c[k] * Lx for k in beta0}; r1 = {k: b4c[k] * Lx for k in beta0}
    r2 = {k: beta0[k] * Lx + slope[k] * Lx * Lx / 2 for k in beta0}
    r3 = {k: beta0[k] * Lx for k in beta0}
    print(f'   x {x}: shifts r0 ' + ', '.join(f'{v:+.3e}' for v in r0.values()) + ' | r1 ' + ', '.join(f'{v:+.3e}' for v in r1.values())
          + ' | r2 ' + ', '.join(f'{v:+.3e}' for v in r2.values()) + ' | (not computed) beta2(m_R) ln x ' + ', '.join(f'{v:+.3e}' for v in r3.values()))
# linearised (b) shift at the (a) vacuum (cb_beta2 stage 2 form) vs the full one
rows1 = {round(r['x'], 6): r for r in run1['scales']}
brw = {round(r['x'], 6): r for r in bt1['rows']}
for x in (0.5, 2.0):
    t = rows1[x]['two']; Lg = math.log(x)
    Da, Db, Dc = b2c['s4'] * Lg, b2c['s2h2'] * Lg, b2c['h4'] * Lg
    K, B = t['K_eff'], t['B_eff']
    lin = 4 * (Dc - 2 * K * Db / (4 * B) + K * K * Da / (4 * B * B))
    full = brw[x]['lam_b'] - t['lam']
    print(f'   x {x}: (b) shift linearised at the (a) vacuum {lin:+.5f}; full {full:+.5f}; (a) two-loop correction over one loop '
          f'{t["lam"] - rows1[x]["one"]["lam"]:+.5f}')
# K^2/B at x = 1 (record numbers) and da0/dln mu
rec1 = rows1[1.0]['record']
print(f'   K^2/B at x=1: tree K, B held {rec1["K"] ** 2 / rec1["B_held"]:.4f}; (K+dK1)^2/B held {(rec1["K"] + rec1["dK1"]) ** 2 / rec1["B_held"]:.4f}; '
      f'K_eff^2/B_eff (direct 1-loop) {rows1[1.0]["one"]["K_eff"] ** 2 / rows1[1.0]["one"]["B_eff"]:.4f}')
a0_1 = rows1[1.0]['record']['lD']; a0_2 = rows1[2.0]['record']['lD']
print(f'   a0(m_R) {a0_1:+.4e}, a0(2 m_R) {a0_2:+.4e}: da0/dln mu {(a0_2 - a0_1) / L2:.4f}; 2 B_held {2 * rec1["B_held"]:.4f}; '
      f'zero crossing at x = {math.exp(-a0_1 / ((a0_2 - a0_1) / L2)):.4f}')
# the record's formula vs direct pieces at x = 1
o1 = rows1[1.0]['one']
print(f'   x=1 pieces: K+dK1 {rec1["K"] + rec1["dK1"]:.6f} vs K_eff {o1["K_eff"]:.6f}; Lh+dl1/4 {rec1["Lh"] + rec1["dl_1loop"] / 4:.6f} vs Lam_eff '
      f'{o1["Lam_eff"]:.6f}; B held {rec1["B_held"]:.6f} / B(mu) {rec1["B_mu"]:.6f} vs B_eff {o1["B_eff"]:.6f}')
lam_rebuilt = 4 * (o1['Lam_eff'] - (rec1['K'] + rec1['dK1']) ** 2 / (4 * o1['B_eff'])) + rec1['dl_tree']
print(f'   direct lambda with the record K+dK1 and Lh+dl1 but B_eff: {4 * ((rec1["Lh"] + rec1["dl_1loop"] / 4) - (rec1["K"] + rec1["dK1"]) ** 2 / (4 * o1["B_eff"])) + rec1["dl_tree"]:+.6f} '
      f'(record B held {rec1["lam_B_held"]:+.6f}, direct {o1["lam"]:+.6f})')
# x = 4 profile
for cand in (1, 2):
    run = load(f'bv_run_K{cand}.json')
    r4 = [r for r in run['scales'] if abs(r['x'] - 4.0) < 1e-9][0]
    reason = r4['two']['reason']
    i = reason.index(': [') + 2
    try:
        prof = json.loads(reason[i:])
        V = [p['V'] for p in prof]
        mono = all(V[k + 1] > V[k] for k in range(len(V) - 1))
        print(f'   K{cand} x=4 scan: {len(prof)} points, V from {V[0]:+.3e} (s/s1 {prof[0]["s_over"]}) to {V[-1]:+.3e}; monotonic rise {mono}')
    except Exception as exc:   # truncated reason string
        print(f'   K{cand} x=4 scan: profile string truncated in the json ({len(reason)} chars): {exc}')
    sz = r4['size_at_one_loop_vacuum']
    print(f'   K{cand} x=4 at the one-loop vacuum: V0 {sz["V0"]:+.4e} V1 {sz["V1"]:+.4e} V0+V1 {sz["V0"] + sz["V1"]:+.4e} V2 {sz["V2"]:+.4e}')
for cand in (1, 2):
    bt = load(f'bv_btreat_K{cand}.json')
    r4 = [r for r in bt['rows'] if abs(r['x'] - 4.0) < 1e-9][0]
    reason = r4.get('reason', '')
    try:
        prof = json.loads(reason[reason.index(': [') + 2:])
        V = [p['V'] for p in prof]
        print(f'   K{cand} (b) x=4 scan: {len(prof)} points; V {V[0]:+.3e} -> {V[-1]:+.3e}; monotonic rise '
              f'{all(V[k + 1] > V[k] for k in range(len(V) - 1))}')
    except Exception as exc:
        print(f'   K{cand} (b) x=4 scan: profile not parsed ({exc})')
# readings
for x in (0.5, 2.0):
    rd = load(f'bv_btreat_readings_K1_x{x:g}.json')['readings']
    lams = {k: v['lam'] for k, v in rd.items()}; mhs = {k: v['Mh'] for k, v in rd.items()}
    print(f'   readings x {x}: ' + ', '.join(f'{k} {lams[k]:+.6f} ({mhs[k]:.3f})' for k in lams)
          + f'; spread {max(lams.values()) - min(lams.values()):.5f} in lambda, {max(mhs.values()) - min(mhs.values()):.3f} GeV; '
          f'(a) {rows1[x]["two"]["lam"]:+.6f}')
# 5. the |V0 + V1| ratio at the one-loop vacuum, and the protocol-intended reading (beta2 at m_R, first order) estimated by
#    a linear response through the three computed readings (two parameters: the s^4 shift and the s^2h^2 shift, the h^4
#    shift folded in at its ratio to s^2h^2 in each reading; an estimate, not a run)
for x in sorted(rows1):
    z = rows1[x]['size_at_one_loop_vacuum']
    print(f'5. x {x}: V0 {z["V0"]:+.4e} V1 {z["V1"]:+.4e} V2 {z["V2"]:+.4e}: V2/V1 {z["V2"] / z["V1"]:+.4f}, '
          f'V2/|V0+V1| {z["V2"] / abs(z["V0"] + z["V1"]):+.4f}')
print(f'   R(s^4)/a0: x_ext=2 {b2c["s4"] / rows1[2.0]["record"]["lD"]:.6f}, x_ext=4 {b4c["s4"] / rows1[4.0]["record"]["lD"]:.6f}; '
      f'R(s2h2)/a2 and R(h4)/a4 from the plane coefficients in bv_btreat outputs: x_ext=2 '
      f'{b2c["s2h2"] / bt1["stage1"]["plane_v4"][2]:.4f}, {b2c["h4"] / bt1["stage1"]["plane_v4"][4]:.4f}; x_ext=4 '
      f'{b4c["s2h2"] / e4["stage1"]["plane_v4"][2]:.4f}, {b4c["h4"] / e4["stage1"]["plane_v4"][4]:.4f}')
prop0 = (b2c['s4'] / rows1[2.0]['record']['lD']) * rows1[1.0]['record']['lD']
print(f'   s^4 running at m_R if R(s^4) = k a0: {prop0:+.3e} per e-fold (linear-in-ln mu: {beta0["s4"]:+.3e})')
import numpy as _np   # noqa: E402
est = {}
for x in (0.5, 2.0):
    rd = load(f'bv_btreat_readings_K1_x{x:g}.json')
    la = rows1[x]['two']['lam']
    A = []; y = []
    for nm in ('r0', 'r1', 'r2'):
        sh = rd['readings'][nm]['shift']
        A.append([sh['s4'], sh['s2h2'] + sh['h4']]); y.append(rd['readings'][nm]['lam'] - la)
    A = _np.array(A); y = _np.array(y)
    co, *_ = _np.linalg.lstsq(A, y, rcond=None)
    fitres = float(_np.max(_np.abs(A @ co - y)))
    Lx = math.log(x)
    d3 = {k: beta0[k] * Lx for k in beta0}
    lam3 = la + co[0] * d3['s4'] + co[1] * (d3['s2h2'] + d3['h4'])
    mh = {nm: rd['readings'][nm]['Mh'] for nm in ('r0', 'r1', 'r2')}
    lam = {nm: rd['readings'][nm]['lam'] for nm in ('r0', 'r1', 'r2')}
    # local dM_h/dlambda from the two readings farthest apart
    slope = (mh['r1'] - mh['r2']) / (lam['r1'] - lam['r2'])
    Mh3 = mh['r2'] + slope * (lam3 - lam['r2'])
    est[x] = dict(coef=co.tolist(), fit_resid=fitres, lam=lam3, Mh=Mh3)
    print(f'   x {x}: response dlam = {co[0]:+.3f} D(s4) {co[1]:+.3f} D(s2h2 + h4) (max residual {fitres:.1e}); '
          f'beta2(m_R) ln x reading: lambda {lam3:+.6f}, M_h about {Mh3:.2f} GeV (dM_h/dlambda {slope:.0f} GeV)')
res['protocol_intended_estimate'] = est
(HERE / 'out_static.json').write_text(json.dumps(res, indent=1, default=str), encoding='utf-8')
print('done')

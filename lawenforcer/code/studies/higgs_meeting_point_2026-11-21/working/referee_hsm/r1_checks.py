"""Referee of Test HSM, script 1 (read-only checks; writes nothing but its stdout).

1. Freeze: sha256 of PROTOCOL_HSM.txt's bytes before the marker, of the whole file; bytes; CRLF count.
2. Copy fidelity: chain() and search() of hsm_run.py against glhs_run.py l.95-187 and l.218-289 (text diff after
   dropping comment-only lines and trailing comments).
3. Settings: the HSM 'setting' records against MP-SC's F:0.8 one-loop records and Check SO's t0* values.
4. Records: per setting, every solution with its S1 margin (from M4_eig and lam_h), sigma share, phi share of h,
   |E|, GW convention, M_WR / 4.518e13 and / mu_m, band, ORDER, two-field part, lambda(m_R), (iv); refine_fail records.
5. Family: the phi share of h at the family points with y > 0.85, and the passing points at f = 0.5681.
Usage (from this folder): py -3.11 r1_checks.py
"""
import difflib
import glob
import hashlib
import json
import math
import pathlib
import re
import sys

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
WK = HERE.parent                       # .../higgs_meeting_point_2026-11-21/working
TOP = WK.parent
NOTES = TOP.parent
GLHS = NOTES / 'gl_mechanisms_2026-11-06' / 'glhs'
MPSC = NOTES / 'meeting_point_sc_2026-11-21' / 'working'
SO = NOTES / 'second_observable_2026-11-21' / 'working'
MR = 4.518e13

print('=' * 100)
print('1. FREEZE')
data = (TOP / 'PROTOCOL_HSM.txt').read_bytes()
MARK = b'----- marker: everything above this line is frozen -----'
cut = data.index(MARK)
print(' prefix (before marker) sha256:', hashlib.sha256(data[:cut]).hexdigest())
print(' prefix (incl. marker)  sha256:', hashlib.sha256(data[:cut + len(MARK)]).hexdigest())
print(' whole file sha256            :', hashlib.sha256(data).hexdigest())
print(' bytes', len(data), 'CRLF', data.count(b'\r\n'), 'CR', data.count(b'\r'), 'bytes after marker line:',
      len(data) - cut - len(MARK))
wit = (WK / 'FREEZE_WITNESS_HSM.txt').read_text(encoding='utf-8')
print(' witness:\n   ' + wit.replace('\n', '\n   '))

print('=' * 100)
print('2. COPY FIDELITY')


def strip(lines):
    out = []
    for ln in lines:
        s = ln.rstrip('\n')
        if s.strip().startswith('#'):
            continue
        s = re.sub(r'\s+#.*$', '', s) if '#' in s and not s.strip().startswith(("'", '"')) else s
        if s.strip() == '':
            continue
        out.append(s.rstrip())
    return out


g = (GLHS / 'glhs_run.py').read_text(encoding='utf-8').split('\n')
h = (WK / 'hsm_run.py').read_text(encoding='utf-8').split('\n')
g_chain = g[94:187]          # l.95-187
g_search = g[217:289]        # l.218-289
print(' glhs l.95 :', g[94][:60]); print(' glhs l.187:', g[186][:60]); print(' glhs l.218:', g[217][:60])
print(' glhs l.289:', g[288][:60])


def block(lines, start_pat, stop_pat):
    i0 = next(i for i, l in enumerate(lines) if l.startswith(start_pat))
    i1 = next(i for i in range(i0 + 1, len(lines)) if lines[i].startswith(stop_pat))
    return lines[i0:i1], i0 + 1, i1


h_chain, a, b = block(h, 'def chain(', '# ----')
print(f' hsm chain: l.{a}-{b - 1}')
h_search, a, b = block(h, 'def search(', '# ----')
print(f' hsm search: l.{a}-{b - 1}')
for nm, A, B in (('chain', g_chain, h_chain), ('search', g_search, h_search)):
    d = list(difflib.unified_diff(strip(A), strip(B), 'glhs_run.py', 'hsm_run.py', n=0, lineterm=''))
    print(f' --- {nm}: {sum(1 for x in d if x.startswith("-") and not x.startswith("---"))} lines removed, '
          f'{sum(1 for x in d if x.startswith("+") and not x.startswith("+++"))} added (comments ignored)')
    for x in d:
        print('   ' + x)
# the module-level pieces the copied functions rely on
for pat in ('FORCE_SC', 'LN = ', 'FLAT = ', 'ev = G.Evaluator', 'hs = G.HS'):
    print(f' glhs_run: {[l.strip() for l in g if pat in l][:3]}')
    print(f' hsm_run : {[l.strip() for l in h if pat in l][:3]}')

print('=' * 100)
print('3. SETTINGS')
mp = []
for fn in sorted(glob.glob(str(MPSC / 'mpsc_points_w*.jsonl'))):
    for line in open(fn, encoding='utf-8'):
        q = json.loads(line); q['_file'] = pathlib.Path(fn).name; mp.append(q)
so_t0 = {}
for line in open(SO / 'so_analyze_run1_output.txt', encoding='utf-8'):
    m = re.match(r"\((\S+), '(\w)'\)\s+F:0\.8\s+([0-9.]+)", line.strip())
    if m:
        so_t0[m.group(2)] = float(m.group(3))
print(' Check SO t0* for F:0.8 (so_analyze_run1_output.txt):', so_t0)
for fn in sorted(glob.glob(str(WK / 'out' / '*_mpsc_t*.jsonl'))):
    recs = [json.loads(l) for l in open(fn, encoding='utf-8')]
    st = [r for r in recs if r['kind'] == 'setting'][0]
    fm, pat = st['case']
    cand = [q for q in mp if q['which'] == '1L' and q['fit'] == 'F:0.8' and abs(q['case'][0] - fm) < 1e-12
            and q['case'][1] == pat]
    q = cand[0]
    t0 = st['t0']
    lN_exp = 1e4 if t0 == 0 else 1.0 / (3.2423 * so_t0[pat])
    print(f" {st['setting']}: {len(cand)} MP-SC F:0.8 1L record(s) ({[c['_file'] for c in cand]}); "
          f"Lb/Lstar-1 {st['Lb'] / q['Lstar'] - 1:.1e}; mend/mu_m-1 {st['mend'] / q['mu_m'] - 1:.1e}; "
          f"mu_m/mR_own-1 {q['mu_m'] / q['mR_own'] - 1:.1e}; g4 {st['g0']['4'] - q['g4_match']:.1e}; "
          f"gL {st['g0']['L'] - q['gL_match']:.1e}; gR {st['g0']['R'] - q['gL_match']:.1e}; yt {st['yt'] - q['yt_match']:.1e}; "
          f"yb {st['yb']:.9f} ytau {st['ytau']:.9f}; t0 {t0} (SO {so_t0[pat] if t0 else 0}); lN {st['lN']:.6g} "
          f"(expected {lN_exp:.6g}); MP-SC rho_re {q['rho_re']:.4f}")
    # other fits' matching data at the same case (the NOTE says they differ by about 0.1 %)
    oth = [x for x in mp if x['which'] == '1L' and abs(x['case'][0] - fm) < 1e-12 and x['case'][1] == pat]
    for x in oth:
        print(f"     {x['fit']:7s} Lstar {x['Lstar']:.6e} ({x['Lstar'] / q['Lstar'] - 1:+.2e}) mu_m {x['mu_m']:.6e} "
              f"({x['mu_m'] / q['mu_m'] - 1:+.2e}) g4 {x['g4_match']:.6f} gL {x['gL_match']:.6f} yt {x['yt_match']:.6f}")

sys.path.insert(0, str(GLHS))
import glhs_lib as G   # noqa: E402  (read-only)
print(f' gls_rg: YB {G.YB!r} YTAU {G.YTAU!r} YT {G.YT!r} MR {G.MR!r} BAND {G.BAND!r} KQ {G.KQ!r} KL {G.KL!r}')
for lab in (0.5, 0.7, 0.8):
    F = G.gr.fit_F(lab)
    print(f'  fit_F({lab}): y {F["y"]:.6f} s {F["s"]:.6f}')

print('=' * 100)
print('4. RECORDS')


def s1_margin(r):
    eig = sorted(r['M4_eig']); lam = r['lam_h']
    # if h is the lowest, the margin is (second eigenvalue - lam_h); otherwise (lowest - lam_h) < 0
    if abs(eig[0] - lam) <= 1e-10 * max(1, abs(lam)) or lam <= eig[0] + 1e-12:
        return eig[1] - lam
    return eig[0] - lam


def phi_share(r):
    cb2 = 1 / (1 + r['tanb'] ** 2); sb2 = 1 - cb2
    u0 = r['u0']; d = r['d']
    return cb2 * u0[0] ** 2 + sb2 * d[0] ** 2


allsol = {}
for fn in sorted(glob.glob(str(WK / 'out' / '*_mpsc_t*.jsonl'))):
    name = pathlib.Path(fn).stem
    recs = [json.loads(l) for l in open(fn, encoding='utf-8')]
    st = [r for r in recs if r['kind'] == 'setting'][0]
    summ = [r for r in recs if r['kind'] == 'search'][0]
    print(f"--- {name}: nroots {summ['nroots']} nrefined {summ['nrefined']} nSC {summ['nSC']} nadm {summ['nadm']} "
          f"margins {summ['margins']} interp_err {{RG {summ['interp_errors']['RG']:.1e}, S1m {summ['interp_errors']['S1m']:.1e}, "
          f"E {summ['interp_errors']['E']:.1e}, n {summ['interp_errors']['n']}}} edge {summ['domain_edge_admissible']}")
    for r in recs:
        if r['kind'] == 'roots' and r['model'] == 'G':
            tbs = sorted(set(x['tb'] for x in r['roots']))
            nS1 = sum(1 for x in r['roots'] if x['S1'])
            big = [x for x in r['roots'] if x['tb'] > 1]
            print(f"   roots G sig {r['sig']:+d}: {len(r['roots'])} at tb {tbs}; interp S1 pass {nS1}; n_near {r['n_near']}; "
                  f"tb>1 roots: {[(x['tb'], round(x['y'], 4), round(x['s'], 4), x['S1'], round(x['S1_margin'], 5), round(x['E'], 4)) for x in big]}")
        if r['kind'] == 'roots' and r['model'] == 'P':
            print(f"   roots P sig {r['sig']:+d}: {r['roots']}")
        if r['kind'] == 'refine_fail':
            print(f"   REFINE_FAIL sig {r['sig']:+d} model {r['model']} tb {r.get('tb')} interp {r['interp'] if r['model'] == 'P' else (r['interp']['y'], r['interp']['s'], r['interp']['S1'], r['interp']['flag'])}")
    sols = [r for r in recs if r['kind'] == 'solution']
    allsol[name] = sols
    for r in sols:
        if not r.get('S4', True):
            print(f"   sol sig {r['sig']:+d} {r['model']} tb_grid {r['tb_grid']}: S4 fail"); continue
        gw = r['GW']; m = r.get('match') or {}
        mw = gw.get('MWR')
        print(f"   sol sig {r['sig']:+d} {r['model']} tbg {r['tb_grid']} tb {r['tanb']:.4g} y {r['y']:.5f} s {r['s']:.5f} "
              f"SC {int(r['self_consistent'])} S1 {int(r['S1'])} S3 {int(r['S3'])} RG {r['RG']:+.1e} RP {r['RP']:+.1e} "
              f"S1m {s1_margin(r):+.2e} |E| {r['Enorm']:.1e} sig_u {r['sigma_u']:.3f} phi_h {phi_share(r):.3f} "
              f"lam_h {r['lam_h']:.5f} | {gw['conv']} MWR/MR {(mw / MR) if mw else float('nan'):.4f} MWR/mu_m "
              f"{(mw / st['mend']) if mw else float('nan'):.4f} band {int(r['band'])} | "
              f"ORDER {(r.get('ORDER') or {}).get('ok')} 2f {m.get('two_field', float('nan')):+.4f} "
              f"Lh {m.get('Lam_h', float('nan')):.4f} K {m.get('K', float('nan')):.4f} lam_h/2 {r['lam_h'] / 2:.4f} "
              f"B {gw['B']:.5f} dmf {m.get('dl_mf', float('nan')):+.1e} d1l {m.get('dl_1loop', float('nan')):+.4f} "
              f"lam_mR {m.get('lam_mR', float('nan')):+.4f} Mh {m.get('Mh')} iv {(r.get('iv') or {}).get('Delta_iv_CW', float('nan')):+.4f} "
              f"adm {r['admissible'] if 'admissible' in r else None}")

print('--- GL-HS reference: 1e-05H_sc (B1_w1.jsonl) self-consistent solutions')
for fn in ('B1_w0.jsonl', 'B1_w1.jsonl'):
    for line in open(GLHS / 'out' / fn, encoding='utf-8'):
        r = json.loads(line)
        if r.get('kind') == 'solution' and r.get('self_consistent') and r['setting'].endswith('_sc'):
            gw = r['GW']; m = r.get('match') or {}
            print(f"   {r['setting']} {r['point']} sig {r['sig']:+d} {r['model']} tb {r['tanb']:.4g} y {r['y']:.5f} s {r['s']:.5f} "
                  f"S1m {s1_margin(r):+.2e} |E| {r['Enorm']:.1e} sig_u {r['sigma_u']:.3f} phi_h {phi_share(r):.3f} "
                  f"{gw['conv']} MWR/MR {gw['MWR'] / MR:.4f} 2f {m.get('two_field', float('nan')):+.4f} "
                  f"lam_mR {m.get('lam_mR', float('nan')):+.4f} iv {(r.get('iv') or {}).get('Delta_iv_CW', float('nan')):+.4f}")

print('=' * 100)
print('5. FAMILY READINGS')
for fn in sorted(glob.glob(str(WK / 'out' / '*_mpsc_t*.jsonl'))):
    name = pathlib.Path(fn).stem
    for line in open(fn, encoding='utf-8'):
        r = json.loads(line)
        if r['kind'] != 'family':
            continue
        pts = r['pts']
        def phis(p):
            tb = p['tanb']; cb2 = 1 / (1 + tb * tb); sb2 = 1 - cb2
            return cb2 * (1 - p['sigma_u']) + sb2 * (1 - p['sd'] ** 2)
        big = [p for p in pts if p['y'] > 0.85]
        ps = [phis(p) for p in big]
        pas = [p for p in pts if p['S1'] and p['E'] <= 0.01]
        print(f" {name} sig {r['sig']:+d}: stored pts {len(pts)} of {r['npts']}; y>0.85: {len(big)} pts, phi share of h "
              f"{(min(ps), max(ps)) if ps else None}; tb of those {(min(p['tanb'] for p in big), max(p['tanb'] for p in big)) if big else None}")
        if name.startswith('0.5681'):
            for p in pas:
                print(f"     passing (stored): tb {p['tanb']:.5f} y {p['y']:.4f} s {p['s']:.4f} S1m {p['S1_margin']:+.2e} |E| {p['E']:.1e} "
                      f"sig_u {p['sigma_u']:.3f} sd {p['sd']:+.3f}")
            print(f"     tanb_pass (all): {r['tanb_pass']}")

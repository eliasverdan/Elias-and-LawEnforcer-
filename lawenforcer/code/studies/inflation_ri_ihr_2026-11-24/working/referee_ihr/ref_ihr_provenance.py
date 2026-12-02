"""Referee IH-R: the freeze, the order of events, the provenance hashes, and the implementation re-scored from the JSONs.
Reads only; writes nothing but its stdout (redirected to out_ref/ref_ihr_provenance_output.txt).

 1. PROTOCOL_IHR.txt: prefix sha256 against the witness, CR bytes, bytes after the marker.
 2. UTC mtimes of the check's files and of the inputs it reads (Check LD, Check IH).
 3. Every provenance hash recorded in ihr_xi.json, ihr_sm.json and ihr_score.json against the files as they stand;
    ihr_sm.json's sha256 of ihr_xi.json; Check IH's code against IH's own recorded hashes.
 4. The inputs as copied into ihr_xi.json against Check LD's files (exact).
 5. Re-derivation from the JSON rows: xi_tree, the xi_dir intercepts (own least squares), delta_thr, xi_eff, IHR-C2,
    IHR-C3, the label and Q1-Q10 (own code, the frozen text of PROTOCOL_IHR s.3-s.5).
Usage: py -3.11 ref_ihr_provenance.py
"""
import sys
sys.dont_write_bytecode = True
import datetime   # noqa: E402
import hashlib   # noqa: E402
import json   # noqa: E402
import math   # noqa: E402
import pathlib   # noqa: E402
import re   # noqa: E402

sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
CK = W.parent
NOTES = CK.parent
IHW = NOTES / 'inflation_higgs_ih_2026-11-24' / 'working'
LDW = NOTES / 'light_direction_ld_2026-11-23' / 'working'
H_K1 = 1.3494e10 / 2


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def load(p):
    return json.loads(pathlib.Path(p).read_text(encoding='utf-8'))


def utc(p):
    st = pathlib.Path(p).stat()
    m = datetime.datetime.fromtimestamp(st.st_mtime, datetime.timezone.utc).strftime('%H:%M:%S.%f')[:-3]
    return m


print('=' * 100)
print('1. THE FREEZE')
b = (CK / 'PROTOCOL_IHR.txt').read_bytes()
MARK = b'----- marker: everything above this line is frozen -----'
i = b.index(MARK)
pre = hashlib.sha256(b[:i]).hexdigest()
wit = (CK / 'FREEZE_WITNESS_IHR.txt').read_text(encoding='utf-8')
print(f'witness: {wit.strip()}')
print(f'prefix sha256 recomputed: {pre}; in witness: {pre in wit}')
n_cr = b.count(bytes([13]))
tail = b[i + len(MARK):]
print(f'CR bytes in the protocol: {n_cr}; bytes after the marker: {len(b) - i - len(MARK)} '
      f'({tail!r}); marker count {b.count(MARK)}')
print(f'whole-file sha256 PROTOCOL_IHR.txt {sha(CK / "PROTOCOL_IHR.txt")}')

print('=' * 100)
print('2. UTC MTIMES (24 Nov unless stated)')
files = sorted([p for p in CK.rglob('*') if p.is_file() and 'referee_ihr' not in p.parts], key=lambda p: p.stat().st_mtime)
for p in files:
    print(f'  {utc(p)}  {p.stat().st_size:8d}  {p.relative_to(CK)}')
print(' inputs:')
for p in [LDW / 'out' / f'ld_ri_k{k}.json' for k in ('0.5', '1', '2')] + [LDW / 'out' / 'ld_dir.json',
          IHW / 'ih_x.py', IHW / 'ih_common.py', IHW / 'ih_sm_lib.py', IHW / 'out' / 'ih_xi.json',
          IHW / 'out' / 'ih_sm.json', CK.parent / 'inflation_higgs_ih_2026-11-24' / 'DISPOSITIONS_IH.txt']:
    st = p.stat()
    d = datetime.datetime.fromtimestamp(st.st_mtime, datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S')
    print(f'  {d}  {p.relative_to(NOTES)}')

print('=' * 100)
print('3. PROVENANCE HASHES')
XI = load(W / 'out' / 'ihr_xi.json')
SM = load(W / 'out' / 'ihr_sm.json')
SC = load(W / 'out' / 'ihr_score.json')
bad = 0
n = 0
for rel, h in XI['provenance'].items():
    p = (NOTES / rel) if '/' in rel else (W / rel)
    ok = p.exists() and sha(p) == h
    n += 1
    bad += (not ok)
    if not ok:
        print(f'  MISMATCH ihr_xi.json: {rel}')
print(f'  ihr_xi.json: {n} module hashes, mismatches {bad}')
mp = {'ihr_sm.py': W / 'ihr_sm.py', 'ihr_common.py': W / 'ihr_common.py', 'ih_sm_lib.py': IHW / 'ih_sm_lib.py',
      'ih_common.py': IHW / 'ih_common.py'}
for k, h in SM['provenance'].items():
    print(f'  ihr_sm.json {k}: {"match" if sha(mp[k]) == h else "MISMATCH"}')
print(f'  ihr_sm.json ihr_xi_sha256: {"match" if sha(W / "out" / "ihr_xi.json") == SM["ihr_xi_sha256"] else "MISMATCH"}')
ms = {'ihr_score.py': W / 'ihr_score.py', 'ihr_common.py': W / 'ihr_common.py', 'ihr_xi.json': W / 'out' / 'ihr_xi.json',
      'ihr_sm.json': W / 'out' / 'ihr_sm.json'}
for k, h in SC['provenance'].items():
    print(f'  ihr_score.json {k}: {"match" if sha(ms[k]) == h else "MISMATCH"}')
# Check IH's code: against Check IH's own recorded provenance
IXJ = load(IHW / 'out' / 'ih_xi.json')
ISJ = load(IHW / 'out' / 'ih_sm.json')
for nm, p in (('ih_x.py', IHW / 'ih_x.py'), ('ih_common.py', IHW / 'ih_common.py'), ('ih_sm_lib.py', IHW / 'ih_sm_lib.py')):
    rec = []
    for src, J in (('ih_xi.json', IXJ), ('ih_sm.json', ISJ)):
        pv = J.get('provenance', {})
        for kk, vv in pv.items():
            if kk.endswith(nm) and isinstance(vv, str):
                rec.append((src, kk, vv == sha(p)))
    print(f'  Check IH {nm}: now {sha(p)[:16]}...; IH-recorded: {rec}')
for nm in ('ld_x.py', 'ld_common.py'):
    print(f'  Check LD {nm}: {sha(LDW / nm)}')

print('=' * 100)
print('4. THE INPUTS AS COPIED')
LDD = load(LDW / 'out' / 'ld_dir.json')['ri']
for k in ('0.5', '1', '2'):
    F = load(LDW / 'out' / f'ld_ri_k{k}.json')['F']
    e = XI['k'][k]
    same_F = all(e['F'][q] == float(F[q]) for q in ('tau', 'lam', 'Mh', 'K', 'B', 's0', 'mt2'))
    same_x = e['F']['x'] == math.exp(float(F['tau']))
    p = LDD[k]
    same_p = (e['point']['x'] == float(p['x']) and e['point']['s0'] == float(p['s0']) and e['point']['mt2'] == float(p['mt2'])
              and e['point']['tau_vac'] == float(p['tau_vac']))
    print(f'  k = {k}: F block copied exactly: {same_F} (x = e^tau: {same_x}); RI point copied exactly: {same_p}; '
          f'ln x_k - F tau = {math.log(p["x"]) - float(F["tau"]):+.3e}; F vacuum {F["vacuum"]}, clamped {F.get("clamped")}')
    print(f'        F: s0 {F["s0"]:.8f}, tau {F["tau"]:+.6f}, m_t^2 {F["mt2"]:+.8f}, K {F["K"]:.8e}, B {F["B"]:.8e}, '
          f'K/2B {F["K"] / (2 * F["B"]):.6f}, lam {F["lam"]:+.8f}, M_h {F["Mh"]:.4f}')
    print(f'        RI point (ld_dir ri): x {p["x"]:.6f}, s0 {p["s0"]:.8f}, m_t^2 {p["mt2"]:+.8f}; keys {sorted(p.keys())}')

print('=' * 100)
print('5. RE-DERIVED FROM THE JSON ROWS')


def lsq(rows):
    # own least squares for xi = a + b H^2 (closed form)
    xs = [r['H'] ** 2 for r in rows]
    ys = [r['xi'] for r in rows]
    nn = len(xs)
    mx = sum(xs) / nn
    my = sum(ys) / nn
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    bb = sxy / sxx
    return my - bb * mx, bb


lab_pass = {}
for k in ('0.5', '1', '2'):
    e = XI['k'][k]
    F = e['F']
    xt = (1 - F['K'] / (2 * F['B'])) / 6
    a0, s0_ = lsq(e['direct_no_thr']['rows'])
    a1, s1_ = lsq(e['direct_thr']['rows'])
    # each row's xi = m2 / (12 H^2)
    rowchk = max(abs(r['xi'] - r['m2'] / (12 * r['H'] ** 2)) for r in e['direct_no_thr']['rows'] + e['direct_thr']['rows'])
    dthr = a1 - a0
    last = e['align'][-1]
    conv = last['ds'] < 1e-9 and (last['dr'] != 'inf' and float(last['dr']) < 1e-9)
    lv = e['levels']
    c3_four = (lv[3] - lv[0]) < 1e-8 * (lv[4] - lv[3])
    kb = e['k2b_X']
    tol = max(1e-3 * abs(kb['xi_formula']), 2e-5)
    fdiff = a0 - kb['xi_formula']
    print(f'  k = {k}: xi_tree {xt:+.10f} (JSON {e["xi_tree"]:+.10f}); xi_dir none {a0:+.10f} (JSON '
          f'{e["direct_no_thr"]["xi_dir"]:+.10f}), thr {a1:+.10f} (JSON {e["direct_thr"]["xi_dir"]:+.10f}); row xi check '
          f'{rowchk:.1e}')
    print(f'          delta_thr {dthr:+.10f} (JSON {e["delta_thr"]:+.10f}); xi_eff {xt + dthr:+.10f} (JSON '
          f'{e["xi_eff"]:+.10f}); X K/2B {kb["K2B"]:.6f} = K {kb["K"]:.6e} / 2B {kb["B"]:.6e}: '
          f'{kb["K"] / (2 * kb["B"]):.6f}; B = ms2/(8 s0^2): {kb["ms2"] / (8 * e["s0"] ** 2):.6e}')
    print(f'          C3: converged {conv} in {len(e["align"])} rounds (last ds {last["ds"]:.1e}, dr {last["dr"]}); '
          f'four-fold {c3_four} (spread {lv[3] - lv[0]:.1e}, gap {lv[4] - lv[3]:.4e}); formula diff {fdiff:+.2e} '
          f'(tol {tol:.1e}) {abs(fdiff) <= tol}; X vacuum s0 {e["s0"]:.6f} vs RI point {e["point"]["s0"]:.6f} '
          f'(moved {e["s0"] - e["point"]["s0"]:+.4f}); m_t^2 {e["mt2"]:+.6f} vs {e["point"]["mt2"]:+.6f}')
    s = SM['k'][k]
    c2 = s['C2']
    print(f'          C2: M_h {c2["Mh"]:.9f} vs F {c2["Mh_F"]:.9f} (diff {c2["dMh"]:.1e}); K/2B used '
          f'{1 - 6 * e["xi_tree"]:.15f} vs F {F["K"] / (2 * F["B"]):.15f}')
    Hm = s['H_max']
    p = Hm is not None and Hm >= H_K1
    lab_pass[k] = p
    print(f'          SM: mu_m {s["mu_m"]:.6e} (= x m_R? x {s["x_m"]:.6f}), xi_eff used {s["xi_eff"]:+.8f} (= xi side: '
          f'{s["xi_eff"] == e["xi_eff"]}), H_max {Hm:.6e}, ratio {Hm / H_K1:.6f} (JSON {s["ratio"]:.6f}), '
          f'H_max/H_cl {Hm / s["H_cl"]:.4f}, passes {p} (JSON {s["passes"]}); flags {s["flags"]}, monotonic {s["monotonic"]}')
    rd = s['readings']
    print('          readings: ' + '; '.join(f'{nm} {v["ratio"]:.4f}' for nm, v in rd.items() if 'ratio' in v)
          + f'; M_h,req {rd["Mh_req"].get("Mh_req")} (lam_req {rd["Mh_req"].get("lam_req")}); margin M_h - M_h,req '
          f'{s["Mh"] - rd["Mh_req"]["Mh_req"]:+.4f} GeV')
    print(f'          B(H_K1) {s["at_H_K1"]["B"]} ({s["at_H_K1"]["kind"]}), h_min {s["at_H_K1"]["h_min"]}, h_bar '
          f'{s["at_H_K1"]["h_bar"]}; Lambda_I {s["Lambda_I"]:.4e}, Lambda_eff {s["Lambda_eff"]:.4e}, xi(1e10) '
          f'{s["xi_1e10"]:+.6f}')

ctrl = dict(C1=SM['C1']['PASS'], C2=all(SM['k'][k]['C2']['PASS'] for k in ('0.5', '1', '2')),
            C3=all(XI['k'][k]['C3']['PASS'] for k in ('0.5', '1', '2')))
IHSM = load(IHW / 'out' / 'ih_sm.json')
print(f'  C1: H_max {SM["C1"]["H_max"]!r} vs Check IH central {IHSM["cases"]["central"]["H_max"]!r} '
      f'(target in protocol 3.1478848e9); rel {SM["C1"]["rel"]}')
if all(lab_pass.values()):
    lab = 'IHR-HOLDS'
elif lab_pass['1']:
    lab = 'IHR-MARGINAL'
else:
    lab = 'IHR-FAILS'
print(f'  controls {ctrl}; own label {lab} (JSON {SC["label"]})')
x1 = SM['k']['1']
wi = {nm: x1['readings'][nm]['ratio'] for nm in ('Mt_lo', 'Mt_hi', 'als_lo', 'als_hi')}
Q = dict(Q1=all(ctrl.values()), Q2=-0.060 <= XI['k']['1']['xi_eff'] <= -0.040,
         Q3=(-0.035 <= XI['k']['0.5']['delta_thr'] <= -0.020 and -0.015 <= XI['k']['1']['delta_thr'] <= -0.008
             and -0.004 <= XI['k']['2']['delta_thr'] <= -0.001),
         Q4=lab_pass['1'], Q5=not lab_pass['0.5'], Q6=lab_pass['2'], Q7=lab,
         Q8=1.2 <= x1['H_max'] / H_K1 <= 2.5, Q9=all(v >= 1 for v in wi.values()))
print(f'  own scores: {Q}')
print(f'  JSON scores: { {k: v["verdict"] for k, v in SC["predictions"].items()} }')

print('=' * 100)
print('6. RUN LOGS AGAINST THE JSONS (numbers printed in the logs)')
xl = (W / 'ihr_xi_run1_output.txt').read_text(encoding='utf-8')
for m in re.finditer(r'delta_thr ([-+0-9.e]+); xi_tree \(F\) ([-+0-9.]+); xi_eff ([-+0-9.]+)', xl):
    print(f'  ihr_xi log: delta_thr {m.group(1)}, xi_tree {m.group(2)}, xi_eff {m.group(3)}')
sl = (W / 'ihr_sm_run1_output.txt').read_text(encoding='utf-8')
for m in re.finditer(r'H_max ([0-9.e+]+) \(([0-9.]+) H_K1\), H_cl ([0-9.e+]+)', sl):
    print(f'  ihr_sm log: H_max {m.group(1)} ({m.group(2)} H_K1), H_cl {m.group(3)}')
print('  stderr files: ' + ', '.join(f'{p.name} {p.stat().st_size} B' for p in sorted(W.glob('*_stderr.txt'))))
print('done')

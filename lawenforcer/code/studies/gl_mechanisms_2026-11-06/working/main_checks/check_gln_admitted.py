"""Main-session check of the GL-N referee's MUST-FIX (working/referee_gln.txt, item 1), with the record's own code.

Claim: the frozen comparison range [4.8e13, 1.88e14] GeV is a superset read-out. Its light part holds only Test BAU
run 1's vt < 0 passes, which Test BAU-S's card F excludes by sign. Every pass the record still admits (vt > 0) at the
best-fit angles has M_3 >= 8.89e13 GeV, above every in-band M_3 (at most 8.07e13 GeV).

Independent of the referee's scripts: the strict predicate is the record's own bau_common.passes. bau_common cannot be
imported here (its vendored numpy is built for Python 3.12), so the source text of its passes and _rk functions and of
its ETA_OBS, ETA_FLOOR, R_THR and TUNE assignments is read with ast from SR/scripts/bau_common.py and executed as it
stands. Each job's count is compared with the count the record froze in its summary. Nothing is written outside this
file's output.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import ast
import sys
import json
import types
import pathlib

SR = pathlib.Path(str(_REPO / "code"))
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')

_src = (SR / 'scripts' / 'bau_common.py').read_text(encoding='utf-8')
_tree = ast.parse(_src)
_keep = []
for node in _tree.body:
    if isinstance(node, ast.FunctionDef) and node.name in ('passes', '_rk'):
        _keep.append(node)
    elif isinstance(node, ast.Assign):
        names = {t.id for t in node.targets if isinstance(t, ast.Name)}
        names |= {e.id for t in node.targets if isinstance(t, ast.Tuple) for e in t.elts if isinstance(e, ast.Name)}
        if names & {'ETA_OBS', 'ETA_FLOOR', 'R_THR', 'TUNE'}:
            _keep.append(node)
bc = types.SimpleNamespace()
_ns = {}
exec(compile(ast.Module(body=_keep, type_ignores=[]), 'bau_common.py (extract)', 'exec'), _ns)
for _k in ('passes', 'R_THR', 'TUNE'):
    setattr(bc, _k, _ns[_k])
print("extracted from bau_common.py:", [ast.get_source_segment(_src, n).splitlines()[0] for n in _keep])
RES = SR / 'results'
G_R = 0.540755
INBAND_MAX = 0.5681 * 7.681e13 / G_R          # GL-N's largest in-band M_3 (f_max 0.5681 at M_WR = 1.7 m_R)
print(f"bau_common.R_THR = {bc.R_THR:.6f}, TUNE = {bc.TUNE}; in-band M_3 max = {INBAND_MAX:.4e} GeV")


def vt_of(e):
    return e['sgn'] * e['avt'] if ('sgn' in e and 'avt' in e) else e['vt']


def strict(exact):
    out = []
    for e in exact:
        p, g = bc.passes(e)
        if p and g:
            out.append(e)
    return out


def show(label, block):
    ex = block['exact']
    st = strict(ex)
    frozen = block.get('summary', {}).get('n_passing_strict')
    pos = sorted(max(e['M']) for e in st if vt_of(e) > 0)
    neg = sorted(max(e['M']) for e in st if vt_of(e) < 0)
    fmt = lambda xs: (f"[{xs[0]:.4e}, {xs[-1]:.4e}] (n={len(xs)})" if xs else "none")
    print(f"{label:28s} strict {len(st):3d} (frozen {frozen}) | vt>0 {fmt(pos)} | vt<0 {fmt(neg)}")
    return pos, neg


run = json.load(open(RES / 'bau_run_run1.json'))
print("\nTest BAU run 1 (pinned angles):")
admitted_best = []
excluded = []
for card in ('T0-P(real)|H1', 'T0-P(real)|H2'):
    pos, neg = show(card, run['cards'][card])
    admitted_best += pos
    excluded += neg

sign = json.load(open(RES / 'bau_sign_run_run1.json'))
print("\nTest BAU-S run 1 (P_F rule):")
free_angle = []
for job in sorted(sign['jobs']):
    pos, neg = show(job, sign['jobs'][job])
    if job.startswith('V3') or job.startswith('V4'):
        free_angle += pos
    else:
        admitted_best += pos
    if neg:
        print("   NOTE: vt < 0 strict passes inside Test BAU-S job", job)

print("\nTest BAU-S card F on Test BAU run 1's strict passes (row level):")
for key, blk in sign['card_F'].items():
    rows = blk.get('rows', [])
    neg = [r for r in rows if r.get('vt', 0) < 0]
    verd = {}
    for r in neg:
        v = r.get('verdict') or r.get('pf', {}).get('verdict') or r.get('status')
        verd[str(v)] = verd.get(str(v), 0) + 1
    print(f"  {key:22s} rows {len(rows):3d}, vt<0 rows {len(neg):3d}, their verdicts {verd}; block verdicts "
          f"{blk.get('verdicts')}")

print("\nSummary:")
print(f"  lightest admitted (vt > 0) strict pass at the pinned angles: {min(admitted_best):.4e} GeV")
print(f"  lightest vt < 0 strict pass (Test BAU run 1):                {min(excluded):.4e} GeV")
if free_angle:
    print(f"  lightest vt > 0 strict pass with angles free (V3-S/V4-S):     {min(free_angle):.4e} GeV")
print(f"  in-band M_3 max (GL-N):                                       {INBAND_MAX:.4e} GeV")
print(f"  admitted best-fit floor above the in-band maximum: {min(admitted_best) > INBAND_MAX}")

print("\nTest BAU-D (P_F rule, delta grid, theta_23 free; results/bau_delta_run_run1_checkpoint.jsonl):")
jobs = [json.loads(l) for l in open(RES / 'bau_delta_run_run1_checkpoint.jsonl', encoding='utf-8')]
mism_sum = mism_extra = 0
light = {'H1': [], 'H2': []}
nrule = 0
skipped = [jb.get('idx') for jb in jobs if 'res' not in jb]
jobs = [jb for jb in jobs if 'res' in jb]
print(f"  checkpoint lines without results (skipped): {len(skipped)} {skipped[:10]}")
for jb in jobs:
    ex = jb['res']['exact']
    st = strict(ex)
    if st and any(vt_of(e) < 0 for e in st):
        print("   NOTE: vt < 0 strict pass in job", jb['idx'])
    if jb['summary'].get('n_passing_strict') != len(st):
        mism_sum += 1
    if jb['extra'].get('n_strict') != len(st):
        mism_extra += 1
    nrule += jb['extra'].get('n_rule_rejected', 0)
    for e in st:
        light[jb['history']].append((max(e['M']), jb['idx'], e['delta'], e['s23'], e['R_lo']))
print(f"  jobs {len(jobs)}; strict-count mismatches vs summary {mism_sum}, vs extra.n_strict {mism_extra}; "
      f"rule-rejected (P_F) total {nrule}")
for h in ('H1', 'H2'):
    xs = sorted(light[h])
    print(f"  {h}: strict {len(xs)}; lightest M_3: " + "; ".join(
        f"{m:.4e} (job {i}, delta {d:.0f}, s23 {s:.3f}, R_lo {r:.2f})" for m, i, d, s, r in xs[:6]))
    below = [x for x in xs if x[0] <= INBAND_MAX]
    print(f"      at or below the in-band maximum {INBAND_MAX:.4e}: {len(below)}")

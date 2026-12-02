"""Referee (GL-S), item 7 (procedure): (a) the frozen-prefix hash of working/GLS_PROTOCOL.txt against the witness;
(b) file modification and creation times (UTC and local) of the GL-S files, to order the freeze, launches and D-lines;
(c) the records written by the stopped first launch against the final records of the same jobs (same code path and
inputs => identical numbers if the code was unchanged between launches).
Usage: python ref_procedure.py"""
import sys, os, json, hashlib, pathlib, datetime, glob
sys.stdout.reconfigure(encoding='utf-8')
W = pathlib.Path(__file__).resolve().parents[1]
G = W.parent / 'gls'
b = (W / 'GLS_PROTOCOL.txt').read_bytes()
mk = b'----- marker: everything above this line is frozen -----'
pre = b[:b.index(mk) + len(mk)]
CRLF = bytes([13, 10])
print(f'frozen prefix: {len(pre)} bytes, CRLF count {pre.count(CRLF)}, sha256 {hashlib.sha256(pre).hexdigest()}')
print('witness:', (W / 'GLS_FREEZE_WITNESS.txt').read_text(encoding='utf-8').strip())
print(f'marker occurrences in the whole file: {b.count(mk)}')

def ts(x):
    return datetime.datetime.fromtimestamp(x, datetime.timezone.utc).strftime('%H:%M:%S')
rows = []
for p in list(G.iterdir()) + [W / 'GLS_PROTOCOL.txt', W / 'GLS_FREEZE_WITNESS.txt', W / 'BRIEF_GLS.txt']:
    st = p.stat()
    rows.append((st.st_mtime, getattr(st, 'st_birthtime', st.st_ctime), p.name))
print('\nfile times (UTC): modified | created | name   (local time = UTC + 1 h on 6 Nov 2026)')
for m, c, n in sorted(rows):
    print(f'  {ts(m)} | {ts(c)} | {n}')

def load(fn):
    out = []
    for l in open(fn, encoding='utf-8'):
        try:
            out.append(json.loads(l))
        except json.JSONDecodeError:
            pass
    return out

def key(r):
    F = r.get('fit', {})
    return (r.get('Lb'), r.get('lambdaN'), r.get('fmax'), r.get('pattern'), F.get('family'), F.get('sin2'))

def flat_numbers(r, prefix=''):
    out = {}
    if isinstance(r, dict):
        for k, v in r.items():
            if k in ('sec',):
                continue
            out.update(flat_numbers(v, prefix + '/' + k))
    elif isinstance(r, list):
        for i, v in enumerate(r):
            out.update(flat_numbers(v, prefix + f'[{i}]'))
    elif isinstance(r, (int, float)) and not isinstance(r, bool):
        out[prefix] = float(r)
    return out

print('\nstopped first launch vs final records (same job keys):')
pairs = [('gls_run_E1_stopped_oversubscription.jsonl', 'gls_run_E1.jsonl'),
         ('gls_run_VNOY_stopped_oversubscription.jsonl', 'gls_run_VNOY.jsonl'),
         ('gls_run_VOUT_stopped_oversubscription.jsonl', 'gls_run_VOUT.jsonl'),
         ('gls_run_E3_stopped_oversubscription.jsonl', 'gls_run_E3.jsonl')]
for a, bfn in pairs:
    A = load(G / a); B = {key(r): r for r in load(G / bfn)}
    nmatch = 0; worst = 0.0; nd = 0; worstkey = None; nsmall = 0
    for r in A:
        k = key(r)
        if k not in B:
            continue
        nmatch += 1
        fa = flat_numbers(r); fb = flat_numbers(B[k])
        for kk, v in fa.items():
            if kk in fb:
                if max(abs(v), abs(fb[kk])) < 1e-9 or any(s in kk for s in ('hol_max', 'off_sector', 'PS_Delta', 'doublet_complement', 'parity_rel', 'yuk_proj_res')):
                    nsmall += 1
                    continue                    # rounding-level diagnostics (thread-count dependent summation order)
                d = abs(v - fb[kk]) / max(abs(v), abs(fb[kk]))
                if d > worst:
                    worst = d; worstkey = kk
                if d > 1e-9:
                    nd += 1
    print(f'  {a}: {len(A)} records, {nmatch} matched in {bfn}; physics numbers (|x| > 1e-9, symmetry diagnostics excluded): '
          f'worst relative difference {worst:.1e} at {worstkey}; numbers differing by > 1e-9: {nd}; skipped rounding-level {nsmall}')
fl_st = sum([load(f) for f in sorted(glob.glob(str(G / 'gls_flat_E1_*_stopped_oversubscription.jsonl')))], [])
fl = sum([load(f) for f in sorted(glob.glob(str(G / 'gls_flat_E1_*.jsonl'))) if 'stopped' not in f], [])
Bf = {key(r): r for r in fl}
worst = 0.0; nm = 0
for r in fl_st:
    k = key(r)
    if k in Bf and 'flat' in r and 'flat' in Bf[k]:
        nm += 1
        worst = max(worst, abs(r['flat']['minV_recomputed'] - Bf[k]['flat']['minV_recomputed']))
        worst = max(worst, abs(r['GW']['mustar'] - Bf[k]['GW']['mustar']) / Bf[k]['GW']['mustar'])
print(f'  flat-first: {len(fl_st)} stopped records, {nm} matched; worst difference (minV abs, mu* rel) {worst:.1e}')
print(f'  final flat-first records: {len(fl)} (unique keys {len(Bf)})')
# E1 sec field: first-launch timing vs relaunch timing
A = load(G / 'gls_run_E1_stopped_oversubscription.jsonl'); Bl = load(G / 'gls_run_E1.jsonl')
print(f"  E1 seconds per record: first launch {[r['sec'] for r in A][:6]}; relaunch median "
      f"{sorted(r['sec'] for r in Bl)[len(Bl) // 2]}")
# X1: when were the first records available?
X1 = load(G / 'gls_run_X1.jsonl')
print(f"  X1 records {len(X1)}; seconds of the first five {[r['sec'] for r in X1[:5]]}")

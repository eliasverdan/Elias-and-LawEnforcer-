"""Test WR: descriptive region statistics from out/WR_*.json (+ H_b from CTRL_C1). Per pS row: the runs of passing
pF values under R-FLAGS and R-STANDING (contiguous among the points run in that row), the row-wise bounds (half-way
to the first failing neighbour), connectivity (one run per row, runs of adjacent rows overlapping), and the area from
the phase-1 lattice (cells bounded half-way between lattice lines). Also the thin points and the size test."""
import json, pathlib
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / 'out'
P = {}
for f in OUT.glob('WR_*.json'):
    d = json.loads(f.read_text(encoding='utf-8'))
    if d.get('label') in (None, 'ERROR', 'NOT-RUN'):
        continue
    P[(round(d['pF'], 4), round(d['pS'], 4))] = d
P[(0.3, 0.9)] = dict(name='H_b', label='WORKS-STANDING', pF=0.3, pS=0.9, Mh_dK1=124.94552479087167, dMh_vs_Hb=0.0,
                     standing=dict(margin=0.1745))
flags = lambda d: d['label'] in ('WORKS-FLAGS', 'WORKS-STANDING')
stand = lambda d: d['label'] == 'WORKS-STANDING'


def f1(d):
    """DISPOSITIONS_AAR F1 applied per point (reported beside the labels): the flags, and the standing where it is
    decided by 0.3 GeV or more; where it is decided by less, |dM_h| <= 0.5 GeV decides instead."""
    if not flags(d):
        return False
    m = (d.get('standing') or {}).get('margin')
    if m is None:
        return False
    return (m >= 0.3) if abs(m) >= 0.3 else (abs(d['dMh_vs_Hb']) <= 0.5)


def rows(test):
    out = {}
    for pS in sorted({k[1] for k in P}):
        L = sorted((k[0], test(P[k])) for k in P if k[1] == pS)
        runs = []; cur = None
        for i, (pF, ok) in enumerate(L):
            if ok:
                lo = (L[i - 1][0] + pF) / 2 if i > 0 else None
                if cur is None:
                    cur = [pF, pF, lo, None]
                cur[1] = pF
            else:
                if cur is not None:
                    cur[3] = (cur[1] + pF) / 2; runs.append(cur); cur = None
        if cur is not None:
            runs.append(cur)
        out[pS] = runs
    return out


PF1 = (0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.55)
PS1 = (0.5, 0.7, 0.8, 0.9, 1.0, 1.1, 1.25, 1.4, 1.6)


def edges(v):
    e = [v[0] - (v[1] - v[0]) / 2] + [(a + b) / 2 for a, b in zip(v, v[1:])] + [v[-1] + (v[-1] - v[-2]) / 2]
    return [(e[i], e[i + 1]) for i in range(len(v))]


def area(test):
    eF = dict(zip(PF1, edges(PF1))); eS = dict(zip(PS1, edges(PS1))); A = 0.0; n = 0
    for pF in PF1:
        for pS in PS1:
            k = (round(pF, 4), round(pS, 4))
            if k in P and test(P[k]):
                A += (eF[pF][1] - eF[pF][0]) * (eS[pS][1] - eS[pS][0]); n += 1
    return A, n


lines = []
for nm, t in (('R-FLAGS', flags), ('R-STANDING', stand), ('F1 (flags + standing, size test where thin)', f1)):
    R = rows(t)
    lines.append(f'{nm}: per pS row, passing pF runs [first, last] (bounds half-way to the failing neighbours)')
    ok1 = True; prev = None; conn = True
    for pS, runs in R.items():
        npts = sum(1 for k in P if k[1] == pS)
        if npts < 4:
            lines.append(f'  pS {pS:5.3f} (sparse row, {npts} points, not used for connectivity): '
                         + ('; '.join(f'[{a:.3f}, {b:.3f}]' for a, b, lo, hi in runs) if runs else 'none'))
            continue
        if len(runs) > 1:
            ok1 = False
        if prev is not None and runs and prev:
            if not any(a[0] <= b[1] and b[0] <= a[1] for a in runs for b in prev):
                conn = False
        prev = runs if runs else prev
        lines.append(f'  pS {pS:5.3f}: ' + ('; '.join(f'[{a:.3f}, {b:.3f}] (bounds {lo if lo is None else round(lo, 3)}-'
                                                   f'{hi if hi is None else round(hi, 3)})' for a, b, lo, hi in runs)
                                         if runs else 'none'))
    A, n = area(t)
    lines.append(f'  one run per row: {ok1}; adjacent rows overlap: {conn}; phase-1 lattice: {n} cells, area {A:.4f} '
                 f'(pF x pS units)')
A1, _ = area(flags); A2, _ = area(stand); A3, _ = area(f1)
lines.append(f'area ratio R-STANDING / R-FLAGS (phase-1 lattice): {A2 / A1:.3f}; F1 / R-FLAGS: {A3 / A1:.3f}')
lines.append('thin standing decisions (|margin| < 0.3 GeV) and the size test |dM_h| <= 0.5 GeV (DISPOSITIONS_AAR F1 iii):')
for k in sorted(P):
    d = P[k]; st = d.get('standing') or {}
    if st.get('margin') is not None and abs(st['margin']) < 0.3 and d['label'] in ('WORKS-FLAGS', 'WORKS-STANDING'):
        lines.append(f"  ({k[0]:.3f}, {k[1]:.3f}) {d['label']:15s} margin {st['margin']:+.4f}  dM_h {d['dMh_vs_Hb']:+.3f} "
                     f"-> size test {'pass' if abs(d['dMh_vs_Hb']) <= 0.5 else 'FAIL'}")
txt = '\n'.join(lines)
print(txt)
(HERE / 'wr_region.txt').write_text(txt + '\n', encoding='utf-8', newline='\n')

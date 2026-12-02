"""psc_summary.py -- Test PSC: combine part 5 (main + R2 refinement), check the family files, apply the decision rule.

Reads psc_family.json, psc_broken.json, psc_family_r2fine.json, psc_broken_r2fine.json.
Writes psc_summary_output.txt, psc_summary.json.
"""
import os
import json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LOG = []


def log(s=''):
    print(s)
    LOG.append(s)


def load(nm):
    with open(os.path.join(HERE, nm)) as fh:
        return json.load(fh)


PI16 = 16 * np.pi ** 2
sets = []
for suf in ('', '_r2fine'):
    fam = load('psc_family' + suf + '.json')['kept']
    brk = load('psc_broken' + suf + '.json')['results']
    same = len(fam) == len(brk) and all(f['family'] == b['family'] and f['M'] == b['M'] and
                                        json.dumps(f['params'], sort_keys=True) == json.dumps(b['params'], sort_keys=True)
                                        for f, b in zip(fam, brk))
    log(f'family file vs part-5 records{suf or " (main)"}: {len(fam)} / {len(brk)} records, identical (family, M, params) '
        f'sequence: {same}')
    sets.append((fam, brk))

# ---- Li re-check (added after part 5): the exact local condition int_0^M f_R < 0 (rank one below (M-eps, eps) for
# eps -> 0) and an exact near-vertex scan W(M-eps, eps) - W(M) > 0 for eps = M 10^-k, k = 1..12.  The registered check
# (600-step grid, references, multistart with a 1e-3 rank-one tolerance) cannot resolve a minimum at eps < M/600.
import sys
sys.path.insert(0, HERE)
from psc_common import Cutoff  # noqa: E402


def mk_cut(rec):
    comps = []
    for cp in rec['comps']:
        if cp[0] == 'exp':
            comps.append(('exp', complex(cp[1], cp[2]), complex(cp[3], cp[4]) if cp[4] != 0 else cp[3]))
        elif cp[0] == 'cm3':
            comps.append(('cm3', cp[1]))
        else:
            comps.append(('bump', cp[1], cp[2], cp[3]))
    return Cutoff(comps, rec['family'], rec['params'])


excluded = []
for fam, brk in sets:
    for f, r in zip(fam, brk):
        cut = mk_cut(f)
        M = f['M']
        i0M = float(cut.fint(0.0, M))
        scale = 0.5 * M * M * max(np.max(np.abs(cut.f(np.linspace(0, M, 201)))), 1e-300)
        W1 = float(cut.Gred(M))
        # exact first-order condition only: W(M-eps, eps) - W(M) = -eps int_0^M f + O(eps^2).  (A direct scan of
        # Gred(M-eps) + Gred(eps) - Gred(M) at eps << M is dominated by rounding and is not used as a criterion.)
        r['li_strict'] = bool(i0M < 0)
        if not r['li_strict']:
            # minimiser on the (M - eps, eps) line
            eps = M * np.logspace(-12, -1, 2000)
            Wl = (cut.Gred(M - eps) + cut.Gred(eps) - W1) / scale
            excluded.append(dict(family=f['family'], M=M, params={k: f['params'][k] for k in f['params'] if k in ('a', 'a_thr', 'u0/M', 'w/u0')},
                                 int0M=i0M, int0M_rel=i0M / (M * max(np.max(np.abs(cut.f(np.linspace(0, M, 201)))), 1e-300)),
                                 eps_star_over_M=float(eps[np.argmin(Wl)] / M), W_line_min_rel=float(Wl.min()),
                                 n_pairs=len(r['pairs']), all_pairs_fail=all(not p['healthy'] for p in r['pairs']),
                                 partner_lam0=r['scalars']['partner']['lam0']))
log(f'Li re-check: {len(excluded)} kept f_R fail the exact local condition (int_0^M f_R >= 0 or a lower point on the '
    f'(M-eps, eps) line); excluded from the counts below:')
for e in excluded:
    log(f'  {e["family"]} M={e["M"]:g} {e["params"]}: int_0^M f = {e["int0M"]:+.3e} ({e["int0M_rel"]:+.2e} of M max|f|), '
        f'minimum on the line at eps/M = {e["eps_star_over_M"]:.2e} ({e["W_line_min_rel"]:+.2e} below rank one, '
        f'relative); its {e["n_pairs"]} pairs all fail L1: {e["all_pairs_fail"]} (partner q=0 value {e["partner_lam0"]:+.2e})')

rows = {}
allpairs = []
for fam, brk in sets:
    for f, r in zip(fam, brk):
        if not r['li_strict']:
            continue
        k = (r['family'], r['M'])
        t = rows.setdefault(k, dict(fR=0, fR_with_pairs=0, pairs=0, healthy=0, s_fail=0, v_fail=0, v_ok=0,
                                    vmodes={}, smodes={}, lockH=0, pz=0, pz_ratio=[], wr_c=0, wr_ab_only=0,
                                    wr_ok=0, f0pos=0, d_wr_neg=0, d_wr_any=0, d_part_neg=0, d_part_any=0))
        t['fR'] += 1
        t['f0pos'] += int(r['f0'] > 0)
        t['lockH'] += int(r['lockH']['min_piH_04M'] < 0)
        sp = r['scalars']['partner']
        if sp.get('a_q') is not None and 0 < sp['a_q'] < 4 * r['M']:
            t['pz'] += 1
            t['pz_ratio'].append(sp['a_q'] / (4 * r['M']))
        if sp.get('d') is not None:
            t['d_part_any'] += 1
            t['d_part_neg'] += int(sp['d']['residue'] == '-')
        for nm in ('radial', 'extra', 'partner'):
            s = r['scalars'][nm]
            if s['a'] or s['b'] or s['c']:
                t['smodes'][nm] = t['smodes'].get(nm, 0) + 1
        if r['pairs']:
            t['fR_with_pairs'] += 1
        for p in r['pairs']:
            t['pairs'] += 1
            t['healthy'] += int(p['healthy'])
            t['s_fail'] += int(bool(p['s_fail']))
            t['v_fail'] += int(bool(p['v_fail']))
            t['v_ok'] += int(not p['v_fail'])
            for nm in p['v_fail']:
                t['vmodes'][nm] = t['vmodes'].get(nm, 0) + 1
            w = p['modes']['WR']
            if w['c']:
                t['wr_c'] += 1
            elif w['a'] or w['b']:
                t['wr_ab_only'] += 1
            else:
                t['wr_ok'] += 1
            if w.get('d') is not None:
                t['d_wr_any'] += 1
                t['d_wr_neg'] += int(w['d']['residue'] == '-')
            allpairs.append((r, p))

log('')
log('per (sub-family, M): f_R kept | f_R with filter-passing pairs | kept pairs | healthy | verdict | pairs failing: '
    'scalar sector, vector sector | failing vector modes | W_R: (c) / only (a),(b) / healthy | failing scalar modes (per f_R) '
    '| pi_H<0 on (0,4M] | partner zero in (0,4M) (q0/4M range)')
tot = dict(fR=0, pairs=0, healthy=0, v_ok=0, s_fail=0, v_fail=0, lockH=0, pz=0, wr_ok=0)
for k in sorted(rows, key=lambda x: (x[0], x[1])):
    t = rows[k]
    verdict = 'L1-GHOST' if t['pairs'] and t['healthy'] == 0 else ('L1-HEALTHY' if t['healthy'] else 'no kept pair')
    pr = f'{min(t["pz_ratio"]):.3f}-{max(t["pz_ratio"]):.3f}' if t['pz_ratio'] else '-'
    log(f'  {k[0]} M={k[1]:<7g}: {t["fR"]:3d} | {t["fR_with_pairs"]:3d} | {t["pairs"]:3d} | {t["healthy"]} | {verdict:10s} | '
        f'{t["s_fail"]}, {t["v_fail"]} | {t["vmodes"]} | {t["wr_c"]}/{t["wr_ab_only"]}/{t["wr_ok"]} | {t["smodes"]} | '
        f'{t["lockH"]}/{t["fR"]} | {t["pz"]}/{t["fR"]} ({pr})')
    for kk in tot:
        tot[kk] += t[kk]
log(f'TOTAL: f_R {tot["fR"]}, kept pairs {tot["pairs"]}, healthy {tot["healthy"]}, pairs with a healthy vector sector '
    f'{tot["v_ok"]}, pairs failing in the scalar sector {tot["s_fail"]}, in the vector sector {tot["v_fail"]}; W_R healthy in '
    f'{tot["wr_ok"]} pairs; pi_H < 0 on (0,4M] for {tot["lockH"]}/{tot["fR"]} f_R; partner zero in (0,4M) for '
    f'{tot["pz"]}/{tot["fR"]} f_R')
# timelike (d)
dw = sum(t['d_wr_any'] for t in rows.values())
dwn = sum(t['d_wr_neg'] for t in rows.values())
dp = sum(t['d_part_any'] for t in rows.values())
dpn = sum(t['d_part_neg'] for t in rows.values())
log(f'(d) timelike side (R1, R2, R4 only): W_R has a zero in [-q_t, 0) in {dw} pairs, negative residue in {dwn}; partners '
    f'have one for {dp} f_R, negative residue in {dpn}')
# W_R mass term and kinetic sign at q -> 0
neg_m = sum(1 for r, p in allpairs if p['masses']['WR']['lam0'] < 0)
negZ = sum(1 for r, p in allpairs if p['masses']['WR']['Z0'] < 0)
both_pos = sum(1 for r, p in allpairs if p['masses']['WR']['lam0'] > 0 and p['masses']['WR']['Z0'] > 0)
log(f'W_R at q -> 0 over all kept pairs: q=0 kernel (mass term) < 0 in {neg_m}; small-q slope (kinetic) < 0 in {negZ}; '
    f'both > 0 in {both_pos}')
# examples of pairs with W_R both > 0 (if any): where does W_R fail
ex = [(r, p) for r, p in allpairs if p['masses']['WR']['lam0'] > 0 and p['masses']['WR']['Z0'] > 0][:5]
for r, p in ex:
    w = p['modes']['WR']
    log(f'  example W_R mass>0, Z0>0: {r["family"]} M={r["M"]:g} {p["fL"]} lamL={p["lamL"]}: W_R (a) {w["a"]} '
        f'q0={w.get("a_q")}, (b) {w["b"]} min_rel {w["min_rel"]:.2e} at q={w["q_min_rel"]:.2e}')
# scalar-only results for f_R with no filter-passing pair (part 4 rule: supplementary)
nop = [r for fam, brk in sets for r in brk if not r['pairs'] and r['li_strict']]
log(f'f_R with no filter-passing pair (supplementary, R-sector only): {len(nop)}; partner zero in (0,4M) in '
    f'{sum(1 for r in nop if r["scalars"]["partner"].get("a_q") is not None and r["scalars"]["partner"]["a_q"] < 4 * r["M"])}')
# part 4 filter: the q range where it holds, for (f_R, f_L) failing at every lamL (reported at lamL = 64)
fails = []
for fam, brk in sets:
    for f, rr_ in zip(fam, brk):
        if not rr_['li_strict']:
            continue
        for flname in ('exp', 'cm3'):
            fr = f['filter'][flname]
            if fr['lam_min'] is None:
                fails.append((f['family'], f['M'], flname, fr['by_lam']['64']['q_hold'] / f['M']))
ncomb = 2 * sum(1 for fam, brk in sets for r in brk if r['li_strict'])
log(f'(f_R, f_L) combinations of the kept f_R: {ncomb}; passing the filter: {ncomb - len(fails)}; R1/R2/R4 kept pairs '
    f'(the ones with (d)): {sum(t["pairs"] for k, t in rows.items() if k[0] in ("R1", "R2", "R4"))}; min pi_H on (0,4M] over '
    f'kept R3 f_R: {min(r["lockH"]["min_piH_04M"] for fam, brk in sets for r in brk if r["li_strict"] and r["family"] == "R3"):.3f}')
log(f'filter failures (no lamL in the set works): {len(fails)} (f_R, f_L) combinations; at lamL = 64 the unbroken form '
    f'factors stay >= 0 on [0, q_hold] with q_hold/M in ' +
    (f'[{min(x[3] for x in fails):.3g}, {max(x[3] for x in fails):.3g}]' if fails else '-') + '; by cell: ' +
    ', '.join(f'{a}|{b:g}|{c}: {sum(1 for x in fails if x[:3] == (a, b, c))}' for a, b, c in sorted(set(x[:3] for x in fails))))
# raw (non-stationary) partner mass sign
rawneg = sum(1 for fam, brk in sets for r in brk if r['li_strict'] and r['scalars']['partner']['raw_lam0'] < 0)
nall = sum(1 for fam, brk in sets for r in brk if r['li_strict'])
log(f'raw (non-stationary) partner q=0 value negative for {rawneg}/{nall} f_R (= f2_R > 0 there); stationary value '
    f'positive for {sum(1 for fam, brk in sets for r in brk if r["li_strict"] and r["scalars"]["partner"]["lam0"] > 0)}/{nall}')
with open(os.path.join(HERE, 'psc_summary_output.txt'), 'w') as fh:
    fh.write('\n'.join(LOG) + '\n')
with open(os.path.join(HERE, 'psc_summary.json'), 'w') as fh:
    json.dump(dict(rows={f'{k[0]}|{k[1]:g}': v for k, v in rows.items()}, total=tot, excluded=excluded), fh, indent=1, default=float)

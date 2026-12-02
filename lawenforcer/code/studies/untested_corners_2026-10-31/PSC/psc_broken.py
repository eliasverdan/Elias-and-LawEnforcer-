"""psc_broken.py -- Test PSC part 5: the broken phase at D5 for every kept (f_L, lamL, f_R).

For each kept f_R (psc_family.json) and each f_L that passes the symmetric-phase filter, at lamL = its smallest
passing value and at lamL = 64 (the vector kernel is monotone non-decreasing in lamL, so 64 is the most favourable):
 (V) transverse 21x21 Gamma_T(q), all mixings, diagonalised on q = 0, 400 log points on [1e-3 M, 400 M] and 60 log
     points on [400 M, 10]; blocks gluon / W_L / (Y, Zp) / W_R / LQ by the residual symmetry.
 (S) Gamma_S(q) on the 72 real directions of dH with the fixed-norm multiplier (stationary D5); Goldstones (G_Zp,
     G_WR, G_LQ) projected out (unitary gauge; they decouple exactly from the 63 physical directions); physical
     modes: radial (1), extra U(8) zero modes nu d (6), partners (56).  Raw (non-stationary) values also reported.
 L1 criteria: (a) Euclidean zero for 0 < q < 10; (b) negative eigenvalue at some Euclidean q; (c) negative at q = 0;
 (d) first zero on the timelike side q < 0 and the sign of its residue (exponential-type f_R only; R3 bumps are not
     analytic and are skipped for (d)).
 Locks: pi_H(q) = int_0^1 f_R(xi(1-xi) q) < 0 somewhere on (0, 4M]; partner kernel = (8/16pi^2)[q pi_H - 2 int_0^M f_R].
Run: python psc_broken.py  (writes psc_broken_output.txt, psc_broken.json)
"""
import sys
import os
import json
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from psc_common import *  # noqa

LOG = []


def log(s=''):
    print(s, flush=True)
    LOG.append(s)


T0 = time.time()
md = build_model(31101)
d5 = d5_data(md)
SUFFIX = ''
if len(sys.argv) == 2:                    # python psc_broken.py r2fine  -> psc_family_r2fine.json -> *_r2fine outputs
    SUFFIX = '_' + sys.argv[1]
fam = json.load(open(os.path.join(HERE, 'psc_family' + SUFFIX + '.json')))
KEPT = fam['kept']
OUTDIR = HERE
if len(sys.argv) > 2:                     # smoke test: python psc_broken.py <stride> <outdir>
    KEPT = KEPT[::int(sys.argv[1])]
    OUTDIR = sys.argv[2]
VBLK = {'gluon': list(range(0, 8)), 'WL': [8, 9, 10], 'YZ': [11, 12], 'WR': [13, 14], 'LQ': list(range(15, 21))}
lab = md['Elab']
SBLK = {nm: [i for i, l in enumerate(lab) if l == nm] for nm in ('radial', 'extra', 'partner', 'G_Zp', 'G_WR', 'G_LQ')}
PHYS = SBLK['radial'] + SBLK['extra'] + SBLK['partner']
GOLD = SBLK['G_Zp'] + SBLK['G_WR'] + SBLK['G_LQ']
FL = {'exp': cut_exp(), 'cm3': cut_cm3()}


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


def grids(M, qt=10.0):
    qa = np.logspace(np.log10(1e-3 * M), np.log10(400 * M), 400)
    if 400 * M < 10:
        qb = np.logspace(np.log10(400 * M), 1.0, 61)[1:]
        qE = np.concatenate([qa, qb])
    else:
        qE = qa
    qT = -np.logspace(np.log10(1e-3 * M), np.log10(max(qt, 2e-3 * M)), 160)
    return qE, qT


def csum(cut):
    """sum of |coefficients|: the size scale of f on [0, inf) used for the sign tolerances."""
    return float(sum(abs(cp[1]) for cp in cut.comps))


def retau_max(cut):
    return max([float(np.real(cp[2])) for cp in cut.comps if cp[0] == 'exp'] + [1.0])


TOLREL = 1e-11


def tolf(q, M, C):
    """local sign tolerance: TOLREL x the size of the individual kernel terms, (|q| + M) C 8/16pi^2."""
    return TOLREL * (np.abs(q) + M) * C * 8 / PI16


def tensor(Cdict, K, key, nq):
    out = 0
    for kk, C in Cdict.items():
        out = out + np.einsum('ab,q->qab', C, K[kk][key])
    return out


def mode_report(lam0, lamE, qE, lamT=None, qT=None, M=1.0, C=1.0):
    """criteria on one mode function. lam0: value at q=0; lamE on qE (ascending); lamT on qT (0 -> negative).
    Signs are judged against the local tolerance tolf(q) (a fixed fraction of the size of the kernel terms at q)."""
    tolE = tolf(qE, M, C)
    tol0 = float(tolf(0.0, M, C))
    massless = abs(lam0) < 10 * tol0
    neg = lamE < -tolE
    rel = lamE / ((np.abs(qE) + M) * C * 8 / PI16)
    out = dict(lam0=float(lam0), massless=bool(massless), min=float(lamE.min()), q_min=float(qE[np.argmin(lamE)]),
               min_rel=float(rel.min()), q_min_rel=float(qE[np.argmin(rel)]))
    out['c'] = bool(lam0 < -tol0)
    out['b'] = bool(np.any(neg) or out['c'])
    out['b_q'] = [float(qE[neg][0]), float(qE[neg][-1])] if np.any(neg) else None
    sel = qE < 10
    seq_q = qE[sel]
    seq = lamE[sel]
    tseq = tolE[sel]
    if not massless:
        seq_q = np.concatenate([[0.0], seq_q])
        seq = np.concatenate([[lam0], seq])
        tseq = np.concatenate([[tol0], tseq])
    sg = np.sign(np.where(np.abs(seq) < tseq, 0, seq))
    nz = sg != 0                                   # sign changes between consecutive entries outside the tolerance
    seq_q, seq, sg = seq_q[nz], seq[nz], sg[nz]
    ch = np.where(sg[:-1] * sg[1:] < 0)[0]
    out['a'] = bool(ch.size > 0)
    if ch.size:
        i = ch[0]
        out['a_q'] = float(seq_q[i] - seq[i] * (seq_q[i + 1] - seq_q[i]) / (seq[i + 1] - seq[i]))
        out['a_n'] = int(ch.size)
    if lamT is not None:
        tq = qT
        tv = lamT
        if not massless:
            tq = np.concatenate([[0.0], tq])
            tv = np.concatenate([[lam0], tv])
        ttol = tolf(tq, M, C)
        keep = np.isfinite(tv) & (np.abs(tv) > ttol)
        tq, tv = tq[keep], tv[keep]
        sgt = np.sign(tv)
        cht = np.where(sgt[:-1] * sgt[1:] < 0)[0]
        if cht.size:
            i = cht[0]
            q0 = tq[i] - tv[i] * (tq[i + 1] - tq[i]) / (tv[i + 1] - tv[i])
            slope = (tv[i] - tv[i + 1]) / (tq[i] - tq[i + 1])
            out['d'] = dict(q0=float(q0), residue='+' if slope > 0 else '-')
        else:
            out['d'] = None
    return out


RESULTS = []
LKCACHE = {}
tally = {}
for ir, rec in enumerate(KEPT):
    M = rec['M']
    cutR = mk_cut(rec)
    CR = csum(cutR)
    qt = min(10.0, 200.0 / retau_max(cutR))          # timelike range with Re(tau)|E| <= 50 (no overflow)
    qE, qT = grids(M, qt)
    analytic = rec['family'] in ('R1', 'R2', 'R4')
    qall = np.concatenate([[0.0], qE, qT]) if analytic else np.concatenate([[0.0], qE])
    nE = qE.size
    K = pair_kernels(cutR, qall, M, mult=True)
    f1M = float(cutR.f1(M))
    # ---------------- scalars (independent of f_L, lamL)
    GS = tensor(d5['CS'], K, 'SS', qall.size)
    GS = 0.5 * (GS + np.conj(np.transpose(GS, (0, 2, 1))))
    offgold = float(np.max(np.abs(GS[:1 + nE][:, PHYS][:, :, GOLD])) / np.max(np.abs(GS[:1 + nE])))
    sres = {}
    for nm in ('radial', 'extra', 'partner'):
        idx = SBLK[nm]
        ev = np.linalg.eigvalsh(GS[:1 + nE][:, idx][:, :, idx])
        spread = float(np.max(ev.max(axis=1) - ev.min(axis=1)) / max(np.max(np.abs(ev)), 1e-300))
        evt = np.linalg.eigvalsh(np.nan_to_num(GS[1 + nE:][:, idx][:, :, idx])) if analytic else None
        lam = ev.min(axis=1)
        sres[nm] = mode_report(lam[0], lam[1:1 + nE], qE, evt.min(axis=1) if analytic else None,
                               qT if analytic else None, M=M, C=CR)
        sres[nm]['degeneracy_spread'] = spread
        sres[nm]['raw_lam0'] = float(lam[0] - 16 * f1M / PI16)
    evphys = np.linalg.eigvalsh(GS[1:1 + nE][:, PHYS][:, :, PHYS])
    s_minall = float(np.min(evphys.min(axis=1) / tolf(qE, M, CR)) * TOLREL)   # min eigenvalue / local scale
    # partner formula check and lock checks
    piH = Jn(cutR, qE, 0.0, 0.0)[0]
    part_formula = 8 / PI16 * (qE * piH - 2 * cutR.fint(0.0, M))
    part_dev = float(np.max(np.abs(part_formula - np.linalg.eigvalsh(GS[1:1 + nE][:, SBLK['partner']][:, :, SBLK['partner']]).min(axis=1))) /
                     np.max(np.abs(part_formula)))
    q4 = np.linspace(4 * M / 4000, 4 * M, 4000)
    piH4 = Jn(cutR, q4, 0.0, 0.0)[0]
    lockH = dict(min_piH_04M=float(piH4.min()), q_at=float(q4[np.argmin(piH4)]), piH0=float(cutR.f(0.0)))
    s_fail = [nm for nm in sres if sres[nm]['a'] or sres[nm]['b'] or sres[nm]['c']]
    # ---------------- vectors: R block once, L block per f_L
    GR = tensor(d5['CV'], K, 'VT', qall.size)
    pairs = []
    for flname in ('exp', 'cm3'):
        lmin = rec['filter'][flname]['lam_min']
        if lmin is None:
            continue
        key = (flname, M, analytic)
        if key not in LKCACHE:
            if flname == 'cm3' and analytic:
                qL = qall.copy()
                bad = qL <= -3.9
                qL[bad] = -3.9
                kl = L_kernel(FL[flname], qL)
                kl[bad] = np.nan
            else:
                kl = L_kernel(FL[flname], qall)
            LKCACHE[key] = kl
        KLq = LKCACHE[key]
        for lam in sorted(set([lmin, 64])):
            GT = GR + lam * np.einsum('ab,q->qab', d5['CVL'], np.nan_to_num(KLq))
            GT = 0.5 * (GT + np.conj(np.transpose(GT, (0, 2, 1))))
            GT = np.nan_to_num(GT)
            CV_ = CR + lam
            vres = {}
            offblk = 0.0
            for nm, idx in VBLK.items():
                other = [i for i in range(21) if i not in idx]
                offblk = max(offblk, float(np.max(np.abs(GT[:1 + nE][:, idx][:, :, other]))))
                ev = np.linalg.eigvalsh(GT[:, idx][:, :, idx])
                for j in range(ev.shape[1] if nm == 'YZ' else 1):
                    lamv = ev[:, j] if nm == 'YZ' else ev.min(axis=1)
                    lT = None
                    if analytic:
                        lT = lamv[1 + nE:].copy()
                        if flname == 'cm3':
                            okT = qall[1 + nE:] > -3.9
                            lT = np.where(okT, lT, np.nan)
                            lT = lT[okT]
                    tag = nm if nm != 'YZ' else ('YZ_low' if j == 0 else 'YZ_high')
                    vres[tag] = mode_report(lamv[0], lamv[1:1 + nE], qE, lT,
                                            (qT[qall[1 + nE:] > -3.9] if (analytic and flname == 'cm3') else (qT if analytic else None)),
                                            M=M, C=CV_)
            evall = np.linalg.eigvalsh(GT[1:1 + nE])
            v_minall = float(np.min(evall.min(axis=1) / tolf(qE, M, CV_)) * TOLREL)
            v_fail = [nm for nm in vres if vres[nm]['a'] or vres[nm]['b'] or vres[nm]['c']]
            # masses (Lambda^2 units) of broken modes: lam(0) / slope at small q
            mass = {}
            for nm in ('WR', 'LQ', 'YZ_high'):
                idx = VBLK['YZ'] if nm == 'YZ_high' else VBLK[nm]
                ev0 = np.linalg.eigvalsh(GT[0][np.ix_(idx, idx)])
                ev1 = np.linalg.eigvalsh(GT[1][np.ix_(idx, idx)])
                l0, l1 = (ev0[-1], ev1[-1]) if nm == 'YZ_high' else (ev0.min(), ev1.min())
                slope = (l1 - l0) / qE[0]
                mass[nm] = dict(lam0=float(l0), Z0=float(slope), m2=float(l0 / slope) if slope != 0 else None)
            healthy = (not v_fail) and (not s_fail)
            pairs.append(dict(fL=flname, lamL=lam, v_fail=v_fail, s_fail=s_fail, healthy=healthy, v_minall=v_minall,
                              offblock=offblk, modes=vres, masses=mass))
    out = dict(idx=ir, family=rec['family'], M=M, params=rec['params'], f0=rec['f0'], int0M=rec['int0M'],
               f1M=f1M, scalars=sres, s_minall_phys=s_minall, scal_offgold=offgold, partner_formula_dev=part_dev,
               lockH=lockH, pairs=pairs)
    RESULTS.append(out)
    k = f"{rec['family']}|{M:g}"
    t = tally.setdefault(k, dict(fR=0, pairs=0, healthy=0, s_fail=0, v_fail=0, v_only_ok=0, vfail_modes={},
                                 sfail_modes={}, lockH_ok=0, partner_zero_in_04M=0))
    t['fR'] += 1
    t['lockH_ok'] += int(lockH['min_piH_04M'] < 0)
    pz = sres['partner'].get('a_q')
    t['partner_zero_in_04M'] += int(pz is not None and 0 < pz < 4 * M)
    for nm in s_fail:
        t['sfail_modes'][nm] = t['sfail_modes'].get(nm, 0) + 1
    for p in pairs:
        t['pairs'] += 1
        t['healthy'] += int(p['healthy'])
        t['s_fail'] += int(bool(p['s_fail']))
        t['v_fail'] += int(bool(p['v_fail']))
        t['v_only_ok'] += int(not p['v_fail'])
        for nm in p['v_fail']:
            t['vfail_modes'][nm] = t['vfail_modes'].get(nm, 0) + 1
    if ir % 10 == 0:
        print(f'  ... {ir + 1}/{len(KEPT)} done ({time.time() - T0:.0f} s)', flush=True)

log('PART 5: broken phase at D5 (fixed-norm multiplier for the scalars; vectors unaffected by it)')
log('per (sub-family, M): f_R kept | pairs (f_L, lamL in {lam_min, 64}) | healthy pairs | pairs failing in the scalar '
    'sector | in the vector sector | failing modes (count over pairs) | Majorana lock pi_H<0 on (0,4M] | partner zero in (0,4M)')
for k, t in tally.items():
    log(f'  {k:10s}: fR {t["fR"]:3d} | pairs {t["pairs"]:3d} | healthy {t["healthy"]} | scalar-fail {t["s_fail"]} | '
        f'vector-fail {t["v_fail"]} | vector modes {t["vfail_modes"]} | scalar modes (per f_R) {t["sfail_modes"]} | '
        f'lock {t["lockH_ok"]}/{t["fR"]} | partner zero {t["partner_zero_in_04M"]}/{t["fR"]}')
tot_pairs = sum(t['pairs'] for t in tally.values())
tot_h = sum(t['healthy'] for t in tally.values())
tot_v_ok = sum(t['v_only_ok'] for t in tally.values())
log(f'TOTAL pairs {tot_pairs}; healthy (none of (a)-(c)) {tot_h}; pairs whose vector sector alone is healthy {tot_v_ok}')
# structural checks
log(f'checks: max |Gamma_S(phys, Goldstone)|/max|Gamma_S| {max(r["scal_offgold"] for r in RESULTS):.1e}; partner eigenvalue vs '
    f'(8/16pi^2)[q pi_H - 2 int_0^M f] max rel dev {max(r["partner_formula_dev"] for r in RESULTS):.1e}; max vector '
    f'off-block {max(p["offblock"] for r in RESULTS for p in r["pairs"]) if tot_pairs else 0:.1e}; partner degeneracy '
    f'spread {max(r["scalars"]["partner"]["degeneracy_spread"] for r in RESULTS):.1e}')
# detail lines: a few representative records per sub-family
log('')
log('representative records (first kept f_R of each (sub-family, M)): scalar modes lam(0) [16pi^2 units], first '
    'Euclidean zero; W_R/LQ/Zp mass^2 (lam0/Z0), first failing vector modes')
seen = set()
for r in RESULTS:
    k = f"{r['family']}|{r['M']:g}"
    if k in seen:
        continue
    seen.add(k)
    sr = r['scalars']
    line = (f'  {k:10s} {json.dumps({kk: (round(v, 6) if isinstance(v, float) else v) for kk, v in r["params"].items() if kk in ("a", "b", "omegaM", "u0/M", "w/u0")})}'
            f' f(0)={r["f0"]:+.3g} int0M={r["int0M"]:+.3g}: partner lam0 {sr["partner"]["lam0"] * PI16:+.3e} '
            f'zero q={sr["partner"].get("a_q", float("nan")):.3e} (4M={4 * r["M"]:.1e}) min {sr["partner"]["min"] * PI16:+.2e}; '
            f'radial lam0 {sr["radial"]["lam0"] * PI16:+.2e}; extra min {sr["extra"]["min"] * PI16:+.2e}; '
            f'min pi_H(0,4M] {r["lockH"]["min_piH_04M"]:+.3e}')
    log(line)
    for p in r['pairs'][:2]:
        ms = p['masses']
        log(f'      f_L={p["fL"]} lamL={p["lamL"]}: vector fails {p["v_fail"]}; m2 WR {ms["WR"]["m2"]:+.3e} (lam0 '
            f'{ms["WR"]["lam0"] * PI16:+.2e}, Z0 {ms["WR"]["Z0"] * PI16:+.2e}), LQ {ms["LQ"]["m2"]:+.3e}, Zp '
            f'{ms["YZ_high"]["m2"]:+.3e}; WR (a) {p["modes"]["WR"]["a"]} (b) {p["modes"]["WR"]["b"]} (c) '
            f'{p["modes"]["WR"]["c"]}; (d) WR {p["modes"]["WR"].get("d")}')
log(f'({time.time() - T0:.0f} s)')
with open(os.path.join(OUTDIR, 'psc_broken_output' + SUFFIX + '.txt'), 'w') as fh:
    fh.write('\n'.join(LOG) + '\n')
with open(os.path.join(OUTDIR, 'psc_broken' + SUFFIX + '.json'), 'w') as fh:
    json.dump(dict(results=RESULTS, tally=tally), fh, indent=0, default=float)

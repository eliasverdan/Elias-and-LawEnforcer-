"""Joint-package scoping (15 Oct 2026): read the light-neutrino parameters of the W_B carriers from the records.

Read-only. Inputs (never written):
  results/tsn_run_run1.json, results/tsn_run_run1_checkpoint.jsonl   (Test S-nu run 1)
  results/tst_run_run1.json, results/tst_run_run1_checkpoint.jsonl   (Test S-nu-T run 1)
Output: working/jp_carriers_output.txt and working/jp_carriers.json (this folder only).

Carrier sets (sigma >= sigma_hi, L1-consistent strict entries):
  TSN    Test S-nu's 42 (17 cells + 25 converged strict fixed points), z_tail = 3; listed with their chart
         coordinates u in tst_run_run1.json['carriers']['list'] (Test S-nu-T's stage A reproduced them exactly).
  TST-z2 Test S-nu-T's carriers at z_tail = 2 (the record's current tail rule): cells and fixed points.
  TST-z1 Test S-nu-T's carriers at z_tail = 1 (recorded).

The light-neutrino parameters depend only on the chart coordinates u (Test BAU sec. 2.1):
  m_1 = 10**(-7 + u0 (log10 0.023 + 7)) eV, rho = pi u1, sigma = pi u2 (Majorana phases),
  rho_L = 2 pi u3, sigma_L = 2 pi u4 (lepton-quark phases), u5 = the vt chart coordinate.
Every carrier card is normal ordering at the NuFIT 6.0 best fit (delta = 212 deg, s23^2 = 0.470; Test BAU 0.4).
Sigma and m_bb (light exchange) are recomputed here and checked against the frozen code's recorded values at
the matched exact points (match on u to 1e-12).

Also computed per carrier, from the recorded sigma and spectrum (no new physics input):
  M_eff^2 = sum M^4 / sum M^2; Test S: sigma = gap^2 / (4 chat4 M_eff^2), chat4 = 1/2, so
  gap = sqrt(2 sigma) M_eff (tree-level lowest twisted mass = geometric leptoquark mass, S2 A9(i)) and the
  lowest twisted shape-mode mass^2 = gap^2 - 2 M_eff^2 = 2 (sigma - 1) M_eff^2;
  DIP's reading-G route-1 lifetime (DIP sec. 2 D2, frozen numbers): tau(p -> e+ pi0) = 3.62e30 yr at
  M_S = m_R = 4.5179895e13 GeV and |y y'| = 1e-2, scaling as M_S^4 / |y y'|^2.
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
RES = os.path.join(SR, 'results')
sys.path.insert(0, os.path.join(SR, 'scripts', '_deps'))
import numpy as np  # noqa: E402

OUT_TXT = os.path.join(HERE, 'jp_carriers_output.txt')
OUT_JSON = os.path.join(HERE, 'jp_carriers.json')

SIGMA_HI = 2.0408163265306127          # Test S sigma_hi (TST carriers info threshold)
SIGMA_LO = 0.5917159763
T_K = 0.632944031532                   # Test S t_K on L(3,1)
X_K = {2: 2.551052769868, 3: 3.902454937829, 4: 5.969819962220, 5: 9.132492705557,
       6: 13.970825940790, 7: 21.372698821782}  # Test S-nu fact (v): mu_*(M_k)/M_k on Test S's chain
M_K = {k: 45179895474961.92 * 1.25 ** (-k) for k in range(8)}   # Test S-nu grid (sec. 1.2)

# NuFIT 6.0 NO best fit (Test BAU sec. 0.4)
S12SQ, S13SQ, S23SQ, DELTA = 0.308, 0.02215, 0.470, math.radians(212.0)
DM21, DM31 = 7.49e-5, 2.513e-3
ML_LO, ML_HI = -7.0, math.log10(0.023)

# data rows used for scoring (DIP sec. 0.5, BAU sec. 0.2)
D2_SIGMA = 0.0642        # DESI DR2 LCDM, prior Sigma >= 0 (REPORTED only; DIP OD1)
D2P_MLIGHT = 0.023       # DESI DR2 with the oscillation prior (decisive; NO)
D6_MBB_FAV, D6_MBB_FLOOR = 0.122, 0.028   # KamLAND-Zen (most favourable / floor comparison)
TAU_SK = 2.4e34          # Super-K p -> e+ pi0 (D7)
TAU_HK = 1.0e35          # Hyper-K reach (DIP future-reach list, from memory there)
TAU_DIP = 3.62e30        # DIP route 1 at M_S = m_R, |yy'| = 1e-2
M_R = 45179895474961.92

LINES = []


def out(s=''):
    LINES.append(s)
    print(s)


def chart(u):
    ml = 10 ** (ML_LO + u[0] * (ML_HI - ML_LO))
    return ml, math.pi * u[1], math.pi * u[2], 2 * math.pi * u[3], 2 * math.pi * u[4]


def light(ml, rho, sig):
    m1 = ml
    m2 = math.sqrt(ml ** 2 + DM21)
    m3 = math.sqrt(ml ** 2 + DM31)
    c12sq, c13sq = 1 - S12SQ, 1 - S13SQ
    # m = U D U^T with U = U_PDG diag(e^{i rho}, 1, e^{i sigma}); U_e1 = c12 c13, U_e2 = s12 c13, U_e3 = s13 e^{-i delta}
    a = c12sq * c13sq * m1 * np.exp(2j * rho)
    b = S12SQ * c13sq * m2
    c = S13SQ * m3 * np.exp(2j * (sig - DELTA))
    return m1 + m2 + m3, abs(a + b + c), (m1, m2, m3)


def meff(M):
    M = [abs(x) for x in M]
    s2 = sum(x * x for x in M)
    s4 = sum(x ** 4 for x in M)
    return math.sqrt(s4 / s2)


def load_checkpoint(path):
    """index exact points by (job key) -> list of (u, record)"""
    idx = {}
    with open(path) as f:
        for line in f:
            o = json.loads(line)
            key = o.get('jid')
            k = o.get('k')
            card = o.get('card')
            hist = o.get('history')
            zt = None
            res = o.get('res') or {}
            for p in res.get('exact', []):
                idx.setdefault((k, card, hist), []).append(p)
    return idx


def match(idx, k, card, hist, u):
    best, bd = None, 1e9
    for p in idx.get((k, card, hist), []):
        d = max(abs(a - b) for a, b in zip(p['u'], u))
        if d < bd:
            best, bd = p, d
    return best, bd


def proton(mS):
    """DIP route 1: lifetime at |yy'| = 1e-2, and the |yy'| that saturates Super-K and Hyper-K."""
    tau = TAU_DIP * (mS / M_R) ** 4
    return tau, 1e-2 * math.sqrt(tau / TAU_SK), 1e-2 * math.sqrt(tau / TAU_HK)


def row(setname, kind, k, card, hist, parities, sgn, u, M, Mwr, sigma, rec=None, extra=None):
    ml, rho, sig, rhoL, sigL = chart(u)
    S, mbb, ms = light(ml, rho, sig)
    me = meff(M)
    gap = math.sqrt(2 * sigma) * me
    mS = math.sqrt(max(2 * (sigma - 1), 0.0)) * me
    tau, ySK, yHK = proton(mS)
    r = dict(set=setname, kind=kind, k=k, card=card, hist=hist, parities=parities, sgn=sgn,
             u=u, M=[abs(x) for x in M], M_WR=Mwr, sigma=sigma, M_eff=me, gap=gap, m_shape=mS,
             ml_eV=ml, Sigma_eV=S, mbb_eV=mbb, rho=rho, sigma_maj=sig, rhoL=rhoL, sigmaL=sigL,
             tau_route1=tau, yy_max_SK=ySK, yy_HK_reach=yHK)
    if rec is not None:
        r['rec_ml'] = rec.get('ml')
        r['rec_Sigma'] = rec.get('Sigma')
        r['rec_mbb'] = rec.get('mbb')
        r['rec_vt'] = rec.get('vt', {}).get('re') if isinstance(rec.get('vt'), dict) else rec.get('vt')
        r['rec_Delta'] = rec.get('Delta')
        r['rec_delta'] = rec.get('delta')
        r['rec_s23'] = rec.get('s23')
        dbl = rec.get('doublet') or {}
        r['rec_sin2'] = dbl.get('sin2')
        r['rec_yt_PS'] = dbl.get('y_t_PS')
    if extra:
        r.update(extra)
    return r


def summarise(rows, name):
    out('')
    out('=== %s: %d carriers ===' % (name, len(rows)))
    if not rows:
        return {}
    def rng(key, scale=1.0):
        v = [r[key] * scale for r in rows]
        return min(v), float(np.median(v)), max(v)
    s = {}
    for key, sc, unit in [('ml_eV', 1e3, 'meV'), ('Sigma_eV', 1e3, 'meV'), ('mbb_eV', 1e3, 'meV'),
                          ('M_WR', 1.0, 'GeV'), ('sigma', 1.0, ''), ('M_eff', 1.0, 'GeV'),
                          ('gap', 1.0, 'GeV'), ('m_shape', 1.0, 'GeV')]:
        lo, med, hi = rng(key, sc)
        s[key] = (lo, med, hi)
        out('  %-8s min %.4g  median %.4g  max %.4g %s' % (key, lo, med, hi, unit))
    nD2 = sum(1 for r in rows if r['Sigma_eV'] < D2_SIGMA)
    nD2p = sum(1 for r in rows if r['ml_eV'] < D2P_MLIGHT)
    nLeg = sum(1 for r in rows if r['mbb_eV'] >= 0.009)
    nLeg20 = sum(1 for r in rows if r['mbb_eV'] >= 0.020)
    out('  Sigma < 64.2 meV (D2, reported only): %d of %d' % (nD2, len(rows)))
    out('  m_1 < 23 meV (D2\', decisive; a chart input): %d of %d' % (nD2p, len(rows)))
    out('  m_bb >= 9 meV (LEGEND-1000/nEXO optimistic reach): %d; >= 20 meV: %d; any >= 28 meV (KamLAND-Zen floor '
        'comparison): %d' % (nLeg, nLeg20, sum(1 for r in rows if r['mbb_eV'] >= D6_MBB_FLOOR)))
    sg = {}
    for r in rows:
        sg[r['sgn']] = sg.get(r['sgn'], 0) + 1
    out('  vt sign counts: %s ; parities: %s' % (sg, sorted(set(tuple(r['parities']) for r in rows))))
    nHK = sum(1 for r in rows if r['tau_route1'] < TAU_HK)
    nSKdisc = sum(1 for r in rows if r['tau_route1'] < TAU_SK / 10)
    out('  reading G, DIP route 1 at |yy\'| = 1e-2: lifetime < Hyper-K reach (1e35 yr) at %d of %d; '
        'DIP-DISCRIMINATING (< 2.4e33 yr) at %d of %d' % (nHK, len(rows), nSKdisc, len(rows)))
    lo, med, hi = rng('tau_route1')
    out('  route-1 lifetime at |yy\'| = 1e-2: %.3g - %.3g yr (median %.3g)' % (lo, hi, med))
    M1 = [min(r['M']) for r in rows]
    out('  lightest heavy neutrino M_1: %.3g - %.3g GeV (median %.3g)' % (min(M1), max(M1), float(np.median(M1))))
    s2 = [r['rec_sin2'] for r in rows if r.get('rec_sin2') is not None]
    if s2:
        out('  X_L share of the light Higgs sin^2 theta (rows with a recorded value, %d): %.3f - %.3f'
            % (len(s2), min(s2), max(s2)))
    s['M1'] = (min(M1), max(M1))
    s['n_D2'] = nD2
    s['n'] = len(rows)
    return s


def main():
    out('jp_carriers.py: light-neutrino parameters and scales of the W_B carriers (read from the records)')
    out('python %s, numpy %s from %s' % (sys.version.split()[0], np.__version__, os.path.dirname(np.__file__)))
    tsn = json.load(open(os.path.join(RES, 'tsn_run_run1.json')))
    tst = json.load(open(os.path.join(RES, 'tst_run_run1.json')))
    out('tsn head: %s ; tst head: %s' % (tsn['head'], tst['head']))
    idx_tsn = load_checkpoint(os.path.join(RES, 'tsn_run_run1_checkpoint.jsonl'))
    idx_tst = load_checkpoint(os.path.join(RES, 'tst_run_run1_checkpoint.jsonl'))
    out('checkpoint jobs indexed: tsn %d, tst %d' % (len(idx_tsn), len(idx_tst)))

    allrows = {'TSN': [], 'TST-z2': [], 'TST-z1': []}
    worst = {'ml': 0.0, 'Sigma': 0.0, 'mbb': 0.0, 'u': 0.0}

    # --- TSN: the 42 carriers, as listed by Test S-nu-T stage A
    for c in tst['carriers']['list']:
        src = c['sources'][0]
        card, hist = src.split('|')
        rec, du = match(idx_tsn, c['k'], card, hist, c['u'])
        r = row('TSN', c['kind'], c['k'], card, hist, c['parities'], c['sgn'], c['u'], c['M'], c['M_eval'],
                c['sigma'], rec=rec if du < 1e-12 else None, extra={'u_match': du})
        allrows['TSN'].append(r)

    # --- TST z2 and z1: cells (per_k entries with sigma at M_k >= sigma_hi) and converged strict fixed points
    for zt, name in [('z2', 'TST-z2'), ('z1', 'TST-z1')]:
        s = tst['decisive'][zt]['sets']['decisive']
        for ks, pk in s['per_k'].items():
            k = int(ks)
            for e in pk['entries']:
                if e['link']['cell'] != k:          # L1-consistent cell entries only
                    continue
                me = meff(e['M'])
                sig = (X_K[k] * M_K[k]) ** 2 / (2 * T_K ** 2 * me ** 2)
                if sig < SIGMA_HI:
                    continue
                key_hist = e['history']
                rec, du = match(idx_tst, k, e['card'], key_hist, e['u'])
                if rec is None or du > 1e-12:
                    # the tst checkpoint keys may carry the threshold; fall back to the entry's own numbers
                    rec = None
                allrows[name].append(row(name, 'cell', k, e['card'], e['history'], e['parities'], e['sgn'],
                                         e['u'], e['M'], e['M_WR'], sig, rec=rec,
                                         extra={'u_match': du, 'rec_vt': e['vt'], 'rec_Delta': e['Delta'],
                                                'rec_sin2': e['sin2'], 'rec_yt_PS': e['y_t_PS'],
                                                'z_dom': e['z_dom']}))
        for fr in s['fixed_point']['rows']:
            if fr.get('status') != 'converged' or not fr.get('strict_star'):
                continue
            if fr.get('sigma_star') is None or fr['sigma_star'] < SIGMA_HI:
                continue
            allrows[name].append(row(name, 'fp', fr['k'], fr['card'], fr['history'], fr['parities'], fr['sgn'],
                                     fr['u'], fr['M_p'], fr['M_star'], fr['sigma_star'],
                                     extra={'r_star': fr.get('r_star')}))

    # cross-checks against the frozen code's recorded values
    for name, rows in allrows.items():
        for r in rows:
            if r.get('rec_ml') is not None:
                worst['ml'] = max(worst['ml'], abs(r['rec_ml'] / r['ml_eV'] - 1))
                worst['Sigma'] = max(worst['Sigma'], abs(r['rec_Sigma'] / r['Sigma_eV'] - 1))
                worst['mbb'] = max(worst['mbb'], abs(r['rec_mbb'] - r['mbb_eV']) / max(r['rec_mbb'], 1e-6))
    nmatched = sum(1 for rows in allrows.values() for r in rows if r.get('rec_ml') is not None)
    out('')
    out('cross-check (recomputed vs recorded at %d matched exact points): worst rel. dev. m_1 %.2e, Sigma %.2e, '
        'm_bb %.2e' % (nmatched, worst['ml'], worst['Sigma'], worst['mbb']))
    # check the recorded angles of the matched points
    angles = set()
    for rows in allrows.values():
        for r in rows:
            if r.get('rec_delta') is not None:
                angles.add((round(r['rec_delta'], 6), round(r['rec_s23'], 6)))
    out('recorded (delta [rad], s23^2) at matched points: %s (212 deg = %.6f rad)' % (sorted(angles),
                                                                                     math.radians(212)))

    summaries = {}
    for name in ['TSN', 'TST-z2', 'TST-z1']:
        summaries[name] = summarise(allrows[name], name)

    # per-carrier table (TST-z2: the current tail rule's carriers; TSN listed in the json)
    for name in ['TST-z2', 'TST-z1', 'TSN']:
        out('')
        out('--- %s per carrier: kind k card|hist sgn  M_WR[GeV]  sigma  M3[GeV]  gap[GeV]  m_shape[GeV]  '
            'm1[meV]  Sigma[meV]  mbb[meV]  tau_r1(1e-2)[yr]' % name)
        for r in sorted(allrows[name], key=lambda x: (x['kind'], x['M_WR'])):
            out('  %-4s k%d %-8s|%s %+d  %.3e  %6.2f  %.3e  %.3e  %.3e  %6.2f  %6.2f  %6.2f  %.2e' % (
                r['kind'], r['k'], r['card'], r['hist'], r['sgn'], r['M_WR'], r['sigma'], max(r['M']), r['gap'],
                r['m_shape'], r['ml_eV'] * 1e3, r['Sigma_eV'] * 1e3, r['mbb_eV'] * 1e3, r['tau_route1']))

    # union band (all three sets) and the current-rule band
    out('')
    for label, names in [('current tail rule (TST-z2) + z1', ['TST-z2', 'TST-z1']),
                         ('all three sets', ['TSN', 'TST-z2', 'TST-z1'])]:
        rows = [r for n in names for r in allrows[n]]
        S = [r['Sigma_eV'] * 1e3 for r in rows]
        B = [r['mbb_eV'] * 1e3 for r in rows]
        L = [r['ml_eV'] * 1e3 for r in rows]
        out('band over %s (%d rows): m_1 %.2f-%.2f meV, Sigma %.2f-%.2f meV, m_bb %.2f-%.2f meV' % (
            label, len(rows), min(L), max(L), min(S), max(S), min(B), max(B)))

    json.dump({'rows': allrows, 'summaries': summaries, 'cross_check': worst, 'n_matched': nmatched},
              open(OUT_JSON, 'w'), indent=1, default=str)
    with open(OUT_TXT, 'wb') as f:
        f.write(('\n'.join(LINES) + '\n').encode('utf-8'))


if __name__ == '__main__':
    main()

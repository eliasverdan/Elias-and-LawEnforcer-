# E6 check, part 2: the packages that are not in results/bau*-type files, rho_Lambda^(1/4), and the chance estimate.
# Read-only on the record.  Run: py -3.11 e6_other_packages.py
import json, os, glob, math, statistics as st
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
RES = os.path.join(SR, 'results')
NOTES = os.path.join(SR, 'studies')
R_THR, TUNE = 0.980392, 10.0


def stats(v):
    v = sorted(v)
    n = len(v)
    if n == 0:
        return 'n 0'
    f = lambda lo, hi: sum(1 for x in v if lo <= x <= hi) / n
    return ('n %4d  min %8.3g  med %6.3g  max %6.3g meV | in 1.5-3.5: %5.1f %%  in 1.12-4.48: %5.1f %%  < 0.1: %5.1f %%'
            % (n, v[0], st.median(v), v[-1], 100 * f(1.5, 3.5), 100 * f(1.12, 4.48), 100 * f(0, 0.1)))


def walk(o, out, need):
    if isinstance(o, dict):
        if all(k in o for k in need):
            out.append(o)
        for v in o.values():
            walk(v, out, need)
    elif isinstance(o, list):
        for v in o:
            walk(v, out, need)


print('=' * 118)
print('A. Test DIP, T0 (type I only, Dirac matrix = up-type masses x V_L, cap on the heaviest Majorana mass)')
d = json.load(open(os.path.join(RES, 'dip_run.json')))['T0']
print('  primary NO: m_min = %.3f meV, Sigma at m_min %.2f meV; accepted interval (eV) %s' %
      (1e3 * d['primary']['NO']['mmin']['m_min'], 1e3 * d['primary']['NO']['mmin']['Sigma_at_m_min'],
       d['primary']['NO']['accepted_intervals']))
print('  primary IO: m_min = %.3f meV' % (1e3 * d['primary']['IO']['mmin']['m_min']))
u = {k: 1e3 * v['mmin']['m_min'] for k, v in d['U_NO'].items()}
print('  input variations (n %d): m_min %.3f (%s) to %.3f (%s) meV' %
      (len(u), min(u.values()), min(u, key=u.get), max(u.values()), max(u, key=u.get)))
c = {k: 1e3 * v['mmin']['m_min'] for k, v in d['C'].items() if isinstance(v, dict) and 'mmin' in v}
for k, v in c.items():
    print('    variant %-42s m_min %.3f meV' % (k, v))
print('  most favourable 3 sigma corner: %.3f meV' % (1e3 * d['NO_most_favourable']['m_min']))
h = [1e3 * v['mmin']['m_min'] for v in d['haar'].values() if v['mmin'].get('m_min') is not None]
print('  Haar-random V_L (floor of each draw): ', stats(h))

print('=' * 118)
print('B. Test Y (declared Yukawa sector, types I + II, 33 parameters), results/ty_run_run1.json')
t = json.load(open(os.path.join(RES, 'ty_run_run1.json')))
print('  verdict:', t['verdict'])
good = []
for k, j in t['jobs'].items():
    b = j['best']
    o = 'IO' if '-IO' in k else 'NO'
    print('    %-16s %-5s chi2 %9.3g  %s m_lightest %8.4f meV  Sigma %6.1f  m_bb %7.3f meV  delta %5.0f  typeII share %.2g'
          % (k, j['label'], j['chi2'], o, 1e3 * b['m_lightest_low_eV'], 1e3 * b['sum_mnu_low_eV'], 1e3 * b['mbb_low_eV'],
             b['delta_pmns_deg'], b['typeII_share']))
    if j['label'] == 'GOOD' and o == 'NO':
        good.append(1e3 * b['m_lightest_low_eV'])
print('  NO jobs labelled GOOD, best point of each (search end points, not a profile):', stats(good))
p = t['profiles']['V2']['NO']
print('  frozen profile in log10(m_lightest/eV), NO: ' +
      ', '.join('%.2f: %.3g' % (r['q'], r['chi2']) for r in p['logml']))
print('  frozen profile in log10(m_bb/eV), NO:       ' +
      ', '.join('%.2f: %.3g' % (r['q'], r['chi2']) for r in p['logmbb']))

print('=' * 118)
print('C. Tests PT, PT-A, PT-A2 (Hermitian / aligned Yukawa premise), notes/premise_tests_2026-11-16/working/*.jsonl')
W = os.path.join(NOTES, 'premise_tests_2026-11-16', 'working')
rows = {}
for f in sorted(glob.glob(os.path.join(W, '*.jsonl'))):
    for line in open(f):
        try:
            o = json.loads(line)
        except Exception:
            continue
        out = []
        walk(o, out, ('m_lightest_eV', 'chi2'))
        for e in out:
            if e['chi2'] < 12:
                key = (round(e['chi2'], 3), round(1e3 * e['m_lightest_eV'], 3))
                rows[key] = (os.path.basename(f), o.get('tag') or o.get('cname') or o.get('premise'),
                             o.get('ordering') or e.get('ordering'), e)
grp = {}
for (chi, ml), (f, tag, order, e) in sorted(rows.items()):
    if chi > 0.01:
        print('    chi2 %6.3f  m_lightest %6.3f meV  m_bb %6.3f meV  delta %5.1f  typeII share %.2f  [%s; %s; %s]' %
              (chi, ml, 1e3 * e.get('mbb_eV', float('nan')), e.get('delta_pmns_deg', float('nan')),
               e.get('typeII_share', float('nan')), f, tag, order))
    grp.setdefault((f, str(tag), str(order), 'chi2 < 0.01' if chi <= 0.01 else '0.01 < chi2 < 12'), []).append(ml)
for k in sorted(grp):
    print('  %-22s %-28s %-3s %-16s' % k, stats(grp[k]))
print('  all stored NO points with chi2 < 12:', stats([k[1] for k, v in rows.items() if v[2] == 'NO']))

print('=' * 118)
print('D. Test GL-NR (the BAU-type fits rerun in the gauge-loop window), notes/gl_mechanisms_2026-11-06/glnr/search_out')
pas, strict = {}, {}
for f in sorted(glob.glob(os.path.join(NOTES, 'gl_mechanisms_2026-11-06', 'glnr', 'search_out', '*.json'))):
    out = []
    walk(json.load(open(f)), out, ('ml', 'R_lo', 'accepted', 'DL2', 'Delta'))
    for e in out:
        if e.get('accepted') and e['R_lo'] >= R_THR and e['R_core_lo'] >= R_THR / 2 and not e['DL2']:
            key = (round(e['ml'], 12), round(e['R_lo'], 9))
            pas[key] = 1e3 * e['ml']
            if e.get('hierarchical') and e['Delta'] <= TUNE:
                strict[key] = 1e3 * e['ml']
print('  passing:', stats(list(pas.values())))
print('  strict: ', stats(list(strict.values())))

print('=' * 118)
print('E. Tests GL-JN, GL-JN2 (non-thermal history at point A): the admitted pools')
for lab, rel in (('GL-JN  S1_candidates_run2', ('gl_joint_nt_2026-11-10', 'gljn', 'out', 'S1_candidates_run2.json')),
                 ('GL-JN2 S1_candidates_run1', ('gl_joint_nt2_2026-11-11', 'gljn2', 'out', 'S1_candidates_run1.json'))):
    o = json.load(open(os.path.join(NOTES, *rel)))
    for key in ('distinct', 'candidates'):
        v = o[key]
        print('  %s %-10s' % (lab, key), stats([1e3 * e['ml'] for e in v]))
        if key == 'candidates':
            for e in v:
                print('      candidate: m1 %.3f meV, Sigma %.2f meV, m_bb %.3f meV, delta %.0f deg, s23^2 %.3f, M3 %.3e'
                      % (1e3 * e['ml'], 1e3 * e['Sigma'], 1e3 * e['mbb'], math.degrees(e['delta']), e['s23'],
                         e['M'][2] if isinstance(e.get('M'), list) else float('nan')))

print('=' * 118)
print('F. Benchmark IV (September, pre-spectral-route flavour benchmark): stored light-neutrino matrix')
b = json.load(open(os.path.join(RES, 'benchmark_IV_neutrino_high_precision.json')))
m = np.array([[complex(x.replace(' ', '')) for x in row] for row in b['mnu_GeV']])
sv = sorted(np.linalg.svd(m, compute_uv=False) * 1e12)
print('  singular values of mnu: m1 %.4f, m2 %.4f, m3 %.4f meV; sum %.2f meV; dm21 %.3e, dm31 %.3e eV^2' %
      (sv[0], sv[1], sv[2], sum(sv), (sv[1] ** 2 - sv[0] ** 2) * 1e-6, (sv[2] ** 2 - sv[0] ** 2) * 1e-6))
print('  heavy masses (GeV):', ['%.3e' % float(x) for x in b['heavy_masses_GeV']])

print('=' * 118)
print('G. rho_Lambda^(1/4) from stated inputs (ALL FROM MEMORY: Planck 2018 TT,TE,EE+lowE+lensing)')
hbar_GeVs = 6.582119569e-25          # GeV s (exact by SI definition)
c_m = 299792458.0                     # m/s
Mpc = 3.0856775814913673e22           # m
G_GeV = 6.70883e-39                   # GeV^-2 (CODATA 2018, hbar = c = 1)
for h0, OL in ((0.6736, 0.6847), (0.674, 0.685), (0.73, 0.70)):
    H = h0 * 100e3 / Mpc * hbar_GeVs  # GeV
    rho_c = 3 * H ** 2 / (8 * math.pi * G_GeV)
    rho = OL * rho_c
    print('  h = %.4f, Omega_L = %.4f: H0 = %.4e GeV, rho_c = %.4e GeV^4, rho_L = %.4e GeV^4, rho_L^(1/4) = %.4f meV'
          % (h0, OL, H, rho_c, rho, rho ** 0.25 * 1e12))
T = 2.2415
print('  (rho_L^(1/4) changes by 4 per cent between h = 0.674 and 0.73; "2.24 meV" is used below.)')

print('=' * 118)
print('H. Chance of landing within a factor 2 of 2.24 meV, i.e. in [1.12, 4.48] meV, for simple reference spreads')
lo, hi = T / 2, 2 * T
dm21, dm31 = 7.49e-5, 2.513e-3
print('  NO sums at the window ends: m1 = %.2f meV -> Sigma %.2f meV; m1 = %.2f meV -> Sigma %.2f meV; m1 = 0 -> %.2f' %
      (lo, 1e3 * (lo * 1e-3 + math.sqrt(lo ** 2 * 1e-6 + dm21) + math.sqrt(lo ** 2 * 1e-6 + dm31)),
       hi, 1e3 * (hi * 1e-3 + math.sqrt(hi ** 2 * 1e-6 + dm21) + math.sqrt(hi ** 2 * 1e-6 + dm31)),
       1e3 * (math.sqrt(dm21) + math.sqrt(dm31))))
for a, bb in ((0, 10), (0, 23), (1.3, 23), (2.9, 23)):
    print('  uniform on [%.1f, %.0f] meV:          P = %.2f' % (a, bb, (min(hi, bb) - max(lo, a)) / (bb - a)))
for a, bb in ((1e-4, 23), (0.1, 23), (1.0, 23), (1.3, 23), (0.1, 10)):
    print('  log-uniform on [%.4g, %.0f] meV:   P = %.2f' %
          (a, bb, (math.log(min(hi, bb)) - math.log(max(lo, a))) / (math.log(bb) - math.log(a))))
print('  Haar-V_L floors of DIP T0 (50 draws): fraction in window %.2f' % (sum(1 for x in h if lo <= x <= hi) / len(h)))

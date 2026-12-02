"""r7_robust.py -- referee: robustness numbers, from GL-NR's stored evaluations (no new evaluation).
(a) Reading (ii) (Lambda_beta = the window's Lambda_b): for each admitted window pass of classes H2/H1 (absolute band,
    record Lambda_beta band), the Lambda_beta,max that would readmit it, in units of the window's Lambda_b,max(k).
(b) With the record's Lambda_beta band but the triplet floor raised to GL-W's computed scalar floor (M_Delta >=
    0.633 M_WR): the P_F margin of each window pass.
(c) The continuous-k gap of class P_F (moving band) and of reading (ii) for H2 points: GL-NR's gap is the smallest
    M_3/m3max(k) over its evaluated k (the K_C grid and k_need).  By the H2 scaling the P_F margin of an H2 point moves
    with k as whi/vt ~ k^-2 hi(k)/hi(k0) (absolute band) or k^-4 (moving band), and M_3/m3max(k) ~ 1/k; so the smallest
    ratio a point reaches while admitted is at the k where its margin reaches 1 (within [1.14, 1.70]).  R_lo is
    unchanged by k with the absolute band (exact) and rises by 0.4-1.0 % with the moving band (GL-NR R8), so admission
    in R is kept.
Output: r7_robust_run1_output.txt."""
import sys
import json
import math
import pathlib
sys.dont_write_bytecode = True
import r1_lib_lb as LB
HERE = pathlib.Path(__file__).resolve().parent
GLNR = HERE.parent.parent / 'glnr'
MR = 45179895474961.92
W0 = 118155675007304.02
LAM_U, MPL = 1.352709035781532e15, 2.435e18
D_ADD = 1.0 / (32 * math.pi ** 2)
R_THR = 6.00e-10 / 6.12e-10
M3K = 0.5681 * MR / 0.540755          # m3max(k) = M3K * k


class Tee:
    def __init__(self, p):
        self.f = open(p, 'w', encoding='utf-8', newline='\n')
        self.o = sys.stdout

    def write(self, s):
        self.o.write(s)
        self.f.write(s)

    def flush(self):
        pass


sys.stdout = Tee(HERE / 'r7_robust_run2_output.txt')   # run 1 kept: its P_F reading used the absolute band (bug)


def num(v):
    return float(v) if isinstance(v, str) else v


def strict(o):
    return bool(o.get('accepted') and num(o['R_lo']) >= R_THR and num(o['R_core_lo']) >= R_THR / 2 and not o['DL2']
                and o['hierarchical'] and o['Delta'] <= 10.0)


def ceff(Ls, lam):
    return (math.log(lam ** 2) - Ls) / (32 * math.pi ** 2)


def hi_of(Ls, lam_hi):
    c = ceff(Ls, lam_hi)
    return (2 * c if c >= 0 else c / 2) + D_ADD


rows = []
for p in sorted((GLNR / 'search_out').glob('job_*.json')):
    jb = json.loads(p.read_text(encoding='utf-8'))
    j = jb['job']
    for e in jb['res']['exact']:
        if 'M' in e:
            rows.append(('job %d' % j['idx'], j['hist'], j['band'], 'mov', j['k'], j['ang'] == 'BF', e,
                         e['sgn'] * e['avt']))
for p in sorted((GLNR / 'carry_out').glob('*.jsonl')):
    for line in open(p, encoding='utf-8'):
        r = json.loads(line)
        if not r.get('error'):
            rows.append((r['src'], r['hist'], r['band'], r['tail'], r['k'], r['bf'], r['out'], r['out']['vt_used']))

print('(a), (b): absolute-band window passes (record Lambda_beta band), classes H2/H1')
best = {}
for src, hist, band, tail, k, bf, o, vt in rows:
    if band != 'abs' or tail != 'mov' or not strict(o) or vt <= 0:
        continue
    pf = o.get('pf') or {}
    if not pf.get('pf_consistent') or not (1.14 - 1e-12 <= k <= 1.70 + 1e-12 and max(o['M']) <= M3K * k):
        continue
    w = k * W0
    Ls = math.log(LAM_U ** 2) - 32 * math.pi ** 2 * pf['c_eff_Lambda']
    md_lo = MR / 3.0
    hi_need = abs(vt) * md_lo ** 2 / (4 * w * pf['T_b'])
    lam_need = math.exp(0.5 * (32 * math.pi ** 2 * (hi_need - D_ADD) / 2.0 + Ls))
    lb = LB.lb_range(k)
    margin_rec = pf['window_abs_vt'][1] / abs(vt)
    margin_floor = margin_rec * (md_lo / (0.633 * k * MR)) ** 2
    key = (hist, round(max(o['M']), -6), round(k, 4))
    best[key] = (hist, bf, k, max(o['M']), lam_need, lam_need / lb[1], margin_rec, margin_floor, src)
vals = sorted(best.values(), key=lambda x: x[5])
print('distinct (history, M_3, k) window passes: %d' % len(vals))
print('(a) Lambda_beta,max needed to readmit, in units of the window Lambda_b,max(k); smallest five:')
for v in vals[:5]:
    print('  %s bf %-5s k %.4f M_3 %.4e : Lambda_beta,need %.3e GeV = %.1f x Lambda_b,max(k) (%s)'
          % (v[0], v[1], v[2], v[3], v[4], v[5], v[8]))
print('  largest: %.1f x ; best-fit passes: %s' % (vals[-1][5], ', '.join('%.1f x (k %.2f %s)' % (v[5], v[2], v[0])
                                                                       for v in vals if v[1])))
mf = sorted(best.values(), key=lambda x: -x[7])
print('(b) margin with the record band but M_Delta >= 0.633 M_WR: largest %.3f (%s k %.2f M_3 %.3e), smallest %.3f'
      % (mf[0][7], mf[0][0], mf[0][2], mf[0][3], mf[-1][7]))

print('\n(c) continuous-k gap (H2 points: search points and carry-over of H2 points; k-scaling of the P_F margin)')
for reading in ('P_F moving band, record Lambda_beta band', 'reading (ii), absolute band', 'reading (ii), moving band'):
    cand = []
    for src, hist, band, tail, k, bf, o, vt in rows:
        if hist != 'H2' or tail != 'mov' or not strict(o) or vt <= 0:
            continue
        pf = o.get('pf') or {}
        if not pf or pf.get('T_b') is None:
            continue
        mov = reading.startswith('P_F') or reading.endswith('moving band')   # run 2: P_F is the moving band
        if (band == 'mov') != mov and reading.startswith('P_F'):
            continue
        if not reading.startswith('P_F') and band != ('mov' if mov else 'abs'):
            continue
        M3 = max(o['M'])
        Ls = math.log(LAM_U ** 2) - 32 * math.pi ** 2 * pf['c_eff_Lambda']
        w = k * W0
        md0 = MR * (k if mov else 1.0)
        # margin at this k in the reading, then scaled to k'
        if reading.startswith('P_F'):
            m_k = pf['window_abs_vt'][1] / abs(vt)
        else:
            m_k = 4 * hi_of(Ls, LB.lb_range(k)[1]) * w * pf['T_b'] / (md0 / 3.0) ** 2 / abs(vt)
        bestr = None
        kk = 1.14
        while kk <= 1.70 + 1e-9:
            if reading.startswith('P_F'):
                m = m_k * (k / kk) ** 4
            else:
                m = m_k * (k / kk) ** (4 if mov else 2) * hi_of(Ls, LB.lb_range(kk)[1]) / hi_of(Ls, LB.lb_range(k)[1])
            ratio = M3 / (M3K * kk)
            if m >= 1.0 and (bestr is None or ratio < bestr[0]):
                bestr = (ratio, kk, m)
            kk += 0.0025
        if bestr:
            cand.append((bestr[0], bestr[1], bestr[2], M3, bf, src))
    if not cand:
        print('  %s: no H2 evaluation admitted at any k in [1.14, 1.70]' % reading)
        continue
    for bfsel, name in ((True, 'best fit'), (False, 'angles free')):
        c = [x for x in cand if x[4] == bfsel]
        if c:
            g = min(c, key=lambda x: x[0])
            print('  %-42s %-11s continuous gap %.4f at k %.4f (M_3 %.4e, margin %.3f, %s) ; f_need %.3f'
                  % (reading, name, g[0], g[1], g[3], g[2], g[5], 0.5681 * g[0]))
print('done')

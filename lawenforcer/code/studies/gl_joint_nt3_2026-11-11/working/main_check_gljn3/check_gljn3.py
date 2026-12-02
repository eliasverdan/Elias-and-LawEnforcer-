# Main-session check of Test GL-JN3 from the stored records (standard library only; reads, writes nothing but stdout).
# Run from N/gl_joint_nt3_2026-11-11/ :  python -B working/main_check_gljn3/check_gljn3.py
import json, math, hashlib, os

OUT = 'gljn3/out/'
PREFIX = '33ab81bf72ff0298d48af27c2fe77518c78eacd3722d495050cb62f39b9187ec'
A_JSON = '../gl_mechanisms_2026-11-06/glhe/out/A.json'
bad = []


def J(name):
    return json.load(open(OUT + name))


def chk(label, ok, detail=''):
    print(('  ok   ' if ok else '  FAIL ') + label + (' : ' + detail if detail else ''))
    if not ok:
        bad.append(label)


# 0. the freeze
b = open('working/GLJN3_PROTOCOL.txt', 'rb').read()
marker = b'----- marker: everything above this line is frozen -----'
cut = b.index(marker) + len(marker)
h = hashlib.sha256(b[:cut]).hexdigest()
print('0. freeze')
chk('prefix sha256', h == PREFIX, '%s, %d bytes' % (h[:16], cut))
t_freeze = os.path.getmtime('working/GLJN3_FREEZE_WITNESS.txt')
dec = [f for f in os.listdir(OUT) if f.endswith('.json') and (f[:3] in ('S2_', 'S3_', 'M_c', 'F_c', 'O_c'))]
early = [f for f in dec if os.path.getmtime(OUT + f) < t_freeze]
chk('decisive records written after the freeze', not early, '%d records; early: %s' % (len(dec), early))
nohash = []
for f in dec:
    d = J(f)
    if d.get('frozen_prefix_sha256') != PREFIX:
        nohash.append(f)
chk('decisive records carry the prefix hash', not nohash, str(nohash))

A = json.load(open(A_JSON))
bA = {int(k): v for k, v in A['b_nonzero'].items()}
aA = A['a']
print('   point A: a %.10f, b %s' % (aA, bA))

for c, name in ((1, 'K1'), (2, 'K2')):
    print('\n===== %s =====' % name)
    recs = {it: J('S2_c%d_it%d.json' % (c, it)) for it in (0, 1)}
    # 1. the completed boundary
    print('1. boundary')
    for it in (0, 1):
        fb = recs[it]['final_boundary']
        bb = {int(k): v for k, v in fb['b_nonzero'].items()}
        a = fb['a']
        tie = max(abs(bb[125] - 0.5 * bb[84]), abs(bb[127] - (bb[85] + bb[86])), abs(bb[128] + bb[85]),
                  abs(bb[136] - bb[93]))
        dirn = max(abs(bb[k] / a - bA[k] / aA) / abs(bA[k] / aA) for k in (84, 85, 86, 93))
        chk('it %d: eight entries, tied coefficients' % it, len(bb) == 8 and tie < 1e-15, 'max dev %.1e' % tie)
        chk('it %d: direction is A\'s (b/a)' % it, dirn < 1e-12, 'max rel dev %.1e' % dirn)
        p = fb['p']
        chk('it %d: other boundary numbers are A\'s' % it,
            p['pF'] == 0.3 and p['q'] == 3.0 and p['sAS'] == 1.0 and p['sFS'] == 1.0 and fb['Lb'] == 1.5e15,
            'sAF %.10f' % p['sAF'])
    # 2. S2b
    print('2. S2b at iteration 0')
    s2b = recs[0]['S2b']
    m0 = s2b['base_point']['Mh_dK1']
    tr = s2b['sAF_trials']
    print('   base M_h(dK1) %.6f at sAF 1; window fails: %s' % (m0, not (122.2 <= m0 <= 128.2)))
    first = 1.0 - (125.0 - m0) / 400.0
    print('   first trial sAF %.10f ; 1 - (125 - M_h)/400 = %.10f' % (tr[0]['sAF'], first))
    for i, t in enumerate(tr):
        acc = abs(t['Mh_dK1'] - 125.0) <= 1.0
        print('   trial %d: sAF %.10f a %.10f M_h(dK1) %.6f  |.-125| %.4f  accept %s' % (
            i + 1, t['sAF'], t['a'], t['Mh_dK1'], abs(t['Mh_dK1'] - 125.0), acc))
        chk('trial %d acceptance as recorded' % (i + 1), acc == (i == len(tr) - 1))
    if len(tr) == 2:
        sl = (tr[0]['Mh_dK1'] - m0) / (tr[0]['sAF'] - 1.0)
        sec = tr[0]['sAF'] + (125.0 - tr[0]['Mh_dK1']) / sl
        print('   secant from (1, base) and trial 1: slope %.2f, next %.10f (recorded %.10f)' % (sl, sec, tr[1]['sAF']))
    # 3. final record, flags from the raw numbers
    print('3. final record (iteration 1), flags recomputed')
    f = recs[1]['final']
    mh, mhk = f['Mh'], f['Mh_dK1']
    hs = f['hess']
    chk('N3 window 122.2-128.2 on M_h with dK1', 122.2 <= mhk <= 128.2, '%.6f / %.6f' % (mh, mhk))
    chk('Hessian: 10 zero modes, none negative', hs['nzero'] == 10 and hs['n_neg'] == 0,
        'lowest non-zero %+.7f; mirror %+.7f' % (hs['lowest_nonzero'], f['hess_mirror']['lowest_nonzero']))
    par = f['parity']
    chk('parity control', max(par['at_Lb']['dV_max'], par['at_mR']['dV_max'], par['at_mu_e']['dV_max']) < 1e-12
        and par['gL_minus_gR_max'] == 0.0, 'Lb %.1e mR %.1e mu_e %.1e' % (
            par['at_Lb']['dV_max'], par['at_mR']['dV_max'], par['at_mu_e']['dV_max']))
    M = J('M_c%d_it1.json' % c)
    lam = M['V']['V0']['lam']
    print('   lambda(m_R) with dK1 %.7f ; margin to GL-H\'s bound -0.05151: %.4f' % (lam, lam + 0.05151))
    print('   k %.10f  a %.10f  sAF %.10f  second doublet gap %.5f' % (
        f['MWR_over_mR'], recs[1]['final_boundary']['a'], recs[1]['final_boundary']['p']['sAF'],
        f['second_doublet']['gap']))
    # 4. the neutrino side
    print('4. neutrino side (iteration 1)')
    S3 = J('S3_c%d_it1.json' % c)
    res = [u / n - 1.0 for u, n in zip(S3['f_used'], S3['f_need'])]
    chk('N6 below 2 %', max(abs(r) for r in res) < 0.02, ', '.join('%+.4f %%' % (100 * r) for r in res))
    chk('S3 reads the final engine record',
        hashlib.sha256(open(OUT + 'S2_c%d_it1.json' % c, 'rb').read()).hexdigest() == S3['engine_record_sha256'])
    v = S3['frame_engine']['v']
    rat = [m / (fu * v) for m, fu in zip(S3['M_engine'], S3['f_used'])]
    print('   M_i / (f_i v) = %s (1/sqrt 2 = %.6f)' % (', '.join('%.6f' % r for r in rat), 1 / math.sqrt(2)))
    bst = S3['best']
    print('   BR %.7e  T_RH %.6e  m_phi %.6e  admitted %s  rows admitted %d  vt moved %s' % (
        bst['BR_adm'], bst['T_RH'], bst['m_phi'], bst['admitted'], S3['fixed_vt']['n_admitted'],
        S3['moved_vt'] is not None))
    w = S3['fixed_vt']['window']
    print('   vt %.4e in P_F window [%.4e, %.4e]: %.1f %% above the lower edge' % (
        S3['vt_used'], w[0], w[1], 100 * (S3['vt_used'] / w[0] - 1)))
    S30 = J('S3_c%d_it0.json' % c)
    res0 = [u / n - 1.0 for u, n in zip(S30['f_used'], S30['f_need'])]
    print('   iteration 0 residuals: ' + ', '.join('%+.3f %%' % (100 * r) for r in res0))
    # 5. ORDER recount from the per-start lines
    print('5. ORDER (iteration 1), recount from the .jsonl')
    rows = []
    for k in (0, 1):
        rows += [json.loads(l) for l in open(OUT + 'O_c%d_it1_part%dof2_run1.jsonl' % (c, k))]
    ids = sorted(r['i'] for r in rows)
    chk('91 distinct starts', ids == list(range(91)), '%d rows' % len(rows))
    O = J('O_c%d_it1_part0of2_run1.json' % c)
    vD, vL = O['V_D5'], O['V_D5L']
    # run 2: the norm alone does not identify the orbit (three other right-triplet stationary points have the
    # same norm and a higher value), so the value is part of the criterion
    isR = [r for r in rows if r['normR'] > 0.70 and r['normL'] < 1e-6 and r['normP'] < 1e-4 and r['normS'] < 1e-4
           and abs(r['value'] - vD) < 1e-9]
    isL = [r for r in rows if r['normL'] > 0.70 and r['normR'] < 1e-6 and r['normP'] < 1e-4 and r['normS'] < 1e-4
           and abs(r['value'] - vL) < 1e-9]
    oth = [r for r in rows if r not in isR and r not in isL]
    chk('ends at D5 / mirror by the norms agree with the flags',
        all(r['isD5'] for r in isR + isL) and not any(r['isD5'] for r in oth),
        'D5 %d, mirror %d, other %d' % (len(isR), len(isL), len(oth)))
    lo = min(rows, key=lambda r: r['value'])
    print('   V(D5) %+.3e  V(mirror) %+.3e ; lowest end %+.3e (%s, side %s)' % (vD, vL, lo['value'], lo['name'],
                                                                             lo.get('side')))
    below = [r for r in rows if r['value'] < min(vD, vL) - 1e-9]
    chk('no end below D5 and its mirror by more than 1e-9', not below, str([(r['name'], r['value']) for r in below]))
    lo_o = min(oth, key=lambda r: r['value'])
    print('   lowest other end %+.6e (%s; norms R %.3f L %.3f P %.3f S %.3f)' % (
        lo_o['value'], lo_o['name'], lo_o['normR'], lo_o['normL'], lo_o['normP'], lo_o['normS']))
    both = [r for r in rows if r['normR'] > 1e-4 and r['normL'] > 1e-4]
    print('   ends with both triplets non-zero: ' + ', '.join(
        '%+.4e (R %.3f L %.3f P %.1e S %.1e)' % (r['value'], r['normR'], r['normL'], r['normP'], r['normS'])
        for r in both))
    spread = max(abs(r['value'] - vD) for r in isR), max(abs(r['value'] - vL) for r in isL)
    print('   spread of the D5 ends %.1e, of the mirror ends %.1e ; V(D5) - V(mirror) %.2e' % (
        spread[0], spread[1], vD - vL))
    grp = {}
    for r in rows:
        g = grp.setdefault(r['group'], [0, 0, 0])
        g[0 if r in isR else (1 if r in isL else 2)] += 1
    print('   by group (D5, mirror, other): %s' % grp)
    # 6. variations, scale rows, the interval
    print('6. reported read-outs')
    V = M['V']
    print('   ' + '  '.join('%s %.3f' % (k, V[k]['Mh']) for k in ('V0', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6', 'V7')))
    sc = M['scale']
    keys = [k for k in sc[0] if k.startswith('Mh')]
    print('   scale-row keys: %s' % sorted(sc[0].keys()))
    for k in keys:
        print('   %-22s ' % k + '  '.join('%.3f' % s[k] for s in sc))
    xs = [s['x'] for s in sc]
    for k in keys:
        ys = [s[k] for s in sc]
        for i in range(len(xs) - 1):
            for edge in (122.2, 128.2):
                if (ys[i] - edge) * (ys[i + 1] - edge) < 0:
                    lx = math.log(xs[i]) + (edge - ys[i]) / (ys[i + 1] - ys[i]) * (math.log(xs[i + 1] / xs[i]))
                    print('   %s crosses %.1f at x = %.3f (log-linear between %.2f and %.2f); %.2f GeV per e-fold' % (
                        k, edge, math.exp(lx), xs[i], xs[i + 1], (ys[i + 1] - ys[i]) / math.log(xs[i + 1] / xs[i])))
    F = J('F_c%d_it1.json' % c)
    pts = sorted(F['points'], key=lambda p: p['sAF'])
    x = [p['sAF'] for p in pts]
    y = [p['Mh_dK1'] for p in pts]

    def quad(x3, y3, target):
        (x0, x1, x2), (y0, y1, y2) = x3, y3
        d1 = (y1 - y0) / (x1 - x0)
        d2 = ((y2 - y1) / (x2 - x1) - d1) / (x2 - x0)
        # y = y0 + d1 (x - x0) + d2 (x - x0)(x - x1)
        A2, B2, C2 = d2, d1 - d2 * (x0 + x1), y0 - d1 * x0 + d2 * x0 * x1 - target
        disc = math.sqrt(B2 * B2 - 4 * A2 * C2)
        r = [(-B2 + disc) / (2 * A2), (-B2 - disc) / (2 * A2)]
        return [t for t in r if min(x3) - 1e-9 <= t <= max(x3) + 1e-9]

    hi = quad(x[0:3], y[0:3], 128.2)
    lw = quad(x[2:5], y[2:5], 122.2)
    print('   sAF interval, own quadratic through three points: [%s, %s]; recorded [%.6f, %.6f]' % (
        ', '.join('%.6f' % t for t in hi), ', '.join('%.6f' % t for t in lw), F['interval']['sAF_min'],
        F['interval']['sAF_max']))
    chk('interval edges', len(hi) == 1 and len(lw) == 1 and abs(hi[0] - F['interval']['sAF_min']) < 2e-4
        and abs(lw[0] - F['interval']['sAF_max']) < 2e-4)
    sl = (y[3] - y[1]) / (x[3] - x[1])
    print('   central slope %.2f GeV per unit of sAF; d a/d sAF %.3f' % (
        sl, (pts[3]['a'] - pts[1]['a']) / (x[3] - x[1])))
    if c == 2:
        # K2 read at K1's accepted sAF (interpolation, an estimate)
        s1 = J('S2_c1_it1.json')['final_boundary']['p']['sAF']
        (x0, x1, x2), (y0, y1, y2) = x[1:4], y[1:4]
        d1 = (y1 - y0) / (x1 - x0)
        d2 = ((y2 - y1) / (x2 - x1) - d1) / (x2 - x0)
        print('   K2 at K1\'s sAF %.6f (quadratic interpolation): %.3f GeV' % (
            s1, y0 + d1 * (s1 - x0) + d2 * (s1 - x0) * (s1 - x1)))
    if c == 1:
        s2 = J('S2_c2_it1.json')['final_boundary']['p']['sAF']
        (x0, x1, x2), (y0, y1, y2) = x[1:4], y[1:4]
        d1 = (y1 - y0) / (x1 - x0)
        d2 = ((y2 - y1) / (x2 - x1) - d1) / (x2 - x0)
        print('   K1 at K2\'s sAF %.6f (quadratic interpolation): %.3f GeV' % (
            s2, y0 + d1 * (s2 - x0) + d2 * (s2 - x0) * (s2 - x1)))

# 7. the controls against the stored records of GL-JN2 and Check PP
print('\n7. controls against the earlier stored records')
c2 = J('C2C4_run1.json')
pp = json.load(open('../parity_partner_check_2026-11-11/working/out/S2_K1_run1.json'))
print('   C2 deviations from Check PP\'s record: %s' % c2['C2_dev_vs_PP'])
chk('C2 flag', c2['C2_ok'] is True and c2['C4a_ok'] is True and c2['C4b_ok'] is True)
print('   C4b roots: ' + ', '.join('%.10f' % r['a'] for r in c2['C4b']))
c1 = J('C1_run1.json')
print('   C1 keys: %s' % [k for k in c1 if 'dev' in k or 'ok' in k])
for k in c1:
    if 'dev' in k:
        print('   C1 %s: %s' % (k, str(c1[k])[:300]))
s = J('summary_run1.json')
chk('summary verdict', s['verdict'] == 'GLJN3-JOINT (re-tuned 2)' and s['deciding'] == 1, s['verdict'])
print('\nFAILED CHECKS: %s' % (bad if bad else 'none'))

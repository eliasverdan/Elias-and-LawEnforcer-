# Referee check (12 Nov 2026): depth of the one-loop radial minimum along three rays of the triplet sector,
# from the stored grid records of Test TS-N2.  Rays: NEUTRAL (Delta_R = e_21), CB (Delta_R = sigma_3/sqrt2),
# LR (Delta_L and Delta_R both neutral, equal norms).  Along a ray V = |x|^4 [lam + A + B ln(|x|^2/mu*^2)],
# minimum V = -(B/2) |x|^4 at ln(|x|^2/mu*^2) = -1/2 - (lam + A)/B, so
#   ln[depth(ray)/depth(NEUTRAL)] = ln(B_ray/B_N) - 2 (lam_ray + A_ray)/B_ray + 2 A_N/B_N .
# Engine normalisation: |x|^2 = 2 tr(Delta^dag Delta).  Vectors and Majorana fermions only on CB and LR
# (scalar loops left out there: they are M_S^4 ~ quartic^2; the script prints the engine's scalar share of B at
# NEUTRAL so the reader can see where that is safe).  MS-bar constants 5/6 (vectors), 3/2 (fermions).
import json, math, sys, collections
P = 64 * math.pi ** 2
def AB(vec, fer):
    # vec, fer: lists of (multiplicity, M^2/|x|^2); fer multiplicity counts Weyl fermions
    B = (3 * sum(n * c * c for n, c in vec) - 2 * sum(n * c * c for n, c in fer)) / P
    A = (3 * sum(n * c * c * (math.log(c) - 5 / 6) for n, c in vec if c > 0)
         - 2 * sum(n * c * c * (math.log(c) - 1.5) for n, c in fer if c > 0)) / P
    return A, B
recs = []
for fn in ('tsn2_grid_A_run1.jsonl', 'tsn2_grid_B_run1.jsonl'):
    for line in open('../../numbers/tsn2/' + fn):
        recs.append(json.loads(line))
seen = {}
for r in recs:
    seen[(r['mR'], r['lamN'], r['pattern'], r['f'], r['ynu_mode'])] = r
print('records', len(recs), 'unique', len(seen))
worst_val = 0.0
rows = []
for key, r in sorted(seen.items()):
    g2, b2 = r['g_star'] ** 2, r['gB_star'] ** 2
    fs = [abs(x) for x in r['yv_star'][2:5]]
    c = r['c_star']
    rho2, rho3 = c.get('rho2R', 0.0), c.get('rho3', 0.0)
    # NEUTRAL: W_R (2) g^2/2, Z_R (1) g^2+gB^2 ; one Majorana state per family, M^2 = f^2/2
    A_N, B_N = AB([(2, g2 / 2), (1, g2 + b2)], [(1, f * f / 2) for f in fs])
    # validation against the engine (vector + fermion parts)
    Bvf = r['vac']['B_vector'] + r['vac']['B_fermion']
    worst_val = max(worst_val, abs(B_N - Bvf) / abs(Bvf))
    A_e, B_e = r['vac']['A'], r['vac']['B']
    # CB: W_R^+- (2) g^2, B-L boson (1) gB^2 ; two Weyl per family with M^2 = f^2/4
    A_C, B_C = AB([(2, g2), (1, b2)], [(2, f * f / 4) for f in fs])
    lam_C = rho2 / 4
    # LR: W_L, W_R (4) g^2/4 ; (W3L - W3R) (1) g^2/2 ; heavy Z (1) (g^2 + 2 gB^2)/2 ; two Majorana, M^2 = f^2/4
    A_L, B_L = AB([(4, g2 / 4), (1, g2 / 2), (1, (g2 + 2 * b2) / 2)], [(2, f * f / 4) for f in fs])
    lam_L = rho3 / 16
    def lnratio(lam, A, B):
        if B <= 0:
            return float('nan')
        return math.log(B / B_e) - 2 * (lam + A) / B + 2 * A_e / B_e
    rows.append((key, lnratio(lam_C, A_C, B_C), lnratio(lam_L, A_L, B_L), r['vac']['B_scalar'] / B_e,
                 r['lnLb_mustar'], r['Lb_over_MWR'], r['controlled_tree'], r['controlled_loop'], rho2, B_C,
                 abs(A_N - A_e) / abs(A_e)))
print('validation: |B_N(mine, vectors+fermions) - engine| / engine, worst over the grid: %.2e' % worst_val)
print()
print('ln[depth(CB)/depth(NEUTRAL)] and ln[depth(LR)/depth(NEUTRAL)]; positive = that ray is DEEPER than NEUTRAL')
print('ranges over m_R, f, pattern, y_nu; "share" = scalar share of B at NEUTRAL (engine)')
by = collections.defaultdict(list)
for row in rows:
    by[row[0][1]].append(row)
for lam in sorted(by):
    rr = by[lam]
    cb = [x[1] for x in rr]; lr = [x[2] for x in rr]
    print(' lam_N %.3f: CB %+8.3f .. %+8.3f  (CB deeper at %3d of %3d) | LR %+8.3f .. %+8.3f (LR deeper at %3d) | '
          'share %.3f..%.3f | A_N mismatch to engine <= %.1e'
          % (lam, min(cb), max(cb), sum(1 for v in cb if v > 0), len(cb), min(lr), max(lr),
             sum(1 for v in lr if v > 0), min(x[3] for x in rr), max(x[3] for x in rr), max(x[10] for x in rr)))
print()
print('f = 0 points only (gauge loops and the tree quartic alone):')
for lam in sorted(by):
    rr = [x for x in by[lam] if x[0][3] == 0.0 and x[0][2] == 'S' and x[0][4] == '0']
    for x in rr:
        print('  lam_N %.3f m_R %.3e: ln(Lam_b/mu*) %.3f  Lam_b/M_WR %9.4g  rho2(mu*) %.5f  B_CB %.5f  '
              '2 rho2/4 /B_CB %.3f  CB %+.3f  LR %+.3f' % (lam, x[0][0], x[4], x[5], x[8], x[9],
                                                            2 * x[8] / 4 / x[9], x[1], x[2]))
print()
for name, idx in (('controlled_tree', 6), ('controlled_loop', 7)):
    sel = [x for x in rows if x[idx]]
    print('%s points: %d ; CB deeper than NEUTRAL at %d ; LR deeper at %d ; either at %d'
          % (name, len(sel), sum(1 for x in sel if x[1] > 0), sum(1 for x in sel if x[2] > 0),
             sum(1 for x in sel if x[1] > 0 or x[2] > 0)))
    ok = [x for x in sel if not (x[1] > 0 or x[2] > 0) and x[0][1] <= 0.03]
    if ok:
        print('   lam_N <= 0.03 and neither deeper: %d points, Lam_b/M_WR %.3g .. %.3g'
              % (len(ok), min(x[5] for x in ok), max(x[5] for x in ok)))
    sel2 = [x for x in sel if (x[1] > 0 or x[2] > 0)]
    if sel2:
        print('   where CB or LR is deeper: lam_N values %s ; Lam_b/M_WR %.3g .. %.3g'
              % (sorted(set(x[0][1] for x in sel2)), min(x[5] for x in sel2), max(x[5] for x in sel2)))
# X2 comparison point of the agent: lam_N 0.01, m_R 3.162e13, f = 0: CB shallower by e^-0.32, LR by e^-0.63
for x in rows:
    if x[0][0] > 3e13 and x[0][1] == 0.01 and x[0][3] == 0.0 and x[0][2] == 'S' and x[0][4] == '0':
        print('comparison with the agent\'s X2 (CB e^-0.32, LR-mixed e^-0.63 at this point): CB %+.3f LR %+.3f'
              % (x[1], x[2]))

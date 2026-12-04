# Referee check (12 Nov 2026): the note's numbers recomputed from the grid records of Test TS-N2.
import json, math, collections
recs = {}
for fn in ('tsn2_grid_A_run1.jsonl', 'tsn2_grid_B_run1.jsonl'):
    for line in open('../../numbers/tsn2/' + fn):
        r = json.loads(line)
        recs[(r['mR'], r['lamN'], r['pattern'], r['f'], r['ynu_mode'])] = r
R = list(recs.values())
MC = {1e8: 5.421e16, 3.236e10: 2.315e15, 1e12: 3.575e14, 3.162e13: 5.481e13}   # record's two-loop line


def mc(m):
    return min(MC.items(), key=lambda kv: abs(math.log(kv[0] / m)))[1]


def rng(v):
    v = list(v)
    return "%.4g .. %.4g (n=%d)" % (min(v), max(v), len(v))


def mwr2(r):  # M_WR^2 / v^2
    return r['g_star'] ** 2 / 2


def dl(r, k):   # lighter doublet m^2/v^2
    return min(min(r['vac'][k]['m2_u']), min(r['vac'][k]['m2_d']))


def drpp_loop(r):
    # R states sorted: 3 Goldstones, then the two delta_R^{++} states, then the scalon
    return sorted(r['vac']['loop']['m2_R'])[3]


def drpp_tree(r):
    return sorted(r['vac']['tree']['m2_R'])[4]


def lam_eff(r):
    return r['lam_eff_d'] if r['K_d'] <= r['K_u'] else r['lam_eff_u']


print("records", len(R), "status ok", sum(r['status'] == 'ok' for r in R))
print("NEUTRAL first:", sum(r['first_flat']['neutral'] for r in R))
ct = [r for r in R if r['controlled_tree']]
cl = [r for r in R if r['controlled_loop']]
print("controlled_tree", len(ct), "controlled_loop", len(cl))
print("why_not tally:", dict(collections.Counter(w for r in R for w in r['why_not'])))
print("pole e-folds on controlled_tree:", rng(r['pole_efolds'] for r in ct))
print("scalar share of B on controlled_tree:", rng(r['vac']['B_scalar'] / r['vac']['B'] for r in ct))
print("alpha1(mu*)/(2 lam_N) controlled_tree:", rng(r['c_star']['al1R'] / (2 * r['lamN']) for r in ct),
      "| all:", rng(r['c_star']['al1R'] / (2 * r['lamN']) for r in R))
print("lighter doublet / M_WR tree, controlled_tree:", rng(math.sqrt(dl(r, 'tree') / mwr2(r)) for r in ct))
print("lighter doublet / M_WR loop, controlled_tree:", rng(math.sqrt(dl(r, 'loop') / mwr2(r)) for r in ct))
print("lighter doublet / M_WR loop, controlled_loop:", rng(math.sqrt(dl(r, 'loop') / mwr2(r)) for r in cl))
print("max |m2_d(tree) - al1R/2| over all:",
      max(abs(min(r['vac']['tree']['m2_d']) - r['c_star']['al1R'] / 2) for r in R))
print("Delta_L / M_WR tree controlled_tree:", rng(math.sqrt(min(r['vac']['tree']['m2_L']) / mwr2(r)) for r in ct))
print("Delta_L tree min over all:", min(min(r['vac']['tree']['m2_L']) for r in R),
      "; loop negative at", sum(min(r['vac']['loop']['m2_L']) < 0 for r in R), "points;",
      "of these controlled_tree:", sum(min(r['vac']['loop']['m2_L']) < 0 and r['controlled_tree'] for r in R))
neg = [r for r in R if drpp_loop(r) < 0]
print("dR++ loop negative at", len(neg), "points:", dict(collections.Counter(r['lamN'] for r in neg)),
      "; max ln(Lb/mu*) among them by lam_N:",
      {l: round(max(r['lnLb_mustar'] for r in neg if r['lamN'] == l), 3) for l in set(r['lamN'] for r in neg)})
print("   min f among them by (lam_N, pattern):",
      {(l, p): min(r['f'] for r in neg if r['lamN'] == l and r['pattern'] == p)
       for l in set(r['lamN'] for r in neg) for p in 'SD'
       if any(r['lamN'] == l and r['pattern'] == p for r in neg)})
print("f = 0 points, by lam_N:")
for l in sorted(set(r['lamN'] for r in R)):
    s = [r for r in R if r['lamN'] == l and r['f'] == 0.0]
    print("   lam_N %.3f: dR++ loop/tree %s ; doublet loop/tree %s" % (
        l, rng(drpp_loop(r) / drpp_tree(r) for r in s), rng(dl(r, 'loop') / dl(r, 'tree') for r in s)))
    print("              doublet (loop - tree)/v^2 %s ; dR++ (loop - tree)/v^2 %s" % (
        rng(dl(r, 'loop') - dl(r, 'tree') for r in s), rng(drpp_loop(r) - drpp_tree(r) for r in s)))
print("by lam_N (all points of that lam_N):")
for l in sorted(set(r['lamN'] for r in R)):
    s = [r for r in R if r['lamN'] == l]
    print("   lam_N %.3f: Lb/MWR %s ; ln(Lb/mu*)/lamN %s" % (
        l, rng(r['Lb_over_MWR'] for r in s), rng(r['lnLb_mustar'] / l for r in s)))
    print("              v/Lam_b %s ; M_ZR/Lam_b %s" % (
        rng(r['v_over_mustar'] * math.exp(-r['lnLb_mustar']) for r in s),
        rng(r['MZR_over_MWR'] / r['Lb_over_MWR'] for r in s)))
s = [r for r in R if r['f'] > 0 and r['ynu_mode'] != '0']


def split(r, k):
    return min(r['vac'][k]['m2_u']) - min(r['vac'][k]['m2_d'])


print("f>0, y_nu>0:", len(s), "points; u heavier tree at", sum(split(r, 'tree') > 0 for r in s),
      "; loop at", sum(split(r, 'loop') > 0 for r in s))
lines = collections.defaultdict(list)
for k, r in recs.items():
    lines[(k[0], k[1], k[2], k[4])].append(r)
worst_t = worst_l = worst_t_c = 9.0
sc = 0
for k, rr in lines.items():
    rr.sort(key=lambda r: r['f'])
    t0, l0 = dl(rr[0], 'tree'), dl(rr[0], 'loop')
    for r in rr:
        if dl(r, 'tree') <= 0 or dl(r, 'loop') <= 0:
            sc += 1
        worst_t = min(worst_t, dl(r, 'tree') / t0)
        worst_l = min(worst_l, dl(r, 'loop') / l0)
        if r['controlled_tree']:
            worst_t_c = min(worst_t_c, dl(r, 'tree') / t0)
print("lines", len(lines), "; points with a non-positive doublet m2:", sc,
      "; smallest tree ratio to f=0: %.4f (controlled %.4f) ; loop %.4f" % (worst_t, worst_t_c, worst_l))
print("item e, 4(Lam_h - K^2/4B) of the lighter doublet, by lam_N (controlled_tree):")
for l in sorted(set(r['lamN'] for r in ct)):
    s = [r for r in ct if r['lamN'] == l]
    le = [lam_eff(r) for r in s]
    posl = [r['Lb_over_MWR'] for r, x in zip(s, le) if x > 0]
    print("   lam_N %.3f: %s ; positive at %d of %d ; Lam_b/M_WR where positive: %s" % (
        l, rng(le), sum(x > 0 for x in le), len(le), rng(posl) if posl else "-"))
pos = [r for r in ct if lam_eff(r) > 0]
print("   positive at", len(pos), "of", len(ct), "; max Lam_b/M_WR there %.3g" % max(r['Lb_over_MWR'] for r in pos))
print("   by m_R, the values of 4(Lam_h - K^2/4B) for lam_N <= 0.03:")
for m in sorted(MC):
    for l in (0.003, 0.01, 0.03):
        s = [r for r in ct if abs(math.log(r['mR'] / m)) < 1e-6 and r['lamN'] == l]
        print("      m_R %.3e lam_N %.3f: %s" % (m, l, rng(lam_eff(r) for r in s)))
va = [r for r in cl if r['Lb_GeV'] <= mc(r['mR'])]
print("controlled_loop and Lam_b <= M_C:", len(va), "Lb/MWR", rng(r['Lb_over_MWR'] for r in va))
print("   by lam_N:", dict(collections.Counter(r['lamN'] for r in va)))
vat = [r for r in ct if r['Lb_GeV'] <= mc(r['mR'])]
print("controlled_tree and Lam_b <= M_C:", len(vat), "Lb/MWR", rng(r['Lb_over_MWR'] for r in vat))
for m in sorted(MC):
    for l in sorted(set(r['lamN'] for r in R)):
        s = [r for r in R if abs(math.log(r['mR'] / m)) < 1e-6 and r['lamN'] == l]
        n = sum(r['Lb_GeV'] <= MC[m] for r in s)
        print("   m_R %.3e lam_N %.3f: Lam_b <= M_C at %d of %d" % (m, l, n, len(s)))
print("Lam_b above 2.435e18 GeV: controlled_tree points", sum(r['Lb_GeV'] > 2.435e18 for r in ct))
# variant (a), strict CONTROLLED, and item e positive
both = [r for r in va if lam_eff(r) > 0]
print("controlled_loop, Lam_b <= M_C and item e positive:", len(both),
      "Lb/MWR", rng(r['Lb_over_MWR'] for r in both) if both else "-")

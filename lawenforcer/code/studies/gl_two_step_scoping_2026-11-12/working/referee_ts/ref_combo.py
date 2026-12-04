# Referee check (12 Nov 2026): combine the frozen CONTROLLED flags with (1) variant (a), Lam_b <= M_C on the
# record's two-loop line, (2) the depth comparison of ref_depth.py (charge-breaking or left-right ray deeper than
# NEUTRAL), (3) the sign of item e (light quartic with scalon exchange).  Same formulas as ref_depth.py.
import json, math, collections
P = 64 * math.pi ** 2
MC = {1e8: 5.421e16, 3.236e10: 2.315e15, 1e12: 3.575e14, 3.162e13: 5.481e13}


def mc(m):
    return min(MC.items(), key=lambda kv: abs(math.log(kv[0] / m)))[1]


def AB(vec, fer):
    B = (3 * sum(n * c * c for n, c in vec) - 2 * sum(n * c * c for n, c in fer)) / P
    A = (3 * sum(n * c * c * (math.log(c) - 5 / 6) for n, c in vec if c > 0)
         - 2 * sum(n * c * c * (math.log(c) - 1.5) for n, c in fer if c > 0)) / P
    return A, B


def deeper(r):
    g2, b2 = r['g_star'] ** 2, r['gB_star'] ** 2
    fs = [abs(x) for x in r['yv_star'][2:5]]
    c = r['c_star']
    A_e, B_e = r['vac']['A'], r['vac']['B']
    A_C, B_C = AB([(2, g2), (1, b2)], [(2, f * f / 4) for f in fs])
    A_L, B_L = AB([(4, g2 / 4), (1, g2 / 2), (1, (g2 + 2 * b2) / 2)], [(2, f * f / 4) for f in fs])
    cb = math.log(B_C / B_e) - 2 * (c.get('rho2R', 0.0) / 4 + A_C) / B_C + 2 * A_e / B_e
    lr = math.log(B_L / B_e) - 2 * (c.get('rho3', 0.0) / 16 + A_L) / B_L + 2 * A_e / B_e
    return cb, lr


def lam_eff(r):
    return r['lam_eff_d'] if r['K_d'] <= r['K_u'] else r['lam_eff_u']


recs = {}
for fn in ('tsn2_grid_A_run1.jsonl', 'tsn2_grid_B_run1.jsonl'):
    for line in open('../../numbers/tsn2/' + fn):
        r = json.loads(line)
        recs[(r['mR'], r['lamN'], r['pattern'], r['f'], r['ynu_mode'])] = r
R = list(recs.values())
for r in R:
    r['_cb'], r['_lr'] = deeper(r)
    r['_va'] = r['Lb_GeV'] <= mc(r['mR'])
    r['_e'] = lam_eff(r)


def rng(v):
    v = list(v)
    return "%.4g .. %.4g (n=%d)" % (min(v), max(v), len(v)) if v else "- (n=0)"


for name in ('controlled_tree', 'controlled_loop'):
    S = [r for r in R if r[name]]
    a = [r for r in S if r['_va']]
    b = [r for r in a if r['_cb'] <= 0 and r['_lr'] <= 0]
    c = [r for r in b if r['_e'] > 0]
    print(name, len(S))
    print("   and Lam_b <= M_C (variant a):", len(a), "Lam_b/M_WR", rng(x['Lb_over_MWR'] for x in a))
    print("   and NEUTRAL deeper than the CB and LR rays:", len(b), "Lam_b/M_WR", rng(x['Lb_over_MWR'] for x in b),
          "by lam_N", dict(sorted(collections.Counter(x['lamN'] for x in b).items())))
    print("   and item e positive (mass-term repair stable by the record's criterion):", len(c),
          "Lam_b/M_WR", rng(x['Lb_over_MWR'] for x in c), "by lam_N",
          dict(sorted(collections.Counter(x['lamN'] for x in c).items())),
          "by m_R", dict(sorted(collections.Counter(x['mR'] for x in c).items())))
    d = [r for r in S if r['_cb'] <= 0 and r['_lr'] <= 0 and r['_e'] > 0]
    print("   without the variant-(a) cut: NEUTRAL deeper and item e positive:", len(d),
          "Lam_b/M_WR", rng(x['Lb_over_MWR'] for x in d))
S = [r for r in R if r['controlled_loop'] and r['_cb'] > 0]
print("controlled_loop points with CB deeper:", len(S), dict(collections.Counter((x['lamN'], x['mR']) for x in S)))
print("x = gB^2/g^2 at m_R:", rng(r['gB'] ** 2 / r['g'] ** 2 for r in R), "; at mu*:",
      rng(r['gB_star'] ** 2 / r['g_star'] ** 2 for r in R if r['controlled_tree']), "; at Lam_b (controlled):",
      rng(r['gB_Lb'] ** 2 / r['g_Lb'] ** 2 for r in R if r['controlled_tree']))
xs = [r['gB_star'] ** 2 / r['g_star'] ** 2 for r in R if r['controlled_tree']]
print("3 + 4x + 2x^2 at mu* on controlled points: %.2f .. %.2f" % (3 + 4 * min(xs) + 2 * min(xs) ** 2,
                                                                    3 + 4 * max(xs) + 2 * max(xs) ** 2))
xs = [r['gB'] ** 2 / r['g'] ** 2 for r in R]
print("3 + 4x + 2x^2 at m_R: %.2f .. %.2f" % (3 + 4 * min(xs) + 2 * min(xs) ** 2, 3 + 4 * max(xs) + 2 * max(xs) ** 2))
S = [r for r in R if r['f'] == 0.0 and r['lamN'] == 0.003]
print("f = 0, lam_N = 0.003: 1 - alpha1(mu*)/(2 lam_N): %s ; 1/(3+4x+2x^2) at mu*: %s" % (
    rng(1 - r['c_star']['al1R'] / 0.006 for r in S),
    rng(1 / (3 + 4 * (r['gB_star'] / r['g_star']) ** 2 + 2 * (r['gB_star'] / r['g_star']) ** 4) for r in S)))
# item e against the Standard Model quartic the protocol names (0 at 3.2e10 GeV, -0.0086 at 4.518e13 GeV)
for m, tgt in ((3.236e10, 0.0),):
    for l in (0.003, 0.01, 0.03):
        S = [r for r in R if abs(math.log(r['mR'] / m)) < 1e-6 and r['lamN'] == l and r['controlled_tree']]
        print("m_R %.3e lam_N %.3f: item e %s ; target %.4f" % (m, l, rng(r['_e'] for r in S), tgt))

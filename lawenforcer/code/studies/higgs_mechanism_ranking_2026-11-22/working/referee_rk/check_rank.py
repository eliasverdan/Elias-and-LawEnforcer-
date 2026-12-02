"""Referee check for Ranking RK: arithmetic only, from numbers quoted in the record (no physics engine).
1. Re-derive T = N_num + N_cond + N_decl from SCORES_RK s.1 and re-sort by PROTOCOL_RK s.4.
2. The same sort under the counting alternatives the referee raises (do they move any rank?).
3. E(m_R) over the first-order cap 0.01, per candidate, from the record's values.
4. Window margins of M1's rows (GLJN4) and of the computed GL-T V4 points (referee_glt.txt l.84-96, 135-141).
5. Sensitivity of lambda to a change in B, K^2/B, at GL-HE's A (main_checks/check_dk1_other_session_output.txt l.9)
   against the B1 points (higgs_premise_screen NOTE l.97: K 0.040-0.052, B 0.0081-0.0093)."""

LO, HI = 122.2, 128.2

# 1. SCORES_RK s.1-s.3 as written: (name, tier, N_num, N_cond, N_decl, F, L, V)
TIER_ORDER = {'A': 0, 'B': 1, 'C': 2, 'D': 3, 'E': 4}
rows = [
    ('M1', 'A', 8, 0, 4, 1, 0, 5),
    ('M2', 'C', 1, -1, 0, 1, 0, 5),
    ('M3', 'B', 3, 0, 0, 2, 0, 3),
    ('M4', 'B', 5, 1, 0, 2, 0, 2),
    ('M5', 'B', 0, 0, 0, 2, 0, 2),
    ('M6', 'D', 0, 14, 1, 0, 1, 2),
]


def rank(rs):
    out = []
    for n, t, a, b, c, f, l, v in rs:
        out.append((TIER_ORDER[t], a + b + c, f, l, -v, n, t))
    out.sort()
    return [(o[5], o[6], o[1], o[2], o[3], -o[4]) for o in out]


print('1. As written (name, tier, T, F, L, V):')
for r in rank(rows):
    print('  ', r)

# 2. Alternatives raised in the report.
alts = {
    'M1 lambda_N counted (+1 num)': {'M1': ('M1', 'A', 9, 0, 4, 1, 0, 5)},
    'M1 portals as the square premise (num 5, cond 1)': {'M1': ('M1', 'A', 5, 1, 4, 1, 0, 5)},
    'M5 F = 1 (E and tan b one branch parameter)': {'M5': ('M5', 'B', 0, 0, 0, 1, 0, 2)},
    'M3 F = 3 (tan b counted as for M5)': {'M3': ('M3', 'B', 3, 0, 0, 3, 0, 3)},
    'M6 split = baseline E (decl 0)': {'M6': ('M6', 'D', 0, 14, 0, 0, 1, 2)},
    'M5 CONTROL read as FAIL (tier C)': {'M5': ('M5', 'C', 0, 0, 0, 2, 0, 2)},
    'M5 FAIL and F = 1': {'M5': ('M5', 'C', 0, 0, 0, 1, 0, 2)},
}
print('\n2. Alternatives:')
base = [r[0] for r in rank(rows)]
for k, ch in alts.items():
    rs = [ch.get(r[0], r) for r in rows]
    order = [r[0] for r in rank(rs)]
    print(f'   {k}: order {order}  {"(unchanged)" if order == base else "(CHANGED)"}')
    if order != base:
        for r in rank(rs):
            print('      ', r)

# 3. E(m_R) over the cap.
E = {
    'M1 (GLJN4 K1 E_01, l.270)': [0.028260484],
    'M1 lineage A (GLHE l.16)': [0.0283],
    'M4 window points (check_dk1 l.40-46)': [0.0286, 0.0283, 0.0283, 0.0275],
    'M3 P1 0.998 (GLEB l.18)': [0.0388],
    'M5 (DISPOSITIONS_HSM R1 b)': [0.037, 0.046],
    'M2 (GLT l.173)': [0.0001, 0.0068],
}
print('\n3. |E(m_R)| / 0.01:')
for k, v in E.items():
    print(f'   {k}: {min(v)/0.01:.2f} - {max(v)/0.01:.2f}')

# 4. Margins.
print('\n4. Window margins (GeV; negative = outside):')
pts = {
    'M1 K1 central 124.75': 124.75,
    'M1 scale row 0.5 m_R': 122.973, 'M1 scale row 2 m_R': 127.829,
    'M1 M_t/alpha_s low': 123.785, 'M1 M_t/alpha_s high': 125.725,
    'M1 rule settings low/high': 124.04,
    'GL-T example V4 m_R': 122.28, 'GL-T example V4 m_R/2': 121.53, 'GL-T example V4 2m_R': 122.39,
    'GL-T example V7': 122.21,
    'GL-T T-4 V4 m_R': 123.08, 'GL-T T-4 V4 m_R/2': 122.25, 'GL-T T-4 V4 2m_R': 123.23,
    'GL-T T-4 V7': 123.01,
    'M3 P1 frozen stiffness': 123.1, 'M3 P1 tuned stiffness': 122.6,
    'M4 A with dK1': 125.10, 'M4 A scale row low (GLN l.589)': 123.4, 'M4 A scale row high': 128.1,
    'M4 (0.169, 5.33) with dK1': 127.79, 'M4 lambda_N 3 with dK1': 126.13,
}
for k, m in pts.items():
    print(f'   {k}: {m:.2f}  lower {m-LO:+.2f}  upper {HI-m:+.2f}')

# 5. K^2/B (d lambda / d ln B, up to sign).
KA, BA = 0.018091, 0.0079494
print('\n5. K^2/B:')
print(f'   A: {KA**2/BA:.4f}')
for K in (0.040, 0.052):
    for B in (0.0081, 0.0093):
        print(f'   B1 K {K} B {B}: {K**2/B:.4f}  ratio to A {K**2/B/(KA**2/BA):.1f}')
# lambda per GeV near 125 GeV (referee_glt l.125: 309 GeV per unit lambda)
print('   GeV per 0.001 in lambda (309 GeV/unit):', 0.309)
for dl in (0.0051, 0.0010, 0.006, 0.023):
    print(f'   d lambda {dl}: {dl*309:.1f} GeV')

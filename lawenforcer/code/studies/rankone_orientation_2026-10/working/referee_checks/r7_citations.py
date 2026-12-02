"""Referee check r7: print every line-number citation of NOTE.md next to the cited source lines (and the quoted phrase,
when there is one, with a found/not-found flag); then audit the rounding of NOTE's numbers against the run-1 JSONs."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, json, pathlib, re
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
HERE = pathlib.Path(__file__).resolve().parent
T = HERE.parent.parent
SR = pathlib.Path(str(_REPO / "code"))
src = {
    'BT_NOTE': SR/'studies/bidoublet_tilt_2026-10/NOTE.md',
    'P4': SR/'studies/missing_ingredients_2026-09-22/working/P4_referee.md',
    'P2': SR/'studies/missing_ingredients_2026-09-22/working/P2_qft.md',
    'ITER_04': SR/'studies/vacuum_bit_loop_2026-10/iterations/ITER_04.md',
    'ITER_05': SR/'studies/vacuum_bit_loop_2026-10/iterations/ITER_05.md',
    'TestM': SR/'RESULTS_2026-09-25_mpp_parity_top_mass.md',
}
lines = {k: v.read_text(encoding='utf-8').splitlines() for k, v in src.items()}
note = (T/'NOTE.md').read_text(encoding='utf-8').splitlines()
cites = [  # (NOTE line, source, first, last, quoted phrase or None)
    (23, 'BT_NOTE', 273, 282, 'Under a mass-independent reading'),
    (24, 'BT_NOTE', 279, 279, 'The sign of that total is not known'),
    (51, 'P4', 301, 302, 'the legs oppose the'),
    (60, 'P2', 187, 188, 'entangled by 1%'),
    (62, 'P2', 188, 189, 'the vector box alone decides'),
    (81, 'BT_NOTE', 106, 106, "P2's 0.56"),
    (91, 'P2', 40, 42, 'scheme-dependent UV datum'),
    (105, 'ITER_04', 422, 425, '= δ'),
    (107, 'ITER_05', 244, 244, 'this is η_eff > 0'),
    (111, 'P2', 181, 182, 'm_10^2 = m_6^2 at Lambda'),
    (126, 'TestM', 245, 245, 'Λ = 9.766 × 10¹⁴ GeV'),
    (178, 'P2', 186, 187, '0.970'),
    (202, 'P2', 169, 174, '8.25'),
    (280, 'P2', 160, 161, 'unbounded'),
    (313, 'P2', 40, 42, 'scheme-dependent UV datum'),
    (318, 'P2', 365, 366, 'is also needed to orient the rank-one'),
    (321, 'ITER_04', 425, 425, 'η_eff = c₁ + c₃/2 − (3/2)c₁₃'),
    (322, 'ITER_04', 441, 441, 'η_eff ≈ +0.05'),
    (328, 'BT_NOTE', 273, 282, 'The sign of that total is not known'),
    (329, 'BT_NOTE', 106, 106, "P2's 0.56"),
]
for nl, s, a, b_, phrase in cites:
    seg = lines[s][a-1:b_]
    joined = ' '.join(x.strip() for x in seg)
    found = (phrase is None) or (phrase in joined)
    # also: is the phrase present one line outside the range?
    wider = ' '.join(x.strip() for x in lines[s][max(a-2, 0):b_+1])
    print(f'NOTE l.{nl} -> {s} l.{a}-{b_}: phrase {phrase!r} found={found}' + ('' if found else f' (in +-1 range: {phrase in wider})'))
    for k, x in enumerate(seg):
        print(f'      {a+k}: {x[:150]}')
# ---------------- rounding audit ----------------
print('\nROUNDING AUDIT (NOTE table sec. 3 vs ro_q2_fixed_order_run1.json)')
Q2 = json.loads((T/'working/ro_q2_fixed_order_run1.json').read_text(encoding='utf-8'))['Q2 cases (mass units; b = 1/(8 g^2))']
b = 1/(8*0.53513**2)
note_tab = {('M_N', 'Lambda/2'): (0.0184, 0.0123, 0.0085, 0.0308, 0.0270, 0.062, 0.071),
            ('M_N', 'Lambda'): (0.0258, 0.0167, 0.0129, 0.0426, 0.0387, 0.089, 0.098),
            ('M_N', '2 Lambda'): (0.0333, 0.0211, 0.0173, 0.0544, 0.0505, 0.116, 0.125),
            ('m_R', 'Lambda/2'): (0.0313, 0.0200, 0.0161, 0.0513, 0.0475, 0.109, 0.117),
            ('m_R', 'Lambda'): (0.0387, 0.0243, 0.0205, 0.0631, 0.0593, 0.136, 0.145),
            ('m_R', '2 Lambda'): (0.0461, 0.0287, 0.0249, 0.0749, 0.0711, 0.163, 0.172)}
bad = 0
for (wl, ml), vals in note_tab.items():
    r0 = [r for r in Q2 if r['w'] == wl and r['mu0'] == ml and r['a_over_sigma'] == 0.0][0]
    r1 = [r for r in Q2 if r['w'] == wl and r['mu0'] == ml and r['a_over_sigma'] == 1.0][0]
    exact = (float(r0['eta_vec']), float(r0['eta_phi']), float(r1['eta_phi']), float(r0['eta_total']), float(r1['eta_total']),
             min(float(r0['eta_total']), float(r1['eta_total']))/b, max(float(r0['eta_total']), float(r1['eta_total']))/b)
    for lab, nv, ev, nd in zip(('eta_vec', 'eta_phi a=0', 'eta_phi a=s', 'total a=0', 'total a=s', 'total/b min', 'total/b max'),
                               vals, exact, (4, 4, 4, 4, 4, 3, 3)):
        ok = round(ev, nd) == round(nv, nd)
        if not ok:
            bad += 1
            print(f'   {wl}, {ml}: {lab}: NOTE {nv} vs exact {ev:.6f} (rounds to {round(ev, nd)})')
print(f'   {bad} rounding mismatches in the sec. 3 table')
ref = [r for r in Q2 if r['w'] == 'M_N' and r['mu0'] == 'Lambda' and r['a_over_sigma'] == 0.0][0]
print(f'   NOTE l.35: eta_eff = +0.0426 = 0.098 b; exact {float(ref["eta_total"]):.6f} = {float(ref["eta_total"])/b:.5f} b')
print('DONE')

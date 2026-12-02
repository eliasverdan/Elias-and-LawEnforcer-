"""Referee: why the thresholds move the meeting point down (Z2's direction). For the record's (0.5681, D) F:0.5 and
(1e-5, H) F:0.5 1L fixed points: the threshold corrections D_i = 1/alpha_i(SM, mu_m) - 1/alpha_PS(mu_m) implied by the
matched couplings, and a decomposition of ln(Lambda*/mu_meet(MP)) into (a) the lower matching scale with no threshold
and (b) the thresholds. One-loop meeting point in closed form: ln(mu/mu0) = (1/gL^2 - 1/g4^2) 16 pi^2 / (2 (b4 - bL)).
SM side: glc_thresholds.sm_solution() (the record's two-loop SM running). No GL-W engine is built.
Usage: py -3.11 ref_thresholds.py > ref_thresholds_output.txt"""
import sys, math, json, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_common as RC
L = RC.L
GT = L.GT
K16 = 16 * math.pi ** 2
b4, bL = -2.0 / 3.0, -26.0 / 3.0            # GL-S's one-loop b with Sigma (printed by ref_fp.py)
sm = GT.sm_solution()
REC = RC.read_records(HERE.parent)
MP = RC.read_mp(RC.NOTES / 'meeting_point_run_2026-11-16' / 'working' / 'mp_points.jsonl')


def meet(g4, gL, mu0):
    return mu0 * math.exp((1 / gL ** 2 - 1 / g4 ** 2) * K16 / (2 * (b4 - bL)))


g1m, g2m, g3m = sm.sol(math.log(L.MR))[:3]
print(f"W1's matching at m_R = {L.MR:.4e}: SM g3 {g3m:.6f} vs G0 g4 {L.G0['4']:.6f}; SM g2 {g2m:.6f} vs G0 gL "
      f"{L.G0['L']:.6f}; closed-form meeting from G0 {meet(L.G0['4'], L.G0['L'], L.MR):.6e}")
for case in ((0.5681, 'D'), (1e-5, 'H')):
    r = REC[(RC.ckey(case), 'F:0.5', '1L')]
    mu = r['mu_m']
    g1, g2, g3 = sm.sol(math.log(mu))[:3]
    a = lambda g: 4 * math.pi / g ** 2
    D3 = a(g3) - a(r['g4_match']); D2 = a(g2) - a(r['gL_match'])
    m_nothr = meet(g3, g2, mu)                   # matching at mu_m with no threshold
    m_thr = meet(r['g4_match'], r['gL_match'], mu)
    m_mp = MP[(RC.ckey(case), 'F:0.5', 'meet_1L')]
    print(f"\n{case} F:0.5 1L: mu_m {mu:.6e} ({mu / L.MR:.5f} m_R); D3 = {D3:+.4f}, D2 = {D2:+.4f}, D3 - D2 = {D3 - D2:+.4f}")
    print(f"  meeting point: MP (W1's matching at m_R) {m_mp:.6e}; at mu_m without thresholds {m_nothr:.6e} "
          f"(ln shift {math.log(m_nothr / m_mp):+.4f}); with thresholds {m_thr:.6e} (further {math.log(m_thr / m_nothr):+.4f});"
          f" record Lambda* {r['Lstar']:.6e} (total ln {math.log(r['Lstar'] / m_mp):+.4f})")
    print(f"  sensitivity: d ln mu_meet / d(1/alpha_L - 1/alpha_4) (a shift of the difference at any scale, e.g. a "
          f"threshold at Lambda_b) = 2 pi/(b4 - bL) = {2 * math.pi / (b4 - bL):.4f} per unit")

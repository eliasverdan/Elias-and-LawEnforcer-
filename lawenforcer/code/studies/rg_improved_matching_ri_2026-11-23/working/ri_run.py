"""Check RI, the RG-improved matching at one k (PROTOCOL_RI s.2): tau = tau*(phi) + ln k, tau* the root of V1h = 0.
 - One loop: Check BV's bv_lib (computation CB's vacuum, tuning and formula (b)) on V_k = V0(c(tau)) + V1h(tau); then
   lambda (+ the engine's tree exchange at tau(vacuum)) and M_h = mh_of(lambda, m_R e^{tau(vacuum)}).
 - Control RI-C3 at k = 1: V1h at the vacuum over tau in [tau* - 1, tau* + 1] (41 points): one sign change, monotonic.
 - Two loops: V2 (computation CB's matching mode) at the field-dependent scale, its couplings frozen at tau of the
   one-loop vacuum; the coarse scan, joint vacuum and tuning, formula (b), M_h as above.
 Evaluations whose scale falls outside the couplings' range [0.2 m_R, Lambda_b] are clamped to the range's end and
 counted.

EXPECTED OUTCOME (written before the first run; PROTOCOL_RI Q2-Q6): at k = 1, tau* at the vacuum within ln 1.5 of 0;
the one-loop M_h within 1 GeV of 124.56 GeV; the two-loop M_h in the window at k = 1/2, 1, 2; a two-loop vacuum at k = 4
(35 %).
RUN 1 RESULTS (ri_run_k<k>_run1_output.txt, out/ri_run_k<k>.json; M_h in GeV):
   k    tau(vac)  one loop: s0, B, M_h            two loops: s0, B, M_h           clamped (one/two)
   1/2  -0.865    3.1196  0.008333  125.507       2.9733  0.008415  125.133       0 / 4 (scan points at small s)
   1    -0.214    2.9847  0.007576  124.976       3.0144  0.007577  125.603       0 / 0
   2    +0.661    3.6146  0.006245  123.360       3.1512  0.006067  125.600       0 / 0
   4    +3.503    38.87 (clamped at Lambda_b on 1964 evaluations: no vacuum inside the couplings' range); the
        two-loop search, seeded from that point, was stopped (outside the range; not meaningful).
 RI-C3 (k = 1): one sign change, monotonic: PASS.

Usage: py -3.11 ri_run.py <k>    Output: ri_run_k<k>_run<N>_output.txt (stdout), out/ri_run_k<k>.json.
"""
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ri_common as RC   # noqa: E402

k = float(sys.argv[1])
t0 = time.time()
BL = RC.BL
fp = RC.FastPlane()
V = RC.RGIPotential(fp, k=k, mode='rgi')
out = dict(k=k, setup_sec=RC.SETUP_SEC)
fn = RC.OUT / f'ri_run_k{k:g}.json'


def log(m):
    print(m, flush=True)


log(f'RI k = {k}: fast plane built ({time.time() - t0:.0f} s)')
# ---------------------------------------------------------------- one loop
sg = 2.99214
BL.set_vacuum(V, sg)
s1, d2, nit = BL.vacuum_and_tuning_1(V, sg)
BL.set_vacuum(V, s1)
s1, d2, nit2 = BL.vacuum_and_tuning_1(V, s1)
fb1 = BL.formula_b(V, s1, False)
tv1 = V.tau_of(s1, 0.0)
lam1, Mh1, dl1 = RC.higgs_at(fb1['two_field_b'], tv1)
mt2_1 = V.mt2
out['one'] = dict(s0=s1, tau_vac=tv1, mu_over_mR=math.exp(tv1), mt2=mt2_1, d2_resid=d2, lam=lam1, Mh=Mh1, dl_mf=dl1,
                  clamped=V.n_clamped, **fb1)
log(f'one loop: s0 {s1:.8f}; tau(vacuum) {tv1:+.6f} (mu/m_R {math.exp(tv1):.5f}); B {fb1["B_eff"]:.6f} K '
    f'{fb1["K_eff"]:.6f} Lam {fb1["Lam_eff"]:.6f} -> lambda {lam1:+.6f} (M_h {Mh1}); clamped evaluations {V.n_clamped}  '
    f'({time.time() - t0:.0f} s)')
if abs(k - 1.0) < 1e-12:
    ts0 = V.tau_star(s1, 0.0)
    grid = np.linspace(ts0 - 1.0, ts0 + 1.0, 41)
    grid = grid[(grid >= RC.TAU_MIN) & (grid <= RC.TAU_MAX)]
    vals = [fp.V1(s1, 0.0, V.mt2, t) for t in grid]
    sgn = np.sign(vals); changes = int(np.sum(sgn[1:] != sgn[:-1]))
    dif = np.diff(vals); mono = bool(np.all(dif < 0) or np.all(dif > 0))
    out['C3'] = dict(tau_star=ts0, grid=grid.tolist(), V1=[float(x) for x in vals], sign_changes=changes, monotonic=mono,
                     verdict='PASS' if (changes == 1 and mono) else 'FAIL')
    log(f'RI-C3: tau* {ts0:+.6f}; V1h over tau* +-1: sign changes {changes}, monotonic {mono} -> {out["C3"]["verdict"]}')
fn.write_text(json.dumps(RC.clean(out), indent=1), encoding='utf-8')
# ---------------------------------------------------------------- two loops
nclamp0 = V.n_clamped
V.attach_two_loop(tv1, s1)
log(f'two-loop plane at tau {tv1:+.6f} ({time.time() - t0:.0f} s)')
try:
    s2, d2b, hist = BL.vacuum_and_tuning_2(V, s1)
    fb2 = BL.formula_b(V, s2, True)
    tv2 = V.tau_of(s2, 0.0)
    lam2, Mh2, dl2 = RC.higgs_at(fb2['two_field_b'], tv2)
    e = math.exp(-tv2); V.P2.mt2 = V.mt2 * e * e
    v2 = V.P2.V2g(s2 * e, 0.0) * math.exp(4 * tv2)
    out['two'] = dict(vacuum=True, s0=s2, s0_over_s1=s2 / s1, tau_vac=tv2, mu_over_mR=math.exp(tv2), mt2=V.mt2,
                      d2_resid=d2b, tuning=hist, lam=lam2, Mh=Mh2, dl_mf=dl2, V2_at_vacuum=v2,
                      clamped=V.n_clamped - nclamp0, **fb2)
    log(f'two loops: s0 {s2:.8f} (x{s2 / s1:.4f}); tau(vacuum) {tv2:+.6f}; B {fb2["B_eff"]:.6f} K {fb2["K_eff"]:.6f} Lam '
        f'{fb2["Lam_eff"]:.6f} -> lambda {lam2:+.6f} (M_h {Mh2}); clamped {V.n_clamped - nclamp0}  ({time.time() - t0:.0f} s)')
except BL.NoVacuum as exc:
    out['two'] = dict(vacuum=False, reason=str(exc)[:3000], lam=None, Mh=None, clamped=V.n_clamped - nclamp0)
    log(f'two loops: NO VACUUM ({str(exc)[:150]}...)  ({time.time() - t0:.0f} s)')
out['clamped_examples'] = V.clamped_at
RC.EN.restore_setting()
out['sec'] = round(time.time() - t0, 1)
fn.write_text(json.dumps(RC.clean(out), indent=1), encoding='utf-8')
log(f'done ({out["sec"]} s)')

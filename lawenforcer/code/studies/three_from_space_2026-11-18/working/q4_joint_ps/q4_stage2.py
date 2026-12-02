# Q4 step 3: neutrinos on top of the tied fit. Type-I seesaw m_nu = D R^-1 D^T, D = M_nuD = A - 3 e^{i fu} B from stage 1.
# ALGEBRA (q4_count.py, symbolic): V2 closes under the seesaw. With R^-1 = [[0,0,x13],[0,x22,x23],[x13,x23,x33]]:
#   m22 = d0^2 x22, m13 = c_D^2 x13, and (m12, m11) <-> (x23, x33) bijectively. So, up to scale,
#       m_nu = [[n11, n12, n13], [n12, 1, 0], [n13, 0, 0]],
#   ring M_R (x13 = x22):  n13 = (c_D/d0_D)^2 INHERITED from the Dirac matrix, n11 and n12 free;
#   V2 M_R:                n13 free as well: m_nu is an arbitrary V2 matrix and the tie to M_nuD is gone.
# Modes: ringR (n11, n12 real: for sub-case b, where D is real, this is exactly a REAL ring M_R), ringC (n11, n12 complex),
#        v2R (n11, n12, n13 real), v2C (all complex).
# Mixing: U = W_e^dagger W_nu, W from M M^dagger of M_e and of m_nu (the tied convention, same as CKM; equals the complex
#   conjugate of the U of working/tfs_leptons_delta.py, so only the sign of delta differs). delta is quoted in the
#   convention in which the quark J of the same point is positive.
# Inputs (NuFIT 6.0 as read by the LEP referee): r = 7.49e-5/2.513e-3 (log tol 0.027), s12^2 0.308 +- 0.0115,
#   s13^2 0.02215 +- 0.00057; s23^2 and delta are NOT fitted, they are read off; pins as in REPORT_Q3 section 5.5
#   (s23^2 +- 0.002, sin and cos delta +- 0.02). No running of the neutrino parameters (as in the lepton scripts).
# FROZEN = stage-1 parameters held at the stage-1 best point, only the neutrino parameters vary.
# JOINT  = all parameters vary, chi^2 = 13 stage-1 terms + neutrino terms.
# =====================================================================================================================
# PRE-REGISTERED (written before the first run of this script and before any real-data fit had been read):
#   S1  M_e at the stage-1 best point has |c/a0| far from 1 (|a3/a0| > 1) in every V2 sub-case.
#   S2  FROZEN, ring M_R, real (two parameters for r, s12^2, s13^2): does NOT fit, chi^2 > 10. The tie therefore does not
#       "keep" the lepton predictions; it loses the lepton fit itself.
#   S3  FROZEN, ring M_R, complex (four parameters): fits r, s12^2, s13^2 (chi^2 < 1); s13^2 = 0.010 and 0.030 are both
#       reached (theta13 free); s23^2 = 0.56 reached; delta = 180 reached: all three lepton predictions LOST.
#   S4  FROZEN, V2 M_R (real three or complex): fits exactly; everything reached; predictions LOST.
#   S5  JOINT with real ring M_R: Delta chi^2 over stage 1 above 5.
#   Control: the refereed real base solution gives s13^2 = 0.0221, s23^2 = 0.456, delta = 0.
# =====================================================================================================================
# Run: py -3.11 q4_stage2.py CASE SCALE > out/stage2_CASE_SCALE.txt
import sys, os, json, numpy as np
from scipy.optimize import least_squares
import q4_engine as E
R0 = 7.49e-5 / 2.513e-3
def lep(Me, mn):
    we, We = np.linalg.eigh(Me @ Me.conj().T); wn, Wn = np.linalg.eigh(mn @ mn.conj().T); mnu = np.sqrt(np.abs(wn))
    U = We.conj().T @ Wn; A = np.abs(U) ** 2
    s13 = A[0, 2]; s12 = A[0, 1] / (1 - s13); s23 = A[1, 2] / (1 - s13)
    J = np.imag(U[0, 1] * U[1, 2] * np.conj(U[0, 2]) * np.conj(U[1, 1]))
    den = np.sqrt(max(s12 * (1 - s12) * s23 * (1 - s23) * s13, 1e-300))
    sd = J / (den * (1 - s13)); cd = (A[1, 0] - s12 * (1 - s23) - (1 - s12) * s23 * s13) / (2 * den)
    r = (mnu[1] ** 2 - mnu[0] ** 2) / max(mnu[2] ** 2 - mnu[0] ** 2, 1e-300)
    return r, s12, s13, s23, sd, cd
NP = {'ringR': 2, 'ringC': 4, 'v2R': 3, 'v2C': 6}
def sh(y): return 1e-3 * np.sinh(y)
def mnu(D, p, mode):
    kap = (D[0, 2] / D[1, 1]) ** 2
    if mode == 'ringR': n12, n11, n13 = sh(p[0]), sh(p[1]), kap
    elif mode == 'ringC': n12, n11, n13 = sh(p[0]) * np.exp(1j * p[2]), sh(p[1]) * np.exp(1j * p[3]), kap
    elif mode == 'v2R': n12, n11, n13 = sh(p[0]), sh(p[1]), sh(p[2])
    else: n12, n11, n13 = sh(p[0]) * np.exp(1j * p[3]), sh(p[1]) * np.exp(1j * p[4]), sh(p[2]) * np.exp(1j * p[5])
    return np.array([[n11, n12, n13], [n12, 1, 0], [n13, 0, 0]], dtype=complex)
def nres(Me, D, p, mode, pins, sq):
    r, s12, s13, s23, sd, cd = lep(Me, mnu(D, p, mode)); sd = sd * sq
    out = [np.log(max(abs(r), 1e-300) / R0) / 0.027, (s12 - 0.308) / 0.0115, (s13 - pins.get('s13', 0.02215)) / 0.00057]
    if 's23' in pins: out.append((s23 - pins['s23']) / 0.002)
    if 'delta' in pins: out += [(sd - np.sin(pins['delta'])) / 0.02, (cd - np.cos(pins['delta'])) / 0.02]
    out = np.array(out); out[~np.isfinite(out)] = 1e6; return np.clip(out, -1e6, 1e6)
def pstart(mode, rng):
    n = NP[mode]; k = 2 if mode.startswith('ring') else 3
    p = np.zeros(n); p[:k] = np.arcsinh(rng.choice([-1, 1], k) * 10 ** rng.uniform(-2.5, 2.5, k) / 1e-3); p[k:] = rng.uniform(0, 2 * np.pi, n - k); return p
def frozen(Me, D, mode, pins, sq, rng, nst=150):
    sols = []
    for t in range(nst):
        try: s = least_squares(lambda p: nres(Me, D, p, mode, pins, sq), pstart(mode, rng), x_scale='jac', max_nfev=600)
        except Exception: continue
        sols.append((float((s.fun ** 2).sum()), s.x))
    sols.sort(key=lambda q: q[0]); return sols
if __name__ == '__main__':
    case, scale = sys.argv[1], sys.argv[2]; here = os.path.dirname(os.path.abspath(__file__)); rng = np.random.default_rng(2611)
    T3 = lambda a: np.array([[a[2], a[1], a[0]], [a[1], a[0], 0], [a[0], 0, 0]], dtype=complex)
    o = lep(T3([-0.0263, 0.1905, 1.0]), T3([0.3245, -0.7279, 1.0]))
    print('CONTROL, refereed real base solution: r %.5f (obs %.5f) s12^2 %.4f s13^2 %.5f s23^2 %.4f sin d %+.3f cos d %+.3f' % ((o[0], R0) + o[1:]))
    best = json.load(open(os.path.join(here, 'out', f'best_{case}_{scale}.json'))); x = np.array(best['x']); tg = E.target(scale); build = E.CASES[case][0]
    Mu, Md, Me, D = build(x); o13 = E.obs13(Mu, Md, Me); sq = 1.0 if o13[12] > 0 else -1.0; chi1 = best['chi2']
    print(f'=== sub-case {case} at {scale}; stage-1 chi^2 = {chi1:.4f}; sign of the quark J at this point {sq:+.0f}')
    for nm, M in (('M_e', Me), ('M_nuD', D)):
        print(f'   {nm}: a0/a2 = {M[1, 1] / M[0, 0]:.4g}, a1/a2 = {M[0, 1] / M[0, 0]:.4g}, c/a2 = {M[0, 2] / M[0, 0]:.4g}; c/a0 = {M[0, 2] / M[1, 1]:.4g}; a3/a0 = {M[0, 2] / M[1, 1] - 1:.4g}')
    print(f'   inherited by m_nu under a ring M_R: n13 = (c_D/a0_D)^2 = {(D[0, 2] / D[1, 1]) ** 2:.4g}   (the base ring texture has n13 = 1)')
    modes = ['ringR', 'ringC', 'v2R', 'v2C'] if abs(D.imag).max() < 1e-12 * abs(D).max() else ['ringC', 'v2C']
    if 'ringR' not in modes: print('   M_nuD is complex in this sub-case: the real-ring mode is not defined; ringC and v2C only.')
    keep = {}
    for mode in modes:
        print(f'--- FROZEN, mode {mode} ({NP[mode]} neutrino parameters)')
        sols = frozen(Me, D, mode, {}, sq, rng); keep[mode] = sols[:5]; seen = []
        for c, p in sols:
            if c > 25 or len(seen) >= 8: break
            r, s12, s13, s23, sd, cd = lep(Me, mnu(D, p, mode)); key = (round(c, 1), round(s23, 2), round(cd, 1))
            if key in seen: continue
            seen.append(key); print(f'   chi^2(r, s12^2, s13^2) = {c:8.3f}:  r {r:.5f}  s12^2 {s12:.4f}  s13^2 {s13:.5f}  ->  s23^2 {s23:.4f}  delta {np.degrees(np.arctan2(sd * sq, cd)):+7.1f} deg')
        if not seen: print(f'   no solution below 25; best chi^2 = {sols[0][0]:.2f}')
        line = '   pins:'
        for lab, pins in (('s13^2=0.010', {'s13': 0.010}), ('s13^2=0.030', {'s13': 0.030}), ('s23^2=0.456', {'s23': 0.456}), ('s23^2=0.56', {'s23': 0.56}),
                          ('(0.47,0)', {'s23': 0.47, 'delta': 0.0}), ('(0.47,180)', {'s23': 0.47, 'delta': np.pi}), ('(0.47,-90)', {'s23': 0.47, 'delta': -np.pi / 2}), ('(0.56,180)', {'s23': 0.56, 'delta': np.pi})):
            line += f'  {lab}: {frozen(Me, D, mode, pins, sq, rng, 80)[0][0]:.2f}'
        print(line, flush=True)
    for mode in modes[:2]:
        print(f'--- JOINT, mode {mode}: 13 stage-1 terms + r, s12^2, s13^2; {len(x)} + {NP[mode]} parameters')
        LB, UB = E.lsb(case); LBj = np.concatenate([LB, -np.inf * np.ones(NP[mode])]); UBj = np.concatenate([UB, np.inf * np.ones(NP[mode])])
        def jres(y, pins={}):
            Mu, Md, Me, D = build(y[:len(x)]); return np.concatenate([E.resid(y[:len(x)], tg, build), nres(Me, D, y[len(x):], mode, pins, sq)])
        bj = None
        for t in range(40):
            p0 = keep[mode][t % len(keep[mode])][1] if t < 10 else pstart(mode, rng)
            y0 = np.concatenate([np.clip(x + (0.0 if t < 5 else 0.02 * rng.normal(size=len(x))), LB + 1e-9, UB - 1e-9), p0])
            try: s = least_squares(jres, y0, bounds=(LBj, UBj), method='trf', x_scale='jac', xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=1500)
            except Exception: continue
            if bj is None or 2 * s.cost < bj[0]: bj = (2 * s.cost, s.x)
        c, y = bj; rr = jres(y); Mu, Md, Me2, D2 = build(y[:len(x)]); r, s12, s13, s23, sd, cd = lep(Me2, mnu(D2, y[len(x):], mode))
        print(f'   joint chi^2 = {c:.3f} = stage-1 part {float((rr[:13] ** 2).sum()):.3f} + neutrino part {float((rr[13:] ** 2).sum()):.3f};  Delta over stage 1 = {c - chi1:+.3f}  (local search from the stage-1 point only)')
        print(f'   r {r:.5f}  s12^2 {s12:.4f}  s13^2 {s13:.5f}  ->  s23^2 {s23:.4f}  delta {np.degrees(np.arctan2(sd * sq, cd)):+7.1f} deg;  M_e c/a0 = {Me2[0, 2] / Me2[1, 1]:.4g}', flush=True)

# Q4 (19 Nov 2026, side agent): joint Pati-Salam fit of the V2 texture, lepton matrices TIED to the quark ones.
# Module: families, observables, fitting. Used by q4_count.py, q4_closure.py, q4_null.py, q4_real.py, q4_stage2.py.
#
# FORM (derived in REPORT_Q4 section 1). One Yukawa matrix per channel, Y1 for the (1,2,2), Y15 for the (15,2,2), complex
# bidoublets with vevs (k_u, k_d) and (s_u, s_d). With A = k_u Y1, B = s_u Y15:
#     M_u = A + B,   M_d = r (A + rho B),   M_e = r (A - 3 rho B),   M_nuD = A - 3 B,
#     r = k_d/k_u,  rho = (s_d/s_u)/(k_d/k_u), both complex and free; arg r drops out of M M^dagger.
# A and B in the V2 span of one flag: [[a2, a1, c], [a1, a0, 0], [c, 0, 0]], c = a0 + a3.
# SUB-CASES (my choice; hand counts of physical parameters):
#   a    A, B complex                                                        16   (13 observables: saturated)
#   b2   A, B real (real Yukawas), all vev phases: M_u = A + e^{i fu} B, rho = |rho| e^{i fd}        12
#   b    A, B real, fu = 0 (phase in the down/charged-lepton vevs only; the brief's "real V2, complex r, rho")   11
#   d    A, B real, fd = 0 (phase in the up vevs only; "real + minimal phase", the other placement)   11
#   r0   everything real (J = 0 identically; 12 CP-even observables)         10
#   c    A, B complex in the BASE ring (c = a0)                              13   (quark part = B0 of Q3)
#   cb2  A, B real in the base ring, both vev phases                         10
# OBSERVABLES, stage 1 (13): m_u, m_c, m_t, m_d, m_s, m_b, m_e, m_mu, m_tau, |V_us|, |V_cb|, |V_ub|, J.
# Quark inputs and tolerances exactly as REPORT_Q3 section 1. Charged leptons: M_Z 0.48657, 102.718, 1746.24 MeV (as used
# by the LEP referee, not read at source); 2e16 GeV 0.4696, 99.14, 1685.6 MeV (Xing-Zhang-Zhou 0712.1419 table, SM column,
# FROM MEMORY, NOT READ AT SOURCE). Tolerance 3 per cent on each charged-lepton mass at both scales.
# chi^2 = sum (ln(fit/obs)/tol)^2, J linear in |J|. Conventions of q3_engine.py (left rotations from M M^dagger).
#
# =====================================================================================================================
# PRE-REGISTERED PREDICTIONS (written 19 Nov BEFORE the first run of anything in this folder; "fits" = chi^2 < 5,
# "fails" = chi^2 > 10, between = marginal). Not edited afterwards.
#   G0  Every sub-case has its quark part inside the complex V2 of Q3, so chi^2(2e16) >= 3.22 and chi^2(M_Z) >= 0.
#       [algebra + record; certain if Q3's 3.22 is the global minimum]
#   c, cb2  FAIL with chi^2 >= 149.9 at 2e16 and >= 114.7 at M_Z (quark part is B0). Guess 150 to 500.  [certain]
#   r0   FAILS on the 12 CP-even observables: chi^2 10 to 100 at both scales (and J = 0 adds 156).
#   b    FAILS at 2e16: chi^2 between 5 and 60; at M_Z between 2 and 40. Failing observables: the light masses
#        (m_d, m_e, m_u, m_s), i.e. the Georgi-Jarlskog-type relations of the first two families cannot be met with the
#        zeros in place. Jacobian rank 11.
#   d    FAILS, same range, same failing observables. Rank 11.
#   b2   MARGINAL TO FAIL: chi^2 4 to 30 at 2e16. Rank 12.
#   a    FITS in the weak sense at 2e16: chi^2 between 3.2 and 8 (cannot beat 3.22); at M_Z chi^2 < 1. Rank 13 (saturated).
#   NULL (b, d): fewer than 15 per cent of fake sets reach chi^2 < 4; fewer than 5 per cent reach chi^2 < 1.
#        I expect the tied family NOT to be a generic absorber (unlike V2c with its 36 per cent).
#   NULL (a): more than 50 per cent of fake sets reach chi^2 < 4.
#   M_e  At the best point of every V2 sub-case the charged-lepton matrix carries a3 of relative size |a3/a0| > 1
#        (|c_e/a0_e| far from 1): the quarks force it and the tie hands it on.
#   OVERALL: TIED-FIT-FAILS for the predictive sub-cases (b, d); the complex case (a) absorbs. No sub-case will be
#        TIED-FIT-PREDICTS.
# =====================================================================================================================
import numpy as np
from scipy.optimize import least_squares, differential_evolution
sets = {
 'M_Z':     dict(m=[1.27e-3, 0.619, 171.7, 2.9e-3, 0.055, 2.89, 0.48657e-3, 0.102718, 1.74624], V=[0.2250, 0.0411, 0.00370], J=3.1e-5),
 '2e16GeV': dict(m=[0.48e-3, 0.235, 74.0, 1.14e-3, 0.022, 1.0, 0.4696e-3, 0.09914, 1.6856], V=[0.2250, 0.0360, 0.00325], J=2.4e-5),
}
SIG = np.array([0.30, 0.05, 0.03, 0.15, 0.10, 0.03, 0.03, 0.03, 0.03, 0.01, 0.04, 0.08, 0.08])
NAMES = ['m_u', 'm_c', 'm_t', 'm_d', 'm_s', 'm_b', 'm_e', 'm_mu', 'm_tau', '|V_us|', '|V_cb|', '|V_ub|', 'J']
def target(scale):
    d = sets[scale]; return np.concatenate([d['m'], d['V'], [d['J']]])
EPS = 1e-5                                    # real coefficients EPS*sinh(y)
def Tm(v):                                    # v = (a0, a1, a2, c)
    return np.array([[v[2], v[1], v[3]], [v[1], v[0], 0], [v[3], 0, 0]], dtype=complex)
def re(y): return EPS * np.sinh(y)
def rho_re(y): return 1e-4 * np.sinh(y)
LM = (np.log(1e-7), np.log(600.0)); YR = (-18.5, 18.5); LR = (np.log(1e-6), np.log(1e2)); YRHO = (-28.0, 28.0)
LRHO = (np.log(1e-4), np.log(1e8)); PH = (0.0, 2 * np.pi)
def four(A, B, r, rho, fu=0.0, fd=0.0):
    eu = np.exp(1j * fu); z = rho * np.exp(1j * fd)
    return A + eu * B, r * (A + z * B), r * (A - 3 * z * B), A - 3 * eu * B
# builders: x -> (M_u, M_d, M_e, M_nuD)
def b_a(x):       # lmA(4) phA0 | lmB(4) phB(4) | lr lrho phrho
    A = Tm([np.exp(x[0] + 1j * x[4]), np.exp(x[1]), np.exp(x[2]), np.exp(x[3])])
    B = Tm(np.exp(x[5:9] + 1j * x[9:13])); return four(A, B, np.exp(x[13]), np.exp(x[14] + 1j * x[15]))
def b_b2(x): return four(Tm(re(x[0:4])), Tm(re(x[4:8])), np.exp(x[8]), rho_re(x[9]), x[10], x[11])
def b_b(x):  return four(Tm(re(x[0:4])), Tm(re(x[4:8])), np.exp(x[8]), rho_re(x[9]), 0.0, x[10])
def b_d(x):  return four(Tm(re(x[0:4])), Tm(re(x[4:8])), np.exp(x[8]), rho_re(x[9]), x[10], 0.0)
def b_r0(x): return four(Tm(re(x[0:4])), Tm(re(x[4:8])), np.exp(x[8]), rho_re(x[9]))
def b_c(x):       # lmA(3) phA0 | lmB(3) phB(3) | lr lrho phrho ; ring: c = a0
    a0 = np.exp(x[0] + 1j * x[3]); A = Tm([a0, np.exp(x[1]), np.exp(x[2]), a0])
    b = np.exp(x[4:7] + 1j * x[7:10]); B = Tm([b[0], b[1], b[2], b[0]])
    return four(A, B, np.exp(x[10]), np.exp(x[11] + 1j * x[12]))
def b_cb2(x):
    a = re(x[0:3]); b = re(x[3:6]); return four(Tm([a[0], a[1], a[2], a[0]]), Tm([b[0], b[1], b[2], b[0]]), np.exp(x[6]), rho_re(x[7]), x[8], x[9])
# name -> (builder, bounds list, cp_even, hand count, layout tag)
CASES = {
 'a':   (b_a,   [LM] * 4 + [PH] + [LM] * 4 + [PH] * 4 + [LR, LRHO, PH], False, 16, 'cx4'),
 'b2':  (b_b2,  [YR] * 8 + [LR, YRHO, PH, PH], False, 12, 're4'),
 'b':   (b_b,   [YR] * 8 + [LR, YRHO, PH], False, 11, 're4'),
 'd':   (b_d,   [YR] * 8 + [LR, YRHO, PH], False, 11, 're4'),
 'r0':  (b_r0,  [YR] * 8 + [LR, YRHO], True, 10, 're4'),
 'c':   (b_c,   [LM] * 3 + [PH] + [LM] * 3 + [PH] * 3 + [LR, LRHO, PH], False, 13, 'cx3'),
 'cb2': (b_cb2, [YR] * 6 + [LR, YRHO, PH, PH], False, 10, 're3'),
}
def spectra(Ms):
    H = np.array([M @ M.conj().T for M in Ms]); w, W = np.linalg.eigh(H); return np.sqrt(np.abs(w)), W
def ckm(Wa, Wb):
    V = Wa.conj().T @ Wb
    return np.abs([V[0, 1], V[1, 2], V[0, 2]]), np.imag(V[0, 1] * V[1, 2] * np.conj(V[0, 2]) * np.conj(V[1, 1]))
def obs13(Mu, Md, Me):
    m, W = spectra([Mu, Md, Me]); V, J = ckm(W[0], W[1]); return np.concatenate([m.ravel(), V, [J]])
def resid(x, tg, build, cp_even=False):
    Mu, Md, Me, Mn = build(x); o = obs13(Mu, Md, Me)
    r = np.empty(13); r[:12] = np.log(np.maximum(o[:12], 1e-300) / tg[:12]) / SIG[:12]
    r[12] = (abs(o[12]) - tg[12]) / (SIG[12] * tg[12])
    if cp_even: r = r[:12]
    r[~np.isfinite(r)] = 1e6; return np.clip(r, -1e6, 1e6)
def hier(m3):
    return np.array([(m3[0] * m3[1] * m3[2]) ** (1 / 3), np.sqrt(m3[1] * m3[2]), m3[2], (m3[0] * m3[1] * m3[2]) ** (1 / 3)])
def v2_exact(m3, rng, ring=False):
    # a real V2 matrix (a0, a1, a2, c) with singular values exactly m3: signed eigenvalues, t = a0 free (Q3 section 5.2)
    for _ in range(400):
        lam = np.array(m3) * rng.choice([-1, 1], 3); e1 = lam.sum(); e2 = lam[0] * lam[1] + lam[0] * lam[2] + lam[1] * lam[2]; e3 = lam.prod()
        if ring:
            t = -np.sign(e3) * abs(e3) ** (1 / 3); a2 = e1 - t; q = t * a2 - t * t - e2
            if q > 0: return np.array([t, rng.choice([-1, 1]) * np.sqrt(q), a2, t])
            continue
        t = -np.sign(e3) * np.exp(rng.uniform(np.log(1e-3 * m3[0]), np.log(m3[2]))); c2 = -e3 / t; q = (e1 - t) * t + e3 / t - e2
        if q > 0: return np.array([t, rng.choice([-1, 1]) * np.sqrt(q), e1 - t, rng.choice([-1, 1]) * np.sqrt(c2)])
    return hier(m3) * rng.choice([-1, 1], 4)
def start(name, tg, rng, mode):
    build, bnd, cp_even, nh, lay = CASES[name]; n = len(bnd)
    x = np.array([rng.uniform(*b) for b in bnd])
    if mode == 2: return x
    k = 4 if lay.endswith('4') else 3
    if mode == 3:       # quark masses exact at the start: M_u, M_d/r real V2 with the target masses; added after the closure test
        U = v2_exact(tg[0:3], rng, k == 3); D = v2_exact(tg[3:6], rng, k == 3)
        r = np.exp(np.log(tg[5] / tg[2]) + rng.normal(scale=1.5)); rho = rng.choice([-1, 1]) * 10 ** rng.uniform(-2, 2)
        if rng.random() < 0.3:      # choose rho so that m_tau/m_b comes out right for the leading entries (two roots)
            q = tg[8] / tg[5] * rng.choice([-1, 1]); al = D[2] / r / U[2]; rho = (al - q * al) / (q * al - 4 + 3 * al) if abs(q * al - 4 + 3 * al) > 1e-12 else rho
            # from M_e11/M_d11 = (U11 + (-3 rho - 1) B11)/(U11 + (rho - 1) B11) = q with B11 = (D11/r - U11)/(rho - 1)
        Bv = (D / r - U) / (rho - 1); Av = U - Bv
        if lay.startswith('re'):
            x[0:k] = np.arcsinh(Av[:k] / EPS); x[k:2 * k] = np.arcsinh(Bv[:k] / EPS); x[2 * k] = np.log(r); x[2 * k + 1] = np.arcsinh(rho / 1e-4)
            x[2 * k + 2:] = rng.choice([0, np.pi], n - 2 * k - 2) + rng.normal(scale=0.3, size=n - 2 * k - 2)
        else:
            sg = np.sign(Av[2]) if Av[2] != 0 else 1.0; Av, Bv = Av * sg, Bv * sg
            s1 = np.sign(Av[1]) or 1.0; Av[1] *= s1; Bv[1] *= s1
            if k == 4: s3 = np.sign(Av[3]) or 1.0; Av[3] *= s3; Bv[3] *= s3
            x[0:k] = np.log(np.maximum(np.abs(Av[:k]), 2e-7)); x[k] = (0 if Av[0] > 0 else np.pi) + rng.normal(scale=0.3)
            x[k + 1:2 * k + 1] = np.log(np.maximum(np.abs(Bv[:k]), 2e-7)); x[2 * k + 1:3 * k + 1] = np.where(Bv[:k] > 0, 0, np.pi) + rng.normal(scale=0.3, size=k)
            x[-3] = np.log(r); x[-2] = np.log(abs(rho)); x[-1] = (0 if rho > 0 else np.pi) + rng.normal(scale=0.3)
        LB, UB = lsb(name); return np.clip(x, LB + 1e-6, UB - 1e-6)
    hu, hd = hier(tg[0:3])[:k], hier(tg[3:6])[:k]
    r = np.exp(np.log(tg[5] / tg[2]) + rng.normal(scale=1.0))
    if mode == 0:       # both channels up-like, B scaled by a random factor; rho of order one, wide
        Am = hu * np.exp(rng.normal(scale=1.5, size=k)); Bm = hu * np.exp(rng.normal(scale=1.5, size=k)) * 10 ** rng.uniform(-4, 0.5)
        rho = 10 ** rng.uniform(-2, 2)
    else:               # "B' limit": B negligible in M_u, r rho B of down size
        r = 10 ** rng.uniform(-4, -1); rho = 10 ** rng.uniform(1, 5)
        Am = hu * np.exp(rng.normal(scale=1.5, size=k)); Bm = hd * np.exp(rng.normal(scale=1.5, size=k)) / (r * rho)
    Am = np.clip(Am, 2e-7, 500); Bm = np.clip(Bm, 2e-7, 500)
    if lay.startswith('re'):
        x[0:k] = np.arcsinh(Am * rng.choice([-1, 1], k) / EPS); x[k:2 * k] = np.arcsinh(Bm * rng.choice([-1, 1], k) / EPS)
        x[2 * k] = np.log(r); x[2 * k + 1] = np.arcsinh(rho * rng.choice([-1, 1]) / 1e-4)
    else:
        x[0:k] = np.log(Am); x[k + 1:2 * k + 1] = np.log(Bm); x[-3] = np.log(r); x[-2] = np.log(rho)
    return x
MODES = [3, 0, 3, 1, 3, 2]          # start mix (set after the closure test; see REPORT section 2)
def lsb(name):
    bnd = CASES[name][1]
    lo = np.array([-np.inf if b is PH else b[0] for b in bnd]); hi = np.array([np.inf if b is PH else b[1] for b in bnd]); return lo, hi
def fit(name, tg, rng, nst, npolish=8, early=1e-4, x_extra=()):
    build, bnd, cp_even, nh, lay = CASES[name]; LB, UB = lsb(name); pool = []
    xs = [np.clip(x, LB + 1e-9, UB - 1e-9) for x in x_extra] + [start(name, tg, rng, MODES[t % len(MODES)]) for t in range(nst)]
    for x0 in xs:
        try: s = least_squares(resid, x0, args=(tg, build, cp_even), bounds=(LB, UB), method='trf', x_scale='jac', xtol=1e-10, ftol=1e-10, gtol=1e-10, max_nfev=300)
        except Exception: continue
        pool.append((2 * s.cost, s.x))
        if 2 * s.cost < early: break
    pool.sort(key=lambda p: p[0]); best = pool[0]
    for c0, x0 in pool[:npolish]:
        try: s = least_squares(resid, x0, args=(tg, build, cp_even), bounds=(LB, UB), method='trf', x_scale='jac', xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=4000)
        except Exception: continue
        if 2 * s.cost < best[0]: best = (2 * s.cost, s.x)
    return best[0], best[1], np.array(sorted(p[0] for p in pool))
def de(name, tg, seed, maxiter=1500, popsize=25):
    build, bnd, cp_even, nh, lay = CASES[name]; LB, UB = lsb(name)
    f = lambda y: float((resid(y, tg, build, cp_even) ** 2).sum())
    r = differential_evolution(f, bnd, seed=seed, popsize=popsize, maxiter=maxiter, tol=1e-9, polish=False)
    s = least_squares(resid, np.clip(r.x, LB + 1e-9, UB - 1e-9), args=(tg, build, cp_even), bounds=(LB, UB), method='trf', x_scale='jac', xtol=1e-13, ftol=1e-13, gtol=1e-13, max_nfev=4000)
    return r.fun, 2 * s.cost, s.x
def fake(real, rng):
    tg = real.copy(); tg[:9] *= np.exp(rng.uniform(-np.log(3), np.log(3), 9)); tg[9:12] *= np.exp(rng.uniform(-np.log(2), np.log(2), 3))
    s = rng.uniform(0.05, 1.0); tg[12] = s * tg[9] * tg[10] * tg[11]; return tg, s
def describe(x, name, tg):
    build = CASES[name][0]; Mu, Md, Me, Mn = build(x); o = obs13(Mu, Md, Me)
    out = ['   fit/obs: ' + '  '.join(f'{n} {v:.3f}' for n, v in zip(NAMES, np.append(o[:12] / tg[:12], abs(o[12]) / tg[12])))]
    pulls = resid(x, tg, build, False)
    out.append('   pulls:   ' + '  '.join(f'{n} {v:+.2f}' for n, v in zip(NAMES, pulls)))
    for nm, M in (('M_u', Mu), ('M_d', Md), ('M_e', Me), ('M_nuD', Mn)):
        a0, c = M[1, 1], M[0, 2]
        out.append(f'   {nm}: a0/a2 = {a0 / M[0, 0]:.4g}, a1/a2 = {M[0, 1] / M[0, 0]:.4g}, c/a2 = {c / M[0, 0]:.4g};  c/a0 = {c / a0:.4g}, a3/a0 = c/a0 - 1 = {c / a0 - 1:.4g} (|.| = {abs(c / a0 - 1):.4g})')
    return '\n'.join(out)

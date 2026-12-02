# Q3 (19 Nov 2026, side agent): enlargements of the ring texture T(a) = a0 g + a1 (l m + m l) + a2 l l for the quarks.
# Run:  py -3.11 q3_engine.py SCALE VARIANT [NSTARTS] > out_VARIANT_SCALE.txt      SCALE = M_Z or 2e16GeV
#
# INPUTS AND TOLERANCES: exactly those of working/referee_tfs/ref_fit.py (the TFS referee's; masses checked by the
# referee against Xing-Zhang-Zhou arXiv:0712.1419, mixing against PDG 2024):
#   M_Z:     m(u,c,t,d,s,b) = 1.27e-3, 0.619, 171.7, 2.9e-3, 0.055, 2.89 GeV; |V_us| 0.2250, |V_cb| 0.0411, |V_ub| 0.00370; J 3.1e-5
#   2e16GeV: 0.48e-3, 0.235, 74.0, 1.14e-3, 0.022, 1.0;  0.2250, 0.0360, 0.00325;  2.4e-5
#   relative tolerances: masses 0.30, 0.05, 0.03, 0.15, 0.10, 0.03; moduli 0.01, 0.04, 0.08; J 0.08 (log residuals; J linear in |J|)
# Mass term psibar_L M psi_R; left rotations from M M^dagger; V = U_u^dagger U_d. The kinetic (positive) norm is the
# identity in the basis e1,e2,e3; g = antidiagonal ones; l = e1, m = e2, n = e3.
#
# =====================================================================================================================
# PRE-REGISTERED PREDICTIONS (written 19 Nov before the first run of this script; N = hand count of physical parameters;
# "fits" = chi^2 < 5 on the observables used, "fails" = chi^2 > 10; predictions left = (observables used) - N if it fits)
#   B0    base complex, 9 par / 10 obs                                    reproduces 114.70 (M_Z), 149.91 (2e16)   [check]
#   B0r   base real, 6 / 9 CP-even                                        FAILS
#   V1 stabiliser sub-cases (null rotation, boost along l, both): the boost rescales a1 -> e^t a1, a2 -> e^2t a2 and the
#         null rotation shifts a2 -> a2 + 2 s a1; both are absorbed in b. IDENTICAL to B0 (algebra; q3_algebra.py).
#         So of SO(2,1) only ONE parameter is new (the angle phi of the down null direction on the null circle, as seen
#         with the positive norm), and of SO(3,C) only one complex parameter.
#   V1d   all real, real phi: 7 par / 9 CP-even obs (J = 0)               FAILS the moduli (weakly held)
#   V1e   real a, b; complex phi: 8 / 10                                  FAILS
#   V1e2  real a, b, phi; one relative grading phase beta: 8 / 10         FAILS
#   V1g   complex a, b; phi (real phi with complex a,b = SO(3,C)): 11/10  FITS, 0 predictions
#   V2r   + a3 (l n + n l), all real: 8 / 9 CP-even (J = 0)               FITS the moduli (J = 0 is then a failed prediction)
#   V2d7  + real a3 in the down sector only, all real: 7 / 9              FAILS (weakly held)
#   V2d8  real a, b; complex a3 in the down sector only: 8 / 10           FAILS (weakly held)
#   V2c   real a, b; complex a3 in each sector: 10 / 10                   FITS, 0 predictions
#   V2d   complex a, b; complex a3 in the down sector only: 11 / 10       FITS, 0 predictions
#   V2    complex everything: 13 / 10                                     FITS, 0 predictions
#   V3ks  Kerr-Schild double a0 g + a2 l l + c2 n n: 9 / 10               FAILS, structurally (e2 decouples: one angle only)
#   V3k7  mirror flag with one common real kappa, all real: 7 / 9         FAILS
#   V3k8  real a, b; one common complex kappa: 8 / 10                     FAILS
#   V3k12 complex a, b; common complex kappa: 12 / 10                     FITS, 0 predictions
#   V3f   mirror terms free in each sector: 17 / 10                       FITS, 0 predictions
#   V4p   two channels, SAME real ring elements a, a', complex vev ratios, one flag: a sub-family of B0 (8 par)
#                                                                         FAILS, chi^2 >= B0 (certain: sub-family)
#         (V4 with general complex a, a' in one flag IS B0: sums of ring textures are ring textures.)
#   V4x1  two channels with DIFFERENT flags (V4 x V1): 15 / 10            FITS, 0 predictions
#   V5a   Hermitian, one flag: real a, b, one phase alpha: 7 / 10         FAILS (same |V_ub| floor)
#   V5b   Hermitian, down flag moved by U(2,1): 10 / 10                   FITS, 0 predictions
# OVERALL PRE-REGISTERED VERDICT: ABSORBS.
# =====================================================================================================================
import sys, time, numpy as np
from scipy.optimize import least_squares, differential_evolution
from scipy.linalg import expm
sets = {
 'M_Z':     dict(m=[1.27e-3, 0.619, 171.7, 2.9e-3, 0.055, 2.89], V=[0.2250, 0.0411, 0.00370], J=3.1e-5),
 '2e16GeV': dict(m=[0.48e-3, 0.235, 74.0, 1.14e-3, 0.022, 1.0], V=[0.2250, 0.0360, 0.00325], J=2.4e-5),
}
rel = dict(m=np.array([0.30, 0.05, 0.03, 0.15, 0.10, 0.03]), V=np.array([0.01, 0.04, 0.08]), J=0.08)
EPS = 1e-5                      # real coefficients are EPS*sinh(y): both signs, logarithmic for |y| > 2
g = np.array([[0, 0, 1], [0, 1, 0], [1, 0, 0]], float)
E13 = np.array([[0, 0, 1], [0, 0, 0], [1, 0, 0]], float)
s2 = np.sqrt(0.5)
G = s2 * np.array([[0, 1, 0], [-1, 0, -1], [0, 1, 0]], float)     # rotation of the positive plane of g; in so(g) and so(h)
def T(a): return np.array([[a[2], a[1], a[0]], [a[1], a[0], 0], [a[0], 0, 0]], dtype=complex)
def mirror(a): return np.array([[0, 0, 0], [0, 0, a[1]], [0, a[1], a[2]]], dtype=complex)
def Rphi(phi): return np.eye(3) + np.sin(phi) * G + (1 - np.cos(phi)) * (G @ G)
def re(y): return EPS * np.sinh(y)
def cx(lm, ph): return np.exp(lm) * np.exp(1j * ph)
# ---- variants: name -> (spec, builder, cp_even, hand count). spec entries: 'r' sinh-real, 'lm' log-magnitude,
#      'ph' phase, 'ang' angle in (-pi, pi), 'im' imaginary part / small real in (-3, 3)
def b_B0(x):
    return T([cx(x[2], x[6]), np.exp(x[1]), np.exp(x[0])][::-1][::-1]) if False else (
        T([cx(x[2], x[6]), np.exp(x[1]), np.exp(x[0])]), T([cx(x[5], x[8]), cx(x[4], x[7]), np.exp(x[3])]))
def b_B0r(x): return T(re(x[0:3])), T(re(x[3:6]))
def b_V1d(x):
    R = Rphi(x[6]); return T(re(x[0:3])), R.T @ T(re(x[3:6])) @ R
def b_V1e(x):
    R = Rphi(x[6] + 1j * x[7]); return T(re(x[0:3])), R.T @ T(re(x[3:6])) @ R
def b_V1e2(x):
    R = Rphi(x[6]); D = np.diag([1, np.exp(1j * x[7]), np.exp(2j * x[7])]); return T(re(x[0:3])), D @ R.T @ T(re(x[3:6])) @ R @ D
def b_V1g(x):
    R = Rphi(x[10])
    return T([cx(x[2], x[7]), cx(x[1], x[6]), np.exp(x[0])]), R.T @ T([cx(x[5], x[9]), cx(x[4], x[8]), np.exp(x[3])]) @ R
def b_V2r(x): return T(re(x[0:3])) + re(x[6]) * E13, T(re(x[3:6])) + re(x[7]) * E13
def b_V2d7(x): return T(re(x[0:3])), T(re(x[3:6])) + re(x[6]) * E13
def b_V2d8(x): return T(re(x[0:3])), T(re(x[3:6])) + cx(x[6], x[7]) * E13
def b_V2c(x): return T(re(x[0:3])) + cx(x[6], x[7]) * E13, T(re(x[3:6])) + cx(x[8], x[9]) * E13
def b_V2d(x):
    Mu, Md = b_B0(x[:9]); return Mu, Md + cx(x[9], x[10]) * E13
def b_V2(x):       # a2 real, a1u real (grading phase), the rest complex: 8 magnitudes + 5 phases
    Mu = T([cx(x[2], x[8]), np.exp(x[1]), np.exp(x[0])]) + cx(x[3], x[9]) * E13
    Md = T([cx(x[6], x[11]), cx(x[5], x[10]), np.exp(x[4])]) + cx(x[7], x[12]) * E13
    return Mu, Md
def b_V3ks(x):     # a0 g + a2 l l + c2 n n
    def K(a0, a2, c2): return a0 * g + a2 * np.diag([1, 0, 0]) + c2 * np.diag([0, 0, 1])
    return K(cx(x[1], x[6]), np.exp(x[0]), np.exp(x[2])), K(cx(x[4], x[7]), np.exp(x[3]), cx(x[5], x[8]))
def b_V3k7(x):
    a, b, k = re(x[0:3]), re(x[3:6]), re(x[6]) / EPS * 1e-8          # kappa dimensionless, down to 1e-8
    return T(a) + k * mirror(a), T(b) + k * mirror(b)
def b_V3k8(x):
    a, b, k = re(x[0:3]), re(x[3:6]), cx(x[6], x[7]); return T(a) + k * mirror(a), T(b) + k * mirror(b)
def b_V3k12(x):
    a = [cx(x[2], x[7]), cx(x[1], x[6]), np.exp(x[0])]; b = [cx(x[5], x[9]), cx(x[4], x[8]), np.exp(x[3])]; k = cx(x[10], x[11])
    return T(a) + k * mirror(a), T(b) + k * mirror(b)
def b_V3f(x):      # 10 magnitudes, 7 phases
    a = [cx(x[2], x[10]), np.exp(x[1]), np.exp(x[0])]; b = [cx(x[5], x[12]), cx(x[4], x[11]), np.exp(x[3])]
    return (T(a) + mirror([0, cx(x[6], x[13]), cx(x[7], x[14])]), T(b) + mirror([0, cx(x[8], x[15]), cx(x[9], x[16])]))
def b_V4p(x):      # same real a, a' in both sectors; complex vev ratios z_u, z_d; relative scale
    a, ap = re(x[0:3]), re(x[3:6]); zu = x[6] + 1j * x[7]; zd = x[8] + 1j * x[9]
    return T(a + zu * ap), np.exp(x[10]) * T(a + zd * ap)
def b_V4x1(x):     # M_u = T_l(a) + T_l'(a'), M_d = x_d (T_l(a) + r T_l'(a')), a, a' complex, phi complex, r complex
    a = [cx(x[2], x[7]), cx(x[1], x[6]), np.exp(x[0])]; ap = [cx(x[5], x[10]), cx(x[4], x[9]), cx(x[3], x[8])]
    R = Rphi(x[11] + 1j * x[12]); A = T(a); B = R.T @ T(ap) @ R
    return A + B, np.exp(x[13]) * (A + cx(x[14], x[15]) * B)
def b_V5a(x):
    P = np.diag([1, np.exp(1j * x[6]), 1]); return T(re(x[0:3])), P.conj() @ T(re(x[3:6])) @ P
def herm(v):
    H = np.diag(v[0:3]).astype(complex)
    H[0, 1] = v[3] + 1j * v[4]; H[0, 2] = v[5] + 1j * v[6]; H[1, 2] = v[7] + 1j * v[8]
    return H + np.triu(H, 1).conj().T
def b_V5b(x):
    L = expm(1j * g @ herm(x[6:15])); return T(re(x[0:3])), L.conj().T @ T(re(x[3:6])) @ L
VAR = {
 'B0':    (['lm'] * 6 + ['ph'] * 3, b_B0, False, 9),
 'B0r':   (['r'] * 6, b_B0r, True, 6),
 'V1d':   (['r'] * 6 + ['ang'], b_V1d, True, 7),
 'V1e':   (['r'] * 6 + ['ang', 'im'], b_V1e, False, 8),
 'V1e2':  (['r'] * 6 + ['ang', 'ph'], b_V1e2, False, 8),
 'V1g':   (['lm'] * 6 + ['ph'] * 4 + ['ang'], b_V1g, False, 11),
 'V2r':   (['r'] * 8, b_V2r, True, 8),
 'V2d7':  (['r'] * 7, b_V2d7, True, 7),
 'V2d8':  (['r'] * 6 + ['lm', 'ph'], b_V2d8, False, 8),
 'V2c':   (['r'] * 6 + ['lm', 'ph', 'lm', 'ph'], b_V2c, False, 10),
 'V2d':   (['lm'] * 6 + ['ph'] * 3 + ['lm', 'ph'], b_V2d, False, 11),
 'V2':    (['lm'] * 8 + ['ph'] * 5, b_V2, False, 13),
 'V3ks':  (['lm'] * 6 + ['ph'] * 3, b_V3ks, False, 9),
 'V3k7':  (['r'] * 7, b_V3k7, True, 7),
 'V3k8':  (['r'] * 6 + ['lmk', 'ph'], b_V3k8, False, 8),
 'V3k12': (['lm'] * 6 + ['ph'] * 4 + ['lmk', 'ph'], b_V3k12, False, 12),
 'V3f':   (['lm'] * 10 + ['ph'] * 7, b_V3f, False, 17),
 'V4p':   (['r'] * 6 + ['im'] * 4 + ['lm'], b_V4p, False, 8),
 'V4x1':  (['lm'] * 6 + ['ph'] * 5 + ['ang', 'im', 'lm', 'lm', 'ph'], b_V4x1, False, 15),
 'V5a':   (['r'] * 6 + ['ph'], b_V5a, False, 7),
 'V5b':   (['r'] * 6 + ['im'] * 9, b_V5b, False, 10),
}
LMLO, LMHI = np.log(1e-7), np.log(600.0)
BND = {'r': (-18.5, 18.5), 'lm': (LMLO, LMHI), 'lmk': (np.log(1e-8), np.log(1e3)), 'ph': (0, 2 * np.pi), 'ang': (-np.pi, np.pi), 'im': (-3, 3)}
def obs(Mu, Md):
    su, Uu = np.linalg.eigh(Mu @ Mu.conj().T); sd, Ud = np.linalg.eigh(Md @ Md.conj().T)
    V = Uu.conj().T @ Ud
    J = np.imag(V[0, 1] * V[1, 2] * np.conj(V[0, 2]) * np.conj(V[1, 1]))
    return np.sqrt(np.abs(np.concatenate([su, sd]))), np.abs([V[0, 1], V[1, 2], V[0, 2]]), J
def resid(x, d, build, cp_even):
    m, V, J = obs(*build(x)); m = np.maximum(m, 1e-300); V = np.maximum(V, 1e-300)
    r = list(np.log(m / np.array(d['m'])) / rel['m']) + list(np.log(V / np.array(d['V'])) / rel['V'])
    if not cp_even: r.append((abs(J) - d['J']) / (rel['J'] * d['J']))
    r = np.array(r); r[~np.isfinite(r)] = 1e6
    return np.clip(r, -1e6, 1e6)
def start(spec, d, rng, informed):
    x = np.array([rng.uniform(*BND[s]) for s in spec])
    if informed:      # the first six entries are always the ring coefficients (a0,a1,a2 ; b0,b1,b2) or their magnitudes
        mu, md = d['m'][:3], d['m'][3:]
        hier = np.array([(mu[0] * mu[1] * mu[2]) ** (1 / 3), np.sqrt(mu[1] * mu[2]), mu[2], (md[0] * md[1] * md[2]) ** (1 / 3), np.sqrt(md[1] * md[2]), md[2]])
        hier = hier * np.exp(rng.normal(scale=1.0, size=6))
        if spec[0] == 'r': x[:6] = np.arcsinh(hier * rng.choice([-1, 1], size=6) / EPS)
        else: x[:6] = np.log(hier)
        for i, s in enumerate(spec[6:], start=6):       # extra magnitudes: wide; extra angles: half of them small
            if s in ('ang', 'im') and rng.random() < 0.5: x[i] = rng.normal(scale=0.3)
    return x
def jrank(x, d, build, cp_even):
    f = lambda y: resid(y, d, build, cp_even); J = np.zeros((len(f(x)), len(x)))
    for i in range(len(x)):
        h = 1e-6; e = np.zeros(len(x)); e[i] = h; J[:, i] = (f(x + e) - f(x - e)) / (2 * h)
    sv = np.linalg.svd(J, compute_uv=False); return int((sv > 1e-6 * sv[0]).sum()), sv
if __name__ == '__main__':
    scale, name = sys.argv[1], sys.argv[2]; NST = int(sys.argv[3]) if len(sys.argv) > 3 else 300
    d = sets[scale]; spec, build, cp_even, nhand = VAR[name]; nobs = 9 if cp_even else 10
    rng = np.random.default_rng(abs(hash((name, scale))) % 2**31 if False else sum(map(ord, name + scale)) + 20261119)
    t0 = time.time(); best = None; vals = []; pool = []
    LSB = (np.array([BND[s][0] if s in ('r', 'lm', 'lmk') else -np.inf for s in spec]), np.array([BND[s][1] if s in ('r', 'lm', 'lmk') else np.inf for s in spec]))
    for t in range(NST):
        x0 = start(spec, d, rng, informed=(t % 2 == 0))
        try: r = least_squares(resid, x0, args=(d, build, cp_even), bounds=LSB, method='trf', x_scale='jac', xtol=1e-9, ftol=1e-9, gtol=1e-9, max_nfev=300)
        except Exception: continue
        c = 2 * r.cost; vals.append(c); pool.append((c, r.x))
    pool.sort(key=lambda p: p[0])
    for c0, x0 in pool[:10]:        # tight polish of the ten best
        r = least_squares(resid, x0, args=(d, build, cp_even), bounds=LSB, method='trf', x_scale='jac', xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=5000)
        vals.append(2 * r.cost)
        if best is None or 2 * r.cost < best[0]: best = (2 * r.cost, r.x)
    vals = np.sort(vals); c, x = best
    m, V, J = obs(*build(x)); rk, sv = jrank(x, d, build, cp_even)
    xr = start(spec, d, rng, True); rk2, _ = jrank(xr, d, build, cp_even)
    print(f'=== {name} at {scale}: raw parameters {len(spec)}, hand count {nhand}, observables used {nobs}' + (' (CP-even only; J = 0 identically)' if cp_even else ''))
    print(f'  Jacobian rank of the residuals: {rk} at the best point, {rk2} at a random informed point (cannot exceed {nobs})')
    print(f'  least squares, {len(pool)} starts (ten best polished): best chi^2 = {c:.4f}; five lowest {np.round(vals[:5], 4)}; within 1% (+1e-6) of best: {(vals < 1.01 * c + 1e-6).sum()}')
    print('  masses fitted/observed (u c t d s b):', np.round(m / np.array(d['m']), 4))
    print(f'  |V_us| {V[0]:.5f}  |V_cb| {V[1]:.5f}  |V_ub| {V[2]:.6f}  J {J:.3e}    targets {d["V"]} {d["J"]:.1e}')
    if cp_even: print(f'  with J = 0 counted as a tenth observable the chi^2 is {c + (1 / rel["J"]) ** 2:.1f}')
    print('  best x:', np.array2string(x, precision=6, max_line_width=200))
    Mu, Md = build(x)
    print('  M_u/|max| =', np.array2string(Mu / abs(Mu).max(), precision=5, suppress_small=True, max_line_width=200).replace('\n', ' '))
    print('  M_d/|max| =', np.array2string(Md / abs(Md).max(), precision=5, suppress_small=True, max_line_width=200).replace('\n', ' '))
    if c > 1.0:       # a failure claim needs a global method; a zero found by least squares proves itself
        f = lambda y: float((resid(y, d, build, cp_even) ** 2).sum())
        for seed in range(1, 1 + (int(sys.argv[4]) if len(sys.argv) > 4 else 3)):
            r = differential_evolution(f, [BND[s] for s in spec], seed=seed, popsize=30, maxiter=2000, tol=1e-9, polish=False)
            r2 = least_squares(resid, r.x, args=(d, build, cp_even), bounds=LSB, method='trf', x_scale='jac', xtol=1e-13, ftol=1e-13, gtol=1e-13, max_nfev=3000)
            print(f'  differential evolution seed {seed}: chi^2 = {r.fun:.4f}; after least-squares polish {2 * r2.cost:.4f}')
            if 2 * r2.cost < c - 1e-6:
                c = 2 * r2.cost; m, V, J = obs(*build(r2.x))
                print('    LOWER than multi-start. masses f/o:', np.round(m / np.array(d['m']), 4), f'|V| {V[0]:.5f} {V[1]:.5f} {V[2]:.6f} J {J:.3e}')
                print('    x:', np.array2string(r2.x, precision=6, max_line_width=200))
    print(f'  FINAL best chi^2 = {c:.4f}   ({time.time() - t0:.0f} s)')

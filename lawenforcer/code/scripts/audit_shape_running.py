"""Stage C: leading-log one-loop sign of the shape-selecting coupling with spectral boundary values."""
import sys, pathlib, json, hashlib
from fractions import Fraction
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE/'_deps'))
import numpy as np, sympy as sp
O = HERE.parent/'results'
checks = {}; record = {}
def dump():
    O.joinpath('audit_shape_running.json').write_text(json.dumps(dict(record, checks=checks), indent=2, default=str), encoding='utf-8')
def check(name, ok):
    checks[name] = bool(ok); print(name, 'PASS' if ok else 'FAIL', flush=True); dump()
    if not ok: raise AssertionError(name)
def show(name, val):
    record[name] = val; print(name, '=', val, flush=True); dump()
proto = (HERE.parent/'RESULTS_2026-09-22_independent_audit.md').read_bytes()
marker = b'(Results follow below; nothing above this line was edited after the run.)'
show('frozen_prefix_sha256', hashlib.sha256(proto[:proto.index(marker)+len(marker)]).hexdigest())
show('source_sha256', hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())

def E(n, i, j):
    M = np.zeros((n, n), complex); M[i, j] = 1; return M
def su(n):
    out = []
    for i in range(n):
        for j in range(i+1, n):
            out.append((E(n, i, j)+E(n, j, i))/2); out.append((-1j*E(n, i, j)+1j*E(n, j, i))/2)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1; d[k] = -k; out.append(np.diag(d).astype(complex)/np.sqrt(2*k*(k+1)))
    return out
T4 = su(4); T2 = su(2)
check('C0_orthonormal_hermitian_generators',
      len(T4) == 15 and len(T2) == 3 and
      all(abs(np.trace(a@b)-(0.5 if i == j else 0)) < 1e-12 for i, a in enumerate(T4) for j, b in enumerate(T4)) and
      all(np.max(np.abs(a-a.conj().T)) < 1e-12 for a in T4+T2))
gens = [(np.kron(-1j*T, np.eye(2)), '4') for T in T4] + [(np.kron(np.eye(4), -1j*T), 'R') for T in T2]

def composite(X):
    H = np.zeros((8, 8), complex)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b in range(2): H[2*I+a, 2*J+b] = X[J, a]*X[I, b]
    return H
def Xof(x, y):
    X = np.zeros((4, 2), complex); X[3, 0] = x; X[0, 1] = y; return X
def vector_mass2(H, g4=1.0, gR=1.0):
    dH = [t@H+H@t.T for t, _ in gens]; gs = [g4 if lab == '4' else gR for _, lab in gens]
    n = len(gens); M = np.zeros((n, n))
    for a in range(n):
        for b in range(n): M[a, b] = 2*gs[a]*gs[b]*np.real(np.trace(dH[a].conj().T@dH[b]))
    return M
ev = np.sort(np.linalg.eigvalsh(vector_mass2(composite(Xof(1, 0)), g4=1.0, gR=np.sqrt(2.0))))
expected = np.sort(np.array([0]*9 + [1]*6 + [2]*2 + [7]))
show('C1_unit_rank_one_vector_spectrum_g4_1_gR_sqrt2', [round(float(e), 9) for e in ev])
check('C1_unit_rank_one_vector_spectrum', np.max(np.abs(ev-expected)) < 1e-9)

basis = []; weights = []
for i in range(8):
    for j in range(i, 8):
        B = E(8, i, j) + (E(8, j, i) if j != i else 0)
        for ph in (1, 1j):
            basis.append(ph*B); weights.append(2.0 if i == j else 4.0)
W = np.array(weights)
def scalar_mass2(H):
    """G^{-1} Hess of tr[(H^dagger H)^2] in the 72 real canonical coordinates."""
    n = len(basis); Hs = np.zeros((n, n)); HH = H.conj().T@H; HHd = H@H.conj().T
    for b, EB in enumerate(basis):
        Wb = EB@HH + H@EB.conj().T@H + HHd@EB
        for a, EA in enumerate(basis): Hs[a, b] = 4*np.real(np.trace(EA.conj().T@Wb))
    assert np.max(np.abs(Hs-Hs.T)) < 1e-9
    return Hs/W[:, None]
# Hessian sanity: Frobenius metric and a finite-difference derivative of V on a random direction.
rng = np.random.default_rng(1)
Hr = composite(Xof(1.3, 0.7)); dq = rng.normal(size=len(basis))
dH = sum(c*B for c, B in zip(dq, basis))
check('C2a_frobenius_metric_weights', abs(np.real(np.trace(dH.conj().T@dH)) - 0.5*np.sum(W*dq*dq)) < 1e-9)
V = lambda H: np.real(np.trace((H.conj().T@H)@(H.conj().T@H)))
# run-2 repair: V is an exact quartic in the step, so extract the second derivative exactly from five evaluations.
fd = (16*(V(Hr+dH)+V(Hr-dH)) - (V(Hr+2*dH)+V(Hr-2*dH)) - 30*V(Hr))/12
check('C2a_hessian_matches_exact_quartic_second_derivative', abs(fd - dq@(W[:, None]*scalar_mass2(Hr))@dq) < 1e-8*abs(fd))

pts = [(1, 0), (1, 1), (2, 1), (1, 2), (3, 1), (2, 3)]
rows = []; SV = []; SS = []; SF = []
for x, y in pts:
    H = composite(Xof(x, y)); z = x*x+y*y; d = x*x*y*y
    rows.append([z**4, z*z*d, d*d])
    MV = vector_mass2(H); SV.append(3*np.trace(MV@MV))
    MS = scalar_mass2(H); SS.append(np.trace(MS@MS))
    HH = H.conj().T@H; SF.append(-2*np.real(np.trace(HH@HH)))
A = np.array(rows, float)
def fit(vals):
    c = np.linalg.lstsq(A, np.array(vals), rcond=None)[0]
    return c, float(np.max(np.abs(A@c-np.array(vals)))/max(1.0, np.max(np.abs(vals))))
cV, rV = fit(SV); cS, rS = fit(SS); cF, rF = fit(SF)
rat = lambda c: [str(Fraction(float(v)).limit_denominator(10000)) for v in c]
show('C1_vector_fit_z4_z2d_d2_at_g4_gR_1', rat(cV)); show('C1_vector_fit_residual', rV)
check('C1_vector_polynomial_3L_minus8L_16', rV < 1e-9 and np.max(np.abs(cV-np.array([99, -264, 192]))) < 1e-7)
show('C3_fermion_fit_z4_z2d_d2', rat(cF)); show('C3_fermion_fit_residual', rF)
check('C3_fermion_z2d_coefficient_plus8', rF < 1e-9 and np.max(np.abs(cF-np.array([-2, 8, -8]))) < 1e-7)
show('C2_scalar_fit_z4_z2d_d2_per_lambda2', rat(cS)); show('C2_scalar_fit_residual', rS)
check('C2_scalar_fit_exact_on_six_shapes', rS < 1e-8)
BV, BF, BS = -264.0, 8.0, float(cS[1])

# C4: gauge normalisation from the 32-dimensional representation and the a4 Clifford trace.
Tt = np.kron(T4[0], np.eye(4)); full = np.block([[Tt, np.zeros((16, 16))], [np.zeros((16, 16)), -Tt.conj()]])
C4 = 3*np.real(np.trace(full@full))
TR = np.kron(np.eye(4), np.block([[np.zeros((2, 2)), np.zeros((2, 2))], [np.zeros((2, 2)), T2[0]]]))
fullR = np.block([[TR, np.zeros((16, 16))], [np.zeros((16, 16)), -TR.conj()]])
CR = 3*np.real(np.trace(fullR@fullR))
show('C4_casimir_sum_three_families_SU4_and_SU2R', (C4, CR))
check('C4_C_equals_12_and_unified', abs(C4-12) < 1e-12 and abs(CR-12) < 1e-12)
I2 = sp.eye(2); sx = sp.Matrix([[0, 1], [1, 0]]); sy = sp.Matrix([[0, -sp.I], [sp.I, 0]]); sz = sp.diag(1, -1)
kron = lambda a, b: sp.Matrix(sp.kronecker_product(a, b))
gam = [kron(sx, I2)] + [kron(sy, t) for t in (sx, sy, sz)]
Fs = sp.symbols('F01 F02 F03 F12 F13 F23', real=True)
F = sp.zeros(4); idx = 0
for i in range(4):
    for j in range(i+1, 4):
        F[i, j] = Fs[idx]; F[j, i] = -Fs[idx]; idx += 1
E2 = sum(((gam[m]*gam[n]*F[m, n]/2) for m in range(4) for n in range(4)), sp.zeros(4))
lhs = sp.expand((E2*E2).trace()); rhs = sp.expand(-2*sum(F[m, n]**2 for m in range(4) for n in range(4)))
check('C4b_clifford_trace_E2_gauge_is_minus2_FF', sp.expand(lhs-rhs) == 0)
show('C4_boundary_relations', 'g^2 = 6 pi^2/(f0 C) = pi^2/(2 f0); lambda = 8 g^2 rho; fermion weight 64 g^4 rho; rho = b/a^2')

# C5: decisive sign.
out = {}
for rho in (1.0, 0.5, 1/3):
    btot = BV + 64*rho*BF + 64*rho*rho*BS
    out[f'rho_{rho:.4f}'] = dict(gauge=BV, fermion=64*rho*BF, scalar=64*rho*rho*BS, total=btot)
show('C5_b_total_by_rho', out)
b1 = out['rho_1.0000']['total']
show('C5_verdict', 'PASS: eta increases towards the infrared at leading log' if b1 < 0 else
     'FAIL: eta decreases towards the infrared; spread shape reinforced at leading log')
checks['C5_physical_eta_runs_stabilising_at_rho_1'] = bool(b1 < 0); dump()
g2 = 0.28
for key, val in out.items():
    if val['total'] < 0:
        rho = float(key.split('_')[1]); show(f'C6_leading_log_ln_Lambda_over_mR_{key}', 1024*np.pi**2*rho/(abs(val['total'])*g2))
    else:
        show(f'C6_leading_log_ln_Lambda_over_mR_{key}', 'no crossing (eta decreases)')
show('C6_needed_scalar_coefficient_for_crossing_at_rho_1', 'B_S < %.3f' % ((264-512)/64))
print('STAGE C MATHEMATICAL CHECKS', sum(1 for k, v in checks.items() if not k.startswith('C5_physical')), 'PASS;',
      'PHYSICAL C5', 'PASS' if b1 < 0 else 'FAIL', flush=True)

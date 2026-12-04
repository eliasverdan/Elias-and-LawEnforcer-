"""Test EM controls (a), (b), (c) of EM_PROTOCOL.txt section 6. Output: stdout -> em_controls_output.txt, em_controls.json."""
import json, time
import numpy as np
import em_lib as L
import em_solve as S

T0 = time.time()
rng = np.random.default_rng(2026111340)
checks = {}
out = {}


def check(key, name, cond, detail=''):
    checks[key] = bool(cond)
    print(f"[{'PASS' if cond else 'FAIL'}] {key} {name}  {detail}", flush=True)


D = L.D
cuts = S.ST['hull']

# ---------------- (a) g = 0
for ch in ('C1', 'C2'):
    K = S.KGRAM[ch][4:, 4:] * 16.0
    ev = np.linalg.eigvalsh(K)
    f = S.make_obj('E2', ch, [0.0], 0.0, 0.0)
    worst = 0.0
    for _ in range(5):
        r = S.slsqp(f, cuts, rng.normal(size=5) * 2)
        worst = max(worst, np.abs(r.x).max())
    out[f'a_{ch}_eig'] = [float(v) for v in ev]
    check(f'a-E2-{ch}', 'g = 0: contact Gram positive definite, SLSQP returns the free theory lam = 0',
          ev[0] > 1e-10 * ev[-1] and worst < 1e-6, f'eig {np.array2string(ev, precision=4)} max|lam| {worst:.1e}')
print('(a) E1 at g = 0 (REPORTED, not pass/fail): minimum over bounded-below rays, optimisation sample N = 1024')
for ch in ('C1', 'C2'):
    eng = S.engine(ch, 'opt', 1024)
    f = S.make_obj('E1', ch, [0.0], 0.0, 0.0, eng)
    # gradient check of the E1 objective
    l0 = rng.normal(size=5); dl = rng.normal(size=5); h = 1e-6
    fd = (f(l0 + h * dl)[0] - f(l0 - h * dl)[0]) / (2 * h)
    check(f'a-grad-{ch}', 'analytic gradient of E1 against central differences', abs(fd - f(l0)[1] @ dl) < 1e-6,
          f'{fd:.8f} {f(l0)[1] @ dl:.8f}')
    res = []
    for k in range(10):
        s = rng.normal(size=5)
        if k == 0:
            s = np.ones(5)
        from scipy.optimize import minimize
        cons = [{'type': 'ineq', 'fun': lambda l: cuts @ l, 'jac': lambda l: cuts},
                {'type': 'eq', 'fun': lambda l: np.array([l @ l - 1.0]), 'jac': lambda l: 2 * l[None, :]}]
        r = minimize(f, s / np.linalg.norm(s), jac=True, method='SLSQP', constraints=cons, options={'ftol': 1e-13, 'maxiter': 600})
        if (cuts @ r.x).min() > -1e-8:
            res.append((r.fun, r.x))
    res.sort(key=lambda t: t[0])
    vt2 = f(np.ones(5))[0]
    print(f'   {ch}: E1(t^2 ray, the O(60) point) = {vt2:.6f}; min over rays = {res[0][0]:.6f} at lam-ray '
          f'{np.round(res[0][1], 4)}; eta_A/|lam| = {S.ETA_A @ res[0][1]:+.4f}, eta_B/|lam| = {S.ETA_B @ res[0][1]:+.4f}; '
          f'values of all starts: {np.round([t[0] for t in res], 6)}')
    out[f'a_E1_{ch}'] = {'t2_ray': float(vt2), 'min': float(res[0][0]), 'ray': [float(v) for v in res[0][1]],
                         'all': [float(t[0]) for t in res], 'eta_A': float(S.ETA_A @ res[0][1]),
                         'eta_B': float(S.ETA_B @ res[0][1])}

# ---------------- (b1) two-doublet model, contact term, Phi+_a Phi0_b -> Phi+_c Phi0_d
def term(a, b, c, d):
    M = np.zeros((2, 2, 2, 2), complex)          # [g, h, e, f]: out +, out 0, in +, in 0
    for g in range(2):
        for h in range(2):
            for e in range(2):
                for f in range(2):
                    M[g, h, e, f] = -((a == g) * (b == e) * (c == h) * (d == f) + (a == h) * (b == f) * (c == g) * (d == e))
    return M


basis = [0.5 * term(0, 0, 0, 0), 0.5 * term(1, 1, 1, 1), term(0, 0, 1, 1), term(0, 1, 1, 0),
         0.5 * (term(0, 1, 0, 1) + term(1, 0, 1, 0)), 0.5j * (term(0, 1, 0, 1) - term(1, 0, 1, 0)),
         term(0, 0, 0, 1) + term(0, 0, 1, 0), 1j * (term(0, 0, 0, 1) - term(0, 0, 1, 0)),
         term(1, 1, 0, 1) + term(1, 1, 1, 0), 1j * (term(1, 1, 0, 1) - term(1, 1, 1, 0))]
Hs = np.array([[np.real(L.e2_form(a.reshape(4, 4), b.reshape(4, 4), d=2)) for b in basis] for a in basis])
ev = np.linalg.eigvalsh(Hs)
sol = np.zeros((4, 10))
sol[0, [0, 1, 2]] = 1; sol[1, 0] = 1; sol[1, 1] = -1; sol[2, [6, 8]] = 1; sol[3, [7, 9]] = 1
resid = np.abs(Hs @ sol.T).max()
so8 = sol[0] @ Hs @ sol[0]
check('b1', 'two-doublet contact term: null space of the E2 Hessian = {Z1+Z2=2Z3, Z4=Z5=0, Z6=Z7} (2307.08112 eq. 36), dim 4',
      np.sum(ev < 1e-10) == 4 and ev[4] > 1e-6 and resid < 1e-12 and abs(so8) < 1e-12,
      f'eig {np.array2string(ev, precision=5)} resid {resid:.1e} E2(SO(8)) {so8:.1e}')
out['b1_eig'] = [float(v) for v in ev]

# ---------------- (b2) E1 engine on known gates
CNOT = np.array([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]], complex)
e = L.E1Engine([CNOT], 2026111341, 20000, d=2)
ps = e.per_sample(np.array([1.0]))
m, se = ps.mean(), ps.std() / np.sqrt(len(ps))
check('b2-cnot', 'Haar-average linear-entropy entangling power of CNOT = 4/9 (2/9 unnormalised)', abs(m - 4 / 9) < 4 * se,
      f'{m:.5f} +- {se:.5f} vs {4 / 9:.5f}')
out['b2_cnot'] = [float(m), float(se)]
Id = np.eye(D * D, dtype=complex)
Phi = np.eye(D).reshape(D * D) / np.sqrt(D)
vals = []
for O in (Id, S.SW.astype(complex), np.outer(Phi, Phi.conj()) * D):
    vals.append(L.E1Engine([O], 2026111342, 64).per_sample(np.array([1.0])))
check('b2-gates', 'E1(1) = E1(SWAP) = 0, E1(|Phi><Phi|) = 1 at d = 30',
      np.abs(vals[0]).max() < 1e-12 and np.abs(vals[1]).max() < 1e-12 and np.abs(vals[2] - 1).max() < 1e-12,
      f'{np.abs(vals[0]).max():.1e} {np.abs(vals[1]).max():.1e} {np.abs(vals[2] - 1).max():.1e}')

# ---------------- (b3) exact E2 against Monte Carlo
R = (rng.normal(size=(D * D, D * D)) + 1j * rng.normal(size=(D * D, D * D))) / D
lam0 = rng.normal(size=5)
okb3 = True
for nm, M in (('random', R), ('C1 amplitude', sum(x * O for x, O in zip(L.xvec('C1', 0.3, 1.0, 0.9, lam0), S.OPS['C1']))),
              ('C2 amplitude', sum(x * O for x, O in zip(L.xvec('C2', -0.6, 1.0, 0.9, lam0), S.OPS['C2'])))):
    en = L.E1Engine([M], 2026111343, 4000)
    mc = L.e2_mc_batch(en.W[:, 0], en.p1, en.p2)
    ex = np.real(L.e2_form(M, M))
    m, se = mc.mean(), mc.std() / np.sqrt(len(mc))
    okb3 &= abs(m - ex) < 4 * se
    print(f'   b3 {nm}: exact {ex:.6f}  MC {m:.6f} +- {se:.6f}')
    out[f'b3_{nm}'] = [float(ex), float(m), float(se)]
check('b3', 'exact Haar formula for E2 agrees with Monte Carlo within 4 s.e.', okb3)

# ---------------- (c) PS invariance
def expm_h(Hm):
    w, U = np.linalg.eigh(Hm)
    return (U * np.exp(1j * w)) @ U.conj().T


okc = True
worst = [0.0, 0.0, 0.0]
for trial in range(3):
    th4 = rng.normal(size=15); th2 = rng.normal(size=3)
    U = expm_h(np.einsum('a,aij->ij', th4, L.T4) + np.einsum('a,aij->ij', th2, L.T2))
    lam = rng.normal(size=5)
    for ch, U2 in (('C1', U.conj()), ('C2', U)):
        c = [0.3, -0.6, 0.0][trial]
        x = L.xvec(ch, c, 1.0, 0.95, lam)
        M = sum(xx * O for xx, O in zip(x, S.OPS[ch]))
        UU = np.kron(U, U2)
        dM = np.linalg.norm(UU @ M @ UU.conj().T - M) / np.linalg.norm(M)
        e1 = L.E1Engine([M], 2026111344 + trial, 256)
        v0 = e1.per_sample(np.array([1.0]))
        p1, p2 = e1.p1 @ U.T, e1.p2 @ U2.T
        psi = np.einsum('si,sj->sij', p1, p2).reshape(256, D * D)
        v1 = L.lin_entropy_batch((psi @ M.T).reshape(256, D, D))
        d1 = np.abs(v1 - v0).max()
        Mt = UU @ M @ UU.conj().T
        d2 = abs(np.real(L.e2_form(Mt, Mt)) - np.real(L.e2_form(M, M))) / np.real(L.e2_form(M, M))
        # local-unitary invariance of both measures with INDEPENDENT unitaries is not required; not tested
        worst = [max(worst[0], dM), max(worst[1], d1), max(worst[2], d2)]
check('c', 'PS invariance: amplitude, E1 per-state values on the transformed sample, exact E2',
      worst[0] < 1e-9 and worst[1] < 1e-10 and worst[2] < 1e-10, f'{worst[0]:.1e} {worst[1]:.1e} {worst[2]:.1e}')
out['c_worst'] = worst
out['checks'] = checks
out['all_pass'] = all(checks.values())
json.dump(out, open('em_controls.json', 'w'), indent=1)
print(f"\n{sum(checks.values())}/{len(checks)} control checks passed ({time.time() - T0:.0f} s); ALL PASS = {all(checks.values())}")

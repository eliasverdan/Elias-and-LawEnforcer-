"""Referee C, checks 2-5 for the measure E2: own amplitudes, own Haar formula against brute-force Monte Carlo,
closed form for C1, C2 with and without the bounded-below constraint, sensitivity variants.
Run from working/referee_C/ after ref_structure.py:  python -E ref_e2.py > ref_e2_output.txt"""
import numpy as np
from scipy.optimize import minimize
import ref_lib as R

rng = np.random.default_rng(4242)
st = np.load('ref_structure.npz')
P, Minv, etaA, etaB, etaC, alts, T4, T2 = st['P'], st['Minv'], st['etaA'], st['etaB'], st['etaC'], st['alts'], st['T4'], st['T2']
ops = R.amp_ops(T4, T2, list(P))
GP = {'P1': (1.0, 1.0), 'P2': (1.0, 0.540755 / 0.568090)}        # units of g4^2, as the report
D = 30
PREF = 2.0 * D / ((D - 1.0) * (D + 1.0) ** 2)


def gauge(ch, c, g4, gR):
    return R.amplitude(ops, ch, c, g4, gR, np.zeros(5))


def form_e2(A, B):
    return R.e2_exact(A, B).real


def form_frob1(A, B):                       # plain Frobenius norm (no identity subtraction), same prefactor
    return PREF * np.vdot(A, B).real


I4 = np.einsum('ki,lj->klij', np.eye(D), np.eye(D)); SW4 = np.einsum('li,kj->klij', np.eye(D), np.eye(D))


def form_idsw(A, B):                        # squared Frobenius distance from span{1, SWAP}, same prefactor
    basis = [I4, SW4]
    Gm = np.array([[np.vdot(x, y) for y in basis] for x in basis])
    a = np.array([np.vdot(x, A) for x in basis]); b = np.array([np.vdot(x, B) for x in basis])
    return PREF * (np.vdot(A, B) - np.conj(a) @ np.linalg.solve(Gm, b)).real


def quad(ch, c, g4, gR, form, drop_s=False):
    """E(lam) = E(G) - 2 lam.b + lam.K lam  with M = G - 4 sum lam_R Y_R."""
    G = gauge(ch, c, g4, gR)
    if drop_s:
        G = g4 ** 2 * R.a_t(c) * ops['C1']['t4'] + gR ** 2 * R.a_t(c) * ops['C1']['tR']
    Y = ops[ch]['Y']
    K = np.array([[16.0 * form(Y[a], Y[b]) for b in range(5)] for a in range(5)])
    b = np.array([4.0 * form(Y[a], G) for a in range(5)])
    return form(G, G), b, K


def describe(lam):
    co = Minv @ lam
    return 'gam %+.4f c1 %+.4f c3 %+.4f c13 %+.4f c5 %+.4f | eta_A %+.4f eta_B %+.4f eta_C %+.4f alts [%s]' % (
        co[0], co[1], co[2], co[3], co[4], etaA @ lam, etaB @ lam, etaC @ lam, ' '.join('%+.2f' % (a @ lam) for a in alts))


def sphere_min(lam, nstart=10):
    W = np.einsum('r,rab->ab', np.asarray(lam, float), P)
    def fg(v):
        z = v[:D] + 1j * v[D:]; nz = np.vdot(z, z).real; u = np.kron(z, z); Wu = W @ u
        num = np.vdot(u, Wu).real; gz = 2.0 * (Wu.reshape(D, D) @ z.conj())
        gr = 2.0 * (gz / nz ** 2 - 2.0 * num / nz ** 3 * z)
        return num / nz ** 2, np.concatenate([gr.real, gr.imag])
    best = (np.inf, None)
    for _ in range(nstart):
        z0 = rng.normal(size=D) + 1j * rng.normal(size=D)
        r = minimize(fg, np.concatenate([z0.real, z0.imag]), jac=True, method='L-BFGS-B', options={'maxiter': 4000, 'gtol': 1e-12})
        if r.fun < best[0]:
            z = r.x[:D] + 1j * r.x[D:]; z = z / np.linalg.norm(z); u = np.kron(z, z)
            best = (r.fun, np.array([np.vdot(u, p @ u).real for p in P]))
    return best


print('== A. cross-check of the referee amplitudes against the report (basis-independent numbers) ==')
for ch, c, ref in (('C1', 0.0, 46.79393), ('C1', 0.6, 401.18596), ('C2', 0.0, 129.09990), ('C2', -0.3, 175.48324), ('C2', 0.3, 177.11244)):
    print('   gauge-only E2 %s cos %+.1f P1: referee %.5f   report %.5f' % (ch, c, form_e2(gauge(ch, c, 1, 1), gauge(ch, c, 1, 1)), ref))
print('   PS invariance of the referee amplitudes (C1: T x 1 - 1 x T^T, C2: T x 1 + 1 x T), random lam:')
lam_r = rng.normal(size=5); E = np.eye(D)
for ch in ('C1', 'C2'):
    M = R.amplitude(ops, ch, 0.3, 1.0, 0.9, lam_r).reshape(D * D, D * D); w = 0
    for T in (T4[0], T4[5], T4[14], T2[1]):
        g = np.kron(T, E) + (np.kron(E, T) if ch == 'C2' else -np.kron(E, T.T))
        w = max(w, np.abs(M @ g - g @ M).max())
    print('      %s: %.1e' % (ch, w))
print('   forward-limit sign: <D5 D5| M |D5 D5> for the gauge part at cos = 0.9 (t-channel dominated):')
zD = np.zeros(D, complex)
import ref_lib
S = ref_lib.build()
# D5 state in the SAME basis as the stored T4/T2 (ref_structure used the same deterministic build)
zD = ref_lib.to_z(np.outer(np.kron(np.eye(4)[3], np.eye(2)[0]), np.kron(np.eye(4)[3], np.eye(2)[0])), st['Bd'])
for ch in ('C1', 'C2'):
    G = gauge(ch, 0.9, 1, 1)
    zin2 = zD.conj() if ch == 'C1' else zD                 # antiparticle of the D5 flavour = conjugate state
    val = np.einsum('k,l,klij,i,j->', zD.conj(), zin2.conj(), G, zD, zin2)
    print('      %s: %+.4f  (%s)' % (ch, val.real, 'M > 0: attractive' if val.real > 0 else 'M < 0: repulsive'))
print('   sign of sum_A T^A x T^A (C2, particle-particle) by two-particle irrep, (C_R - 2 C_10x3)/2 with C = c4 or c2:')
for nm, c4, c2 in (('(35,5)', 12, 6), ('(35,1)', 12, 0), ("(20',5)", 6, 6), ("(20',1)", 6, 0), ('(45,3)', 8, 2), ('(35,3)a', 12, 2), ("(20',3)a", 6, 2), ('(45,5)a', 8, 6), ('(45,1)a', 8, 0)):
    print('      %-9s SU(4): %+.1f   SU(2)_R: %+.1f' % (nm, (c4 - 9.0) / 2, (c2 - 4.0) / 2))

print('\n== B. exact Haar formula against brute-force Monte Carlo (normalised state, eps = 1e-4, N = 3000) ==')
for ch, c, lam in (('C1', 0.0, lam_r), ('C2', 0.3, lam_r), ('C2', -0.3, np.zeros(5))):
    M = R.amplitude(ops, ch, c, 1.0, 1.0, lam)
    ex = form_e2(M, M); mc, se = R.e2_mc(M, rng, 3000)
    print('   %s cos %+.1f: exact %.4f   MC %.4f +- %.4f   (%.1f s.e.)' % (ch, c, ex, mc, se, (mc - ex) / se))
Mi = R.amplitude(ops, 'C1', 0.3, 1.0, 1.0, lam_r)
print('   for PS-invariant M: E2 / [PREF dist_F^2(M, C.1)] = %.12f' % (form_e2(Mi, Mi) / (PREF * (np.vdot(Mi, Mi).real - abs(np.einsum('klkl->', Mi)) ** 2 / D ** 2))))

print('\n== C. C1, E2: unconstrained minimiser (5x5 linear solve) against the closed form ==')
for gp in ('P1', 'P2'):
    g4, gR = GP[gp]
    for c in (0.0, 0.6, -0.9, 0.3):
        E0, b, K = quad('C1', c, g4, gR, form_e2)
        lam = np.linalg.solve(K, b); val = E0 - b @ lam
        cf = -(3 + c * c) / (1 - c) * (g4 ** 2 + gR ** 2)
        co = Minv @ lam
        bb = sphere_min(lam)[0]
        print('   %s cos %+.1f: min %.5f gauge-only %.5f | %s' % (gp, c, val, E0, describe(lam)))
        print('        closed form eta %.6f (dev %.1e); c1 + (a_t - c) g4^2 = %.1e; c3 + 2 (a_t - c) gR^2 = %.1e; min V4 on sphere %+.4f; eig K %s' % (
            cf, abs(cf - etaA @ lam), co[1] + (R.a_t(c) - c) * g4 ** 2, co[2] + 2 * (R.a_t(c) - c) * gR ** 2, bb, np.round(np.linalg.eigvalsh(K), 3)))
print('   sensitivity (cos = 0, 0.6, -0.9; P1): eta_A when (i) the s-channel annihilation term is dropped, (ii) the measure is')
print('   the plain Frobenius norm (no identity subtraction), (iii) the distance from span{1, SWAP}:')
for c in (0.0, 0.6, -0.9):
    out = []
    for form, ds in ((form_e2, True), (form_frob1, False), (form_idsw, False)):
        E0, b, K = quad('C1', c, 1, 1, form, drop_s=ds); lam = np.linalg.solve(K, b)
        out.append('%+.4f (eta_B %+.4f, gam %+.3f)' % (etaA @ lam, etaB @ lam, (Minv @ lam)[0]))
    print('      cos %+.1f: (i) %s  (ii) %s  (iii) %s' % (c, *out))
print('   residual amplitude at the C1/E2 minimiser, cos = 0, P1: overlap with the Bose-antisymmetric (in the crossed pair) part')
c = 0.0; E0, b, K = quad('C1', c, 1, 1, form_e2); lam = np.linalg.solve(K, b)
Mres = R.amplitude(ops, 'C1', c, 1, 1, lam)
tm = (ops['C1']['t4'] - ops['C1']['s4']) + (ops['C1']['tR'] - ops['C1']['sR'])
resid = Mres - ((R.a_t(c) + c) / 2) * tm
print('      M* - ((a_t + c)/2) sum_G (t - s): E2-norm^2 %.3e (this is the identity/t^2 remainder; M* E2 = %.5f)' % (form_e2(resid, resid), form_e2(Mres, Mres)))


def constrained(ch, c, g4, gR, form, tol_rel=1e-9, max_rounds=400, verbose=False):
    E0, b, K = quad(ch, c, g4, gR, form)
    f = lambda l: (E0 - 2 * b @ l + l @ K @ l, -2 * b + 2 * K @ l)
    cuts = [np.array([1.0, 0, 0, 0, 0])]                         # D5: lam_(35,5) >= 0
    lam = np.linalg.solve(K, b)
    hist = []
    for rnd in range(max_rounds):
        Cm = np.array(cuts)
        r = minimize(f, np.clip(lam, -1e3, 1e3), jac=True, method='SLSQP', constraints=[{'type': 'ineq', 'fun': lambda l: Cm @ l, 'jac': lambda l: Cm}],
                     options={'ftol': 1e-14, 'maxiter': 2000})
        lam = r.x
        bb, xb = sphere_min(lam, nstart=8)
        hist.append((r.fun, bb))
        if bb > -tol_rel * np.abs(lam).max():
            break
        cuts.append(xb)
    act = [i for i, cu in enumerate(cuts) if abs(cu @ lam) < 1e-7 * np.abs(lam).max()]
    return {'lam': lam, 'val': r.fun, 'bb': bb, 'rounds': rnd, 'ncuts': len(cuts), 'active': act, 'E0': E0, 'hist': hist,
            'lam_unc': np.linalg.solve(K, b), 'val_unc': E0 - b @ np.linalg.solve(K, b), 'K': K, 'b': b}


print('\n== D. C2, E2: unconstrained optimum, and the bounded-below-constrained minimiser (referee cutting planes, start: the single cut lam_(35,5) >= 0) ==')
for gp, c, ref in (('P1', 0.0, (60.45189, 9.0809)), ('P2', -0.6, (227.72179, 15.4151)), ('P1', 0.3, (93.66892, 10.1634)),
                   ('P1', 0.9, None), ('P1', -0.9, None), ('P2', 0.9, None), ('P2', -0.9, None)):
    g4, gR = GP[gp]
    res = constrained('C2', c, g4, gR, form_e2)
    lu = res['lam_unc']
    print('   %s cos %+.1f' % (gp, c))
    print('      UNCONSTRAINED: value %.5f (gauge-only %.5f); lam_(35,5) = V4(D5) = %+.4f; min V4 on sphere %+.4f; %s' % (
        res['val_unc'], res['E0'], lu[0], sphere_min(lu)[0], describe(lu)))
    cmu = Minv @ lu
    print('         moment-map expectation -(a_t + b_u) g4^2 -> c1 = %+.4f (found %+.4f); 2 (a_t + b_u) gR^2 -> c3 = %+.4f (found %+.4f)' % (
        (R.a_t(c) + R.b_u(c)) * g4 ** 2, cmu[1], 2 * (R.a_t(c) + R.b_u(c)) * gR ** 2, cmu[2]))
    lam = res['lam']
    print('      CONSTRAINED:   value %.5f; min V4 on sphere %+.2e (rel %.1e); rounds %d, cuts %d, active cuts %s; V4(D5) = %+.2e' % (
        res['val'], res['bb'], res['bb'] / np.abs(lam).max(), res['rounds'], res['ncuts'], res['active'], lam[0]))
    print('         %s' % describe(lam))
    if ref:
        print('         report: min %.5f eta_A %+.4f' % ref)
    # eta = 0 constrained (D5 cut + eta_A = 0 + all cuts found): depth
    # safety: shift by delta t^2 to make strictly feasible; eta_A, eta_B unchanged, value change reported
    if res['bb'] < 0:
        lam2 = lam + (-res['bb']) * 1.01
        v2 = res['E0'] - 2 * res['b'] @ lam2 + lam2 @ res['K'] @ lam2
        print('         strictly feasible point lam + |min V4| t^2: value %.5f (change %.2e), eta_A %+.4f, min V4 %+.2e' % (
            v2, v2 - res['val'], etaA @ lam2, sphere_min(lam2)[0]))
    # is the D5 cut alone enough?
    K, b = res['K'], res['b']
    f = lambda l: (res['E0'] - 2 * b @ l + l @ K @ l, -2 * b + 2 * K @ l)
    C1m = np.array([[1.0, 0, 0, 0, 0]])
    r1 = minimize(f, lu, jac=True, method='SLSQP', constraints=[{'type': 'ineq', 'fun': lambda l: C1m @ l, 'jac': lambda l: C1m}], options={'ftol': 1e-14, 'maxiter': 2000})
    print('         with the D5 cut alone: value %.5f, eta_A %+.4f, min V4 on sphere %+.3e' % (r1.fun, etaA @ r1.x, sphere_min(r1.x)[0]))

print('\n== E. C2 with the exchange-symmetric variant of E2 (distance from span{1, SWAP}); t^2 is then free ==')
for gp, c in (('P1', 0.0), ('P1', 0.3), ('P1', -0.3), ('P2', -0.6), ('P1', 0.9)):
    g4, gR = GP[gp]
    E0, b, K = quad('C2', c, g4, gR, form_idsw)
    w, U = np.linalg.eigh(K)
    lam = U[:, w > 1e-9 * w.max()] @ ((U[:, w > 1e-9 * w.max()].T @ b) / w[w > 1e-9 * w.max()])     # minimum-norm solution
    val = E0 - b @ lam
    null = U[:, w <= 1e-9 * w.max()]
    print('   %s cos %+.1f: eig K %s; null direction(s) %s' % (gp, c, np.round(w, 4), np.round(null.T, 4)))
    mn = sphere_min(lam)[0]
    lamf = lam + max(0.0, -mn) + 0.0
    print('      min %.5f (gauge-only %.5f); min-norm solution: min V4 %+.4f; after adding t^2 to reach min V4 = 0: %s ; min V4 %+.2e' % (
        val, E0, mn, describe(lamf), sphere_min(lamf)[0]))
print('done')

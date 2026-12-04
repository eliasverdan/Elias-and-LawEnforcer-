"""rr4_controls.py - controls C1-C5 of PROTOCOL_RR4.txt s.5 (C0 is the copy run of hg_checks_k11b.py; C6, C7 use the
scan). Prints to stdout; run as: python -B rr4_controls.py > rr4_controls_runK_output.txt
"""
import time
import numpy as np
from scipy.linalg import expm
import rr4_engine as E
from rr4_scan import Setup

t0 = time.time()
S = Setup(verbose=True)
MF, MLY, ML0 = S.MF, S.MLY, S.ML0
rng = np.random.default_rng(5)
C64 = 1 / (64 * np.pi ** 2)

print('\nC2  closure: fit residuals of every one-loop functional onto the basis (pass: all < 1e-8)')
for k, r in S.res.items():
    print(f"    {k:7s} K = {dict(full=MF, lightY=MLY, light0=ML0)[k].B.K:2d}: " + ', '.join(f'{a} {b:.1e}' for a, b in r.items()))
print('    C2 ' + ('PASS' if max(max(r.values()) for r in S.res.values()) < 1e-8 else 'FAIL'))
print(f"    engine constants: Y2(D,f) = {MF.Y2[('D', 'f')]:.6f}, Y2(E,f) = {MF.Y2[('E', 'f')]:.6f}, "
      f"C2(D,4) = {MF.C2[('D', '4')]:.4f}, C2(D,R) = {MF.C2[('D', 'R')]:.4f}, C2(Y,4) = {MF.C2[('Y', '4')]:.4f}")
print(f"    gauge b (16 pi^2 dg/dln mu = -b g^3): full {E.gauge_b(MF)}, light+Y {E.gauge_b(MLY)}, light {E.gauge_b(ML0)}")
print('    basis (full):', ', '.join(MF.B.names))

print('\nC3  gauge invariance and the boundary potential')
worst = 0.0
for M in (MF, MLY, ML0):
    for _ in range(2):
        z = rng.normal(size=M.C.n)
        v0 = M.B.val(z)
        for A in range(18):
            v1 = M.B.val(expm(0.3 * M.C.t[A]) @ z)
            worst = max(worst, np.abs(v1 - v0).max() / np.abs(v0).max())
print(f'    max relative change of a basis element under exp(0.3 t_A), 18 generators, 2 points per model: {worst:.1e}')
w2 = 0.0
for (g2, y2, w20) in ((0.5, 0.0, 0.0), (0.5, 0.6, 0.0), (0.7, 0.3, 1.0)):
    c = E.boundary_full(MF.B, g2, y2, w20)
    for _ in range(4):
        z = rng.normal(size=MF.C.n)
        w2 = max(w2, abs(c @ MF.B.val(z) - E.V_susy_direct(MF.C, z, g2, y2, w20)) / abs(E.V_susy_direct(MF.C, z, g2, y2, w20)))
print(f'    boundary coefficients against the potential written from the fields (D, F_Y, F_Delta, 20\'): {w2:.1e}')
w3 = 0.0
dR = np.array([0.5 * sum(E.casimir_e(R)) for R in E.SYM])          # V_D of one (10,1,3) at unit coupling on the 5 parts
for x in (1.0, 0.3, 0.1):
    for sign in (+1, -1):
        cos2 = 0.5 * (1 + sign * np.sqrt(x)); sin2 = 1 - cos2
        g2, y2, w20 = 0.5, 0.57, 1.0
        c5 = (E.light_map(MF.B, ML0.B, cos2) @ E.boundary_full(MF.B, g2, y2, w20))[:5]
        for n, v in E.ORBITS.items():
            Fv = E.fvec(v)
            expect = x * g2 * E.dterm(v) + y2 * (1 - x) / 4 + w20 * g2 * (cos2 ** 2 + sin2 ** 2) * Fv[E.I_20]
            w3 = max(w3, abs(c5 @ Fv - expect))
            w3 = max(w3, abs(dR @ Fv - E.dterm(v)))
print(f'    light-direction restriction against x g^2 V_D + |y|^2 (1-x)/4 + w20 g^2 (cos^4 + sin^4) f_20\': {w3:.1e}')
print('    C3 ' + ('PASS' if max(worst, w2, w3) < 1e-10 else 'FAIL'))
print('    f-vectors (weights in (20\',1,1), (20\',1,5), (45,1,3), (35,1,1), (35,1,5)) and V_D of the named orbits:')
for n, v in E.ORBITS.items():
    print(f"      {n:12s} {np.round(E.fvec(v), 6)}  V_D {E.dterm(v):.6f}  stabiliser {E.stabiliser_dim(v)}")

print('\nC1  the engine in the leading-log limit against K11b (recorded: hg_checks_k11b_output.txt)')
print('    light content chi alone; slope b = -d lam/dt at t = 0 WITHOUT the anomalous-dimension term, per |chi|^4')


def slope_parts(model, c, g2, nf, f):
    g = {'4': np.sqrt(g2), 'R': np.sqrt(g2)}
    sc, ga, fe, an = E.beta_parts(model, c, g, nf, f)
    full = model.beta_c(c, g, {('f', 'f', 'f', 'f'): nf * f ** 4}, {'f': nf * f ** 2})
    assert np.allclose(sc + ga + fe + an, full, atol=1e-12)
    return [0.5 * p / E.PI16 for p in (sc, ga, fe, an)]            # d/dt = -(1/2) d/dln mu; b = +(...)


g2 = 0.5
rec = {('x0.1', 'D5'): (0.1911, 0.04701, 4.066), ('x0.1', 'LK'): (0.1411, 0.03624, 3.895),
       ('x1', 'D5'): (None, 0.09578, None), ('x1', 'KB'): (None, 0.04769, None)}
okC1 = True
for tag, x, w in (('x0.1', 0.1, 34.3), ('x1', 1.0, 0.0)):
    kappa = w * g2 * (1 - x) / 120
    cos2 = 0.5 * (1 + np.sqrt(x))
    c5 = x * g2 * dR + kappa
    sc, ga, fe, an = slope_parts(ML0, c5, g2, 3, np.sqrt(g2) * np.sqrt(cos2))
    for n in (('D5', 'LK') if tag == 'x0.1' else ('D5', 'KB')):
        Fv = S.F0[n]
        lam0 = c5 @ Fv; b = (sc + ga + fe) @ Fv; bfull = (sc + ga + fe + an) @ Fv
        r = rec[(tag, n)]
        dev = abs(b - r[1])
        okC1 &= dev < 6e-6
        print(f"    {tag:5s} {n:3s}: lam0 {lam0:.4f} (rec {r[0]}), b {b:.5f} (rec {r[1]:.5f}), t* = lam0/b {lam0 / b:.3f} "
              f"(rec {r[2]}); parts scalar {sc @ Fv:+.5f} gauge {ga @ Fv:+.5f} fermion {fe @ Fv:+.5f}; "
              f"anomalous-dimension term {an @ Fv:+.5f} -> full RG slope {bfull:+.5f}")
print('    C1 ' + ('PASS (agreement to the printed digits)' if okC1 else 'FAIL'))

print('\nC4  minimiser and classifier')
val, v = S.sm.minimise(-np.eye(5)[E.I_CARTAN], nrand=24)
Fv = E.fvec(v)
print(f"    c = -e_(35,1,5): min {val:.8f}, Cartan weight {Fv[E.I_CARTAN]:.8f}, V_D {E.dterm(v):.6f}, stabiliser "
      f"{E.stabiliser_dim(v)} -> {'D5' if Fv[E.I_CARTAN] >= 1 - 1e-6 else 'not D5'}")
ok4 = Fv[E.I_CARTAN] >= 1 - 1e-6
val, v = S.sm.minimise(dR, nrand=24)
Fv = E.fvec(v)
print(f"    c = V_D: min {val:.2e}, Cartan weight {Fv[E.I_CARTAN]:.6f}, V_D {E.dterm(v):.2e} -> "
      f"{'D5' if Fv[E.I_CARTAN] >= 1 - 1e-6 else 'not D5'}")
ok4 &= (abs(val) < 1e-8) and Fv[E.I_CARTAN] < 1 - 1e-6
print('    C4 ' + ('PASS' if ok4 else 'FAIL'))

print('\nC5  stage-1 scalar loop against the referee\'s identity (rc6a (2)), D-term alone, unit coupling')
RG = np.array([np.block([[np.real(g), -np.imag(g)], [np.imag(g), np.real(g)]]) for g in E.GEN])


def trs4(v):
    psi = np.concatenate([v.real, v.imag])
    Rp = RG @ psi
    H = 2 * Rp.T @ Rp + np.einsum('a,aij->ij', Rp @ psi, RG)
    return float(np.sum(np.linalg.eigvalsh(H) ** 2))


def trv4(v):
    w = np.array([g @ v for g in E.GEN])
    return float(np.sum(np.linalg.eigvalsh(2 * np.real(w.conj() @ w.T)) ** 2))


cD = E.boundary_full(MF.B, 1.0, 0.0, 0.0)
ok5 = True
for n in ('D5', 'LK'):
    v = E.ORBITS[n]
    mu4, mu2 = E.moment(v)
    B2 = 18 * mu4 @ mu4 + 40 * mu2 @ mu2
    for x in (0.3, 0.1):
        cos2 = 0.5 * (1 + np.sqrt(x))
        z = MF.C.assemble(D=np.sqrt(cos2) * v, E=np.sqrt(1 - cos2) * v)
        H = np.einsum('k,kab->ab', cD, MF.B.hess(z))
        H = H[:120, :120]
        lhs = float(np.sum(H * H)); rhs = trv4(v) + x * (trs4(v) - trv4(v) + B2)
        ok5 &= abs(lhs - rhs) < 1e-8
        print(f"    {n:3s} x {x}: Tr H_full^2 = {lhs:.8f}; Tr m_V^4 + x (Tr H_chi^2 - Tr m_V^4 + B2) = {rhs:.8f} "
              f"(Tr m_V^4 {trv4(v):.4f}, Tr H_chi^2 {trs4(v):.4f}, B2 {B2:.4f})")
print('    C5 ' + ('PASS' if ok5 else 'FAIL'))

print('\nSigns from the objects (boundary = supersymmetric form, g^2 = 0.5, f = g, n_f = 3, |y| = 1.07 g, w20 = 0):')
g2 = 0.5; y2 = (1.07 ** 2) * g2
c = E.boundary_full(MF.B, g2, y2, 0.0)
sc, ga, fe, an = slope_parts(MF, c, g2, 3, np.sqrt(g2))
i4 = MF.B.index['|Y|^4']
print(f"    |Y|^4 coupling: tree value {c[i4]:.3f}; d/dt (t = ln M_s^2/mu^2) = scalar {-sc[i4]:+.6f} gauge {-ga[i4]:+.6f} "
      f"fermion {-fe[i4]:+.6f} anomalous {-an[i4]:+.6f}: total {-(sc + ga + fe + an)[i4]:+.6f}")
for nm in ('|Y|^2|D|^2', '|Y|^2|E|^2'):
    i = MF.B.index[nm]
    print(f"    {nm}: tree {c[i]:.4f}; d/dt = {-(sc + ga + fe + an)[i]:+.6f} (scalar {-sc[i]:+.6f}, gauge {-ga[i]:+.6f}, "
          f"fermion {-fe[i]:+.6f}, anomalous {-an[i]:+.6f})")
print(f'\ncontrols done in {time.time() - t0:.1f}s')

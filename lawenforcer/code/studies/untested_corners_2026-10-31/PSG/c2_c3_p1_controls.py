"""c2_c3_p1_controls.py -- Test PSG controls C2 and C3 (31 Oct 2026).

C2: P1 Finding 2.3 on the composite cone with P1's orthonormal generators (copied from
    missing_ingredients_2026-09-22/working/stage2/p1_bosonic.py and p1_graded.py):
    tr M_V^2 = 13 z^2 - 8 d, tr M_V^4 = (33, -88, 64), ||P_6 H||^2 = d, Casimirs (10,1,3) 4.5 + 2.0, (6,1,1) 2.5 + 0.
    (P1's "M_V^2" is the unnormalised metric mu_ab = 2 Re tr(dH_a^dag dH_b) = Re tr_F([T_a,D]^dag [T_b,D]).)
C3: P1's a4 table at weight 1: su(4) 16, su(2)_L 16, su(2)_R 16 (P1 generators sun(n): -tr_fund T^2 = 2),
    Majorana quartic tr(D^4) on the cone 2(1,-4,4), Majorana kinetic tr(dD dD) = 2.
Then the same quantities in this test's module (psg_common, standard normalisation) and the conversions:
    k = tr_F(rho_a^dag rho_a) = 4 per generator (P1's 16 = 4 x 4); mu = 2N; canonical M_V^2 = (3/(2k)) mu = (3/4) N;
    CCM check: 1/(4 g^2) = (f0/16pi^2)(2/3) k_3fam -> g^2 = pi^2/(2 f0) for three families (k_3fam = 12).
Also: covariance [rho(T), D(H)] = D(A H + H A^T); gradient of the exact S_w potential against finite differences.
Run:  python c2_c3_p1_controls.py   (writes c2_c3_output.txt)
"""
import numpy as np, io, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import psg_common as pc

buf = io.StringIO()
def say(s=''):
    print(s); buf.write(s + '\n')

# ======================= copied from P1 (p1_graded.py / p1_bosonic.py) =======================
rng = np.random.default_rng(7)
def kron(*a):
    out = np.array([[1.0 + 0j]])
    for x in a: out = np.kron(out, x)
    return out
def dag(A): return A.conj().T
def E(n, i, j):
    M = np.zeros((n, n), complex); M[i, j] = 1; return M
T = np.zeros((16, 8), complex)
for i in range(4):
    for a in range(2):
        T[4*i+2+a, 2*i+a] = 1
def composite(X):
    H = np.zeros((8, 8), complex)
    for i in range(4):
        for a in range(2):
            for j in range(4):
                for b in range(2):
                    H[2*i+a, 2*j+b] = X[j, a]*X[i, b]
    return H
def DE(phi, H):
    h = np.block([[np.zeros((2, 2)), phi], [dag(phi), np.zeros((2, 2))]])
    A = kron(np.eye(4), h); M = T @ H @ T.T
    return np.block([[A, M], [dag(M), A.conj()]])
def sun(n):
    g = []
    for i in range(n):
        for j in range(i+1, n):
            g.append(E(n, i, j) - E(n, j, i)); g.append(1j*(E(n, i, j) + E(n, j, i)))
    for i in range(n-1):
        g.append(1j*(E(n, i, i) - E(n, i+1, i+1)))
    return g
def finitegen(c, l, r):
    p = kron(c, np.eye(4)) + kron(np.eye(4), np.block([[l, np.zeros((2, 2))], [np.zeros((2, 2)), r]]))
    return np.block([[p, np.zeros_like(p)], [np.zeros_like(p), p.conj()]])
Z2, Z4 = np.zeros((2, 2)), np.zeros((4, 4))
G4 = [finitegen(a, Z2, Z2) for a in sun(4)]
GL = [finitegen(Z4, a, Z2) for a in sun(2)]
GR = [finitegen(Z4, Z2, a) for a in sun(2)]
def sector_proj():
    out = {}
    for name, (blk, wk) in {'pL': (0, (0, 1)), 'pR': (0, (2, 3)), 'aL': (1, (0, 1)), 'aR': (1, (2, 3))}.items():
        v = np.zeros(32)
        for i in range(4):
            for w in wk:
                v[blk*16 + 4*i + w] = 1
        out[name] = np.diag(v).astype(complex)
    return out
SP = sector_proj(); names = ['pL', 'pR', 'aL', 'aR']
def cone_X(x, y):
    X = np.zeros((4, 2), complex); X[3, 0] = x; X[0, 1] = y; return X
def fit_shape(fun, n=14):
    rows, vals = [], []
    for _ in range(n):
        x, y = rng.uniform(0.3, 1.4, 2); zz, d = x*x + y*y, x*x*y*y
        rows.append([zz**4, zz*zz*d, d*d]); vals.append(fun(x, y))
    sol, *_ = np.linalg.lstsq(np.array(rows), np.array(vals), rcond=None)
    return sol, np.max(np.abs(np.array(rows) @ sol - np.array(vals)))
def orthonormal(G):
    out = []
    for g in G:
        v = g.copy()
        for u in out: v = v - np.trace(dag(u) @ v)/np.trace(dag(u) @ u)*u
        out.append(v/np.sqrt(2*np.trace(dag(v) @ v).real))
    return out
gens = []
for a in orthonormal(sun(4)): gens.append(('4', kron(a, np.eye(2))))
for a in orthonormal(sun(2)): gens.append(('R', kron(np.eye(4), a)))
def act(A, H): return A @ H + H @ A.T
def MV2(H):
    dH = [act(A, H) for _, A in gens]
    return np.array([[2*np.real(np.trace(dag(x) @ y)) for y in dH] for x in dH])
def fit2(fun, n=12):
    rows, vals = [], []
    for _ in range(n):
        x, y = rng.uniform(0.3, 1.4, 2); zz, d = x*x + y*y, x*x*y*y
        rows.append([zz**2, d]); vals.append(fun(x, y))
    sol, *_ = np.linalg.lstsq(np.array(rows), np.array(vals), rcond=None)
    return sol, np.max(np.abs(np.array(rows) @ sol - np.array(vals)))
def fit4(fun, n=14):
    rows, vals = [], []
    for _ in range(n):
        x, y = rng.uniform(0.3, 1.4, 2); zz, d = x*x + y*y, x*x*y*y
        rows.append([zz**4, zz*zz*d, d*d]); vals.append(fun(x, y))
    sol, *_ = np.linalg.lstsq(np.array(rows), np.array(vals), rcond=None)
    return sol, np.max(np.abs(np.array(rows) @ sol - np.array(vals)))
def HS6(H):
    return np.array([[(H[i, j] - H[2*(i//2)+(j % 2), 2*(j//2)+(i % 2)])/2 for j in range(8)] for i in range(8)])
Hc = lambda x, y: composite(cone_X(x, y))
# ======================= end of copied code =======================

say('C2  P1 Finding 2.3 (copied construction, P1 orthonormal generators)')
s2, r2 = fit2(lambda x, y: np.trace(MV2(Hc(x, y))))
s6, r6 = fit2(lambda x, y: np.real(np.trace(dag(HS6(Hc(x, y))) @ HS6(Hc(x, y)))))
s4, r4 = fit4(lambda x, y: np.trace(np.linalg.matrix_power(MV2(Hc(x, y)), 2)))
H10 = np.zeros((8, 8), complex); H10[6, 6] = 1
H6 = HS6(composite(cone_X(1, 1))); H6 /= np.linalg.norm(H6)
cas = {}
for nm, Hx in (('(10,1,3)', H10), ('(6,1,1)', H6)):
    cas[nm] = (sum(np.linalg.norm(act(A, Hx))**2 for t, A in gens if t == '4'),
               sum(np.linalg.norm(act(A, Hx))**2 for t, A in gens if t == 'R'))
say(f'    tr M_V^2 = {s2[0]:.4f} z^2 {s2[1]:+.4f} d (resid {r2:.1e});  ||P6 H||^2 = {s6[0]:.4f} z^2 {s6[1]:+.4f} d')
say(f'    tr M_V^4 = ({s4[0]:.4f}, {s4[1]:+.4f}, {s4[2]:+.4f}) (resid {r4:.1e})')
say(f'    Casimirs: (10,1,3) {cas["(10,1,3)"][0]:.4f} + {cas["(10,1,3)"][1]:.4f};  (6,1,1) {cas["(6,1,1)"][0]:.4f} + '
    f'{cas["(6,1,1)"][1]:.4f}')
okC2 = (np.allclose(s2, [13, -8], atol=1e-9) and np.allclose(s4, [33, -88, 64], atol=1e-8)
        and np.allclose(s6, [0, 1], atol=1e-9) and np.allclose(cas['(10,1,3)'], [4.5, 2.0], atol=1e-12)
        and np.allclose(cas['(6,1,1)'], [2.5, 0.0], atol=1e-12))
say(f'    -> {"PASS" if okC2 else "FAIL"}')

say('C3  P1 a4 table at weight 1 (copied construction)')
quart = sum(fit_shape(lambda x, y, s=s: np.trace(SP[s] @ np.linalg.matrix_power(DE(np.zeros((2, 2)), Hc(x, y)), 4)).real)[0]
            for s in names)
gk = np.array([[(-sum(np.trace(SP[s] @ t @ t) for t in Gx)/len(Gx)).real for Gx in (G4, GL, GR)] for s in names])
Hdir = np.zeros((8, 8), complex); Hdir[6, 6] = 1
dMaj = DE(np.zeros((2, 2)), Hdir)
kin = sum(np.trace(SP[s] @ dMaj @ dMaj).real for s in names)
say(f'    gauge kinetic su(4), su(2)_L, su(2)_R: {gk.sum(0).round(6)} (per sector: {gk.round(3).tolist()})')
say(f'    Majorana quartic on the cone: ({quart[0]:.4f}, {quart[1]:+.4f}, {quart[2]:+.4f});  Majorana kinetic {kin:.4f}')
okC3 = np.allclose(gk.sum(0), [16, 16, 16], atol=1e-9) and np.allclose(quart, [2, -8, 8], atol=1e-8) and abs(kin - 2) < 1e-12
say(f'    -> {"PASS" if okC3 else "FAIL"}')

# ======================= this test's module against the record =======================
say('Module cross-checks (psg_common, standard normalisation tr_fund t t^dag = 1/2)')
rs = np.random.default_rng(31101)
Hr = pc.rand_H(rs) * 1.3
dev_cov = max(pc.mx(rho @ pc.D_of(Hr) - pc.D_of(Hr) @ rho - pc.D_of(pc.act(A, Hr)))
              for rho, A in zip(pc.RHO4 + pc.RHOR, pc.A_ACT))
dev_L = max(pc.mx(rho @ pc.D_of(Hr) - pc.D_of(Hr) @ rho) for rho in pc.RHOL)
kvals = [np.real(np.trace(dag(r) @ r)) for r in pc.RHO_PS]
mu = np.array([[np.real(np.trace(dag(a @ pc.D_of(Hr) - pc.D_of(Hr) @ a) @ (b @ pc.D_of(Hr) - pc.D_of(Hr) @ b)))
                for b in pc.RHO4 + pc.RHOR] for a in pc.RHO4 + pc.RHOR])
dev_mu = pc.mx(mu - 2 * pc.N_of(Hr))
Jreal = pc.mx(pc.Jconj(pc.D_of(Hr)) - pc.D_of(Hr))
odd = pc.mx(pc.D_of(Hr) @ pc.GAMMA_F + pc.GAMMA_F @ pc.D_of(Hr))
gen_J = max(pc.mx(pc.Jconj(r) - r) for r in pc.RHO_PS)
say(f'    [rho(T), D(H)] = D(A H + H A^T): {dev_cov:.1e};  su(2)_L commutes with D(H): {dev_L:.1e};  '
    f'J D J^-1 = D: {Jreal:.1e};  D gamma_F = -gamma_F D: {odd:.1e};  J rho J^-1 = rho: {gen_J:.1e}')
say(f'    k = tr_F(rho_a^dag rho_a): min {min(kvals):.6f}, max {max(kvals):.6f} (P1 normalisation: 16 = 4 x 4)')
say(f'    mu_ab = Re tr_F([T_a,D]^dag [T_b,D]) = 2 N_ab: dev {dev_mu:.1e}')
# Casimirs in the standard normalisation on pure states
refs = pc.ref_points()
for nm in ('D5', 'S8', 'sextet Pf!=0'):
    Hn = refs[nm]
    c4 = sum(np.linalg.norm(pc.act(A, Hn)) ** 2 for A in pc.A4); c2 = sum(np.linalg.norm(pc.act(A, Hn)) ** 2 for A in pc.AR)
    say(f'    Casimir sum_a ||T_a.H||^2/||H||^2 at {nm:13s}: su(4) {c4:.4f} + su(2)_R {c2:.4f};  sextet fraction '
        f'{pc.sextet_fraction(Hn):.4f};  purities (q,pA,pB) = {tuple(round(v, 4) for v in pc.purities(Hn))}')
# composite cone in this module: tr mu = 13 z^2 - 8 d, tr mu^2 = (33,-88,64)
s2m, _ = fit2(lambda x, y: np.trace(2 * pc.N_of(Hc(x, y))))
s4m, r4m = fit4(lambda x, y: np.trace(np.linalg.matrix_power(2 * pc.N_of(Hc(x, y)), 2)))
say(f'    module on the cone: tr mu = {s2m[0]:.4f} z^2 {s2m[1]:+.4f} d; tr mu^2 = ({s4m[0]:.4f}, {s4m[1]:+.4f}, {s4m[2]:+.4f})')
# canonical vector masses at D5 and S8 (units ||H||^2): M_V^2 = (3/4) N
for nm in ('D5', 'S8', 'sextet Pf!=0', 'E'):
    ev = np.sort(np.linalg.eigvalsh(pc.MV2(refs[nm])))[::-1]
    nz = ev[ev > 1e-12]
    say(f'    canonical M_V^2 at {nm:13s} (units ||H||^2): {len(nz)} massive, values {np.round(nz, 4).tolist()}; '
        f'tr = {np.sum(ev):.6f}, tr M^4 = {np.sum(ev**2):.6f}')
# CCM normalisation check: gauge kinetic (f0/16pi^2)(2/3) k sum F^2 = 1/(4 g^2) sum F^2 -> g^2 = 6 pi^2/(f0 k)
f0 = 1.0
g2_3fam = 6 * np.pi ** 2 / (f0 * 3 * kvals[0])
say(f'    CCM check: g^2 (three families, k = 12) = {g2_3fam:.6f} vs pi^2/(2 f0) = {np.pi**2/2:.6f}')
# gradient check of the exact S_w potential
for cut in ('exp', 'cubic', 'step'):
    x0 = pc.x_of_H(pc.rand_H(rs) * np.sqrt(0.3))
    w = -0.37
    V0, Z0 = pc.Sw_val_grad(pc.H_of_x(x0), w, cut)
    g = pc.grad_x(Z0)
    hstep = 1e-6; num = np.zeros(72)
    for k in range(72):
        dx = np.zeros(72); dx[k] = hstep
        num[k] = (pc.Sw_val_grad(pc.H_of_x(x0 + dx), w, cut)[0] - pc.Sw_val_grad(pc.H_of_x(x0 - dx), w, cut)[0]) / (2 * hstep)
    vF, vV = pc.Sw_parts(pc.H_of_x(x0), cut)
    say(f'    gradient check ({cut:5s}, w = {w}): max |analytic - numeric| = {np.max(np.abs(g - num)):.1e} '
        f'(|g| = {np.linalg.norm(g):.3f}); V = V_F + w V_V consistent: {abs(V0 - (vF + w * vV)):.1e}')
okmod = (dev_cov < 1e-12 and dev_L < 1e-12 and dev_mu < 1e-10 and abs(min(kvals) - 4) < 1e-12 and abs(max(kvals) - 4) < 1e-12
         and np.allclose(s2m, [13, -8], atol=1e-9) and np.allclose(s4m, [33, -88, 64], atol=1e-8) and Jreal < 1e-14)
say(f'    module checks: {"PASS" if okmod else "FAIL"}')
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'c2_c3_output.txt'), 'w').write(buf.getvalue())

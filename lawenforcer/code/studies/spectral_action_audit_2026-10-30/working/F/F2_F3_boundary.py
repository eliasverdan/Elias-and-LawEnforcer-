"""
Auditor F, checks F2 and F3: own derivation of the a4 coefficients and of the boundary relations.

Part 1 (F2): for D = i gamma^mu nabla_mu (x) 1 + gamma5 (x) Phi on flat R^4, D^2 = -(nabla^2 + E) with
   E = -Phi^2 - i gamma^mu gamma5 (x) (nabla_mu Phi) + (1/2) gamma^mu gamma^nu (x) F_mu nu,  Omega_mu nu = 1 (x) F_mu nu.
 Gilkey/Vassilevich a4 integrand (flat, total derivatives dropped): (1/16pi^2) tr[ E^2/2 + Omega^2/12 ].
 Verify numerically, with explicit Euclidean gammas and random finite matrices, that
   tr[E^2/2 + Omega^2/12] = 2 Tr(nabla Phi)^2 + 2 Tr Phi^4 - (2/3) Tr(F_mu nu F_mu nu)
 and verify D^2 = -(nabla^2+E) symbolically on plane-wave data. Control: gamma5 -> 1 must break it.
Part 2 (F3): derive the boundary relations for N_f families from
   L = c4 [Tr(D Phi)^2 + Tr Phi^4] - c2 Tr Phi^2 + (f0/24pi^2) Tr_HF(F^dag F),
   c4 = f0/(8 pi^2), c2 = f2 Lambda^2/(4 pi^2),
 and the finite traces of F1_triple.py, then compare with the record's list (BRIEF F3).
"""
import numpy as np, sympy as sp
from numpy.linalg import norm
rng = np.random.default_rng(3)
OUT = []
def rep(s): print(s); OUT.append(s)

# ---------------- Part 1 ----------------
s0 = np.eye(2); s1 = np.array([[0,1],[1,0]],complex); s2 = np.array([[0,-1j],[1j,0]]); s3 = np.diag([1.,-1]).astype(complex)
g = [np.kron(s1, s1), np.kron(s1, s2), np.kron(s1, s3), np.kron(s2, s0)]   # Hermitian, {g_mu, g_nu} = 2 delta
for a in range(4):
    for b in range(4):
        assert norm(g[a]@g[b] + g[b]@g[a] - 2*(a==b)*np.eye(4)) < 1e-12
g5 = g[0]@g[1]@g[2]@g[3]
g5 = g5 if norm(g5@g5 - np.eye(4)) < 1e-12 else 1j*g5
assert norm(g5@g5 - np.eye(4)) < 1e-12 and all(norm(g5@x + x@g5) < 1e-12 for x in g)
n = 6
def herm(n): X = rng.normal(size=(n,n)) + 1j*rng.normal(size=(n,n)); return (X + X.conj().T)/2
def antih(n): return 1j*herm(n)
Phi = herm(n); dPhi = [herm(n) for _ in range(4)]
F = [[None]*4 for _ in range(4)]
for a in range(4):
    F[a][a] = np.zeros((n,n))
    for b in range(a+1, 4):
        X = antih(n); F[a][b] = X; F[b][a] = -X
def E_of(G5):
    E = -np.kron(np.eye(4), Phi@Phi)
    for mu in range(4):
        E = E - 1j*np.kron(g[mu]@G5, dPhi[mu])
        for nu in range(4):
            E = E + 0.5*np.kron(g[mu]@g[nu], F[mu][nu])
    return E
def a4_density(G5):
    E = E_of(G5)
    Om2 = sum(np.kron(np.eye(4), F[a][b]@F[a][b]) for a in range(4) for b in range(4))
    return (0.5*np.trace(E@E) + np.trace(Om2)/12).real
lhs = a4_density(g5)
TrdPhi2 = sum(np.trace(d@d).real for d in dPhi)
TrPhi4 = np.trace(np.linalg.matrix_power(Phi,4)).real
TrFF = sum(np.trace(F[a][b]@F[a][b]).real for a in range(4) for b in range(4))
rhs = 2*TrdPhi2 + 2*TrPhi4 - (2.0/3.0)*TrFF
rep(f"a4 integrand: tr[E^2/2 + Omega^2/12] = {lhs:.10f};  2Tr(dPhi)^2 + 2TrPhi^4 - (2/3)TrFF = {rhs:.10f}")
ok1 = abs(lhs-rhs) < 1e-9*abs(rhs)
rep(f"[{'PASS' if ok1 else 'FAIL'}] a4 = (f0/16pi^2)[2 Tr(DPhi)^2 + 2 Tr Phi^4 + (2/3) Tr(F^dag F)]  (kinetic coefficient = quartic coefficient)")
lhs_c = a4_density(np.eye(4))
rep(f"[{'PASS' if abs(lhs_c-rhs) > 1e-3*abs(rhs) else 'FAIL'}] control gamma5 -> 1 changes the density ({lhs_c:.4f} vs {rhs:.4f})")

# D^2 = -(nabla^2 + E): check on a plane wave in the abelian-free case F = 0 with Phi(x) = Phi0 + x.B (B_mu Hermitian)
# D = i g^mu d_mu + g5 Phi(x);  D^2 psi = [-d^2 + Phi^2 + i g^mu g5 (d_mu Phi)] psi  for constant spinor-matrix psi(x) = e^{ikx} v
# => E = -Phi^2 - i g^mu g5 (d_mu Phi).  Check the sign of the cross term directly:
B = [herm(n) for _ in range(4)]
x0 = rng.normal(size=4)
def Phi_x(x): return Phi + sum(x[m]*B[m] for m in range(4))
def D_on(fun, x, h=1e-5):
    # (D psi)(x) for psi a function R^4 -> C^{4n}
    out = np.kron(g5, Phi_x(x)) @ fun(x)
    for m in range(4):
        e = np.zeros(4); e[m] = h
        out = out + 1j*np.kron(g[m], np.eye(n)) @ (fun(x+e) - fun(x-e))/(2*h)
    return out
v = rng.normal(size=4*n) + 1j*rng.normal(size=4*n)
k = rng.normal(size=4)
psi = lambda x: np.exp(1j*k@x)*v
Dpsi = lambda x: D_on(psi, x)
D2psi = D_on(Dpsi, x0, h=1e-4)
pred = (k@k)*psi(x0) + np.kron(np.eye(4), Phi_x(x0)@Phi_x(x0))@psi(x0) \
       + sum(1j*np.kron(g[m]@g5, B[m]) for m in range(4))@psi(x0) \
       + sum(-2*k[m]*np.kron(g[m]@g5, Phi_x(x0)) * 0 for m in range(4))@psi(x0)
# the cross term {i g d, g5 Phi}: i g^m g5 (d_m Phi) + (i g^m g5 Phi d_m + i g5 g^m Phi d_m) = i g^m g5 (d_m Phi)
err = norm(D2psi - pred)/norm(pred)
rep(f"[{'PASS' if err < 1e-5 else 'FAIL'}] D^2 = -d^2 + Phi^2 + i g^mu g5 (d_mu Phi)  (rel err {err:.1e}) => E = -Phi^2 - i g^mu g5 d_mu Phi")

# ---------------- Part 2: boundary relations ----------------
f0, f2, Lam, g2, Nf = sp.symbols('f0 f2 Lambda g2 N_f', positive=True)
c4 = f0/(8*sp.pi**2); c2 = f2*Lam**2/(4*sp.pi**2)
# gauge: (f0/24pi^2) * C * g^2 * F^a F^a = (1/4) F^a F^a,  C = Tr_HF(rho(T^a)^2) = 4 N_f  (F1_triple.py)
C = 4*Nf
g2_sol = sp.solve(sp.Eq(f0/(24*sp.pi**2)*C*g2, sp.Rational(1,4)), g2)[0]
rep(f"gauge coupling at Lambda: g^2 = {sp.simplify(g2_sol)}   (N_f=3: {sp.simplify(g2_sol.subs(Nf,3))})")
c4_g = sp.simplify(c4.subs(f0, sp.solve(sp.Eq(g2_sol, g2), f0)[0]))
rep(f"c4 in terms of g^2: c4 = {c4_g}   (N_f=3: {sp.simplify(c4_g.subs(Nf,3))};  1/(2 c4) = {sp.simplify(1/(2*c4_g.subs(Nf,3)))})")

# Family structure: Dirac block = phi (x) Y (colour universal), Majorana block = H (x) Y_M.
# Traces per unit (from the 32 N_f operator; F1_triple.py and the block algebra):
#   Tr (D phi-part)^2 = 16 tr(Y^dag Y) tr(dphi^dag dphi)     [2 (part+antipart) x 4 colours x 2 (L->R, R->L)]
#   Tr (D H-part)^2   = 2 tr(Y_M^dag Y_M) tr(dH^dag dH)
#   quaternion phi:  tr(phi^dag phi) = 2|h|^2 ; Tr Phi^4 (phi-part) = 32 tr((Y^dag Y)^2) |h|^4 ... (see F1: 32 u^2 per unit Yukawa)
# canonical fields: kinetic c4*Tr(D Phi)^2 -> |D h_c|^2  etc.
rho_s, sig = sp.symbols('rho sigma', positive=True)    # rho = tr(Y^4)/(tr Y^2)^2 (family ratio); sigma = tr(Y_M^4)/(tr Y_M^2)^2
# (i) quaternionic bidoublet h (one doublet coupling equally to u,d,nu,e): kinetic 32 c4 tr(Y^2) |dh|^2
#     m_f = y_f |h| ; h = h_c / sqrt(32 c4 trY^2) => y_f^2 = Y_f^2/(32 c4 trY^2); top-dominant (rank-one Y): y^2 = 1/(32 c4)
y2_q = sp.simplify(1/(32*c4_g))
lamH_q = sp.simplify(32*c4_g*rho_s/(32*c4_g)**2)      # quartic 32 c4 tr(Y^4)|h|^4  -> lambda_H |h_c|^4
rep(f"quaternionic bidoublet: y^2 = {y2_q} (N_f=3: {sp.simplify(y2_q.subs(Nf,3))});  lambda_H (V = lambda_H |h_c|^4) = {lamH_q} (N_f=3, rho=1: {sp.simplify(lamH_q.subs({Nf:3, rho_s:1}))})")
# (ii) general complex bidoublet with only the up column (phi_up = doublet), kinetic: 2 colours-sum... per column:
#     Tr(D phi)^2 = 16 tr(Y^2) (|d phi_up|^2 + |d phi_dn|^2) ; Yukawa of up column couples u (3 colours) and nu
y2_c = sp.simplify(1/(16*c4_g))
lamH_c = sp.simplify(16*c4_g*rho_s/(16*c4_g)**2)      # Tr Phi^4 for a single doublet column: 16 tr(Y^4)|phi|^4
rep(f"complex bidoublet, one column (doublet) only: y^2 = {y2_c} (N_f=3: {sp.simplify(y2_c.subs(Nf,3))}); lambda (|phi_c|^4) = {lamH_c} (N_f=3, rho=1: {sp.simplify(lamH_c.subs({Nf:3,rho_s:1}))})")
# (iii) Majorana: kinetic 2 c4 tr(Y_M^2) tr(dH^dag dH), quartic 2 c4 tr(Y_M^4) tr((H^dag H)^2)
lam_M = sp.simplify(2*c4_g*sig/(2*c4_g)**2)
yM2 = sp.simplify(1/(2*c4_g))
rep(f"Majorana: quartic lambda (V = lambda tr((H_c^dag H_c)^2)) = {lam_M} (N_f=3: {sp.simplify(lam_M.subs(Nf,3))});  y_M^2 = {yM2} (N_f=3: {sp.simplify(yM2.subs(Nf,3))}); real sigma: y_sigma^2 = y_M^2/2 = {sp.simplify(yM2.subs(Nf,3)/2)}")
# (iv) cone potential in canonical fields, quaternionic Higgs, w = tr(phi_c^dag phi_c) = 2|h_c|^2, all family matrices rank one and aligned
w, zc, dc = sp.symbols('w z d', nonnegative=True)
# Tr D^4 = 32 u^2 + 8 u z^2 + 2 p2^2 with u = |h|^2 = w/(2*32c4) ... careful: u = |h|^2, |h|^2 = |h_c|^2/(32 c4) = w/(64 c4);
# z^2 = tr(H^dag H) = tr(H_c^dag H_c)/(2 c4) = zc^2/(2 c4);  p2^2 = tr((H^dag H)^2) = (zc^2-2dc)^2/(4 c4^2)
u_ = w/(64*c4_g); z2_ = zc**2/(2*c4_g); p22_ = (zc**2 - 2*dc)**2/(4*c4_g**2)
Vq = sp.expand(sp.simplify(c4_g*(32*u_**2 + 8*u_*z2_ + 2*p22_)).subs(Nf, 3))
rep(f"cone quartic potential (N_f=3, rank-one aligned families): V4 = {sp.factor_terms(Vq)}")
target = g2/8*w**2 + g2*w*zc**2 + 8*g2*(zc**2 - 2*dc)**2
rep(f"record's (g^2/8) w^2 + g^2 w z^2 + 8 g^2 (z^2-2d)^2 minus mine: {sp.simplify(sp.expand(target - Vq))}")
ctrl = sp.expand(sp.simplify(c4_g*(32*u_**2 + 4*u_*z2_ + 2*p22_)).subs(Nf, 3))
rep(f"control (cross term 4uz^2 instead of 8uz^2) differs: {sp.simplify(sp.expand(target - ctrl)) != 0}")
# one-family normalisation of the same relations
rep("one-family (N_f = 1) values of the same relations: "
    f"y^2(quat) = {y2_q.subs(Nf,1)}, lambda_H = {lamH_q.subs({Nf:1, rho_s:1})}, y_M^2 = {yM2.subs(Nf,1)}, lambda = {lam_M.subs({Nf:1, sig:1})}, g^2 = {g2_sol.subs(Nf,1)}")
# (v) quartic shape at Lambda: single trace (z^2-2d)^2 = z^4 - 4 z^2 d + 4 d^2 -> eta/alpha = -4
pz = sp.Poly(sp.expand((zc**2-2*dc)**2), zc, dc)
rep(f"single-trace shape coefficients (z^4, z^2 d, d^2): {pz.coeff_monomial(zc**4)}, {pz.coeff_monomial(zc**2*dc)}, {pz.coeff_monomial(dc**2)}  => eta = -4 alpha")
# (vi) CCM SM check (hep-th/0610241): a = Tr(Y^dag Y) sum, kinetic (f0/2pi^2) a |D phi|^2, quartic (f0/2pi^2) b |phi|^4
#   reproduce from c4 Tr(DPhi)^2 with Tr over 96: Tr(D Phi)^2 = 4 a |D phi|^2
aS, bS = sp.symbols('a b', positive=True)
kin_ccm = sp.simplify(c4*4*aS); quart_ccm = sp.simplify(c4*4*bS)
rep(f"CCM check: kinetic coefficient {kin_ccm} (CCM: f0 a/(2 pi^2)); quartic {quart_ccm} (CCM: f0 b/(2 pi^2))")
# top-dominant SM: a = 3 y_t^2, b = 3 y_t^4, g^2 = pi^2/(2 f0) (N_f=3):
f0_of_g = sp.pi**2/(2*g2)
yt2 = sp.simplify(2*sp.pi**2/(3*f0_of_g))   # canonical H = sqrt(f0 a/2pi^2) phi ; m_t = y_t^0 |phi| -> y_t^2 = (2pi^2)/(f0 * 3)
lam_sm = sp.simplify((f0_of_g*3/(2*sp.pi**2)) / (f0_of_g*3/(2*sp.pi**2))**2)  # b/a^2 * 2pi^2/f0 with b/a^2 = 1/3
rep(f"SM (CCM) top-dominant: y_t^2 = {yt2} [CCM: (4/3) g^2], lambda (V = lambda |H|^4) = {lam_sm} [CCM: (2/3)?? check vs paper]")
with open(__file__.replace('.py','_output.txt'), 'w') as fh:
    fh.write("\n".join(OUT) + "\n")

"""P1 stage 2, part 3: supertrace / bosonic sectors.
(S-a) a4 gauge and potential coefficients of a Dirac operator vs a complex-scalar Laplacian, with the
      statistics weights of the induced action (fermion +1/2 Tr log -> +, boson -Tr log -> -).
(S-b) Shapes on the composite cone of the non-single-trace bosonic invariants: vector mass matrix
      tr M_V^2, tr M_V^4, and the D-term sum_a D_a^2 (SUSY), fitted to a z^2 + b d / alpha z^4 + eta z^2 d + kappa d^2.
"""
import sys, io, contextlib, itertools
with contextlib.redirect_stdout(io.StringIO()):
    from p1_graded import *
# ---------- S-a: spin traces (Euclidean), U(1) test field ----------
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.array([[1, 0], [0, -1]], complex); I2 = np.eye(2)
gam = [np.kron(s1, s) for s in (s1, s2, s3)] + [np.kron(s2, I2)]   # Euclidean, {g_mu,g_nu} = 2 delta
assert all(np.allclose(gam[m] @ gam[n] + gam[n] @ gam[m], 2*(m == n)*np.eye(4)) for m in range(4) for n in range(4))
f = rng.normal(size=(4, 4)); f = f - f.T; F = 1j*f          # antihermitian u(1) field strength F_mn = i f_mn
Esp = 0.5*sum(gam[m] @ gam[n]*F[m, n] for m in range(4) for n in range(4))
Fsq = np.sum(np.abs(F)**2)                                  # |F|^2 = sum_mn f_mn^2 > 0
a4_dirac = (0.5*np.trace(Esp @ Esp) + np.trace(sum(F[m, n]**2*np.eye(4) for m in range(4) for n in range(4)))/12).real
a4_scal = (sum(F[m, n]**2 for m in range(4) for n in range(4))/12).real
print(f"S-a: gauge part of a4 per unit |F|^2: Dirac (4 spinor comps) {a4_dirac/Fsq:+.6f}  (expect +2/3),  complex scalar {a4_scal/Fsq:+.6f} (expect -1/12)")
print(f"     induced-action weights: fermion +1/2 * a4(D^2) -> {0.5*a4_dirac/Fsq:+.4f}; complex boson -1 * a4(P_B) -> {-a4_scal/Fsq:+.4f}: BOTH POSITIVE (screening, ratio {0.5*a4_dirac/(-a4_scal):.1f} = b_Dirac/b_scalar = 4)")
print(f"     potential part: fermion +1/2 * (1/2) tr_4(D_F^4 x 1_4) = +1 * tr D_F^4 ; boson -1 * (1/2) tr M_B^4 : OPPOSITE signs (Coleman-Weinberg Str)")

# ---------- S-b: vector-boson mass matrix and D-terms on the cone ----------
def orthonormal(G):
    # Gram-Schmidt w.r.t. -tr(XY) (antihermitian), normalised to tr(t t^dag) = 1/2 on the defining rep
    out = []
    for g in G:
        v = g.copy()
        for u in out: v = v - np.trace(dag(u) @ v)/np.trace(dag(u) @ u)*u
        out.append(v/np.sqrt(2*np.trace(dag(v) @ v).real))
    return out
gens = []
for a in orthonormal(sun(4)): gens.append(('4', kron(a, np.eye(2))))
for a in orthonormal(sun(2)): gens.append(('R', kron(np.eye(4), a)))
print('CHECK Casimir of fundamental SU(4) with orthonormal generators:', np.round(sum(-(a @ a) for a in orthonormal(sun(4)))[0,0].real, 6), '(expect 15/8 = 1.875)')
def act(A, H): return A @ H + H @ A.T
def MV2(H):
    dH = [act(A, H) for _, A in gens]
    return np.array([[2*np.real(np.trace(dag(x) @ y)) for y in dH] for x in dH])
def Dterm(H):
    return sum((np.real(1j*np.trace(dag(H) @ act(A, H))))**2 for _, A in gens)
def fit2(fun, n=12):
    rows, vals = [], []
    for _ in range(n):
        x, y = rng.uniform(0.3, 1.4, 2); zz, d = x*x + y*y, x*x*y*y
        rows.append([zz**2, d]); vals.append(fun(x, y))
    sol, *_ = np.linalg.lstsq(np.array(rows), np.array(vals), rcond=None)
    return sol, np.max(np.abs(np.array(rows) @ sol - np.array(vals)))
Hc = lambda x, y: composite(cone_X(x, y))
sol, res = fit2(lambda x, y: np.trace(MV2(Hc(x, y))))
print(f"\nS-b: tr M_V^2 on cone = {sol[0]:.4f} z^2 + {sol[1]:+.4f} d  (resid {res:.1e});  d-coefficient/z^2-coefficient = {sol[1]/sol[0]:+.4f}")
print("     (sign of the d-term: + means spread costs more mass^2 from the vector trace)")
# Casimir cross-check: ||P_10 H||^2, ||P_6 H||^2 on the cone
def HS6(H):  # colour-antisymmetric (6,1,1) part: antisymmetrise in colour, symmetrise... use realign convention of dynamics_model_III.HS
    return np.array([[(H[i, j] - H[2*(i//2)+(j % 2), 2*(j//2)+(i % 2)])/2 for j in range(8)] for i in range(8)])
sol6, res6 = fit2(lambda x, y: np.real(np.trace(dag(HS6(Hc(x, y))) @ HS6(Hc(x, y)))))
print(f"     ||P_6 H||^2 on cone = {sol6[0]:.4f} z^2 + {sol6[1]:+.4f} d (resid {res6:.1e})  [A2 F5: proportional to d]")
# direct Casimirs: evaluate sum_a ||T_a H||^2 / ||H||^2 on pure (10,1,3) and pure (6,1,1) elements
H10 = np.zeros((8, 8), complex); H10[6, 6] = 1                 # nu_R nu_R: in (10,1,3)
H6 = HS6(composite(cone_X(1, 1))); H6 /= np.linalg.norm(H6)
for nm, Hx in (("(10,1,3) nu_R nu_R", H10), ("(6,1,1) element", H6)):
    print(f"     sum_a ||T_a.H||^2/||H||^2 on {nm}: SU(4) part {sum(np.linalg.norm(act(A,Hx))**2 for t,A in gens if t=='4')/np.linalg.norm(Hx)**2:.4f}, SU(2)_R part {sum(np.linalg.norm(act(A,Hx))**2 for t,A in gens if t=='R')/np.linalg.norm(Hx)**2:.4f}")
def fit4(fun, n=14):
    rows, vals = [], []
    for _ in range(n):
        x, y = rng.uniform(0.3, 1.4, 2); zz, d = x*x + y*y, x*x*y*y
        rows.append([zz**4, zz*zz*d, d*d]); vals.append(fun(x, y))
    sol, *_ = np.linalg.lstsq(np.array(rows), np.array(vals), rcond=None)
    return sol, np.max(np.abs(np.array(rows) @ sol - np.array(vals)))
sol, res = fit4(lambda x, y: np.trace(np.linalg.matrix_power(MV2(Hc(x, y)), 2)))
print(f"S-b: tr M_V^4 on cone: (alpha, eta, kappa) = ({sol[0]:.4f}, {sol[1]:+.4f}, {sol[2]:+.4f}), eta/alpha = {sol[1]/sol[0]:+.4f} (resid {res:.1e})")
sol, res = fit4(lambda x, y: Dterm(Hc(x, y)))
print(f"S-b: D-term sum_a D_a^2 on cone (H alone, no Hbar): (alpha, eta, kappa) = ({sol[0]:.4f}, {sol[1]:+.4f}, {sol[2]:+.4f}), eta/alpha = {sol[1]/sol[0]:+.4f} (resid {res:.1e})")
# single trace for comparison (fermion trace) normalised
sol, res = fit4(lambda x, y: np.trace(np.linalg.matrix_power(dag(Hc(x, y)) @ Hc(x, y), 2)).real)
print(f"control: single trace tr (H^dag H)^2: ({sol[0]:.4f}, {sol[1]:+.4f}, {sol[2]:+.4f})  [expect (1,-4,4)]")
sol, res = fit4(lambda x, y: np.trace(dag(Hc(x, y)) @ Hc(x, y)).real**2)
print(f"control: double trace (tr H^dag H)^2: ({sol[0]:.4f}, {sol[1]:+.4f}, {sol[2]:+.4f})  [expect (1,0,0)]")

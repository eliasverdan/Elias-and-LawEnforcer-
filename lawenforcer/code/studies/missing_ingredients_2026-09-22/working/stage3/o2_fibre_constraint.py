"""O lens, O2(a)+(b).
(a) Map the Majorana shape direction to the fibre: SU(2)_L x SU(2)_R on V_- = H (conformal = Re H, shifts = Im H);
    intertwiner counts between the composite's PS parts and V_-; the bidoublet (1,2,2) = V_- type shape problem.
(b) Kinetic metric of the composite on the cone near rank one: pullback metric, the sextet (S) kinetic form, the
    orbit-space metric, and the PS-invariant field-space Krein forms  G_mu = ||dH||^2 - mu ||P6 dH||^2.
Own code; conventions as in o1_orbits.py.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
rng = np.random.default_rng(20260923)
np.set_printoptions(precision=5, suppress=True, linewidth=170)

# ---------------- (a) quaternions ----------------
def qmul(p, q):
    a1, b1, c1, d1 = p; a2, b2, c2, d2 = q
    return np.array([a1*a2 - b1*b2 - c1*c2 - d1*d2, a1*b2 + b1*a2 + c1*d2 - d1*c2,
                     a1*c2 - b1*d2 + c1*a2 + d1*b2, a1*d2 + b1*c2 - c1*b2 + d1*a2])
E = np.eye(4); I_, J_, K_ = E[1], E[2], E[3]
def Lmat(u): return np.column_stack([qmul(u, E[k]) for k in range(4)])      # q -> u q
def Rmat(u): return np.column_stack([qmul(E[k], u) for k in range(4)])      # q -> q u
suL = [Lmat(u) for u in (I_, J_, K_)]            # su(2)_L : q -> u q
suR = [-Rmat(u) for u in (I_, J_, K_)]           # su(2)_R : q -> -q u   (q -> a q b^-1 infinitesimally)
print("=== O2(a) SU(2)_L x SU(2)_R on V_- = H (index 0 = Re H = conformal, 1..3 = Im H = shifts) ===")
print("  [su(2)_L, su(2)_R] = 0:", max(np.max(abs(A@B - B@A)) for A in suL for B in suR) < 1e-14)
diag = [suL[k] + suR[k] for k in range(3)]
print("  diagonal su(2) (q -> [u,q]) kills Re H:", all(np.allclose(D@E[0], 0) for D in diag),
      "; rotates Im H as a vector (adjoint):", np.allclose(diag[0][1:, 1:], 2*np.array([[0, 0, 0], [0, 0, -1], [0, 1, 0]])))
print("  su(2)_R alone maps Re H into Im H (conformal is NOT an SU(2)_R singlet): suR[0] @ e_conf =", suR[0]@E[0])

def intertwiners(repA, repB):
    """dim of {M : M A_k = B_k M for all k} for real matrix reps (lists of generators)"""
    na, nb = repA[0].shape[0], repB[0].shape[0]
    rows = []
    for A, B in zip(repA, repB):
        # vec(M A - B M) = (A^T (x) I - I (x) B) vec(M)
        rows.append(np.kron(A.T, np.eye(nb)) - np.kron(np.eye(na), B))
    K = np.vstack(rows); s = np.linalg.svd(K, compute_uv=False)
    return int(na*nb - np.sum(s > 1e-10))
# real SU(2) triplet (adjoint) and singlet, as reps of su(2)_L + su(2)_R (L acts trivially)
adj = [np.array([[0, 0, 0], [0, 0, -1], [0, 1, 0]]), np.array([[0, 0, 1], [0, 0, 0], [-1, 0, 0]]), np.array([[0, -1, 0], [1, 0, 0], [0, 0, 0]])]
adj = [a.astype(float) for a in adj]
Z3 = np.zeros((3, 3)); Z1 = np.zeros((1, 1))
trip_R = [Z3]*3 + [2*a for a in adj]           # (1,3): SU(2)_L trivial, SU(2)_R adjoint (normalised to match suR)
sing = [Z1]*6
Vm = suL + suR
# fix the relative normalisation of the adjoint to the one su(2)_R induces on Im H
print("  intertwiners (1,3) -> V_- under su(2)_L+su(2)_R:", intertwiners(trip_R, Vm),
      "; (1,1) -> V_-:", intertwiners(sing, Vm))
trip_diag = [2*a for a in adj]; sing_d = [Z1]*3
print("  under the diagonal su(2) only: triplet -> V_-:", intertwiners(trip_diag, diag), "; singlet -> V_-:", intertwiners(sing_d, diag),
      "  (type-level match only: triplet ~ shifts Im H, singlet ~ conformal Re H)")
print("  => Hom_PS((10,1,3) or (6,1,1), V_-=(1,2,2)) = 0 : the composite's parts are SU(2)_L singlets, V_- is an SU(2)_L doublet.")
print("     The fibre 10 = V_+ + V_- = (6,1,1) + (1,2,2): the Majorana SHAPE coordinate S in (6,1,1) is V_+ type (gravitational,")
print("     healthy for gravity), not V_- (conformal/shift, the half the programme rotates).")

# bidoublet shape problem: Phi in M_2(C) = H (x) C, (1,2,2);  delta_Phi = |det Phi|^2 / (tr Phi^dag Phi)^2 in [0,1/4]
print("\n  bidoublet (1,2,2) = V_- (x) C: the same two-singular-value Schur problem as the Majorana cone")
for name, Phi in (("Phi = 1 (custodial, = Re H, conformal direction)", np.eye(2) + 0j),
                  ("Phi = diag(1,0) (k_d = 0, rank one = up-type only)", np.diag([1, 0]) + 0j),
                  ("Phi = diag(1,0.3)", np.diag([1, 0.3]) + 0j),
                  ("random Phi", rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2)))):
    G = Phi.conj().T@Phi; t = np.real(np.trace(G)); dP = abs(np.linalg.det(Phi))**2/t**2
    print("    %-50s delta_Phi = %.4f  single trace tr(G^2)/t^2 = %.4f = 1 - 2 delta_Phi = %.4f ; det Phi = %s"
          % (name, dP, np.real(np.trace(G@G))/t**2, 1 - 2*dP, np.round(np.linalg.det(Phi), 4)))
# J_ (from the SU(2)_R Weyl spinor e_up) = right multiplication by the unit imaginary quaternion along T3R.
# In 2x2 language (quaternion u = i sigma3 acting on the right), eigenvectors of Phi -> Phi sigma3 are the column matrices.
s3 = np.diag([1, -1]) + 0j
print("  J_-eigen bidoublets (Phi sigma3 = +-Phi) are exactly the rank-one column vacua: diag(1,0) ->",
      np.allclose(np.diag([1, 0])@s3, np.diag([1, 0])), "; Phi = 1 (conformal) is not an eigenvector:", not np.allclose(np.eye(2)@s3, np.eye(2)))
print("  diag(1,0) = (1 + sigma3)/2 = conformal (Re H) + i * (longitudinal shift along the frame axis)/2 in H (x) C: a complex NULL vector of det.")

# ---------------- (b) kinetic metric of the composite on the cone ----------------
def composite(X): return np.einsum('ja,ib->iajb', X, X).reshape(8, 8)
def P6(H):
    Ht = H.reshape(4, 2, 4, 2); return ((Ht - Ht.transpose(2, 1, 0, 3))/2).reshape(8, 8)
def cX(v): return (v[:8] + 1j*v[8:]).reshape(4, 2)
def dH(X, Y): return composite(X + Y) - composite(X) - composite(Y) + 0*X[0, 0]   # bilinear part: X Y + Y X crossed
def metric_forms(X):
    basis = [cX(np.eye(16)[k]) for k in range(16)]
    D = [dH(X, B) for B in basis]
    G = np.array([[np.real(np.vdot(a, b)) for b in D] for a in D])
    GS = np.array([[np.real(np.vdot(P6(a), P6(b))) for b in D] for a in D])
    return G, GS
e = np.eye(4); f = np.eye(2); LEP, UP, DN = 3, 0, 1
print("\n=== O2(b) kinetic metric on the cone (pullback of tr dH^dag dH to X-space R^16) ===")
pts = []
for s2 in (0.0, 1e-3, 0.1, 0.5, 1.0):
    X = np.outer(e[LEP], f[UP]) + s2*np.outer(e[2], f[DN]) + 0j
    X = X/np.linalg.norm(X); pts.append(("s2/s1 = %g" % s2, X))
pts.append(("random", (lambda X: X/np.linalg.norm(X))(rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2)))))
pts.append(("near the vertex |X| = 1e-3 (rank one)", 1e-3*np.outer(e[LEP], f[UP]) + 0j))
for name, X in pts:
    G, GS = metric_forms(X)
    ev = np.linalg.eigvalsh(G); evs = np.linalg.eigvalsh(GS)
    print("  %-38s |X|=%.0e  pullback metric eig min/max = %.3e / %.3e (rank %d)  | sextet form ||P6 dH||^2: rank %d, nonzero eig %s"
          % (name, np.linalg.norm(X), ev.min(), ev.max(), int(np.sum(ev > 1e-12*max(1, ev.max()))),
             int(np.sum(evs > 1e-10)), np.round(evs[evs > 1e-10], 4)))
# at rank one: which directions carry the sextet kinetic term?
X0 = np.outer(e[LEP], f[UP]) + 0j
G, GS = metric_forms(X0)
w, V = np.linalg.eigh(GS)
mask = np.zeros((4, 2)); mask[:3, DN] = 1; mask = np.concatenate([mask.ravel(), mask.ravel()])
top = V[:, w > 1e-10]
print("  at rank one the sextet kinetic form lives exactly on the (quark, R-down) = d_R-type slice: overlap %.6f ; its weight relative"
      " to the full pullback metric on the slice = %.4f" % (np.sum((top*mask[:, None])**2)/np.sum(top**2),
                                                          np.trace(top.T@GS@top)/np.trace(top.T@G@top)))
print("  => S is NOT kinetically degenerate at the rank-one stratum: d S = s * d y + O(y) with s = |X| != 0. The only degeneration of")
print("     the pullback metric is at the vertex X = 0 (metric ~ |X|^2). The orbit-space coordinate delta ~ |y|^2/s^2 has induced")
print("     metric ~ s^2 d(delta)^2/(4 delta): a polar-coordinate singularity of the orbit space, not a non-propagating field.")

# PS-invariant flat Krein forms on the linear arena, pulled back:  G_mu = ||dH||^2 - mu ||P6 dH||^2
print("\n  PS-invariant field-space forms G_mu = ||dH||^2 - mu ||P6 dH||^2 (P10 and P6 are PS projectors, so this is gauge invariant):")
print("  %-10s | min eigenvalue of the pullback over cone points (s2/s1 = 0, 0.1, 0.5, 1, random) | slice (d_R) eigenvalue at rank one" % "mu")
for mu in (0.0, 1.0, 1.5, 2.0, 2.5, 4.0):
    mins = []
    for name, X in pts[:1] + pts[2:6]:
        G, GS = metric_forms(X); mins.append(np.linalg.eigvalsh(G - mu*GS).min())
    G, GS = metric_forms(X0); Gm = G - mu*GS
    sl = top.T@Gm@top
    print("  mu = %-5.2f | %s | %s" % (mu, " ".join("%+.3f" % m for m in mins), np.round(np.linalg.eigvalsh(sl), 4)))
print("  (on the LINEAR arena the pure-sextet directions have G_mu-norm (1 - mu): ghosts for mu > 1)")
print("DONE")

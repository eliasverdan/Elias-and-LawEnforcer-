"""
4f: the antipodal identification of elliptic de Sitter space acting on fermions.
==============================================================================
Embedding: dS_4 = {X in R^{4,1}: <X,X> = -X0^2 + X1^2 + ... + X4^2 = 1}. Antipodal map A = -I.
Euclidean side (pin_rp4_test): Cl(5) with G_i^2 = -1, D_E = x(Gamma - 2), lift T psi(x) = x . psi(-x), T^2 = +1.
L1  Wick rotation X0_E = i X0  =>  Gamma_0^L = i G_0 (squares to +1), Gamma_i^L = G_i (square to -1), so
    Xslash^2 = -<X,X> = -1 on dS_4, and the continued lift T psi(X) = Xslash psi(-X) still has T^2 = +1.
L2  T commutes with the embedding Dirac operator D_L = Xslash (Gamma_L - 2), Gamma_L = -sum_{a<b} Gamma_a Gamma_b L_ab
    with L_ab = X_a d_b - X_b d_a (indices lowered with eta): checked by finite differences at random points.
L3  Action on the vector current J^a = psi^dag Gamma_0 Gamma^a psi (Spin(4,1)-covariant, index raised with eta):
    the identified field's current at -X versus the push-forward dA J = -J of the current at X.
L4  Reality: is there a charge conjugation C (C Gamma_a^* C^-1 = s Gamma_a for all a) such that the linear T maps
    Majorana fields (psi = C psi^*) to Majorana fields? Check C Xslash^* C^-1 = +Xslash (compatible) or -Xslash
    (incompatible).
L5  Summary.
"""
import numpy as np, itertools
rng = np.random.default_rng(7)
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1., -1]).astype(complex); I2 = np.eye(2)
E = [np.kron(s1, s1), np.kron(s1, s2), np.kron(s1, s3), np.kron(s2, I2), np.kron(s3, I2)]
GE = [1j*e for e in E]                                   # Euclidean, square to -1
GL = [1j*GE[0]] + GE[1:]                                 # Lorentzian: Gamma_0 = i G_0
eta = np.diag([-1., 1, 1, 1, 1])
print("=" * 78); print(" L1  CLIFFORD RELATIONS AND T^2"); print("=" * 78)
ok = all(np.allclose(GL[a]@GL[b] + GL[b]@GL[a], -2*eta[a, b]*np.eye(4)) for a in range(5) for b in range(5))
print(f"  {{Gamma_a, Gamma_b}} = -2 eta_ab: {ok}   (Gamma_0^2 = +1, Gamma_i^2 = -1)")
def pt():
    v = rng.normal(size=4); v /= np.linalg.norm(v); ch = rng.uniform(-1.5, 1.5)
    return np.concatenate([[np.sinh(ch)], np.cosh(ch)*v])     # on the hyperboloid
X = pt(); sl = lambda X: sum(X[a]*GL[a] for a in range(5))
print(f"  <X,X> = {X@eta@X:.12f};  Xslash^2 = {np.round(sl(X)@sl(X), 12)[0,0].real} x 1")
print("  T^2 psi(X) = Xslash(X) Xslash(-X) psi(X) = -Xslash^2 psi = +psi:  T^2 = +1 (the pin+ lift continues).")

print("\n" + "=" * 78); print(" L2  T COMMUTES WITH THE dS DIRAC OPERATOR"); print("=" * 78)
# random smooth spinor field on R^{4,1}: psi(X) = sum c_k exp(i k.X) (generic, not on-shell)
K = rng.normal(size=(6, 5))*0.7; C = rng.normal(size=(6, 4)) + 1j*rng.normal(size=(6, 4))
psi = lambda X: (np.exp(1j*K@X)[:, None]*C).sum(0)
def dpsi(f, X, b, h=1e-5):
    e = np.zeros(5); e[b] = h; return (f(X + e) - f(X - e))/(2*h)
def D(f, X):
    Xl = eta@X                                            # lowered X_a
    Gam = np.zeros(4, complex)
    for a in range(5):
        for b in range(a+1, 5):
            # L_ab = X_a d_b - X_b d_a with lowered X; d_b = d/dX^b, and Gamma_a Gamma_b with upper-index gammas
            Lab = Xl[a]*dpsi(f, X, b) - Xl[b]*dpsi(f, X, a)
            Gam -= eta[a, a]*eta[b, b]*(GL[a]@GL[b])@Lab
    return sl(X)@(Gam - 2*f(X))
Tf = lambda f: (lambda X: sl(X)@f(-X))
errs = []
for _ in range(20):
    X = pt()
    lhs = D(Tf(psi), X); rhs = Tf(lambda Y: D(psi, Y))(X)
    errs.append(np.max(np.abs(lhs - rhs))/max(1, np.max(np.abs(rhs))))
print(f"  max relative |D T psi - T D psi| over 20 random points: {max(errs):.2e}")
print("  (The proof is algebraic, as on S^4: Gamma_L is even under X -> -X, Xslash is odd, and Xslash anticommutes")
print("   past Gamma_L - 2 the same way; the finite differences confirm it with the Lorentzian signs.)")

print("\n" + "=" * 78); print(" L3  TIME ORIENTATION OF THE CURRENT"); print("=" * 78)
G0 = GL[0]
same = flip = 0
for _ in range(200):
    X = pt(); p = rng.normal(size=4) + 1j*rng.normal(size=4)
    Jup = lambda q: eta@np.array([np.real(np.conj(q)@G0@GL[a]@q) for a in range(5)])   # J^a
    P = lambda Y, V: V - (V@eta@Y)*Y
    a, b = P(X, Jup(p)), P(-X, Jup(sl(X)@p))         # psi(-X) = Xslash psi(X) up to sign (bilinear: sign drops)
    same += np.allclose(b, a, atol=1e-8*np.abs(a).max()); flip += np.allclose(b, -a, atol=1e-8*np.abs(a).max())
print(f"  tangent current of the identified field at -X equals J(X) (same R^5 vector): {same}/200; equals -J(X): {flip}/200")
print("  The push-forward is dA J = -J. So J(-X) = -dA J(X): the current is odd under the identification.")
print("  Since dA reverses the time orientation (paper 2, Lemma 2(iii)), J stays future-pointing w.r.t. the local")
print("  time field while its push-forward would be past-pointing: on bilinears the lift acts as CPT does,")
print("  j(x) -> -j(-x), charge-odd. This is CPT-type, not P (paper 1, sec. 7.3).")

print("\n" + "=" * 78); print(" L4  MAJORANA REALITY"); print("=" * 78)
found = []
basis = [np.eye(4)] + [np.kron(a_, b_) for a_, b_ in itertools.product([I2, s1, s2, s3], repeat=2)][1:]
for s in (+1, -1):
    # solve C Gamma_a^* = s Gamma_a C for all a (linear in C)
    M = np.vstack([np.kron(np.eye(4), GL[a].conj().T) - s*np.kron(GL[a], np.eye(4)) for a in range(5)])
    # vec(C Gamma*) = (Gamma*^T kron I) vec(C) in column-major; use explicit construction instead
    rows = []
    for a in range(5):
        A_ = np.zeros((16, 16), complex)
        for k in range(16):
            Ck = np.zeros(16, complex); Ck[k] = 1; Ck = Ck.reshape(4, 4)
            A_[:, k] = (Ck@GL[a].conj() - s*GL[a]@Ck).reshape(16)
        rows.append(A_)
    A_ = np.vstack(rows); u, sv, vh = np.linalg.svd(A_)
    null = vh[(sv > 1e-9).sum():]
    if len(null):
        Cm = null[0].conj().reshape(4, 4)
        CCs = Cm@Cm.conj()                                # (C K)^2 = C C^*
        found.append((s, CCs[0, 0]))
        print(f"  C with C Gamma_a^* C^-1 = {s:+d} Gamma_a exists; (C K)^2 = C C^* = {np.round(CCs[0,0], 8)} x 1"
              f"  -> {'real (Majorana) structure' if np.isclose(CCs[0,0].real/abs(CCs[0,0]), 1) else 'quaternionic: no Majorana spinors'}")
    else:
        print(f"  no C with C Gamma_a^* C^-1 = {s:+d} Gamma_a")
print("  In 5 dimensions (the embedding) only one such C exists; whether Majorana spinors exist on the 4d slice is")
print("  decided by the 4d tangent algebra. Check that directly:")
X = pt(); Xs = sl(X)
# tangent Clifford generators at X: e_mu = Gamma_a e_mu^a for an orthonormal tangent frame
Q = np.linalg.qr(np.column_stack([X, rng.normal(size=(5, 4))]))[0]   # Euclidean QR, then fix with eta
frame = []
for v in Q.T[1:]:
    w = v - (v@eta@X)*X
    for f in frame: w = w - (w@eta@f)/(f@eta@f)*f
    frame.append(w/np.sqrt(abs(w@eta@w)))
sig = [np.sign(f@eta@f) for f in frame]
tg = [sum(f[a]*GL[a] for a in range(5)) for f in frame]
for s in (+1, -1):
    rows = []
    for g in tg:
        A_ = np.zeros((16, 16), complex)
        for k in range(16):
            Ck = np.zeros(16, complex); Ck[k] = 1; Ck = Ck.reshape(4, 4)
            A_[:, k] = (Ck@g.conj() - s*g@Ck).reshape(16)
        rows.append(A_)
    A_ = np.vstack(rows); u, sv, vh = np.linalg.svd(A_); null = vh[(sv > 1e-9).sum():]
    for nvec in null[:1]:
        Cm = nvec.conj().reshape(4, 4); CCs = (Cm@Cm.conj())[0, 0]
        CXC = Cm@Xs.conj()@np.linalg.inv(Cm)
        rel = '+Xslash' if np.allclose(CXC, Xs) else ('-Xslash' if np.allclose(CXC, -Xs) else 'neither')
        kind = 'Majorana (real)' if np.isclose(CCs.real/abs(CCs), 1) else 'quaternionic'
        print(f"  4d tangent: C gamma_mu^* C^-1 = {s:+d} gamma_mu: (CK)^2 = {np.round(CCs/abs(CCs), 6)} [{kind}];  C Xslash^* C^-1 = {rel}")
print("  The real (Majorana) structure has C Xslash^* C^-1 = +Xslash, so T commutes with the conjugation CK:")
print("  T(C psi^*) = C (T psi)^*. The linear lift maps Majorana fields to Majorana fields, with T^2 = +1.")

print("\n" + "=" * 78); print(" L5  RESOLUTION"); print("=" * 78)
print("  On the Lorentzian side the Euclidean pin+ lift continues to T psi(X) = Xslash psi(-X), with T^2 = +1, commuting")
print("  with the dS Dirac operator and preserving the Majorana condition. So a Majorana (equivalently Weyl) field has a")
print("  consistent identification on elliptic de Sitter space, and on bilinears it acts as CPT (L3).")
print("  The other pin+ structure is -T. The two are related by (-1)^F, a gauge transformation (pin_slice_test), so")
print("  physical (fermion-parity-even) observables do not distinguish them: the Lorentzian form of the Euclidean sum.")
print("  Not checked here: the global positive-frequency (vacuum) choice. Without a time orientation there is none;")
print("  paper 1, sec. 7.5 (Dulac and Wei) already describes the state per observer patch.")

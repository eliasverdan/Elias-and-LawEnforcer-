# Agent QB, 14 Nov 2026. Kill check for candidate B5, branch (d): a "modular structure built from the fibre's (6,4)
# Krein form" (K_LEDGER item C03 calls it unexamined). Own code; the Clifford construction follows the same
# Jordan-Wigner convention as working/G/spin64_stab.py but nothing is imported from it.
# Checks:
#  (1) the so(6,4)-invariant Hermitian forms on the chiral 16 form a 1-dimensional space, spanned by eta = the SO(4)
#      chirality (product of the four V_- generators): "the" Krein form is unique;
#  (2) eta = +1 on one PS-irreducible 8-dim sector and -1 on the other, so on the R-sector the Krein form is minus the
#      standard (U(8)_R-invariant) form, and on Sym^2(R) the induced form is +identity: U(8)-invariant, hence equal on
#      D5 and E at equal norm (S2-blind);
#  (3) eta commutes with T3R and with all of su(2)_R: the form is T3R-even (cannot supply (ii)'s T3R-odd source);
#  (4) the "relative modular operator" of two majorants, Delta = eta * eta2 with eta2 = e^X eta e^-X (X a boost in
#      i*p), equals e^{-2X}, is positive, and its imaginary powers move R-sector Majorana states out of Sym^2(R),
#      D5 and E alike.
import numpy as np
np.set_printoptions(precision=4, suppress=True)
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1., -1]).astype(complex)
I2 = np.eye(2)
def kron(*a):
    out = np.eye(1)
    for m in a: out = np.kron(out, m)
    return out
G = []
for k in range(5):
    G.append(kron(*([s3]*k), s1, *([I2]*(4-k)))); G.append(kron(*([s3]*k), s2, *([I2]*(4-k))))
G = np.array(G)                      # Hermitian, square 1; 0..5 = V_+ (six), 6..9 = V_- (four)
chi = (-1j)**5 * np.linalg.multi_dot(list(G))
w, V = np.linalg.eigh(chi); P16 = V[:, w > 0]
r16 = lambda X: P16.conj().T @ X @ P16
M = {(a, b): 0.25*(G[a]@G[b] - G[b]@G[a]) for a in range(10) for b in range(a+1, 10)}
K = [r16(M[(a, b)]) for (a, b) in M if (a < 6 and b < 6) or (a >= 6 and b >= 6)]   # k: anti-Hermitian
Pb = [r16(M[(a, b)]) for (a, b) in M if a < 6 <= b]                                   # p (compact form)
so64 = K + [1j*X for X in Pb]       # real form so(6,4) = k + i p acting on the 16
print("dims: k", len(K), " p", len(Pb), " so(6,4)", len(so64))

# (1) invariant Hermitian forms B: X^dag B + B X = 0 for all X in so(6,4)
n = 16
basis = []
for i in range(n):
    for j in range(i, n):
        E = np.zeros((n, n), complex); E[i, j] = 1; E[j, i] = 1; basis.append(E)
        if i != j:
            F = np.zeros((n, n), complex); F[i, j] = 1j; F[j, i] = -1j; basis.append(F)
rows = []
for X in so64:
    cols = [(X.conj().T @ B + B @ X).flatten() for B in basis]
    A = np.array(cols).T
    rows.append(np.vstack([A.real, A.imag]))
A = np.vstack(rows)
sv = np.linalg.svd(A, compute_uv=False)
null = int(np.sum(sv < 1e-9))
print("(1) dim of so(6,4)-invariant Hermitian forms on the 16:", null)
eta = r16(G[6]@G[7]@G[8]@G[9]); eta = (eta + eta.conj().T)/2
print("    eta Hermitian, eta^2 = 1:", np.allclose(eta, eta.conj().T), np.allclose(eta@eta, np.eye(n)))
print("    eta invariant (X^dag eta + eta X = 0 for all X):",
      max(np.abs(X.conj().T@eta + eta@X).max() for X in so64) < 1e-12)

# (2) sectors: eta = +-1 on the two PS-irreducible 8-dim pieces
ev, U = np.linalg.eigh(eta)
print("(2) eta eigenvalues:", np.round(ev, 6))
Rb = U[:, ev < 0]; Lb = U[:, ev > 0]           # call eta = -1 "R" (convention)
Kform_R = Rb.conj().T @ eta @ Rb
print("    Krein form on R-sector = -identity:", np.allclose(Kform_R, -np.eye(8)))
# PS acts irreducibly on each sector? check commutant dimension of k restricted to R
kR = [Rb.conj().T @ X @ Rb for X in K]
Acomm = np.array([np.concatenate([(Y@B - B@Y).flatten() for Y in kR]) for B in
                  [np.eye(8)[:, [i]] @ np.eye(8)[[j], :] for i in range(8) for j in range(8)]]).T
print("    commutant of PS on R-sector, complex dim:", 64 - np.linalg.matrix_rank(Acomm, tol=1e-9),
      "(1 => irreducible, so every PS-invariant form there is a multiple of the standard U(8)-invariant one)")
# induced form on Sym^2(R): (eta x eta) restricted
etaR2 = np.kron(Kform_R, Kform_R)
print("    induced form on R x R (hence on Sym^2 R) = +identity:", np.allclose(etaR2, np.eye(64)))

# (3) T3R-evenness: eta commutes with every element of k, in particular with su(2)_R and T3R
print("(3) [eta, k] = 0 (so eta commutes with su(2)_R, T3R-even):", max(np.abs(eta@X - X@eta).max() for X in K) < 1e-12)

# (4) relative modular operator of two majorants
rng = np.random.default_rng(7)
c = rng.normal(size=len(Pb)); Xb = sum(ci*1j*P for ci, P in zip(c, Pb)); Xb = 0.3*Xb/np.linalg.norm(c)  # Hermitian boost
def expm_h(H, t=1.0):
    e, W = np.linalg.eigh(H); return W @ np.diag(np.exp(t*e)) @ W.conj().T
eta2 = expm_h(Xb) @ eta @ expm_h(Xb, -1.0)
Delta = eta @ eta2
print("(4) Delta = eta eta2 equals exp(-2X):", np.allclose(Delta, expm_h(Xb, -2.0)),
      " positive:", np.all(np.linalg.eigvalsh((Delta + Delta.conj().T)/2) > 0))
def U_it(t):                          # Delta^{it} = exp(-2 i t X)
    e, W = np.linalg.eigh(Xb); return W @ np.diag(np.exp(-2j*t*e)) @ W.conj().T
# D5-type and E-type rank-one states in Sym^2(R), built from weight vectors of the R-sector
J6 = r16(M[(0, 1)] + M[(2, 3)] + M[(4, 5)]); JA = r16(M[(6, 7)] + M[(8, 9)]); JB = r16(M[(6, 7)] - M[(8, 9)])
Hc = Rb.conj().T @ (1j*(0.37*J6 + 0.11*JA + 0.053*JB)) @ Rb
e8, W8 = np.linalg.eigh((Hc + Hc.conj().T)/2)
vecs = [Rb @ W8[:, i] for i in range(8)]
# a product vector (one weight vector) and a maximally entangled one (sum of two weight vectors with different
# colour and isospin weights: chosen as the pair with the most different J6 and JA charges)
q = [(np.real(np.vdot(v, 1j*J6@v)), np.real(np.vdot(v, 1j*JA@v)), np.real(np.vdot(v, 1j*JB@v))) for v in vecs]
print("    R-sector weights (J6, JA, JB):", [tuple(np.round(x, 3)) for x in q])
vp = vecs[0]
d5 = np.outer(vp, vp)
# entangled: pick two weight vectors differing in both colour (J6) and isospin charge
cand = [(i, j) for i in range(8) for j in range(i+1, 8)
        if abs(q[i][0]-q[j][0]) > 1e-6 and (abs(q[i][1]-q[j][1]) > 1e-6 or abs(q[i][2]-q[j][2]) > 1e-6)]
i, j = cand[0]; we = (vecs[i] + vecs[j])/np.sqrt(2); Ee = np.outer(we, we)
PR = Rb @ Rb.conj().T
def frac_out(Hm, t):
    Ut = U_it(t); H2 = Ut @ Hm @ Ut.T
    Hin = PR @ H2 @ PR.T
    return 1 - np.linalg.norm(Hin)**2/np.linalg.norm(H2)**2
for t in (0.0, 0.5, 1.0):
    print("    t = %.1f  fraction of the state outside Sym^2(R):  D5-type %.4f   entangled %.4f"
          % (t, frac_out(d5, t), frac_out(Ee, t)))
print("    Krein norms at t = 0 (equal norm in, equal Krein norm out): D5 %.6f  E %.6f" %
      (np.real(np.vdot(d5.flatten(), np.kron(eta, eta) @ d5.flatten())),
       np.real(np.vdot(Ee.flatten(), np.kron(eta, eta) @ Ee.flatten()))))

# (5) Which boosts leave a state invariant? The modular flow of the pair (eta, e^X eta e^-X) fixes H iff X.H = 0.
#     Dimension of {X in i*p : X.H = 0} for the D5-type and entangled states (cf. G's A7, computed independently).
def stab_dim(Hm, gens):
    vs = []
    for X in gens:
        Y = X @ Hm + Hm @ X.T
        vs.append(np.concatenate([Y.real.flatten(), Y.imag.flatten()]))
    return len(gens) - np.linalg.matrix_rank(np.array(vs), tol=1e-8)
ip = [1j*X for X in Pb]
print("(5) dim{X in i*p : X.H = 0}:  D5-type", stab_dim(d5, ip), "  entangled", stab_dim(Ee, ip),
      "  (dim{X in k : X.H = 0}: D5-type", stab_dim(d5, K), " entangled", stab_dim(Ee, K), ")")
# random spread state in Sym^2(R) and a sextet-type state for contrast
Hs = sum(rng.normal()*np.outer(vecs[a], vecs[a]) for a in range(8))
print("    spread-type (diagonal, generic weights): i*p", stab_dim(Hs, ip), " k", stab_dim(Hs, K))

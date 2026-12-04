"""E7 check: what does the KO-6 / gamma_F-graded trace of g.562 actually cancel?

Rebuilds the g.562 finite triple verbatim (blocks PL, PR, AL, AR; gamma_F = diag(+,-,-,+)), then:
  1. Str(D^2k) = 0 for ANY odd D (cyclicity: Tr(g D X) = -Tr(D g X) = -Tr(g X D)); random odd D as control.
  2. The ungraded a2 coefficient: the Higgs Hessian of Tr(D_F^2) is nonzero (the physical Lambda^2 |H|^2 term).
  3. The graded trace of gauge bilinears, Str_F(T_a T_b), vanishes for SU(4), SU(2)_L and SU(2)_R generators
     (no Yang-Mills term), while Tr_F(T_a T_b) does not.
  4. The graded Higgs kinetic structure Str([T, D_F]^dag [T, D_F]) and the a4 quartic Str(D_F^4) vanish too.
  5. J-pairing: J gamma = -gamma J and J X J^-1 = X  =>  Str(X) = -conj(Str(X)); for Hermitian X, Str(X) = 0.
So the graded functional is identically zero on J-even operators: it removes Yang-Mills, Einstein-Hilbert and the
Higgs kinetic term together with Lambda^2|H|^2. It is not the trace of the fermion-induced action.
"""
import numpy as np

rng = np.random.default_rng(25102026)
NF = 3
I4 = np.eye(4, dtype=complex)
epsw = np.array([[0, -1], [1, 0]], dtype=complex)
Y1f = np.diag([7.3e-6, 3.60e-3, 0.936]).astype(complex)
Y2f = np.diag([1.60e-5, 3.20e-4, 1.60e-2]).astype(complex)
MRt = np.array([[0, 1, 0], [1, 0, 0], [0, 0, 1]], dtype=complex)
e_up = np.array([1, 0], dtype=complex)
e_l = np.array([0, 0, 0, 1], dtype=complex)
d = 8 * NF
gam = np.diag(sum([[float(s)] * d for s in (1, -1, -1, 1)], []))


def dag(M):
    return M.conj().T


def build_D(Phi, Dvec):
    Phit = epsw @ Phi.conj() @ epsw.T
    Y = np.kron(np.kron(Phi, I4), Y1f) + np.kron(np.kron(Phit, I4), Y2f)
    Kc = np.einsum('sJ,tI->sItJ', Dvec.reshape(2, 4), Dvec.reshape(2, 4)).reshape(8, 8)
    M = np.kron(Kc, MRt)
    D = np.zeros((4 * d, 4 * d), dtype=complex)
    D[0:d, d:2 * d] = dag(Y)
    D[d:2 * d, 0:d] = Y
    D[d:2 * d, 3 * d:4 * d] = M
    D[3 * d:4 * d, d:2 * d] = dag(M)
    D[2 * d:3 * d, 3 * d:4 * d] = Y.T
    D[3 * d:4 * d, 2 * d:3 * d] = Y.conj()
    return D


Phi0 = np.diag([1.0, 0.0]).astype(complex)
Dv0 = np.kron(e_up, e_l)
D0 = build_D(Phi0, Dv0)
print("gamma_F anticommutes with D_F: |{g,D}| = %.1e" % np.abs(gam @ D0 + D0 @ gam).max())

# 1. McKean-Singer / cyclicity for an arbitrary odd operator
X = rng.normal(size=(4 * d, 4 * d)) + 1j * rng.normal(size=(4 * d, 4 * d))
X = X + dag(X)
Dodd = 0.5 * (X - gam @ X @ gam)          # odd part of a random Hermitian matrix
vals = [abs(np.trace(gam @ np.linalg.matrix_power(Dodd, 2 * k))) / abs(np.trace(np.linalg.matrix_power(Dodd, 2 * k)))
        for k in (1, 2, 3)]
print("1. random odd D (no J, no Yukawa structure): |Str D^2k|/Tr D^2k, k=1..3 = %s" % ["%.1e" % v for v in vals])


# 2. the ungraded a2 Higgs coefficient
def tr2(hvec, graded):
    Phi = Phi0.copy()
    Phi[0, 0] += hvec[0] + 1j * hvec[1]
    Phi[1, 0] += hvec[2] + 1j * hvec[3]
    D = build_D(Phi, Dv0)
    D2 = D @ D
    return float(np.trace((gam @ D2) if graded else D2).real)


h = 1e-3
for graded in (False, True):
    H = np.zeros((4, 4))
    for i in range(4):
        for j in range(4):
            ei, ej = np.eye(4)[i], np.eye(4)[j]
            H[i, j] = (tr2(h * (ei + ej), graded) - tr2(h * (ei - ej), graded) - tr2(h * (ej - ei), graded)
                       + tr2(-h * (ei + ej), graded)) / (4 * h * h)
    print("2. Higgs Hessian of %s Tr(D_F^2): diag = %s" % ("GRADED" if graded else "UNGRADED",
                                                           np.round(np.diag(H), 6)))
print("   ungraded value check: 4*Tr(Y1f^2 + ...) structure; top entry ~ 4*12*0.936^2/12*... (nonzero)")

# 3. gauge generators on H_F.  P blocks are C^2 (SU(2)_{L or R}) x C^4 (SU(4)) x C^3 (flavour); A blocks carry the
#    conjugate representation (-T^*).
s = [np.array([[0, 1], [1, 0]], dtype=complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], dtype=complex)]
lam4 = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
lam4 = lam4 + dag(lam4)
lam4 = lam4 - np.trace(lam4) / 4 * np.eye(4)         # a random su(4) generator


def gen(on_PL, on_PR):
    """Generator acting as on_PL (24x24) on PL, on_PR on PR, conjugate rep on AL, AR."""
    T = np.zeros((4 * d, 4 * d), dtype=complex)
    T[0:d, 0:d] = on_PL
    T[d:2 * d, d:2 * d] = on_PR
    T[2 * d:3 * d, 2 * d:3 * d] = -on_PL.conj()
    T[3 * d:4 * d, 3 * d:4 * d] = -on_PR.conj()
    return T


I2, I3 = np.eye(2), np.eye(3)
Z = np.zeros((d, d))
gens = {"SU(4)": gen(np.kron(np.kron(I2, lam4), I3), np.kron(np.kron(I2, lam4), I3)),
        "SU(2)_L": gen(np.kron(np.kron(s[0] / 2, I4), I3), Z),
        "SU(2)_R": gen(Z, np.kron(np.kron(s[2] / 2, I4), I3))}
for name, T in gens.items():
    print("3. %-8s Tr_F(T^2) = %8.3f   Str_F(T^2) = %.1e   (Yang-Mills coefficient, ungraded vs graded)"
          % (name, np.trace(T @ T).real, abs(np.trace(gam @ T @ T))))

# 4. graded Higgs-kinetic structure and the a4 quartic
Phir = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
Dvr = rng.normal(size=8) + 1j * rng.normal(size=8)
Dr = build_D(Phir, Dvr)
for name, T in gens.items():
    C = T @ Dr - Dr @ T
    print("4. %-8s Tr([T,D]^+[T,D]) = %10.4f   Str = %.1e" % (name, np.trace(dag(C) @ C).real,
                                                              abs(np.trace(gam @ dag(C) @ C))))
print("4. a4 quartic: Tr D^4 = %.4f, Str D^4 = %.1e" % (np.trace(np.linalg.matrix_power(Dr, 4)).real,
                                                      abs(np.trace(gam @ np.linalg.matrix_power(Dr, 4)))))

# 5. the J-pairing argument, numerically: J(x) = S conj(x), S swaps P <-> A blocks
S = np.zeros((4 * d, 4 * d))
S[0:d, 2 * d:3 * d] = np.eye(d)
S[d:2 * d, 3 * d:4 * d] = np.eye(d)
S[2 * d:3 * d, 0:d] = np.eye(d)
S[3 * d:4 * d, d:2 * d] = np.eye(d)
print("5. J D J^-1 = D: %.1e;  J gamma J^-1 = -gamma: %.1e" % (np.abs(S @ Dr.conj() @ S.T - Dr).max(),
                                                              np.abs(S @ gam @ S.T + gam).max()))
for name, T in gens.items():
    T2 = T @ T
    print("   %-8s J T J^-1 = -T: %.1e, so T^2 is J-even: |J T^2 J^-1 - T^2| = %.1e"
          % (name, np.abs(S @ T.conj() @ S.T + T).max(), np.abs(S @ T2.conj() @ S.T - T2).max()))

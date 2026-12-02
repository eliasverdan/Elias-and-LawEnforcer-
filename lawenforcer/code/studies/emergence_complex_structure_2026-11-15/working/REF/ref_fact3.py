# ref_fact3.py - Referee of Scoping EMJ. Fact 3: "any rotation-invariant composite in the Majorana sector has rank 8".
# (a) SO(3)_u-invariant elements of Sym^2(C^8) (contravariant H) and invariant bilinear forms M on C^8, ranks over the
#     whole invariant space; (b) the actual Lorentz-invariant 5-form composites (126 + 126bar) of the soldering-numbers
#     scoping, their Majorana-block parts, PS content and ranks.
import numpy as np, itertools
from collections import Counter
from ref_common import *

np.set_printoptions(precision=4, suppress=True, linewidth=140)
ROTf = [to_f(rho(X)) for X in ROT]
BOOf = [to_f(rho(X)) for X in BOOST]
S_rot = [spin(R) for R in ROTf]
wc, Vc = np.linalg.eigh(CHI)


def block(chi, c4):
    P = Vc[:, np.abs(wc - chi) < 1e-6]
    m = P.conj().T @ C4 @ P; w, V = np.linalg.eigh((m + m.conj().T) / 2)
    return P @ V[:, np.abs(w - c4) < 1e-6]


def sym_basis(n):
    out = []
    for a in range(n):
        for b in range(a, n):
            E = np.zeros((n, n), complex); E[a, b] = 1; E[b, a] = 1
            out.append(E / np.linalg.norm(E))
    return out


SYM8 = sym_basis(8)
# so(V-) generators in f-coords (indices 6..9), for the su(2)_R / su(2)_L Casimir that separates (10,1,3) from (6,1,1)
SOM = []
for a in range(6, 10):
    for b in range(a + 1, 10):
        X = np.zeros((10, 10)); X[a, b] = 1; X[b, a] = -1      # antisymmetric on the negative-definite block
        SOM.append(spin(X))
SOP = []
for a in range(6):
    for b in range(a + 1, 6):
        X = np.zeros((10, 10)); X[a, b] = 1; X[b, a] = -1
        SOP.append(spin(X))


def inv_space(Sb, covariant):
    rows = []
    for S in Sb:
        rows.append(np.array([((S.T @ E + E @ S) if covariant else (S @ E + E @ S.T)).ravel() for E in SYM8]).T)
    ns = nullspace(np.vstack(rows))
    return [sum(c * E for c, E in zip(ns[:, k], SYM8)) for k in range(ns.shape[1])]


def casimir_value(H, Sgens, covariant):
    acts = [((S.T @ H + H @ S) if covariant else (S @ H + H @ S.T)) for S in Sgens]
    tot = -sum((S.T @ A + A @ S) if covariant else (S @ A + A @ S.T) for S, A in zip(Sgens, acts))
    return np.vdot(H.ravel(), tot.ravel()).real / np.vdot(H.ravel(), H.ravel()).real


def rk(H, tol=1e-8):
    s = np.linalg.svd(H, compute_uv=False)
    return int((s > tol * s[0]).sum()), s / s[0]


print("=" * 100)
print("3a. SO(3)_u-invariants in the Majorana block Sym^2(C^8), each PS block of each chirality")
print("=" * 100)
summary = {}
for chi in (1, -1):
    for c4 in (1, -1):
        PB = block(chi, c4)
        Sb = [PB.conj().T @ S @ PB for S in S_rot]
        SbM = [PB.conj().T @ S @ PB for S in SOM]; SbP = [PB.conj().T @ S @ PB for S in SOP]
        for cov in (False, True):
            invs = inv_space(Sb, cov)
            # diagonalise the so(V-) Casimir on the invariant space -> PS-pure invariants
            n = len(invs)
            Cm = np.array([[np.vdot(Hi.ravel(), (-sum(((S.T @ (S.T @ Hj + Hj @ S) + (S.T @ Hj + Hj @ S) @ S) if cov else
                                                       (S @ (S @ Hj + Hj @ S.T) + (S @ Hj + Hj @ S.T) @ S.T))
                                                      for S in SbM)).ravel()) for Hj in invs] for Hi in invs])
            w, U = np.linalg.eig(Cm)
            pure = [sum(U[j, k] * invs[j] for j in range(n)) for k in range(n)]
            info = []
            for k, H in enumerate(pure):
                r, sv = rk(H)
                info.append((round(float(np.real(w[k])), 3), round(casimir_value(H, SbP, cov), 3), r, np.round(sv, 3)))
            # minimal ranks over the invariant space: generalised eigenvalues of the pencil H0 - mu H1
            H0, H1 = pure[0], pure[1]
            mus = np.linalg.eigvals(np.linalg.solve(H1, H0))
            ranks = sorted(set(rk(H0 - mu * H1)[0] for mu in mus))
            summary[(chi, c4, cov)] = (n, info, ranks)
            print(f"  CHI={chi:+d} C4={c4:+d} {'covariant M' if cov else 'contravariant H'}: dim invariants {n}")
            for (cm, cp, r, sv) in info:
                piece = "(10,1,3)" if cm > 1e-6 else "(6,1,1)"
                print(f"     PS-pure invariant: so(4)_- Casimir {cm:6.3f}, so(6) Casimir {cp:6.3f} -> {piece}: rank {r}, sv {sv}")
            print(f"     ranks attained at the degenerate points of the pencil a*H(10,1,3) + b*H(6,1,1): {ranks}")
print("  [A] C^8 = spin 2 + spin 1 under SO(3)_u, so the invariant symmetric tensors are a B_2 + b B_1 (Schur):")
print("      rank 8 if ab != 0, 5 if b = 0, 3 if a = 0. No rank one: there is no SO(3)_u-invariant line in C^8.")

print("\n" + "=" * 100)
print("3b. Lorentz-invariant 5-vectors on V (f-coords) and their 126 composite")
print("=" * 100)
SUB5 = list(itertools.combinations(range(10), 5))
IDX5 = {I: k for k, I in enumerate(SUB5)}


def wedge_action(X):
    M = np.zeros((252, 252), complex)
    for col, I in enumerate(SUB5):
        for pos, i in enumerate(I):
            for j in range(10):
                c = X[j, i]
                if abs(c) < 1e-14:
                    continue
                L = list(I); L[pos] = j
                if len(set(L)) < 5:
                    continue
                perm = sorted(range(5), key=lambda t: L[t])
                sgn = np.linalg.det(np.eye(5)[perm])
                M[IDX5[tuple(sorted(L))], col] += sgn * c
    return M


gens = ROTf + BOOf
Mstack = np.vstack([wedge_action(X) for X in gens])
ns5 = nullspace(Mstack)
print(f"  dim of SO(1,3)-invariant 5-vectors: {ns5.shape[1]}  (Schur count [A]: Lambda^4(9) and Lambda^5(9) one each)")
# also k = 4 for completeness
SUB4 = list(itertools.combinations(range(10), 4))


def Gam_multi(I):
    return np.linalg.multi_dot([GAM[i] for i in I]) if len(I) > 1 else GAM[I[0]]


def Gam5(w):
    return sum(w[k] * Gam_multi(I) for k, I in enumerate(SUB5) if abs(w[k]) > 1e-14)


# charge conjugation: product of the gammas with Gamma^T = -Gamma
anti = [a for a in range(10) if np.linalg.norm(GAM[a].T + GAM[a]) < 1e-12]
symm = [a for a in range(10) if np.linalg.norm(GAM[a].T - GAM[a]) < 1e-12]
Cs = {"C_anti": np.linalg.multi_dot([GAM[a] for a in anti]), "C_sym": np.linalg.multi_dot([GAM[a] for a in symm])}
for name, C in Cs.items():
    sgn = [bool(np.linalg.norm(GAM[a].T @ C - C @ GAM[a]) < 1e-10) for a in range(10)]
    sgn2 = [bool(np.linalg.norm(GAM[a].T @ C + C @ GAM[a]) < 1e-10) for a in range(10)]
    print(f"  {name}: Gamma^T C = +C Gamma for all a: {all(sgn)}; = -C Gamma for all a: {all(sgn2)}")

P16 = {chi: Vc[:, np.abs(wc - chi) < 1e-6] for chi in (1, -1)}
for k in range(ns5.shape[1]):
    pass
# work with a basis of the invariant 5-vectors; check equivariance first
w0 = ns5[:, 0]
okeq = max(np.linalg.norm(spin(X) @ Gam5(w0) - Gam5(w0) @ spin(X)) for X in gens)
print(f"  equivariance check ||[S(X), Gamma(omega)]|| = {okeq:.1e} (omega Lorentz-invariant)")
for name, C in Cs.items():
    print(f"  --- bilinear psi^T {name} Gamma(omega) chi ---")
    for k in range(ns5.shape[1]):
        Gw = Gam5(ns5[:, k])
        for chi in (1, -1):
            B16 = P16[chi].T @ C @ Gw @ P16[chi]
            symdev = np.linalg.norm(B16 - B16.T) / max(np.linalg.norm(B16), 1e-30)
            nrm = np.linalg.norm(B16)
            out = f"    omega_{k} on the 16 with CHI={chi:+d}: ||B|| = {nrm:.3e}, sym. defect {symdev:.1e}"
            if nrm > 1e-8:
                for c4 in (1, -1):
                    PB = block(chi, c4)
                    Mb = PB.T @ C @ Gw @ PB
                    if np.linalg.norm(Mb) > 1e-10:
                        r, sv = rk(Mb)
                        out += f"\n        R/L block C4={c4:+d}: rank {r}, sv {np.round(sv, 4)}"
                    else:
                        out += f"\n        block C4={c4:+d}: zero"
                PBp, PBm = block(chi, 1), block(chi, -1)
                cross = PBp.T @ C @ Gw @ PBm
                out += f"\n        cross block (C4=+1 x C4=-1): norm {np.linalg.norm(cross):.3e}, rank {rank(cross)}"
            print(out)

print("\n" + "=" * 100)
print("3c. PS content of the composite's Majorana-block part (the symmetric C), and its position in the invariant pencil")
print("=" * 100)
C = Cs["C_anti"] if np.linalg.norm((P16[1].T @ Cs['C_anti'] @ Gam5(ns5[:, 0]) @ P16[1]) -
                                  (P16[1].T @ Cs['C_anti'] @ Gam5(ns5[:, 0]) @ P16[1]).T) < 1e-8 else Cs["C_sym"]
for k in range(ns5.shape[1]):
    Gw = Gam5(ns5[:, k])
    for chi in (1, -1):
        for c4 in (1, -1):
            PB = block(chi, c4)
            Mb = PB.T @ C @ Gw @ PB
            if np.linalg.norm(Mb) < 1e-10:
                print(f"  omega_{k}, CHI={chi:+d}, C4={c4:+d}: Majorana-block part ZERO")
                continue
            SbM = [PB.conj().T @ S @ PB for S in SOM]
            Sb = [PB.conj().T @ S @ PB for S in S_rot]
            invs = inv_space(Sb, True)
            # coefficients of Mb in the covariant invariant basis
            A = np.array([H.ravel() for H in invs]).T
            coef, res, *_ = np.linalg.lstsq(A, Mb.ravel(), rcond=None)
            resid = np.linalg.norm(A @ coef - Mb.ravel()) / np.linalg.norm(Mb)
            cm = casimir_value(Mb, SbM, True)
            r, sv = rk(Mb)
            print(f"  omega_{k}, CHI={chi:+d}, C4={c4:+d}: in SO(3)_u-invariant span (resid {resid:.1e});"
                  f" so(4)_- Casimir expectation {cm:.3f}; rank {r}; sv {np.round(sv, 4)}")

"""H02 - Scoping EMJ, Agent H: the KSW corners left unobstructed by H01 C3.f (15 Nov 2026).

For a complex metric g in the KSW domain, F = G_g on real symmetric h (complex bilinear, lambda = -1/2). A real complex
structure J on Sym^2(R^4) is F-orthogonal iff J^2 = -1, J^T A J = A, J^T B J = B with A = Re F, B = Im F.
H01's obstruction (a non-degenerate odd-odd member of span{A, B}) is sufficient, not necessary. Here:
 (1) list which corners are unobstructed, with the inertias of A, B and the spectrum of K = A^-1 B;
 (2) decide existence directly: J must commute with K (when A is invertible) and be A-orthogonal; minimise
     f(J) = |J^2 + 1|^2 + |J^T A J - A|^2 + |J^T B J - B|^2 over many random starts (normalised forms);
 (3) for comparison run the same minimiser on the Lorentzian end (should reach 0) and the Euclidean end (should not).
"""
import numpy as np

rng = np.random.default_rng(7)


def sym_basis():
    B = []
    for a in range(4):
        for b in range(a, 4):
            M = np.zeros((4, 4))
            if a == b:
                M[a, a] = 1.0
            else:
                M[a, b] = M[b, a] = 1 / np.sqrt(2)
            B.append(M)
    return B


SB = sym_basis()


def F_general(g):
    gi = np.linalg.inv(g)
    Fm = np.zeros((10, 10), dtype=complex)
    for a in range(10):
        for b in range(10):
            h, k = SB[a], SB[b]
            Fm[a, b] = np.trace(gi @ h @ gi @ k) - 0.5 * np.trace(gi @ h) * np.trace(gi @ k)
    return Fm


def inertia(S, tol=1e-9):
    w = np.linalg.eigvalsh((S + S.T) / 2)
    return int((w > tol).sum()), int((w < -tol).sum()), int((abs(w) <= tol).sum())


def obstructed_form(Fm, na=720):
    for a in np.linspace(0, np.pi, na, endpoint=False):
        S = np.cos(a) * Fm.real + np.sin(a) * Fm.imag
        pp, qq, zz = inertia(S)
        if zz == 0 and pp % 2 == 1 and qq % 2 == 1:
            return True, a
    return False, None


def min_residual(A, B, starts=40, iters=6000):
    n = A.shape[0]
    sA, sB = np.linalg.norm(A), np.linalg.norm(B)
    A = A / max(sA, 1e-300)
    B = B / max(sB, 1e-300) if sB > 1e-12 else np.zeros_like(B)
    best = np.inf
    bestJ = None
    for s in range(starts):
        M = rng.normal(size=(n, n)) / np.sqrt(n)
        lr = 0.02
        for it in range(iters):
            P = M @ M + np.eye(n)
            CA = M.T @ A @ M - A
            CB = M.T @ B @ M - B
            f = (P * P).sum() + (CA * CA).sum() + (CB * CB).sum()
            g = 2 * (P @ M.T + M.T @ P) + 4 * (A @ M @ CA) + 4 * (B @ M @ CB)
            step = lr
            while True:
                Mn = M - step * g
                Pn = Mn @ Mn + np.eye(n)
                CAn = Mn.T @ A @ Mn - A
                CBn = Mn.T @ B @ Mn - B
                fn = (Pn * Pn).sum() + (CAn * CAn).sum() + (CBn * CBn).sum()
                if fn <= f or step < 1e-10:
                    break
                step *= 0.5
            M = Mn
            lr = min(step * 1.5, 0.2)
            if fn < 1e-24:
                break
        if fn < best:
            best, bestJ = fn, M
    return best, bestJ


corners = []
for d in (0.05, 0.01, 0.002):
    corners += [(np.pi - d, 0, 0, 0), (np.pi / 2 - d, np.pi / 2 - d, 0, 0), (np.pi / 2 - d, -(np.pi / 2 - d), 0, 0),
                (np.pi / 3, np.pi / 3, np.pi / 3 - d, 0), (np.pi / 4, np.pi / 4, np.pi / 4, np.pi / 4 - d),
                (np.pi / 4, -np.pi / 4, np.pi / 4, -(np.pi / 4 - d)), (2 * np.pi / 3 - d, -np.pi / 3, 0, 0)]

print("Controls: Lorentzian end (F = G_eta real, (6,4)) and Euclidean end ((9,1))")
gL = np.diag([-1.0, 1, 1, 1]).astype(complex)
gE = np.eye(4).astype(complex)
for lab, g in (("Lorentzian", gL), ("Euclidean", gE)):
    Fm = F_general(g)
    r, _ = min_residual(Fm.real, Fm.imag, starts=12, iters=4000)
    print(f"  {lab:10s}: inertia Re F {inertia(Fm.real)}, min residual {r:.3e}")

print()
print("Corners (t = args of diag(e^{i t_k})), sum|t| = pi - d")
for t in corners:
    g = np.diag(np.exp(1j * np.array(t)))
    Fm = F_general(g)
    A, B = Fm.real, Fm.imag
    ob, a = obstructed_form(Fm)
    line = f"  t = ({', '.join(f'{x:+.4f}' for x in t)}), sum|t| = {np.abs(t).sum():.4f}: "
    line += f"Re F {inertia(A)}, Im F {inertia(B)}, obstructed = {ob}"
    print(line)
    if not ob:
        # spectrum of K and direct existence test
        if abs(np.linalg.det(A)) > 1e-12:
            K = np.linalg.solve(A, B)
            ev = np.linalg.eigvals(K)
            print(f"      eig(A^-1 B) = {np.round(np.sort_complex(ev), 4)}")
        # scan the members of span{A,B}: list distinct non-degenerate inertias
        seen = set()
        for al in np.linspace(0, np.pi, 720, endpoint=False):
            S = np.cos(al) * A + np.sin(al) * B
            seen.add(inertia(S))
        print(f"      inertias in span: {sorted(seen)}")
        r, J = min_residual(A, B)
        print(f"      direct test: min |J^2+1|^2 + |J^T A J - A|^2 + |J^T B J - B|^2 = {r:.3e}"
              f"  -> {'F-orthogonal J EXISTS' if r < 1e-12 else 'no F-orthogonal J found'}")

"""r2d_alignment.py - Scoping CB route R2: explicit stabilisers and vacuum alignment by the Pati-Salam forces.

WHAT. Hyperfermion flavour spaces V, W carry PS representations; a hypercolour-singlet condensate is a matrix
Sigma (psi^T Sigma psi~), unitary up to scale when every hyperfermion gets a mass (QCD-like / real / pseudo-real
hypercolour: QUOTED standard pattern SU(N)xSU(N) -> SU(N), SU(N) -> SO(N), SU(N) -> Sp(N)).
  F(Sigma) = -2 sum_a g_a^2 Tr(Sigma^+ T_a^{V T} Sigma T_a^W) / dim  = coupling-weighted average of Delta C2 over Sigma.
One PS gauge-boson exchange prefers maximal F (this is also the direction of least sum g^2 M_gauge^2:
Peskin/Preskill vacuum alignment, QUOTED; as a selection rule it remains HEURISTIC at this level of the note).
Stabiliser: {X in su(4)+su(2)_L+su(2)_R : X_V^T Sigma + Sigma X_W = 0}; printed as
  dim [dim of intersection with su(4), su(2)_L, su(2)_R].
  Reference patterns: G_SM = 12 [8,3,0];  SU(4)xSU(2)_V = 18 [15,0,0];  Sp(4)xSU(2)_LxSU(2)_R = 16 [10,3,3].
Maximisation: Riemannian gradient ascent on the unitary matrices of the given symmetry type, 24 random starts,
couplings (g4^2, gL^2, gR^2) = (1,1,1), (1,2,2), (1,0.5,0.5), (1,1,2), (1,3,3).

EXPECTED OUTCOME (written before the first run):
 E0 controls: rank-one nu^c nu^c vev in (10b,1,3): stabiliser 12 [8,3,0]; identity-type bidoublet: 18 [15,0,0];
    F of pure channels on the 16: bidoublet 15/4 g4^2; sextet (6,1,1) on both chiralities 5/4 g4^2 + 3/4 (gL^2+gR^2);
    nu^c nu^c: -3/4 g4^2 - 1/2 gR^2 (repulsive).
 A (16; pseudo-real), B (16; real), C (16;F)+(16;Fb), D (4,2,1;F)+(4b,1,2;Fb): at equal couplings the maximum is
    F = 15/4, the bidoublet direction, stabiliser SU(4) x SU(2)_V = 18 [15,0,0]: electroweak-type breaking at the
    hypercolour scale, B-L unbroken. For g2^2 > (5/3) g4^2 the sextet direction 16 [10,3,3] wins where it exists
    (A? B, C): colour broken to Sp(4), B-L broken, SU(2)_R unbroken. In no case G_SM.
 E (4b,1,2;F)+(4,1,2;F)+(4b,2,1;Fb)+(4,2,1;Fb): F = 15/4 with two bidoublets; relative orientation not fixed at
    this order (stabiliser 15 or 18).
 No full-rank Sigma on any of these has stabiliser containing G_SM (Lemma A); checked numerically for A-C by
 solving for the Sigma invariant under an explicit G_SM and printing its rank.
"""
import numpy as np
import itertools

rng = np.random.default_rng(20261120)


def su_gens(n):
    g = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex); m[i, j] = m[j, i] = 0.5; g.append(m)
            m = np.zeros((n, n), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; g.append(m)
    for k in range(1, n):
        m = np.zeros((n, n), complex)
        for i in range(k):
            m[i, i] = 1
        m[k, k] = -k
        g.append(m / np.sqrt(2 * k * (k + 1)))
    return g


T4 = su_gens(4)
T2 = su_gens(2)
I2, I4 = np.eye(2), np.eye(4)
Z8 = np.zeros((8, 8), complex)


def blk(*ms):
    n = sum(m.shape[0] for m in ms)
    out = np.zeros((n, n), complex)
    k = 0
    for m in ms:
        out[k:k + m.shape[0], k:k + m.shape[0]] = m
        k += m.shape[0]
    return out


# generators on the PS representations (4,2,1), (4b,1,2), (4,1,2), (4b,2,1); label: 0 = su4, 1 = L, 2 = R
def rep(conj4, isL):
    gens = []
    for t in T4:
        gens.append((0, np.kron(-t.conj() if conj4 else t, I2)))
    for t in T2:
        gens.append((1, np.kron(I4, t) if isL else Z8.copy()))
    for t in T2:
        gens.append((2, Z8.copy() if isL else np.kron(I4, t)))
    return gens


def dsum(*reps):
    return [(reps[0][a][0], blk(*[r[a][1] for r in reps])) for a in range(21)]


R421, R4b12, R412, R4b21 = rep(0, 1), rep(1, 0), rep(0, 0), rep(1, 1)
R16 = dsum(R421, R4b12)


def Fval(S, V, W, g):
    E = sum(g[l] * np.trace(S.conj().T @ tv.T @ S @ tw) for (l, tv), (_, tw) in zip(V, W))
    return float((-2 * E / np.trace(S.conj().T @ S)).real)


def stab(S, V, W, tol=1e-7):
    cols = [(tv.T @ S + S @ tw).ravel() for (_, tv), (_, tw) in zip(V, W)]
    M = np.array(cols).T
    M = np.vstack([M.real, M.imag])

    def nul(idx):
        if not idx:
            return 0
        sv = np.linalg.svd(M[:, idx], compute_uv=False)
        return len(idx) - int((sv > tol).sum())
    lab = [l for l, _ in V]
    return nul(list(range(21))), [nul([i for i in range(21) if lab[i] == l]) for l in (0, 1, 2)]


def expi(H):
    w, v = np.linalg.eigh(H)
    return (v * np.exp(1j * w)) @ v.conj().T


def randU(n):
    q, r = np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))
    return q * (np.diag(r) / abs(np.diag(r)))


def maximise(V, W, g, kind, n, starts=24, iters=6000):
    """kind: 'gen' (unitary), 'sym' (U U^T), 'alt' (U J U^T)"""
    same = kind != 'gen'
    A = [g[l] * tv.T for l, tv in V]
    B = [tw for _, tw in W]
    res = []
    for s in range(starts):
        U = randU(n)
        if kind == 'sym':
            S = U @ U.T
        elif kind == 'alt':
            J = np.kron(np.array([[0, 1], [-1, 0]]), np.eye(n // 2))
            S = U @ J @ U.T
        else:
            S = U
        eta = 0.2

        def E(S):
            return sum(np.trace(S.conj().T @ a @ S @ b) for a, b in zip(A, B)).real
        e = E(S)
        for it in range(iters):
            if same:
                M = sum(S @ b @ S.conj().T @ a + (b @ S.conj().T @ a @ S).T for a, b in zip(A, B))
                G = 1j * (M - M.conj().T)
            else:
                C = sum((S @ b @ S.conj().T) @ a - a @ (S @ b @ S.conj().T) for a, b in zip(A, B))
                G = 1j * C
            gn = np.linalg.norm(G)
            if gn < 1e-10:
                break
            while True:
                X = expi(-eta * G)
                S2 = X @ S @ X.T if same else X @ S
                e2 = E(S2)
                if e2 < e - 1e-4 * eta * gn ** 2 or eta < 1e-12:
                    break
                eta *= 0.5
            S, e = S2, e2
            eta = min(eta * 1.6, 1.0)
        res.append((Fval(S, V, W, g), S))
    res.sort(key=lambda x: -x[0])
    return res


def report(name, V, W, kind, n, out):
    out.write('\n%s\n' % name)
    for g in [(1, 1, 1), (1, 2, 2), (1, 0.5, 0.5), (1, 1, 2), (1, 3, 3)]:
        res = maximise(V, W, g, kind, n)
        best = res[0][0]
        vals = sorted({round(r[0], 4) for r in res}, reverse=True)
        st = sorted({str(stab(r[1], V, W)) for r in res if abs(r[0] - best) < 1e-5})
        out.write('   g^2 = %-14s max F = %.5f   stabiliser(s) at the maximum: %s   local values found: %s\n' % (
            str(g), best, '; '.join(st), vals[:5]))
        out.flush()


if __name__ == '__main__':
    out = open('out_r2d.txt', 'w')
    g1 = (1, 1, 1)
    # ---- E0 controls on the 16: basis (4,2,1) [index 2a+i] then (4b,1,2) [8 + 2a+alpha]
    S = np.zeros((16, 16), complex)
    S[8 + 2 * 3 + 0, 8 + 2 * 3 + 0] = 1                         # nu^c nu^c: lepton colour index 4, T3R up
    out.write('E0 rank-one nu^c nu^c in (10b,1,3): stabiliser %s, F(1,1,1) = %.4f\n' % (stab(S, R16, R16), Fval(S, R16, R16, g1)))
    eps = np.array([[0, 1], [-1, 0]], complex)
    Sb = np.zeros((16, 16), complex)
    Sb[:8, 8:] = np.kron(I4, I2)
    Sb[8:, :8] = np.kron(I4, I2).T
    out.write('E0 bidoublet (1,2,2), symmetric: stabiliser %s, F = %.4f\n' % (stab(Sb, R16, R16), Fval(Sb, R16, R16, g1)))
    Sa = Sb.copy(); Sa[8:, :8] *= -1
    out.write('E0 bidoublet (1,2,2), antisymmetric: stabiliser %s, F = %.4f\n' % (stab(Sa, R16, R16), Fval(Sa, R16, R16, g1)))
    J4 = np.kron(eps, I2)
    S6 = blk(np.kron(J4, eps), np.kron(J4, eps))
    out.write('E0 sextets (6,1,1) on both chiralities (symmetric Sigma): stabiliser %s, F = %.4f; symmetric: %s\n' % (
        stab(S6, R16, R16), Fval(S6, R16, R16, g1), np.allclose(S6, S6.T)))
    S10 = blk(np.zeros((8, 8)), np.kron(I4, I2))
    out.write('E0 (10b,1,3) direction delta x delta on (4b,1,2) only (rank 8): stabiliser %s, F = %.4f\n' % (
        stab(S10, R16, R16), Fval(S10, R16, R16, g1)))
    Sx = blk(np.kron(J4, eps), np.kron(I4, I2))
    out.write('E0 sextet on (4,2,1) + (10b,1,3) delta x delta on (4b,1,2) (full rank): stabiliser %s, F = %.4f\n' % (
        stab(Sx, R16, R16), Fval(Sx, R16, R16, g1)))
    # ---- G_SM-invariant bilinears on the 16: solve X^T S + S X = 0 for SU(3), SU(2)_L, Y
    def sm_gens(R):
        idx3 = [i for i, t in enumerate(T4) if abs(t[3, :]).sum() + abs(t[:, 3]).sum() < 1e-12]   # su(3) on colours 1-3
        assert len(idx3) == 8
        gens = [R[i][1] for i in idx3] + [R[15 + k][1] for k in range(3)]
        bl = np.sqrt(6) * 2 / 3 * R[14][1]              # B-L = diag(1/3,1/3,1/3,-1) = (2 sqrt6/3) T_15
        gens.append(R[20][1] + bl / 2)                  # Y = T3R + (B-L)/2
        return gens
    gs = sm_gens(R16)
    rows = []
    n = 16
    basis = []
    for i in range(n):
        for j in range(n):
            E_ = np.zeros((n, n), complex); E_[i, j] = 1
            basis.append(E_)
    M = np.array([np.concatenate([(x.T @ b + b @ x).ravel() for x in gs]) for b in basis]).T
    u, sv, vh = np.linalg.svd(M)
    ns = vh[(sv > 1e-9).sum():].conj()
    out.write('E0 G_SM-invariant bilinear forms on the 16: dimension %d; max rank of an invariant Sigma: %d\n' % (
        len(ns), max(np.linalg.matrix_rank(sum(rng.normal() * v for v in ns).reshape(n, n), tol=1e-8) for _ in range(5)) if len(ns) else 0))
    yv = np.diag(gs[-1]).real
    out.write('   hypercharges on the 16 (6Y): %s\n' % sorted(int(round(6 * y)) for y in yv))
    out.flush()
    # ---- alignment
    report('A  (16; pseudo-real R): Sigma antisymmetric unitary on the 16   [SU(2): (16;2); Sp(2n): (16;F)]', R16, R16, 'alt', 16, out)
    report('B  (16; real R): Sigma symmetric unitary on the 16   [(16;V) of SO(n), (16;6) of SU(4), real spinors]', R16, R16, 'sym', 16, out)
    report('C  (16;F)+(16;Fb): Sigma general unitary 16 x 16', R16, R16, 'gen', 16, out)
    report('D  (4,2,1;F)+(4b,1,2;Fb): Sigma unitary 8 x 8', R421, R4b12, 'gen', 8, out)
    VE = dsum(R4b12, R412)
    WE = dsum(R4b21, R421)
    report('E  (4b,1,2;F)+(4,1,2;F)+(4b,2,1;Fb)+(4,2,1;Fb): Sigma unitary 16 x 16', VE, WE, 'gen', 16, out)
    out.close()

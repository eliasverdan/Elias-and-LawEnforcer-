"""r2d2_alignment.py - Scoping CB route R2: vacuum alignment by the Pati-Salam forces, vectorised rerun.

r2d_alignment.py printed its controls E0 (out_r2d.txt) and was then stopped: its optimiser was too slow (CHOICE: the
maximisation is redone here with 10 starts, at most 4000 steps, gradient tolerance 1e-7, stabiliser tolerance 1e-4,
couplings (g4^2,gL^2,gR^2) = (1,1,1), (1,2,2), (1,.5,.5), (1,2,1), (1,1,2)). Definitions as in r2d_alignment.py:
  F(Sigma) = -2 sum_a g_a^2 Tr(Sigma^+ T_a^{V T} Sigma T_a^W)/dim; stabiliser printed as dim [su(4), su(2)_L, su(2)_R parts].
  Reference: G_SM = 12 [8,3,0]; SU(4)xSU(2)_V = 18 [15,0,0]; Sp(4)xSU(2)xSU(2) = 16 [10,3,3]; G_PS = 21 [15,3,3].
HEURISTIC as a selection rule (one PS gauge boson exchange / least gauge-boson mass).

EXPECTED OUTCOME (written before the first run; cases A-E as stated in r2d_alignment.py, unchanged):
 A (16; pseudo-real), B (16; real), C (16;F)+(16;Fb), D (4,2,1;F)+(4b,1,2;Fb): maximum F = 15/4 g4^2 in the
   bidoublet direction, stabiliser 18 [15,0,0], unless g2^2 > (5/3) g4^2 where (B, C; A if the direction exists)
   the sextet direction 16 [10,3,3] wins. Never 12 [8,3,0].
 E: F = 15/4, stabiliser 18 or 15.
 Pass-2 examples (state form):
 F  (1,1,3;F)+(1,1,1;F), pseudo-real R: Sigma antisymmetric 4x4. Expected: SU(2)_R -> U(1)_R, stabiliser 19 [15,3,1],
    F = 1 gR^2 (average over the four doublets of Delta C2 = 2 on the triplet pair and 0 on the mixed pair).
 G  (6,1,1;F), pseudo-real R: Sigma antisymmetric 6x6. Expected SU(4) -> SU(3)xU(1)_{B-L}: 15 [9,3,3], F = 1 g4^2.
 H  (1,2,2;F), pseudo-real R: Sigma antisymmetric 4x4. Expected: (1,1,3) direction (SU(2)_R -> U(1)) if gL > gR,
    (1,3,1) if gR > gL, degenerate at equal couplings; stabiliser 19 [15,3,1] or [15,1,3]; F = (3/2) g_big^2 - (1/2) g_small^2.
 I  (1,1,3;F)+(1,1,1;F)+(6,1,1;F): Sigma antisymmetric 10x10: expected product of F and G: 13 [9,3,1]
    = SU(3)xSU(2)_LxU(1)_{B-L}xU(1)_R (rank 5, B-L and T3R separately unbroken; NOT G_SM).
"""
import numpy as np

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
# su(4) on the 6 = Lambda^2 4
pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
P6 = np.zeros((6, 16))
for k, (i, j) in enumerate(pairs):
    P6[k, 4 * i + j] = 1 / np.sqrt(2)
    P6[k, 4 * j + i] = -1 / np.sqrt(2)
SU4 = {'1': [np.zeros((1, 1), complex)] * 15, '4': T4, '4b': [-t.conj() for t in T4],
       '6': [P6 @ (np.kron(t, np.eye(4)) + np.kron(np.eye(4), t)) @ P6.T for t in T4]}
eps3 = np.zeros((3, 3, 3))
for a, b, c in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
    eps3[a, b, c] = 1
    eps3[a, c, b] = -1
SU2 = {'1': [np.zeros((1, 1), complex)] * 3, '2': T2, '3': [-1j * eps3[a] for a in range(3)]}
for nm, gs in list(SU4.items()) + list(SU2.items()):
    n = len(gs)
    # control: quadratic Casimir
    c2 = sum(g @ g for g in gs)
    assert np.allclose(c2, c2[0, 0] * np.eye(len(c2))), nm
assert np.isclose(sum(g @ g for g in SU4['6'])[0, 0].real, 2.5) and np.isclose(sum(g @ g for g in SU2['3'])[0, 0].real, 2)


def rep(r4, rL, rR):
    a, b, c = SU4[r4], SU2[rL], SU2[rR]
    d4, dL, dR = len(a[0]), len(b[0]), len(c[0])
    out = [np.kron(np.kron(t, np.eye(dL)), np.eye(dR)) for t in a]
    out += [np.kron(np.kron(np.eye(d4), t), np.eye(dR)) for t in b]
    out += [np.kron(np.kron(np.eye(d4), np.eye(dL)), t) for t in c]
    return np.array(out)


def dsum(*reps):
    n = sum(r.shape[1] for r in reps)
    out = np.zeros((21, n, n), complex)
    k = 0
    for r in reps:
        d = r.shape[1]
        out[:, k:k + d, k:k + d] = r
        k += d
    return out


LAB = np.array([0] * 15 + [1] * 3 + [2] * 3)


def Fval(S, V, W, g):
    gw = np.array(g, float)[LAB]
    E = np.einsum('a,ij,aik,kl,alj->', gw, S.conj(), np.transpose(V, (0, 2, 1)), S, W)
    return float((-2 * E / np.trace(S.conj().T @ S)).real)


def stab(S, V, W, tol=1e-4):
    M = np.array([(V[a].T @ S + S @ W[a]).ravel() for a in range(21)]).T
    M = np.vstack([M.real, M.imag])

    def nul(idx):
        sv = np.linalg.svd(M[:, idx], compute_uv=False)
        return len(idx) - int((sv > tol).sum())
    return nul(list(range(21))), [nul([i for i in range(21) if LAB[i] == l]) for l in (0, 1, 2)]


def expi(H):
    w, v = np.linalg.eigh(H)
    return (v * np.exp(1j * w)) @ v.conj().T


def randU(n):
    q, r = np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))
    return q * (np.diag(r) / abs(np.diag(r)))


def maximise(V, W, g, kind, starts=10, iters=4000):
    n = V.shape[1]
    same = kind != 'gen'
    gw = np.array(g, float)[LAB]
    A = gw[:, None, None] * np.transpose(V, (0, 2, 1))
    B = W
    res = []

    def E(S):
        return np.einsum('ij,aij->', S.conj(), A @ S @ B).real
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
        e = E(S)
        for it in range(iters):
            X = S @ B @ S.conj().T                       # (21,n,n)
            if same:
                M = (X @ A).sum(0) + (B @ (S.conj().T @ A @ S)).sum(0).T
                G = 1j * (M - M.conj().T)
            else:
                G = 1j * (X @ A - A @ X).sum(0)
            gn = np.linalg.norm(G)
            if gn < 1e-7:
                break
            while True:
                Xs = expi(-eta * G)
                S2 = Xs @ S @ Xs.T if same else Xs @ S
                e2 = E(S2)
                if e2 < e - 1e-4 * eta * gn ** 2 or eta < 1e-13:
                    break
                eta *= 0.5
            S, e = S2, e2
            eta = min(eta * 1.7, 1.0)
        res.append((Fval(S, V, W, g), S, gn))
    res.sort(key=lambda x: -x[0])
    return res


def report(name, V, W, kind, out):
    out.write('\n%s\n' % name)
    for g in [(1, 1, 1), (1, 2, 2), (1, 0.5, 0.5), (1, 2, 1), (1, 1, 2)]:
        res = maximise(V, W, g, kind)
        best = res[0][0]
        vals = sorted({round(r[0], 3) for r in res}, reverse=True)
        st = sorted({str(stab(r[1], V, W)) for r in res if abs(r[0] - best) < 1e-4})
        out.write('   g^2 = %-12s max F = %.4f  stabiliser(s) at the maximum: %s  values over starts: %s  (worst |grad| %.0e)\n' % (
            str(g), best, '; '.join(st), vals[:4], max(r[2] for r in res)))
        out.flush()


if __name__ == '__main__':
    out = open('out_r2d2.txt', 'w')
    R421, R4b12, R412, R4b21 = rep('4', '2', '1'), rep('4b', '1', '2'), rep('4', '1', '2'), rep('4b', '2', '1')
    R16 = dsum(R421, R4b12)
    R113, R111, R611, R122 = rep('1', '1', '3'), rep('1', '1', '1'), rep('6', '1', '1'), rep('1', '2', '2')
    # control: bidoublet on the 16
    Sb = np.zeros((16, 16), complex)
    Sb[:8, 8:] = np.eye(8)
    Sb[8:, :8] = np.eye(8)
    out.write('control: bidoublet on the 16: F(1,1,1) = %.4f, stabiliser %s\n' % (Fval(Sb, R16, R16, (1, 1, 1)), stab(Sb, R16, R16)))
    report('A  (16; pseudo-real R): Sigma antisymmetric unitary on the 16   [SU(2): (16;2); Sp(2n): (16;F)]', R16, R16, 'alt', out)
    report('B  (16; real R): Sigma symmetric unitary on the 16   [(16;V) of SO(n), (16;6) of SU(4), real spinors]', R16, R16, 'sym', out)
    report('C  (16;F)+(16;Fb): Sigma general unitary 16 x 16', R16, R16, 'gen', out)
    report('D  (4,2,1;F)+(4b,1,2;Fb): Sigma unitary 8 x 8', R421, R4b12, 'gen', out)
    report('E  (4b,1,2;F)+(4,1,2;F)+(4b,2,1;Fb)+(4,2,1;Fb): Sigma unitary 16 x 16', dsum(R4b12, R412), dsum(R4b21, R421), 'gen', out)
    V = dsum(R113, R111)
    report('F  (1,1,3;F)+(1,1,1;F), pseudo-real R: Sigma antisymmetric 4 x 4', V, V, 'alt', out)
    report('G  (6,1,1;F), pseudo-real R: Sigma antisymmetric 6 x 6', R611, R611, 'alt', out)
    report('H  (1,2,2;F), pseudo-real R: Sigma antisymmetric 4 x 4', R122, R122, 'alt', out)
    V = dsum(R113, R111, R611)
    report('I  (1,1,3;F)+(1,1,1;F)+(6,1,1;F), pseudo-real R: Sigma antisymmetric 10 x 10', V, V, 'alt', out)
    out.close()

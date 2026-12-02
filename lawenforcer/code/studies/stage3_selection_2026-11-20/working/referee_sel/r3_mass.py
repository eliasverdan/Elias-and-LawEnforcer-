# Referee check 7 (S3 item 5.5). EXPECTATION before running: the rival (4,2,3)+(4b,3,2) gets a full-rank Dirac mass
# from ONE bidoublet (1,2,2): 6x6 isospin block of rank 6 for a generic vev; I am unsure about the
# charge-conserving vev (only the two neutral components) and expect rank 6 there too.
# Method (own): invariant tensors of SU(2) in 2x3x2 from the null space of the summed generators; float ranks.
import numpy as np

def spin(d):
    j = (d - 1) / 2; m = np.array([j - k for k in range(d)])
    Jz = np.diag(m); Jp = np.zeros((d, d))
    for k in range(1, d):
        Jp[k - 1, k] = np.sqrt(j * (j + 1) - m[k] * (m[k] + 1))
    return Jz, Jp, Jp.T, m

def invariant(dims):
    ops = [spin(d) for d in dims]
    N = int(np.prod(dims)); rows = []
    for comp in (0, 1, 2):
        tot = np.zeros((N, N))
        for i, d in enumerate(dims):
            mats = [np.eye(x) for x in dims]; mats[i] = ops[i][comp]
            M = mats[0]
            for x in mats[1:]:
                M = np.kron(M, x)
            tot += M
        rows.append(tot)
    A = np.vstack(rows)
    u, s, vt = np.linalg.svd(A)
    null = vt[np.sum(s > 1e-9):]
    return null, [o[3] for o in ops]

def test(dL, dR, label):
    # psi = (4, dL[0], dR[0]), psi' = (4b, dL[1], dR[1]), Phi = (1,2,2)
    nL, mL = invariant((dL[0], dL[1], 2)); nR, mR = invariant((dR[0], dR[1], 2))
    print(label, "invariants L,R:", len(nL), len(nR))
    CL = nL[0].reshape(dL[0], dL[1], 2); CR = nR[0].reshape(dR[0], dR[1], 2)
    rng = np.random.default_rng(1)
    for kind in ("generic", "neutral"):
        v = rng.normal(size=(2, 2))
        if kind == "neutral":
            v = np.array([[0, v[0, 1]], [v[1, 0], 0]])   # T3L + T3R = 0 components
        M = np.einsum("abc,xyd,cd->axby", CL, CR, v).reshape(dL[0] * dR[0], dL[1] * dR[1])
        print("   vev", kind, " mass block", M.shape, "rank", np.linalg.matrix_rank(M, tol=1e-9))

test((2, 3), (3, 2), "(4,2,3)+(4b,3,2) with (1,2,2):")
test((2, 1), (1, 2), "control 16 = (4,2,1)+(4b,1,2) with (1,2,2):")

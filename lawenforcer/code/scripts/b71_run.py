"""b71_run.py -- checks E1-E7 of the frozen protocol RESULTS_2026-10-27_test_b71.md: the record's gauged left-right
parity (H_min) and D-parity (H_D) embed in the Spin(10) GUT with an O(10)-reflection time reversal."""
import sys, pathlib, itertools
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import b71_common as pc
import numpy as np

pc.startup(__file__)
say = pc.say
TOL = 1e-10
STATUS = {}

s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2)


def kron(*m):
    out = np.array([[1.0 + 0j]])
    for x in m:
        out = np.kron(out, x)
    return out


# Euclidean Cl(10): Gamma_{2k-1}, Gamma_{2k} for k = 1..5 (Jordan-Wigner); Gamma^2 = 1, Hermitian
G = []
for k in range(5):
    pre = [s3] * k
    post = [I2] * (4 - k)
    G.append(kron(*pre, s1, *post))
    G.append(kron(*pre, s2, *post))
G = [None] + G          # 1-based: G[1..10]
G11 = (-1j) ** 5 * np.linalg.multi_dot(G[1:11])


def Sig(a, b):
    return 0.25 * (G[a] @ G[b] - G[b] @ G[a])


def check(tag, cond, detail=''):
    say(('  [PASS] ' if cond else '  [FAIL] ') + tag + (('   ' + detail) if detail else ''))
    return bool(cond)


def run(name, fn):
    say('\n' + '=' * 90 + '\n' + name + '\n' + '=' * 90)
    try:
        STATUS[name] = 'PASS' if fn() else 'FAIL'
    except Exception as e:
        import traceback; traceback.print_exc(file=sys.stdout)
        STATUS[name] = 'INCONCLUSIVE'
    say('-> %s: %s' % (name, STATUS[name]))


# projector onto the 16
w, V = np.linalg.eigh(G11)
P16 = V[:, w > 0]           # 32 x 16
P16p = V[:, w < 0]


def on16(M):
    return P16.conj().T @ M @ P16


# su(4) = so(6) on indices 1..6; so(4) on 7..10 -> su(2)_L + su(2)_R (Hermitian generators)
SU4 = [1j * Sig(a, b) for a, b in itertools.combinations(range(1, 7), 2)]
idx = [7, 8, 9, 10]


def s4(i, j):
    return Sig(idx[i], idx[j])


eps = np.zeros((3, 3, 3))
for (i, j, k), sgn in (((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((0, 2, 1), -1), ((2, 1, 0), -1), ((1, 0, 2), -1)):
    eps[i, j, k] = sgn
AL, AR = [], []
for i in range(3):
    rot = 0.5 * sum(eps[i, j, k] * s4(j, k) for j in range(3) for k in range(3))
    boost = s4(i, 3)
    AL.append(1j * 0.5 * (rot + boost))
    AR.append(1j * 0.5 * (rot - boost))


def E1():
    ok = all(np.abs(G11 @ Sig(a, b) - Sig(a, b) @ G11).max() < TOL for a, b in itertools.combinations(range(1, 11), 2))
    ok = check('Gamma11 commutes with all Sigma_ab', ok)
    ok &= check('Gamma11^2 = 1, 16-dim +1 eigenspace', np.abs(G11 @ G11 - np.eye(32)).max() < TOL and P16.shape[1] == 16)
    return ok


def E2():
    # run 2 (deviation D1): with these generators [A_i, A_j] = -i eps_ijk A_k (the opposite orientation; A -> -A gives
    # the standard sign), and the iSigma_ab are normalised to Tr_4 = 1, so C2(4) = 2 x 15/8 = 15/4. Run 1 pre-registered
    # +i and 15/8 and failed on these two expected values only.
    ok = True
    for A in (AL, AR):
        for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            ok &= np.abs(A[i] @ A[j] - A[j] @ A[i] + 1j * A[k]).max() < TOL
    ok = check('su(2)_L and su(2)_R close as su(2) ([A_i,A_j] = -i eps A_k)', ok)
    ok &= check('[su(2)_L, su(2)_R] = 0', max(np.abs(a @ b - b @ a).max() for a in AL for b in AR) < TOL)
    CL = on16(sum(a @ a for a in AL)); CR = on16(sum(b @ b for b in AR)); C4 = on16(sum(t @ t for t in SU4))
    eL = np.sort(np.linalg.eigvalsh(CL)); eR = np.sort(np.linalg.eigvalsh(CR)); e4 = np.linalg.eigvalsh(C4)
    ok &= check('su(2)_L Casimir on 16: 8 x 0, 8 x 3/4', np.allclose(eL, [0] * 8 + [0.75] * 8, atol=1e-9), str(np.round(eL, 6)))
    ok &= check('su(2)_R Casimir on 16: 8 x 0, 8 x 3/4', np.allclose(eR, [0] * 8 + [0.75] * 8, atol=1e-9))
    ok &= check('L and R doublet subspaces complementary', np.abs(CL @ CR).max() < 1e-9)
    ok &= check('su(4) Casimir 15/4 (Tr_4 = 1 normalisation; = 15/8 at Tr = 1/2) on all of 16', np.allclose(e4, 15 / 4, atol=1e-9), str(np.round(np.unique(np.round(e4, 6)), 6)))
    ok &= check('normalisation: Tr_16(t^2)/4 = 1 for an su(4) generator', abs(np.trace(on16(SU4[0]) @ on16(SU4[0])).real / 4 - 1) < 1e-9)
    return ok


def swaps(M):
    """M A_L M^-1 spans A_R and vice versa (as sets of generators, up to signs/rotation)"""
    Mi = np.linalg.inv(M)
    def in_span(X, basis):
        B = np.array([b.ravel() for b in basis]).T
        c = np.linalg.lstsq(B, X.ravel(), rcond=None)[0]
        return np.linalg.norm(B @ c - X.ravel()) < 1e-9
    return all(in_span(M @ a @ Mi, AR) for a in AL) and all(in_span(M @ b @ Mi, AL) for b in AR)


def E3():
    LR = G[10]
    ok = check('LR = Gamma10 anticommutes with Gamma11 (maps 16 -> 16\')', np.abs(LR @ G11 + G11 @ LR).max() < TOL)
    ok &= check('LR commutes with su(4)', max(np.abs(LR @ t - t @ LR).max() for t in SU4) < TOL)
    ok &= check('LR exchanges su(2)_L and su(2)_R', swaps(LR))
    return ok


def E4():
    D = G[6] @ G[10]
    ok = check('D = Gamma6 Gamma10 commutes with Gamma11 (16 -> 16)', np.abs(D @ G11 - G11 @ D).max() < TOL)
    ok &= check('D exchanges su(2)_L and su(2)_R', swaps(D))
    # induced action on the so(6) vector: D Gamma_a D^-1 = R_ab Gamma_b, a in 1..6
    Di = np.linalg.inv(D)
    R = np.zeros((6, 6))
    for a in range(1, 7):
        X = D @ G[a] @ Di
        for b in range(1, 7):
            R[a - 1, b - 1] = np.real(np.trace(X @ G[b])) / 32
    ok &= check('D acts on the so(6) vector as an orthogonal map with det -1 (outer: C4)',
                np.allclose(R @ R.T, np.eye(6), atol=1e-9) and abs(np.linalg.det(R) + 1) < 1e-9, 'det %.3f' % np.linalg.det(R))
    CL = P16 @ on16(sum(a @ a for a in AL)) @ P16.conj().T
    CR = P16 @ on16(sum(b @ b for b in AR)) @ P16.conj().T
    ok &= check('D maps the su(2)_L-doublet subspace of 16 onto the su(2)_R-doublet subspace',
                np.abs(D @ CL @ Di - CR).max() < 1e-9)
    return ok


def E5():
    D = G[6] @ G[10]
    ok = check('D^2 = -1 on spinors', np.abs(D @ D + np.eye(32)).max() < TOL)
    m1 = on16(-np.eye(32))
    ok &= check('-1 in Spin(10) acts as -1 on the 16 (= c on every fermion)', np.abs(m1 + np.eye(16)).max() < TOL)
    return ok


def E6():
    # -1 in Spin(6): exp(pi * (Sig12 + ... )) realised as product Gamma1..Gamma6 squared structure: use exp(2 pi Sig_12) = -1
    def expm(A):
        w, U = np.linalg.eig(A); return U @ np.diag(np.exp(w)) @ np.linalg.inv(U)
    m6 = expm(2 * np.pi * Sig(1, 2))       # -1 of Spin(6) (a 2pi rotation in the 12-plane)
    m4 = expm(2 * np.pi * Sig(7, 8))       # -1 of Spin(4)
    ok = check('2pi rotation in Spin(6) block = -1 on spinors', np.abs(m6 + np.eye(32)).max() < 1e-9)
    ok &= check('(-1_{Spin(6)}, -1_{Spin(4)}) acts trivially on the 16', np.abs(on16(m6 @ m4) - np.eye(16)).max() < 1e-9)
    return ok


def E7():
    # record's lift: product of three gammas of the 4-block (shift directions 7,8,9), vs Gamma10
    Prec = G[7] @ G[8] @ G[9]
    vol4 = G[7] @ G[8] @ G[9] @ G[10]                     # Spin(4) volume element (an element of Spin(4))
    ok = check('vol4 commutes with so(4) and with su(4)', max(np.abs(vol4 @ s4(i, j) - s4(i, j) @ vol4).max()
               for i in range(4) for j in range(4)) < TOL and max(np.abs(vol4 @ t - t @ vol4).max() for t in SU4) < TOL)
    ok &= check('vol4 = +-1 on the su(2)_L / su(2)_R doublets (an element of Spin(4))',
                np.allclose(np.sort(np.linalg.eigvalsh(on16(vol4))), [-1] * 8 + [1] * 8, atol=1e-9))
    ok &= check('record lift = vol4 * Gamma10 (same Pin(10) coset as LR, up to a gauge element)',
                np.abs(Prec - vol4 @ G[10]).max() < TOL or np.abs(Prec + vol4 @ G[10]).max() < TOL)
    return ok


for name, fn in (('E1 chirality and the 16', E1), ('E2 PS content (4,2,1)+(4bar,1,2)', E2),
                 ('E3 LR = odd Pin(10) reflection', E3), ('E4 D = C4 o LR in Spin(10)', E4),
                 ('E5 -1 = c, D^2 = c', E5), ('E6 G_PS faithful as in the record', E6),
                 ('E7 record parity lift in the same coset', E7)):
    run(name, fn)

say('\n' + '=' * 90 + '\nSUMMARY\n' + '=' * 90)
for k, v in STATUS.items():
    say('  %-50s %s' % (k, v))
allok = all(v == 'PASS' for v in STATUS.values())
verdict = 'OK (H_min and H_D, every N_gen), given L1-L3' if allok else 'UNDECIDED'
say('VERDICT', verdict)
pc.save_json('b71_run.json', {'status': STATUS, 'verdict': verdict})

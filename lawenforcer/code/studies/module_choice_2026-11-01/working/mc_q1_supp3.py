"""mc_q1_supp3.py -- Test MC, sharpenings S2 and S3 (written after the referee's report; REPORT sec. 6 and 10).

S2 (referee SHOULD 2). The record fluctuates by A_PS (Reading A prop:higgs): Omega^1 = span a[D, b], a, b in pi(A_PS);
   Omega^2 = span ahat [w, bhat], w in Omega^1, ahat, bhat in J pi(A_PS) J^-1. For a generic COLOUR-INVARIANT vacuum D
   in F_SM, on each of the four type-(A) carriers, report the complex rank of the quark doublet-singlet blocks in
   Omega^1 and Omega^2, and the colour-invariant part three ways:
     (i)   colour-invariant operators in the span (whole operators), and their quark block;
     (ii)  the colour-invariant part of the span of the quark blocks alone (the referee's b'' count);
     (iii) the colour-invariant part of the physical real projection P(X) = (X + X^dag + J X J^-1 + J X^dag J^-1)/4.
   The referee's two scripts disagreed between (i) and (ii); averaging over colour commutes with the block
   projection when the span is colour-invariant, so (i) and (ii) must agree, and this resolves which is right.
S3 (referee SHOULD 3). On the CC bimodule, every grading that commutes with pi(A_SM) and pi^o(A_SM) and anticommutes
   with J (a sign for each J-pair of SM pieces; the nu_R pair, which shares its labels with its conjugate, is held at
   gamma_F's value): Y_q, and the gauge anomalies of {gamma = +1} as left-handed content.

Bimodule model as in mc_q2.py (copied, not imported). numpy only.  Run:  python mc_q1_supp3.py > mc_q1_supp3_output.txt
"""
import hashlib
import itertools
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
PROTO_SHA = '465dc1778b8e1835f04e01b323944dbba688a5a3a9b79fd74dcbde4886e733c6'
sha = hashlib.sha256((HERE.parent / 'PROTOCOL.txt').read_bytes()).hexdigest()
print('protocol sha256 =', sha, '(matches frozen value)' if sha == PROTO_SHA else 'MISMATCH')
if sha != PROTO_SHA:
    sys.exit(2)
print('source mc_q1_supp3.py sha256 =', hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())
rng = np.random.default_rng(20261103)
N = 32
EYE = np.eye(N, dtype=complex)
ATOL = 1e-8
GAPS = []


def rank_of(vecs, tag):
    A = np.asarray(vecs)
    if A.shape[0] == 0:
        return 0, None
    s = np.linalg.svd(A, compute_uv=False)
    thr = ATOL * max(1.0, s[0])
    k = int(np.sum(s > thr))
    gap = (s[k - 1] / s[k]) if 0 < k < s.size and s[k] > 0 else np.inf
    GAPS.append((tag, gap))
    return k, s


def span_basis(vecs, tag):
    A = np.asarray(vecs)
    u, s, vh = np.linalg.svd(A, full_matrices=False)
    thr = ATOL * max(1.0, s[0])
    k = int(np.sum(s > thr))
    GAPS.append((tag, (s[k - 1] / s[k]) if 0 < k < s.size and s[k] > 0 else np.inf))
    return vh[:k]


def null_space(M, tag):
    nr, nc = M.shape
    u, s, vh = np.linalg.svd(M, full_matrices=(nr < nc))
    sf = np.zeros(nc)
    sf[:s.size] = s
    thr = ATOL * max(1.0, sf.max())
    r = int(np.sum(sf > thr))
    srt = np.sort(sf)[::-1]
    GAPS.append((tag, (srt[r - 1] / srt[r]) if 0 < r < nc and srt[r] > 0 else np.inf))
    return vh[r:].conj().T


def vecR(X):
    return np.concatenate([X.real.ravel(), X.imag.ravel()])


def matR(v):
    return (v[:N * N] + 1j * v[N * N:]).reshape(N, N)


# ------------------------------------------------------------------ algebra and bimodule model (mc_q2.py)
I2c = np.eye(2, dtype=complex)
QU = [I2c, np.array([[1j, 0], [0, -1j]]), np.array([[0, 1], [-1, 0]], complex), np.array([[0, 1j], [1j, 0]])]
Z4, Z2 = np.zeros((4, 4), complex), np.zeros((2, 2), complex)


def E(n, k, l):
    M = np.zeros((n, n), complex)
    M[k, l] = 1
    return M


APS_BASIS = ([(E(4, k, l), Z2, Z2) for k in range(4) for l in range(4)]
             + [(1j * E(4, k, l), Z2, Z2) for k in range(4) for l in range(4)]
             + [(Z4, q, Z2) for q in QU] + [(Z4, Z2, q) for q in QU])


def iota(lam, q, m3):
    m = np.zeros((4, 4), complex)
    m[:3, :3] = m3
    m[3, 3] = lam
    return (m, q, np.diag([lam, np.conj(lam)]))


ASM_BASIS = ([iota(1, Z2, np.zeros((3, 3))), iota(1j, Z2, np.zeros((3, 3)))]
             + [iota(0, q, np.zeros((3, 3))) for q in QU]
             + [iota(0, Z2, E(3, k, l)) for k in range(3) for l in range(3)]
             + [iota(0, Z2, 1j * E(3, k, l)) for k in range(3) for l in range(3)])
E3 = iota(0, Z2, np.eye(3))
EH = iota(0, I2c, np.zeros((3, 3)))
DIM = {'4': 4, '4b': 4, '2L': 2, '2R': 2}


def irrep(label, a):
    m, qL, qR = a
    return {'4': m, '4b': np.conj(m), '2L': qL, '2R': qR}[label]


class Module:
    def __init__(self, orbits):
        self.pieces = []
        for (i, j, s) in orbits:
            p = len(self.pieces)
            self.pieces += [dict(i=i, j=j, s=s, partner=p + 1), dict(i=j, j=i, s=-s, partner=p)]
        off = 0
        for pc in self.pieces:
            pc['di'], pc['dj'] = DIM[pc['i']], DIM[pc['j']]
            pc['off'] = off
            off += pc['di'] * pc['dj']
        U = np.zeros((N, N))
        for pc in self.pieces:
            pp = self.pieces[pc['partner']]
            for k in range(pc['di']):
                for l in range(pc['dj']):
                    U[pp['off'] + l * pp['dj'] + k, pc['off'] + k * pc['dj'] + l] = 1.0
        self.U = U.astype(complex)
        self.gamma = np.diag(np.concatenate([np.full(pc['di'] * pc['dj'], pc['s']) for pc in self.pieces])).astype(
            complex)

    def pi(self, a):
        M = np.zeros((N, N), complex)
        for pc in self.pieces:
            o, n = pc['off'], pc['di'] * pc['dj']
            M[o:o + n, o:o + n] = np.kron(irrep(pc['i'], a), np.eye(pc['dj']))
        return M

    def Jop(self, X):
        return self.U @ np.conj(X) @ self.U.conj().T

    def opp(self, X):
        return self.Jop(X.conj().T)


def kinematic_basis(gamma, Jop):
    imgs = []
    for idx in range(2 * N * N):
        v = np.zeros(2 * N * N)
        v[idx] = 1.0
        X = matR(v)
        X = (X + X.conj().T) / 2
        if gamma is not None:
            X = (X - gamma @ X @ gamma) / 2
        X = (X + Jop(X)) / 2
        imgs.append(vecR(X))
    K = np.array(imgs)
    w, V = np.linalg.eigh((K + K.T) / 2)
    return np.array([matR(V[:, i]) for i in np.where(w > 0.5)[0]])


def first_order_space(Dbasis, alg_pi, alg_opp, tag):
    cur = Dbasis.copy()
    for i, a in enumerate(alg_pi):
        if cur.shape[0] == 0:
            break
        Da = cur @ a - a @ cur
        blocks = []
        for bo in alg_opp:
            Y = Da @ bo - bo @ Da
            blocks.append(np.concatenate([Y.real.reshape(cur.shape[0], -1), Y.imag.reshape(cur.shape[0], -1)], axis=1))
        Nc = null_space(np.concatenate(blocks, axis=1).T, f'{tag}:a{i}').real
        cur = np.einsum('km,kij->mij', Nc, cur)
    return cur


def join(P1, P2):
    return P1 + P2 - P1 @ P2


# the four type-(A) classes (canonical PS data from mc_q2_output.txt, classes #0-#3)
CARRIERS = {
    'K_F (CC, gamma_F)': [('2L', '4', -1), ('2R', '4', +1)],
    'CC bimodule, colour grading': [('2L', '4', -1), ('2R', '4', -1)],
    'Cartan bimodule, RS gamma_F': [('2L', '4', -1), ('2R', '4b', -1)],
    'Cartan carrier (Gamma)': [('2L', '4', -1), ('2R', '4b', +1)],
}

print('\nS2: A_PS fluctuations of a generic colour-invariant vacuum D in F_SM')
for name, orbits in CARRIERS.items():
    M = Module(orbits)
    asm_pi = [M.pi(x) for x in ASM_BASIS]
    asm_opp = [M.opp(p) for p in asm_pi]
    aps_pi = [M.pi(x) for x in APS_BASIS]
    aps_hat = [M.Jop(p) for p in aps_pi]                     # ahat = J a J^-1
    kin = kinematic_basis(M.gamma, M.Jop)
    F = first_order_space(kin, asm_pi, asm_opp, f'S2F:{name}')
    piE3, piEH = M.pi(E3), M.pi(EH)
    Pq, Pd = join(piE3, M.opp(piE3)), join(piEH, M.opp(piEH))
    Xq_t, Xq_s = Pq @ (EYE - Pd), Pd @ Pq                     # target = quark singlets, source = quark doublets
    # colour generators: su(3) inside M_3(C), acting by pi(X) + J pi(X) J^-1
    su3 = []
    for k in range(3):
        for l in range(3):
            for ph in (1, 1j):
                A = np.zeros((3, 3), complex)
                A[k, l] += ph
                A[l, k] -= np.conj(ph)
                if k == l and ph == 1:
                    continue
                su3.append(A - np.trace(A) / 3 * np.eye(3))
    Gc = [M.pi(iota(0, Z2, A)) + M.Jop(M.pi(iota(0, Z2, A))) for A in su3]
    # colour-invariant vacuum: the subspace of F commuting with Gc, then a generic element
    cols = [np.concatenate([vecR(D @ G - G @ D) for G in Gc]) for D in F]
    Nc = null_space(np.array(cols).T, f'S2col:{name}').real
    Fcol = np.einsum('km,kij->mij', Nc, F)
    D = np.einsum('k,kij->ij', rng.normal(size=len(Fcol)), Fcol)
    colour_ok = max(np.max(np.abs(D @ G - G @ D)) for G in Gc)
    # Omega^1 and Omega^2 (complex spans), from random elements of A_PS
    def rnd(basis):
        return sum(c * b for c, b in zip(rng.normal(size=len(basis)), basis))
    om1 = [rnd(aps_pi) @ (D @ rnd(aps_pi) - rnd(aps_pi) @ D) for _ in range(400)]
    B1 = span_basis([X.ravel() for X in om1], f'S2om1:{name}')
    om1b = [v.reshape(N, N) for v in B1]
    om2 = []
    for _ in range(1500):
        w = sum(c * x for c, x in zip(rng.normal(size=len(om1b)) + 1j * rng.normal(size=len(om1b)), om1b))
        ah, bh = rnd(aps_hat), rnd(aps_hat)
        om2.append(ah @ (w @ bh - bh @ w))
    B2 = span_basis([X.ravel() for X in om2], f'S2om2:{name}')
    om2b = [v.reshape(N, N) for v in B2]
    out = [f'  {name:30s} colour-invariant F_SM real dim {len(Fcol):2d} (|[D, colour]| {colour_ok:.1e}); '
           f'|quark block of D| {np.max(np.abs(Xq_t @ D @ Xq_s)):.1e}']
    for lab, Bm in (('Omega^1', om1b), ('Omega^2', om2b)):
        q_rank, _ = rank_of([(Xq_t @ X @ Xq_s).ravel() for X in Bm], f'S2qr:{name}:{lab}')
        # (i) colour-invariant operators in the span
        cmat = np.array([np.concatenate([(X @ G - G @ X).ravel() for G in Gc]) for X in Bm]).T
        Ninv = null_space(cmat, f'S2inv:{name}:{lab}')
        inv_ops = [sum(c * X for c, X in zip(col, Bm)) for col in Ninv.T]
        inv_q, _ = rank_of([(Xq_t @ X @ Xq_s).ravel() for X in inv_ops], f'S2invq:{name}:{lab}') if inv_ops else (0, None)
        # (ii) colour-invariant part of the span of the quark blocks alone
        QB = span_basis([(Xq_t @ X @ Xq_s).ravel() for X in Bm], f'S2qb:{name}:{lab}') if q_rank else np.zeros((0, N * N))
        if QB.shape[0]:
            qb_ops = [v.reshape(N, N) for v in QB]
            cmat2 = np.array([np.concatenate([(X @ G - G @ X).ravel() for G in Gc]) for X in qb_ops]).T
            blk_inv = null_space(cmat2, f'S2blk:{name}:{lab}').shape[1]
        else:
            blk_inv = 0
        # (iii) physical real projection, then colour-invariant part, then its quark block (real rank)
        phys = [(X + X.conj().T + M.Jop(X) + M.Jop(X.conj().T)) / 4 for X in Bm] + \
               [(1j * X + (1j * X).conj().T + M.Jop(1j * X) + M.Jop((1j * X).conj().T)) / 4 for X in Bm]
        PB = span_basis([vecR(X) for X in phys], f'S2phys:{name}:{lab}')
        pops = [matR(v) for v in PB]
        cmat3 = np.array([np.concatenate([vecR(X @ G - G @ X) for G in Gc]) for X in pops]).T
        N3 = null_space(cmat3, f'S2pinv:{name}:{lab}').real
        pinv = [sum(c * X for c, X in zip(col, pops)) for col in N3.T]
        pinv_q, _ = rank_of([vecR(Xq_t @ X @ Xq_s) for X in pinv], f'S2pinvq:{name}:{lab}') if pinv else (0, None)
        out.append(f'      {lab}: complex dim {len(Bm):4d}; quark-block complex rank {q_rank:3d}; (i) colour-invariant '
                   f'operators {len(inv_ops):3d}, their quark block rank {inv_q}; (ii) colour-invariant part of the '
                   f'quark-block span {blk_inv}; (iii) physical (real) dim {len(pops):4d}, colour-invariant '
                   f'{len(pinv):3d}, their quark block real rank {pinv_q}')
    print('\n'.join(out), flush=True)

# ------------------------------------------------------------------ S3: all A_SM-level gradings of the CC bimodule
print('\nS3: gradings of the CC bimodule that commute with A_SM and A_SM^o only (one sign per J-pair of SM pieces)')
M = Module(CARRIERS['K_F (CC, gamma_F)'])
asm_pi = [M.pi(x) for x in ASM_BASIS]
asm_opp = [M.opp(p) for p in asm_pi]
# SM pieces of the particle half: PL = (2L,4) piece -> Q_L (colour rows 0-2), L_L (row 3);
# PR = (2R,4) piece -> weak row 0 (lambda): u_R (cols 0-2), nu_R (col 3); weak row 1 (lambda bar): d_R, e_R
pc = {(p['i'], p['j']): p for p in M.pieces}


def piece_proj(key, rows, cols):
    p = pc[key]
    P = np.zeros((N, N), complex)
    for k in rows:
        for l in cols:
            idx = p['off'] + k * p['dj'] + l
            P[idx, idx] = 1
    return P


MULT = {  # particle-side projector, hypercharge, colour (3 or 1), weak dim
    'Q': (piece_proj(('2L', '4'), [0, 1], [0, 1, 2]), 1 / 6, 3, 2),
    'L': (piece_proj(('2L', '4'), [0, 1], [3]), -1 / 2, 1, 2),
    'u': (piece_proj(('2R', '4'), [0], [0, 1, 2]), 2 / 3, 3, 1),
    'd': (piece_proj(('2R', '4'), [1], [0, 1, 2]), -1 / 3, 3, 1),
    'nu': (piece_proj(('2R', '4'), [0], [3]), 0.0, 1, 1),
    'e': (piece_proj(('2R', '4'), [1], [3]), -1.0, 1, 1),
}
# check: each particle projector commutes with pi(A_SM) and pi^o(A_SM), and J maps it to its antiparticle partner
ok_mult = all(max(np.max(np.abs(P @ a - a @ P)) for a in asm_pi + asm_opp) < 1e-12 for (P, _, _, _) in MULT.values())
print('  particle-multiplet projectors commute with pi(A_SM) and pi^o(A_SM):', ok_mult)
base_sign = {'Q': -1, 'L': -1, 'u': +1, 'd': +1, 'nu': +1, 'e': +1}       # gamma on the particle pieces for gamma_F
K_all = kinematic_basis(None, M.Jop)                                    # Hermitian, J-real (no grading)
F_all = first_order_space(K_all, asm_pi, asm_opp, 'S3Fall')
print(f'  Hermitian J-real first-order D for A_SM (no grading condition): real dim {len(F_all)}')
Pq, Pd = join(M.pi(E3), M.opp(M.pi(E3))), join(M.pi(EH), M.opp(M.pi(EH)))
rows = []
for flips in itertools.product((1, -1), repeat=5):
    sgn = dict(base_sign)
    for k, f in zip(['Q', 'L', 'u', 'd', 'e'], flips):
        sgn[k] *= f
    g = np.zeros((N, N), complex)
    for k, (P, Y, c, w) in MULT.items():
        g += sgn[k] * (P - M.Jop(P))                                     # antiparticle partner gets the opposite sign
    assert np.allclose(g @ g, EYE) and np.allclose(M.Jop(g), -g)
    # odd part of F_all: D with D g = -g D
    cols = [vecR(D @ g + g @ D) for D in F_all]
    Nc = null_space(np.array(cols).T, f'S3odd:{flips}').real
    Fg = np.einsum('km,kij->mij', Nc, F_all)
    yq, _ = rank_of([vecR(Pq @ (EYE - Pd) @ D @ Pd @ Pq) for D in Fg], f'S3yq:{flips}') if len(Fg) else (0, None)
    # anomalies of {g = +1} as left-handed Weyl content: particle multiplet with sign +1 enters with (Y, R);
    # its antiparticle partner (sign -1 for it) enters when the particle sign is -1, with (-Y, conj R)
    A = dict(SU3cubed=0.0, SU3sqY=0.0, SU2sqY=0.0, Ycubed=0.0, gravY=0.0, doublets=0)
    for k, (P, Y, c, w) in MULT.items():
        s = sgn[k]
        y = Y if s > 0 else -Y
        a3 = (1 if s > 0 else -1) if c == 3 else 0                       # 3 -> +1, 3bar -> -1
        A['SU3cubed'] += a3 * w
        A['SU3sqY'] += (0.5 * w * y) if c == 3 else 0.0
        A['SU2sqY'] += (0.5 * c * y) if w == 2 else 0.0
        A['Ycubed'] += c * w * y ** 3
        A['gravY'] += c * w * y
        A['doublets'] += c if w == 2 else 0
    free = all(abs(A[x]) < 1e-12 for x in ('SU3cubed', 'SU3sqY', 'SU2sqY', 'Ycubed', 'gravY')) and A['doublets'] % 2 == 0
    std = all(f == 1 for f in flips)
    allflip = all(f == -1 for f in flips)
    rows.append((flips, len(Fg), yq, free, A, std, allflip))
for flips, nF, yq, free, A, std, allflip in rows:
    tag = ' <- gamma_F' if std else (' <- -gamma_F on all but nu_R' if allflip else '')
    print(f'  flips (Q,L,u,d,e) {str(flips):22s} dim_R F_SM {nF:3d}  Y_q {yq:2d}  anomaly-free {str(free):5s}  '
          f'SU3^3 {A["SU3cubed"]:+.2f} SU3^2Y {A["SU3sqY"]:+.3f} SU2^2Y {A["SU2sqY"]:+.3f} Y^3 {A["Ycubed"]:+.3f} '
          f'grav {A["gravY"]:+.3f}{tag}')
both = [r for r in rows if r[2] > 0 and r[3]]
print(f'  gradings with Y_q > 0 and anomaly-free: {len(both)}: {[r[0] for r in both]}')
print(f'  rank decisions {len(GAPS)}; smallest gap {min(g for _, g in GAPS):.2e}')

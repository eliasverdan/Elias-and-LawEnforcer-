"""rc4_x2_witnesses_unitarity.py -- referee check 4 (independent code; imports only ref_core, ref_arena):
  (a) X2 at D5: the Hessian forms h_54, h_1050, h_4125 on the 36-dim arena, the rank-raising complement C(zeta),
      the ANTI witness Delta = (0, -1, 1) and the D5 side (1, 1, 1), in floating point with margins;
  (b) tree-level unitarity of the witnesses: the 2 -> 2 amplitude eigenvalues in every channel (Sigma Sigma: -4 lam_R;
      Sigma Sigmabar: the crossing matrix, solved exactly from random pairs);
  (c) the bounds used for T+-: |H3(Phi)| <= 4 |Phi|^2 Q2 and the source bound |dH3(Phi0)[phi]| <= 8 sqrt10 |phi| Q2.
Output: rc4_x2_witnesses_unitarity_output.txt."""
import sys, pathlib, itertools, time
from fractions import Fraction as Fr
import numpy as np
import sympy as sp
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_core as R
import ref_arena as A

OUT = open(HERE / 'rc4_x2_witnesses_unitarity_output.txt', 'w', encoding='utf-8')


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.write(s + '\n')


RES = []


def check(name, ok, detail=''):
    RES.append((name, bool(ok)))
    say(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f'  ({detail})' if detail else ''))


T0 = time.time()
rng = np.random.default_rng(31337)
RS3 = ['54', '1050', '4125']

# ------------------------------------------------------------------------------------------------ (a) X2
# arena basis: Delta and S parts of the 36 bilinears, an independent subset
cand = []
for (i, j), b in A.Bij.items():
    cand.append(R.PD2(b))
    cand.append(R.PS2(b))
basis, M = [], np.zeros((0, R.D), complex)
for v in cand:
    vc = v[0] + 1j * v[1]
    if not np.any(vc):
        continue
    M2 = np.vstack([M, vc])
    if np.linalg.matrix_rank(M2) > M.shape[0]:
        M, basis = M2, basis + [v]
check('arena basis: 36 independent integer vectors (30 Delta, 6 S)', len(basis) == 36)
d5 = A.D5V


def Lof(x):
    return R.cadd((1, R.outer(d5, x)), (1, R.outer(x, d5)))


PL = []
for x in basis:
    pw = R.Tpowers(Lof(x), 3)
    pwf = [p[0].astype(float) + 1j * p[1].astype(float) for p in pw]
    PL.append({Rr: sum(float(c) * pwf[k] for k, c in enumerate(R.LAG_SYM2[Rr])) for Rr in RS3})
Lf = [Lof(x) for x in basis]
Lf = [l[0].astype(float) + 1j * l[1].astype(float) for l in Lf]
H = {Rr: np.array([[np.vdot(Lf[i], PL[j][Rr]) for j in range(36)] for i in range(36)]) for Rr in RS3}
for Rr in RS3:
    H[Rr] = (H[Rr] + H[Rr].conj().T) / 2
Xb = np.array([x[0] + 1j * x[1] for x in basis]).T                  # D x 36
G = Xb.conj().T @ Xb
say(f'   arena Hessians built ({time.time() - T0:.0f} s)')
Lch = np.linalg.cholesky(G)
Li = np.linalg.inv(Lch)                                              # orthonormal coordinates: y = L^H c
Hn = {Rr: Li @ H[Rr] @ Li.conj().T for Rr in RS3}
for Rr in RS3:
    ev = np.linalg.eigvalsh(Hn[Rr])
    say(f'   h_{Rr} on the arena: min eig {ev.min():.3e}, max {ev.max():.3e}, zero modes {int((abs(ev) < 1e-9 * abs(ev).max()).sum())}')
okpsd = all(np.linalg.eigvalsh(Hn[Rr]).min() > -1e-9 * np.abs(np.linalg.eigvalsh(Hn[Rr])).max() for Rr in RS3)
check('h_54, h_1050, h_4125 are positive semi-definite on the arena', okpsd)


def coords(v):
    """coordinates of a D-vector in the orthonormal arena frame."""
    c, *_ = np.linalg.lstsq(Xb, v, rcond=None)
    assert np.allclose(Xb @ c, v)
    return Lch.conj().T @ c


Qd = R.Q2(d5)
out_x2 = {}
for zn, zv in (('1', 1.0), ('sqrt2', 2 ** 0.5), ('2', 2.0)):
    Tv = []
    for j in range(8):
        b = A.Bpair(A.w1, j)
        t = (R.PD2(b)[0] + 1j * R.PD2(b)[1]) / 2 + zv * (R.PS2(b)[0] + 1j * R.PS2(b)[1]) / 2
        Tv.append(coords(t))
    Tm = np.array(Tv).T                                              # 36 x 8
    Uq, sq, _ = np.linalg.svd(Tm)
    r = int((sq > 1e-9 * sq[0]).sum())
    Cb = Uq[:, r:]                                                   # orthonormal basis of C(zeta)
    MC = {Rr: Cb.conj().T @ Hn[Rr] @ Cb for Rr in RS3}
    k0 = np.linalg.eigvalsh(sum(MC.values())).min()

    def minC(Dl):
        return np.linalg.eigvalsh(sum(Dl[i] * MC[Rr] for i, Rr in enumerate(RS3))).min()

    def ent(Dl):
        vals = []
        for k in A.ENT:
            t = Tm[:, k]
            vals.append((t.conj() @ sum(Dl[i] * Hn[Rr] for i, Rr in enumerate(RS3)) @ t).real / (t.conj() @ t).real)
        return vals
    anti, d5s = minC((0, -1, 1)), minC((1, 1, 1))
    ea, ed = ent((0, -1, 1)), ent((1, 1, 1))
    scale = max(np.abs(np.linalg.eigvalsh(MC[Rr])).max() for Rr in RS3)
    out_x2[zn] = (r, Cb.shape[1], k0, anti, d5s, ea, ed)
    say(f'   zeta = {zn}: dim T1 = {r}, dim C = {Cb.shape[1]}, min eig of sum h_R on C = {k0:.3e} (scale {scale:.2e}); '
        f'Delta = (0,-1,1): min on C = {anti:.4e}, entangling {[round(v, 4) for v in ea]}; '
        f'Delta = (1,1,1): min on C = {d5s:.4e}, entangling {[round(v, 4) for v in ed]}')
check('X2: dim C = 28 and K0 = 0 for every zeta; at Delta = (0,-1,1) the Hessian is positive definite on C and negative '
      'on the three entangling directions (eta < 0); at Delta = (1,1,1) positive on both (float, margins printed)',
      all(o[0] == 8 and o[1] == 28 and o[2] > 1e-6 and o[3] > 1e-6 and all(v < 0 for v in o[5]) and o[4] > 1e-6
          and all(v > 0 for v in o[6]) for o in out_x2.values()))
# how much of the X2 region needs lam_4125: with Delta_4125 = 0, can (Delta_54, -1, 0) be X2?
best = max(np.linalg.eigvalsh(sum(d * MCx for d, MCx in zip((a54, -1, 0), [Cb.conj().T @ Hn[Rr] @ Cb for Rr in RS3]))).min()
           for a54 in (0, 1, 10, 100, 1000))
say(f'   (zeta = 2) with Delta_4125 = 0 and Delta_1050 = -1, best min eig on C over Delta_54 in {{0,1,10,100,1000}}: {best:.3e}')
say(f'   ({time.time() - T0:.0f} s)')

# ------------------------------------------------------------------------------------------------ (b) unitarity
RS = ['54', '1050', '4125', '2772']
RPS = ['1', '45', '210', '770', '5940', '8910']
rows, rhs = [], {Rr: [] for Rr in RS}
for _ in range(9):
    s1, s2 = R.rand126(rng), R.rand126(rng)
    W1, W2 = R.outer_cj(s1, s1), R.outer_cj(s2, s2)
    kb = R.proj_bilinears(W1, R.Tpowers(W2, 5), R.LAG_PH)
    assert all(kb[r][1] == 0 for r in RPS)
    rows.append([sp.Rational(kb[r][0].numerator, kb[r][0].denominator) for r in RPS])
    V = R.cadd((1, R.outer(s1, s2)), (1, R.outer(s2, s1)))
    nb = R.proj_bilinears(V, R.Tpowers(V, 3), R.LAG_SYM2)
    for Rr in RS:
        rhs[Rr].append(-sp.Rational(nb[Rr][0].numerator, nb[Rr][0].denominator))   # -4 ||P_R sym||^2 = -<V, P_R V>
Km = sp.Matrix(rows)
check('the six ph-channel overlaps of random pairs have full rank 6 (crossing solvable)', Km.rank() == 6, f'rank {Km.rank()}')
X = {}
okx = True
for Rr in RS:
    sol = (Km.T * Km).inv() * Km.T * sp.Matrix(rhs[Rr])
    okx &= Km * sol == sp.Matrix(rhs[Rr])
    X[Rr] = {RPS[k]: sol[k] for k in range(6)}
check('crossing matrix exact on all 9 pairs (unit lam_R -> Sigma Sigmabar channel eigenvalues)', okx)
say('   crossing matrix X[R][R\'] (Sigma Sigmabar amplitude eigenvalue in channel R\' per unit lam_R):')
for Rr in RS:
    say(f'      {Rr:5s}: ' + ', '.join(f'{k}: {v}' for k, v in X[Rr].items()))
check('singlet channel: X[R][1] = -4 dim(R)/126 (analytic)', all(X[Rr]['1'] == sp.Rational(-4 * R.DIMS[Rr], 126) for Rr in RS))
wit = {'W+': (Fr(11, 10), Fr(11, 10), Fr(11, 10), Fr(1)), 'W-': (Fr(9, 10), Fr(9, 10), Fr(9, 10), Fr(1)),
       'T+-/X3 (lam_R = 1)': (1, 1, 1, 1), 'X2 ANTI (2,1,3,2)': (2, 1, 3, 2)}
bound = 8 * np.pi
for wn, lv in wit.items():
    amp = {r: float(sum(sp.Rational(Fr(l).numerator, Fr(l).denominator) * X[Rr][r] for l, Rr in zip(lv, RS))) for r in RPS}
    pp = {Rr: -4 * float(l) for l, Rr in zip(lv, RS)}
    worst = max(abs(v) for v in amp.values())
    say(f'   {wn}: Sigma Sigmabar eigenvalues {{{", ".join(f"{k}: {v:.1f}" for k, v in amp.items())}}}; '
        f'Sigma Sigma eigenvalues -4 lam_R up to {max(abs(v) for v in pp.values()):.1f}; '
        f'largest |M| / (8 pi) = {worst / bound:.1f}; rescale by <= {bound / worst:.3f} for |a0| <= 1/2')
check('the witnesses violate tree-level s-wave unitarity in the Sigma Sigmabar singlet channel (|M| > 8 pi) as stated, '
      'and every witness is restored by a uniform rescaling (signs and certificates are homogeneous)',
      all(abs(float(sum(sp.Rational(Fr(l).numerator, Fr(l).denominator) * X[Rr]['1'] for l, Rr in zip(lv, RS)))) > bound
          for lv in wit.values()))
say(f'   ({time.time() - T0:.0f} s)')

# ------------------------------------------------------------------------------------------------ (c) T+- bounds
PAIRS = [(a, b) for a in range(10) for b in range(10) if a != b]
THREES = list(itertools.combinations(range(10), 3))


def Nf(sv):
    s = np.zeros((len(PAIRS), len(THREES)), complex)
    for p, (a, b) in enumerate(PAIRS):
        for t, Mm in enumerate(THREES):
            if a in Mm or b in Mm:
                continue
            idx = [a, b] + list(Mm)
            s[p, t] = R.parity(idx) * sv[R.POS[sum(1 << i for i in idx)]]
    return (s.conj() @ s.T).reshape(10, 10, 10, 10, order='C') if False else s.conj() @ s.T


def H3b(Nm, P1, P2):
    tot = 0
    for p, (a, b) in enumerate(PAIRS):
        for q, (c, d) in enumerate(PAIRS):
            tot += 0.5 * (P1[a, c] * P2[b, d] + P2[a, c] * P1[b, d]) * Nm[p, q]
    return tot.real


worst_quart, worst_src = 0.0, 0.0
Phi0 = np.diag([1.0] * 6 + [-1.0] * 4)
for _ in range(6):
    z = R.rand126(rng)
    sv = z[0] + 1j * z[1]
    Nm = Nf(sv)
    Q = R.Q2(z)
    for _ in range(4):
        P = rng.normal(size=(10, 10)); P = P + P.T
        worst_quart = max(worst_quart, abs(H3b(Nm, P, P)) / (np.sum(P * P) * Q))
    # the source gradient: dH3(Phi0)[phi] = 2 H3(Phi0, phi); its maximum over unit symmetric phi is the norm of the
    # symmetric matrix G with G_bd = d/dphi_bd, built column by column
    Gm = np.zeros((10, 10))
    for b in range(10):
        for d in range(b, 10):
            E = np.zeros((10, 10)); E[b, d] = E[d, b] = 1.0
            val = 2 * H3b(Nm, Phi0, E)
            Gm[b, d] = Gm[d, b] = val / (2.0 if b != d else 1.0)
    worst_src = max(worst_src, np.sqrt(np.sum(Gm * Gm)) / Q)
say(f'   sampled sup |H3(Phi)| / (|Phi|^2 Q2) = {worst_quart:.3f} (bound used: 4); sampled sup |dH3(Phi0)[phi]| / (|phi| Q2) = '
    f'{worst_src:.3f} (bound used: 8 sqrt10 = {8 * 10 ** 0.5:.2f})')
check('the bounds used for the T+- certificates hold on samples (|H3| <= 4 |Phi|^2 Q2, source <= 8 sqrt10 |phi| Q2)',
      worst_quart <= 4 + 1e-9 and worst_src <= 8 * 10 ** 0.5)
say(f'\n{sum(ok for _, ok in RES)}/{len(RES)} referee checks passed; failures: {[n for n, ok in RES if not ok]}')
say(f'run time {time.time() - T0:.0f} s')
OUT.close()

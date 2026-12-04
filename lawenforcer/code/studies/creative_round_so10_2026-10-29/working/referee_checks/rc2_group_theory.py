"""rc2_group_theory.py -- referee check of the group-theory facts in the creative round (NOTE §0 item 2, §2 C/H, §3.8, §6).

Independent of cr_checks.py / cr_yukawa_144.py:
  - the 126's weights are read off the Krylov-built 126 of rc_core.py (Cartan eigenvalues), not written down;
  - tensor products are decomposed from full weight multisets by the trivial-highest-weight Brauer-Klimyk peel
    (each weight mu contributes sign(w) to the irrep w(mu+rho)-rho), with my own reflection code;
  - the 126bar/1728/4950 shares of Phi0~ (x) Sigma_b are computed from the moments <Z,Z>, <Z,CZ>, <Z,C^2 Z>
    (a Vandermonde solve), not from a Lagrange projector;
  - the decuplet annihilation and the holomorphic channel are computed in the Fock basis, and compared with Schur;
  - Sym^2(144) and Lambda^2(144) are decomposed, because a Majorana-type Yukawa psi psi Sigma needs the SYMMETRIC part.
Run from this folder with python -B.
"""
import itertools
import math
import sys
from collections import Counter
import numpy as np
import rc_core as rc

sys.dont_write_bytecode = True
OUT, CHK = [], []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


def check(name, ok, detail=''):
    CHK.append((name, bool(ok)))
    say(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f'  {detail}' if detail else ''))


RHO = np.array([4, 3, 2, 1, 0], float)
PROOTS = [np.eye(5)[i] - s * np.eye(5)[j] for i in range(5) for j in range(i + 1, 5) for s in (1, -1)]


def wdim(lam):
    lam = np.asarray(lam, float)
    return round(np.prod([np.dot(lam + RHO, r) for r in PROOTS]) / np.prod([np.dot(RHO, r) for r in PROOTS]))


def cas_L(lam):
    lam = np.asarray(lam, float)
    return float(np.dot(lam, lam + 2 * RHO))


def reflect_dominant(mu):
    """bring mu to the dominant D5 chamber (x1 >= ... >= x4 >= |x5|) by permutations and even sign changes;
    return (dominant weight, sign) or (None, 0) if mu is on a wall"""
    x = np.array(mu, float)
    sign = 1
    # make entries non-negative using sign flips in pairs (even sign changes have det +1)
    negs = [i for i in range(5) if x[i] < -1e-12]
    # bubble sort by absolute value, counting transpositions
    ax = np.abs(x)
    order = list(range(5))
    arr = list(ax)
    for i in range(5):
        for j in range(4 - i):
            if arr[j] < arr[j + 1] - 1e-12:
                arr[j], arr[j + 1] = arr[j + 1], arr[j]
                order[j], order[j + 1] = order[j + 1], order[j]
                sign = -sign
    arr = np.array(arr)
    if any(abs(arr[i] - arr[i + 1]) < 1e-12 for i in range(4)):
        return None, 0
    if len(negs) % 2 == 1:
        if arr[4] < 1e-12:
            pass                       # flip the zero entry instead: still an even sign change
        else:
            arr[4] = -arr[4]
    return arr, sign


def decompose(weights):
    """multiset of weights (list of 5-tuples, entries in Z/2) -> Counter of highest weights (as tuples of 2*lambda)"""
    acc = Counter()
    for mu in weights:
        d, s = reflect_dominant(np.array(mu, float) + RHO)
        if d is None:
            continue
        acc[tuple(np.round(2 * (d - RHO)).astype(int))] += s
    return Counter({k: v for k, v in acc.items() if v})


def name(k2):
    lam = np.array(k2, float) / 2
    return f'{wdim(lam)}(' + ','.join(f'{x:g}' for x in lam) + ')'


def show(dec):
    return ' + '.join(f'{m if m > 1 else ""}{name(k)}' for k, m in sorted(dec.items(), key=lambda t: wdim(np.array(t[0]) / 2)))


say('rc2_group_theory.py -- python', sys.version.split()[0], '-- numpy', np.__version__)
say('=' * 112)
say('1. the 126 weights from the explicit Krylov 126 (Cartan H_k = i L_{2k,2k+1})')
Hs = [1j * rc.L126[(2 * k, 2 * k + 1)] for k in range(5)]
Hmix = sum(math.sqrt(p) * H for p, H in zip((2, 3, 5, 7, 11), Hs))      # incommensurate: no weight collisions
w, U = np.linalg.eigh((Hmix + Hmix.conj().T) / 2)
W126 = []
for j in range(rc.NQ):
    u = U[:, j]
    W126.append(tuple(np.round([np.vdot(u, H @ u).real for H in Hs], 9)))
d5w = tuple(np.round([np.vdot(rc.Q.conj().T @ rc.D5, H @ (rc.Q.conj().T @ rc.D5)).real / np.vdot(rc.D5, rc.D5).real for H in Hs], 9))
say(f'    D5 weight {d5w}; number of weights {len(W126)}')
dec126 = decompose(W126)
check('the Krylov 126 decomposes as one irrep of dimension 126', len(dec126) == 1 and list(dec126.values())[0] == 1
      and wdim(np.array(list(dec126)[0]) / 2) == 126, show(dec126))
hw126 = np.array(list(dec126)[0]) / 2
say(f'    its highest weight in this convention: {hw126}')
# 54 weights (traceless symmetric of the vector)
E = np.eye(5)
W10 = [tuple(s * E[i]) for i in range(5) for s in (1, -1)]
W54 = []
for i in range(5):
    for j in range(i + 1, 5):
        for si in (1, -1):
            for sj in (1, -1):
                W54.append(tuple(si * E[i] + sj * E[j]))
    for s in (2, -2):
        W54.append(tuple(s * E[i]))
W54 += [tuple(np.zeros(5))] * 4
check('54 weights decompose to the 54 alone', show(decompose(W54)) == '54(2,0,0,0,0)', show(decompose(W54)))

say('=' * 112)
say('2. 54 x 126')
prod = [tuple(np.array(x) + np.array(y)) for x in W54 for y in W126]
dec = decompose(prod)
say('    54 x 126 = ' + show(dec))
conj126 = tuple(np.round(2 * np.array([hw126[0], hw126[1], hw126[2], hw126[3], -hw126[4]])).astype(int))
check('54 x 126 = 126bar + 1728 + 4950 (the 126 itself absent; the 126bar present once)',
      dec.get(conj126, 0) == 1 and dec.get(tuple(np.round(2 * hw126).astype(int)), 0) == 0
      and sorted(wdim(np.array(k) / 2) for k in dec) == [126, 1728, 4950])
for k in dec:
    lam = np.array(k) / 2
    say(f'    {name(k)}: C2(L) = {cas_L(lam):.0f}, C2(T) = {cas_L(lam)/2:.1f}, T(R) = {wdim(lam) * cas_L(lam) / 2 / 45:.1f}, '
        f'self-conjugate: {abs(lam[4]) < 1e-12}')

say('=' * 112)
say('3. shares of Phi0~ (x) Sigma_b in 126bar, 1728, 4950, from the moments <Z,C^k Z>, k = 0, 1, 2')
phit = np.diag([2.0] * 6 + [-3.0] * 4)          # the traceless (6,4) direction (unique up to scale)
B = rc.BLOCKS
BN = ['sextet (6,1,1)', '(15,2,2)', 'decuplet (10,3,1)', 'decuplet (10bar,1,3)']


def act(p, Z):
    Mv = rc.VGEN[p]
    out = np.einsum('ia,ajk->ijk', Mv, Z) + np.einsum('ja,iak->ijk', Mv, Z)
    out = out + np.einsum('kl,ijl->ijk', rc.L126[p], Z)
    return out


def casZ(Z):
    out = np.zeros_like(Z)
    for p in rc.PAIRS:
        out -= act(p, act(p, Z))
    return out


cvals = sorted(cas_L(np.array(k) / 2) for k in dec)        # 25, 35, 49
Vm = np.array([[c ** e for c in cvals] for e in range(3)])
shares = {}
rng = np.random.default_rng(7)
for n in BN:
    V = B[n]
    sig = V @ (rng.normal(size=V.shape[1]) + 1j * rng.normal(size=V.shape[1]))
    sig /= np.linalg.norm(sig)
    Z = np.einsum('ij,k->ijk', phit, sig).astype(complex)
    CZ = casZ(Z)
    m0 = np.vdot(Z, Z).real
    m1 = np.vdot(Z, CZ).real
    m2 = np.vdot(CZ, CZ).real
    s = np.linalg.solve(Vm, np.array([1.0, m1 / m0, m2 / m0]))
    shares[n] = dict(zip(cvals, s))
    # residual: C^3 moment predicted vs actual
    m3 = np.vdot(CZ, casZ(CZ)).real / m0
    ok = abs(m3 - sum(si * c ** 3 for si, c in zip(s, cvals))) < 1e-6 * m3
    check(f'shares on {n}: 126bar {s[0]:.4f}, 1728 {s[1]:.4f}, 4950 {s[2]:.4f} (C^3 moment consistent)', ok and all(s > -1e-9))
CX = {'sextet (6,1,1)': 10, '(15,2,2)': 7, 'decuplet (10,3,1)': 6, 'decuplet (10bar,1,3)': 6}
check('note H2 shares reproduced: 126bar (1/9, 1/36, 0), 1728 (2/21, 5/21, 6/21), 4950 (50/63, 185/252, 5/7)',
      all(abs(shares[n][c] - v) < 1e-9 for n, vals in
          [('sextet (6,1,1)', (1 / 9, 2 / 21, 50 / 63)), ('(15,2,2)', (1 / 36, 5 / 21, 185 / 252)),
           ('decuplet (10,3,1)', (0, 6 / 21, 5 / 7)), ('decuplet (10bar,1,3)', (0, 6 / 21, 5 / 7))]
          for c, v in zip(cvals, vals)))
check('every channel share is affine in C_X: 126bar = (C_X-6)/36, 1728 = (12-C_X)/21, 4950 = (150+5C_X)/252',
      all(abs(shares[n][25] - (CX[n] - 6) / 36) < 1e-9 and abs(shares[n][35] - (12 - CX[n]) / 21) < 1e-9
          and abs(shares[n][49] - (150 + 5 * CX[n]) / 252) < 1e-9 for n in BN))
say('    => every Phi~^2 |Sigma|^2 effect is (universal) + (one number) x C_X: the "770 channel" is one parameter, and the')
say('       (15,2,2) always sits between the sextet and the decuplets ((15,2,2)-Delta gap = 1/4 of the S-Delta gap)')
say('    1728 exchange as an equivalent g4 (SO10S normalisation, ||Phi0~||^2 = 2.4 (a+b)^2): g4 = (2.4/21)|y|^2/M^2 = '
    f'{2.4/21:.4f} |y|^2/M^2')

say('=' * 112)
say('4. the decuplet annihilation and the holomorphic channel (Fock basis), against Schur')
phis = np.array([2.0] * 6 + [-3.0] * 4)
Dphi = sum(phis[j] * rc.number_op(j) for j in range(10))           # derivation action of diag(phi) on Lambda^5
Pperp = np.eye(rc.DIM) - rc.Q @ rc.Q.conj().T
for n in BN:
    V = rc.Q @ B[n]                                                  # block basis in Lambda^5 coordinates
    W = Dphi @ V
    in126 = np.linalg.norm(rc.Q.conj().T @ W)
    out = np.linalg.norm(Pperp @ W)
    hol = np.linalg.svd(V.T @ Dphi @ V, compute_uv=False)            # holomorphic bilinear u^T D_Phi v on the block
    say(f'    {n:22s}: |126 part| {in126:.2e}, |126bar part| {out:8.4f}, holomorphic singular values max {hol.max():.4f}')
    if 'decuplet' in n:
        check(f'{n}: annihilated into the 126bar and no holomorphic mass', out < 1e-9 and hol.max() < 1e-9)
    else:
        check(f'{n}: the traceless vev maps it into the 126bar only (126 part zero)', in126 < 1e-9 and out > 1e-6)
say('    Schur: 126bar = (6,1,1)+(10bar,3,1)+(10,1,3)+(15,2,2) contains neither decuplet of the 126, and no PS singlet is')
say('    in (10,3,1)x(10,3,1) or (10bar,1,3)x(10bar,1,3) or (10,3,1)x(10bar,1,3): ANY PS-singlet 126->126bar map or')
say('    holomorphic bilinear kills the decuplets. The lemma is true and follows from PS group theory alone.')

say('=' * 112)
say('5. the 144: Yukawa content, including the symmetric part needed for psi psi Sigma')
S16 = [tuple(np.array(s) / 2) for s in itertools.product((1, -1), repeat=5) if sum(1 for x in s if x < 0) % 2 == 0]
S16b = [tuple(np.array(s) / 2) for s in itertools.product((1, -1), repeat=5) if sum(1 for x in s if x < 0) % 2 == 1]
c144 = Counter(tuple(np.array(v) + np.array(s)) for v in W10 for s in S16)
for s in S16b:
    c144[s] -= 1
W144 = [k for k, m in c144.items() for _ in range(m)]
check('144 weights: 10 x 16 - 16bar is one irrep of dimension 144', show(decompose(W144)).startswith('144(') and len(W144) == 144,
      show(decompose(W144)))
W144b = [tuple(-np.array(x)) for x in W144]
sym = [tuple(np.array(W144[i]) + np.array(W144[j])) for i in range(144) for j in range(i, 144)]
alt = [tuple(np.array(W144[i]) + np.array(W144[j])) for i in range(144) for j in range(i + 1, 144)]
dsym, dalt = decompose(sym), decompose(alt)
say('    Sym^2(144) = ' + show(dsym))
say('    Lam^2(144) = ' + show(dalt))
k126 = tuple(np.round(2 * hw126).astype(int))
k126b = conj126
say(f'    (in this convention the 126 of rc_core has highest weight {hw126}; 16 x 16 contains '
    f'{"it" if decompose([tuple(np.array(x)+np.array(y)) for x in S16 for y in S16]).get(k126,0) else "its conjugate"})')
check('Sym^2(144) contains both the 126 and the 126bar (so psi psi Sigma and psi psi Sigma* both exist)',
      dsym.get(k126, 0) >= 1 and dsym.get(k126b, 0) >= 1,
      f'Sym2: 126 x{dsym.get(k126,0)}, 126bar x{dsym.get(k126b,0)}; Lam2: 126 x{dalt.get(k126,0)}, 126bar x{dalt.get(k126b,0)}')
d144x144b = decompose([tuple(np.array(x) + np.array(y)) for x in W144 for y in W144b])
check('144 x 144bar contains 1, 54 and 770 once each (Dirac mass, 54 Yukawa, and the 770 the box feeds)',
      d144x144b.get((0, 0, 0, 0, 0), 0) == 1 and d144x144b.get((4, 0, 0, 0, 0), 0) == 1 and d144x144b.get((4, 4, 0, 0, 0), 0) == 1)
for lab, ws in (('16 x 144', S16), ('16bar x 144', S16b)):
    dd = decompose([tuple(np.array(x) + np.array(y)) for x in ws for y in W144])
    say(f'    {lab} = ' + show(dd))

say('=' * 112)
say('6. Landau poles (one loop, 1/alpha_U = 37.3 at M_X = 1.35e15, b = -34/3 below the extra field)')
aU, MX, MPl = 1 / 37.3, 1.35e15, 2.435e18


def landau(M, db):
    """extra field of mass M >= M_X adding db to b (matter adds); returns the pole scale"""
    inv = 37.3 + (34 / 3) / (2 * math.pi) * math.log(M / MX)
    b = -34 / 3 + db
    return M * math.exp(2 * math.pi * inv / b) if b > 0 else float('inf')


T1728 = 672
for lab, db in (('complex 1728 scalar', T1728 / 3), ('real 1728 scalar', T1728 / 6), ('vector-like 144+144bar', 4 / 3 * 34),
                ('one Weyl 144', 2 / 3 * 34)):
    at_mx = landau(MX, db)
    say(f'    {lab:24s}: at M_X the pole is at {at_mx:.3e} GeV (ln = {math.log(at_mx/MX):.2f})')
for lab, db in (('complex 1728', T1728 / 3), ('real 1728', T1728 / 6)):
    lo, hi = MX, MPl
    for _ in range(80):
        mid = math.sqrt(lo * hi)
        if landau(mid, db) > MPl:
            hi = mid
        else:
            lo = mid
    inv_pl = lambda M: (37.3 + (34 / 3) / (2 * math.pi) * math.log(M / MX)) - (-34 / 3 + db) / (2 * math.pi) * math.log(MPl / M)
    say(f'    {lab}: pole above Mbar_Pl iff M > {hi:.2e} GeV = {hi/MPl:.3f} Mbar_Pl; at M = Mbar_Pl/2, 1/alpha(Mbar_Pl) = '
        f'{inv_pl(MPl/2):.1f}; at M = Mbar_Pl/10, {inv_pl(MPl/10):.1f}')
check('a complex 1728 at M >= 0.5 Mbar_Pl keeps 1/alpha > 20 up to Mbar_Pl (the 1728 kill assumes M_1728 = M_X)',
      (37.3 + (34 / 3) / (2 * math.pi) * math.log(MPl / 2 / MX)) - (-34 / 3 + T1728 / 3) / (2 * math.pi) * math.log(2) > 20)
say('    needed coupling: g4(1728) = 0.114 |y|^2/M^2 must exceed |g4_X| = 0.033 (leading log, Mbar_Pl boundary) -> |y| > 0.54 M')

say('=' * 112)
say('7. Weyl dimensions and indices quoted in the note')
for lam, d in (((2, 1, 1, 1, 0), 1728), ((3, 1, 1, 1, 1), 4950), ((2, 2, 0, 0, 0), 770), ((1.5, .5, .5, .5, .5), 144),
               ((1, 1, 1, 1, 1), 126), ((2, 0, 0, 0, 0), 54)):
    lam = np.array(lam, float)
    say(f'    {lam}: dim {wdim(lam)} (expected {d}), T(R) = {wdim(lam) * cas_L(lam) / 2 / 45:g}')
check('T(144) = 34, T(126) = 35, T(54) = 12, T(1728) = 672', [round(wdim(np.array(l, float)) * cas_L(np.array(l, float)) / 90)
      for l in ((1.5, .5, .5, .5, .5), (1, 1, 1, 1, 1), (2, 0, 0, 0, 0), (2, 1, 1, 1, 0))] == [34, 35, 12, 672])

say('=' * 112)
npass = sum(1 for _, ok in CHK if ok)
say(f'checks: {npass}/{len(CHK)} pass')
with open('rc2_group_theory_output.txt', 'w', encoding='utf-8') as fh:
    fh.write('\n'.join(OUT) + '\n')

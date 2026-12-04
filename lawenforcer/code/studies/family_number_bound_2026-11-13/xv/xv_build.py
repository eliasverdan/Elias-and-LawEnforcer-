# Check XV, step 1: build the X-charged Pati-Salam quartics of Delta_R (R), Delta_L (L), Sigma (S), Phi (P) explicitly.
# Own enumeration of complete index contractions (delta, SU(2) epsilon, SU(4) epsilon_4), numerical rank per field type,
# gauge-invariance check on random group elements, dense coefficient tensors in the record's complex coordinates z.
# Field tensors and coordinates are W1's (N/gauge_loop_so77_2026-11-05/w1/fields.py, imported read-only):
#   R[i,a,j,b], L[i,al,j,be] (8x8 symmetric, decuplet), S[i,j,al,a] (colour up, colour down, L up, R down), P[al,a].
# Real canonical coordinates phi, z = (x + i y)/sqrt2; the record's sphere is |phi| = 1, i.e. sum |z|^2 = 1/2.
import sys, pathlib, itertools, string, pickle, math, functools
import numpy as np
print = functools.partial(print, flush=True)
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
W1DIR = HERE.parents[1] / 'gauge_loop_so77_2026-11-05' / 'w1'
sys.path.insert(0, str(W1DIR)); sys.path.insert(0, str(W1DIR.parent / 'phase0'))
from fields import Content                                          # noqa: E402

IDX = {'R': [('c', 1), ('r', 1), ('c', 1), ('r', 1)],
       'L': [('c', 1), ('l', 1), ('c', 1), ('l', 1)],
       'P': [('l', 1), ('r', -1)],
       'S': [('c', 1), ('c', -1), ('l', 1), ('r', -1)]}
E2 = np.array([[0.0, 1.0], [-1.0, 0.0]])
E4 = np.zeros((4, 4, 4, 4))
for p in itertools.permutations(range(4)):
    s = 1
    for i in range(4):
        for j in range(i + 1, 4):
            if p[i] > p[j]: s = -s
    E4[p] = s

def su2_matchings(items):
    """items: list of (label, variance). pairs: delta if opposite variance, epsilon if equal."""
    if not items:
        yield []; return
    first, rest = items[0], items[1:]
    for k, other in enumerate(rest):
        kind = 'd' if first[1] != other[1] else 'e'
        for m in su2_matchings(rest[:k] + rest[k + 1:]):
            yield [((first[0], other[0]), kind)] + m

def su4_matchings(items):
    """delta pairs (opposite variance) or epsilon_4 on four indices of equal variance."""
    if not items:
        yield []; return
    first, rest = items[0], items[1:]
    for k, other in enumerate(rest):
        if first[1] != other[1]:
            for m in su4_matchings(rest[:k] + rest[k + 1:]):
                yield [((first[0], other[0]), 'd')] + m
    same = [k for k, o in enumerate(rest) if o[1] == first[1]]
    for trio in itertools.combinations(same, 3):
        rem = [o for k, o in enumerate(rest) if k not in trio]
        for m in su4_matchings(rem):
            yield [((first[0],) + tuple(rest[k][0] for k in trio), 'E')] + m

def patterns_for(slots):
    by = {'c': [], 'l': [], 'r': []}
    for s, (f, cj) in enumerate(slots):
        for p, (t, v) in enumerate(IDX[f]):
            by[t].append(((s, p), -v if cj else v))
    per = [list(su4_matchings(by['c'])), list(su2_matchings(by['l'])), list(su2_matchings(by['r']))]
    out = []
    for combo in itertools.product(*per):
        letters = iter(string.ascii_letters.replace('z', '').replace('Z', '')); lab = {}; extra = []
        for grp in combo:
            for (idx, kind) in grp:
                if kind == 'd':
                    L = next(letters); lab[idx[0]] = L; lab[idx[1]] = L
                else:
                    Ls = [next(letters) for _ in idx]
                    for i, L in zip(idx, Ls): lab[i] = L
                    extra.append((''.join(Ls), kind))
        subs = [''.join(lab[(s, p)] for p in range(len(IDX[f]))) for s, (f, cj) in enumerate(slots)]
        out.append((subs, extra))
    return out

def absorb(subs, extra, ops):
    """contract every SU(2) epsilon into the operand that carries its second index (fast einsum: only eps_4 stay)."""
    subs = list(subs); ops = list(ops); rest = []
    for e, k in extra:
        if k != 'e':
            rest.append(e); continue
        i, j = e
        s = next(n for n, x in enumerate(subs) if j in x); ax = ops[s].ndim - len(subs[s]) + subs[s].index(j)
        ops[s] = np.moveaxis(np.tensordot(ops[s], E2, axes=([ax], [1])), -1, ax)      # sum_j op[..j..] E2[i,j]
        subs[s] = subs[s].replace(j, i)
    return subs, rest, ops

def ev(pat, ops):
    """ops: list of arrays with a leading batch axis; returns batch of complex values."""
    subs, rest, ops = absorb(pat[0], pat[1], ops)
    spec = ','.join(['z' + s for s in subs] + rest) + '->z'
    return np.einsum(spec, *ops, *[E4 for _ in rest], optimize=('greedy', 2 ** 27))

TYPES = {  # name: slots (field, conj);  X = 2 per Delta
    'R^4': [('R', 0)] * 4, 'R^2L^2': [('R', 0), ('R', 0), ('L', 0), ('L', 0)], 'L^4': [('L', 0)] * 4,
    'R^2S^2': [('R', 0), ('R', 0), ('S', 0), ('S', 0)], 'R^2SS*': [('R', 0), ('R', 0), ('S', 0), ('S', 1)],
    'R^2S*^2': [('R', 0), ('R', 0), ('S', 1), ('S', 1)],
    'L^2S^2': [('L', 0), ('L', 0), ('S', 0), ('S', 0)], 'L^2SS*': [('L', 0), ('L', 0), ('S', 0), ('S', 1)],
    'L^2S*^2': [('L', 0), ('L', 0), ('S', 1), ('S', 1)],
    'RLS^2': [('R', 0), ('L', 0), ('S', 0), ('S', 0)], 'RLSS*': [('R', 0), ('L', 0), ('S', 0), ('S', 1)],
    'RLS*^2': [('R', 0), ('L', 0), ('S', 1), ('S', 1)],
    # controls: types that must have NO invariant (X = 4 with Phi; X = 2, 6)
    'ctl R^2P^2': [('R', 0), ('R', 0), ('P', 0), ('P', 0)], 'ctl R^2PP*': [('R', 0), ('R', 0), ('P', 0), ('P', 1)],
    'ctl R^2SP': [('R', 0), ('R', 0), ('S', 0), ('P', 0)], 'ctl R^2SP*': [('R', 0), ('R', 0), ('S', 0), ('P', 1)],
    'ctl RLSP': [('R', 0), ('L', 0), ('S', 0), ('P', 0)], 'ctl RLPP': [('R', 0), ('L', 0), ('P', 0), ('P', 0)],
    'ctl RLPP*': [('R', 0), ('L', 0), ('P', 0), ('P', 1)], 'ctl RLS*P': [('R', 0), ('L', 0), ('S', 1), ('P', 0)],
    'ctl R^3L': [('R', 0), ('R', 0), ('R', 0), ('L', 0)], 'ctl R^3R*': [('R', 0), ('R', 0), ('R', 0), ('R', 1)],
    # positive control: X-neutral types with known counts in W1's basis (R^2R*^2: 5 real = 5 complex-rank here)
    'ctl+ R^2R*^2': [('R', 0), ('R', 0), ('R', 1), ('R', 1)],
}

def rand_su(n, rng):
    H = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); H = H + H.conj().T; H -= np.trace(H) / n * np.eye(n)
    w, v = np.linalg.eigh(H)
    return (v * np.exp(1j * w)) @ v.conj().T

def act(F, name, U4, UL, UR):
    if name == 'R':
        return np.einsum('ij,ab,jbkc,lk,dc->iald', U4, UR, F, U4, UR)
    if name == 'L':
        return np.einsum('ij,ab,jbkc,lk,dc->iald', U4, UL, F, U4, UL)
    if name == 'P':
        return np.einsum('ab,bc,dc->ad', UL, F, UR.conj())
    if name == 'S':
        return np.einsum('ij,jkbc,lk,ab,dc->ilad', U4, F, U4.conj(), UL, UR.conj())

if __name__ == '__main__':
    rng = np.random.default_rng(20261113)
    C = Content(with_sigma=True)
    # the group action used here must be the record's: check against its generators (first order)
    phi = rng.normal(size=C.n); worst = 0.0
    for A in range(21):
        T = np.zeros((4, 4), complex) if A >= 15 else None
        from fields import SU4, SU2
        G4 = SU4[A] if A < 15 else np.zeros((4, 4)); GL = SU2[A - 15] if 15 <= A < 18 else np.zeros((2, 2))
        GR = SU2[A - 18] if A >= 18 else np.zeros((2, 2)); h = 1e-6
        U4 = np.eye(4) + 1j * h * G4; UL = np.eye(2) + 1j * h * GL; UR = np.eye(2) + 1j * h * GR
        phi2 = C.assemble({f: act(C.tensor(phi, f), f, U4, UL, UR) for f in 'RLPS'})
        worst = max(worst, np.abs((phi2 - phi) / h - C.t[A] @ phi).max())
    print('group action here vs the record generators C.t (first order, 21 generators, all four fields): max dev %.1e' % worst)
    npts = 14
    pts = [rng.normal(size=C.n) for _ in range(npts)]
    st = {}
    for f in 'RLPS':
        T = np.array([C.tensor(p, f) for p in pts]); st[(f, 0)] = T; st[(f, 1)] = T.conj()
    U4, UL, UR = rand_su(4, rng), rand_su(2, rng), rand_su(2, rng)
    stg = {}
    for f in 'RLPS':
        T = np.array([act(C.tensor(p, f), f, U4, UL, UR) for p in pts]); stg[(f, 0)] = T; stg[(f, 1)] = T.conj()
    basis = {}
    print('\nTYPE          patterns  nonzero  complex rank   max rel. change under a random SU(4)xSU(2)LxSU(2)R element')
    tot = {'8': 0, '4': 0}
    for name, slots in TYPES.items():
        pats = patterns_for(slots)
        if not pats:
            print('%-13s %7d  %7d  %5d' % (name, 0, 0, 0)); continue
        V = np.array([ev(p, [st[s] for s in slots]) for p in pats])
        Vg = np.array([ev(p, [stg[s] for s in slots]) for p in pats])
        nrm = np.linalg.norm(V, axis=1); ok = nrm > 1e-8        # absolute: non-zero patterns have norm O(1-100) here
        if not ok.any():
            print('%-13s %7d  %7d  %5d          (largest pattern norm %.1e: every contraction vanishes)' % (name, len(pats), 0, 0, nrm.max())); continue
        inv = np.abs(Vg[ok] - V[ok]).max() / np.abs(V[ok]).max()
        Vn = V[ok] / nrm[ok, None]
        sv = np.linalg.svd(Vn, compute_uv=False); rank = int((sv > 1e-9 * sv[0]).sum())
        print('%-13s %7d  %7d  %5d          %.1e    (singular values %s)' % (name, len(pats), int(ok.sum()), rank, inv,
              ' '.join('%.2e' % x for x in sv[:rank + 1])))
        if name.startswith('ctl'):
            continue
        # greedy choice of 'rank' independent patterns (largest residual first)
        idx = np.nonzero(ok)[0]; chosen = []; Q = np.zeros((0, npts), complex)
        for _ in range(rank):
            Rr = Vn - (Vn @ Q.conj().T) @ Q if len(Q) else Vn
            k = int(np.argmax(np.linalg.norm(Rr, axis=1))); chosen.append(int(idx[k]))
            q = Rr[k] / np.linalg.norm(Rr[k]); Q = np.vstack([Q, q])
        basis[name] = [(slots, pats[k]) for k in chosen]
        tot['8' if name in ('R^4', 'R^2L^2', 'L^4') else '4'] += rank
    print('\nCOUNT: X = +8 invariants %d (record: 3);  X = +4 invariants %d (record: 16).  With conjugates: %d (record: 38).'
          % (tot['8'], tot['4'], 2 * (tot['8'] + tot['4'])))
    # dense tensors in z coordinates: I = sum T[k,l,m,n] u1_k u2_l u3_m u4_n, u = z or conj z of the slot's field
    dense = {}
    for name, lst in basis.items():
        for j, (slots, pat) in enumerate(lst):
            subs, extra = pat
            ops = [(C.basis[f].conj() if cj else C.basis[f]) for f, cj in slots]
            subs2, rest, ops = absorb(subs, extra, ops)
            spec = ','.join([ch + s for ch, s in zip('WXYZ', subs2)] + rest) + '->WXYZ'
            T = np.einsum(spec, *ops, *[E4 for _ in rest], optimize=('greedy', 2 ** 27))
            # symmetrise over identical slots
            if slots[0] == slots[1]: T = 0.5 * (T + T.transpose(1, 0, 2, 3))
            if slots[2] == slots[3]: T = 0.5 * (T + T.transpose(0, 1, 3, 2))
            if len(set(slots)) == 1:
                T = sum(T.transpose(p) for p in itertools.permutations(range(4))) / 24
            key = name + ('' if len(lst) == 1 else '#%d' % (j + 1))
            dense[key] = (slots, T)
            # check dense tensor against the einsum pattern at the sample points
            z = {f: np.array([C.z(p, f) for p in pts]) for f in 'RLPS'}
            u = [z[f].conj() if cj else z[f] for f, cj in slots]
            v = np.einsum('klmn,zk,zl,zm,zn->z', T, *u, optimize=('greedy', 2 ** 27))
            v0 = ev(pat, [st[s] for s in slots])
            print('   dense %-10s spec %s  eps: %s   dense-vs-pattern %.1e' % (key, ','.join(subs),
                  ' '.join(e + ':' + k for e, k in extra), np.abs(v - v0).max() / np.abs(v0).max()))
    pickle.dump(dense, open(HERE / 'xv_dense.pkl', 'wb'))
    print('saved xv_dense.pkl with %d complex invariants' % len(dense))

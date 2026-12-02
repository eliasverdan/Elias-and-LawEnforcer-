"""Enumerate PS-invariant quartic contractions of the W1 fields and select a real basis by numerical rank.

A pattern is a complete contraction of four slot tensors (field or conjugate) using delta between a covariant and a
contravariant index of the same group and, for SU(2) only, epsilon between two indices of equal variance.
Each pattern gives a complex quartic F(phi); its real and imaginary parts are candidate real invariants.
Values, gradients and Hessians are computed exactly by einsum with derivative tensors in one or two slots.
"""
import itertools, string, pickle, sys
import numpy as np
from fields import Content

IDX = {'R': [('c', 1), ('r', 1), ('c', 1), ('r', 1)],
       'L': [('c', 1), ('l', 1), ('c', 1), ('l', 1)],
       'P': [('l', 1), ('r', -1)],
       'S': [('c', 1), ('c', -1), ('l', 1), ('r', -1)]}
XCH = {'R': 1, 'L': 1, 'P': 0, 'S': 0}
EPS = np.array([[0.0, 1.0], [-1.0, 0.0]])

def slot_indices(field, conj):
    return [(t, -v if conj else v) for (t, v) in IDX[field]]

def matchings(items, allow_eps):
    """perfect matchings of items = list of (label, variance); delta pairs need opposite variance;
    eps pairs (same variance) allowed if allow_eps. Yields list of (i, j, kind)."""
    if not items:
        yield []
        return
    first = items[0]; rest = items[1:]
    for k, other in enumerate(rest):
        if first[1] != other[1]:
            kind = 'd'
        elif allow_eps:
            kind = 'e'
        else:
            continue
        remaining = rest[:k] + rest[k + 1:]
        for m in matchings(remaining, allow_eps):
            yield [(first[0], other[0], kind)] + m

def patterns_for(slots):
    """slots: list of (field, conj). Returns list of einsum specs: (subscripts, list of operand kinds)."""
    allidx = []   # (slot, pos, type, var)
    for s, (f, cj) in enumerate(slots):
        for p, (t, v) in enumerate(slot_indices(f, cj)):
            allidx.append((s, p, t, v))
    by_type = {}
    for a in allidx:
        by_type.setdefault(a[2], []).append(a)
    per_type = []
    for t, lst in by_type.items():
        items = [((a[0], a[1]), a[3]) for a in lst]
        if len(items) % 2:
            return []
        if t == 'c' and sum(v for _, v in items) != 0:
            return []
        per_type.append(list(matchings(items, allow_eps=(t != 'c'))))
    out = []
    for combo in itertools.product(*per_type):
        letters = iter(string.ascii_letters)
        lab = {}; eps_ops = []
        for pairs in combo:
            for (a, b, kind) in pairs:
                if kind == 'd':
                    L = next(letters); lab[a] = L; lab[b] = L
                else:
                    L1 = next(letters); L2 = next(letters); lab[a] = L1; lab[b] = L2; eps_ops.append(L1 + L2)
        subs = []
        for s, (f, cj) in enumerate(slots):
            subs.append(''.join(lab[(s, p)] for p in range(len(IDX[f]))))
        spec = ','.join(subs + eps_ops) + '->'
        out.append((spec, len(eps_ops)))
    return out

def types_list(fields):
    syms = []
    for f in fields:
        syms += [(f, False), (f, True)]
    out = []
    for combo in itertools.combinations_with_replacement(range(len(syms)), 4):
        slots = [syms[i] for i in combo]
        x = sum((XCH[f] * (-1 if cj else 1)) for f, cj in slots)
        if x != 0:
            continue
        out.append(slots)
    return out

class Invariant:
    """real invariant = sum_j coef_j * part_j( einsum(spec_j, slots_j) )"""
    def __init__(self, terms):
        self.terms = terms   # list of (slots, spec, neps, part('re'/'im'), coef)

def eval_pattern(content, phi, slots, spec, neps):
    ops = [content.tensor(phi, f).conj() if cj else content.tensor(phi, f) for f, cj in slots] + [EPS] * neps
    return np.einsum(spec, *ops, optimize=True)

def batch_spec(spec, nslots):
    lhs, rhs = spec.split('->')
    parts = lhs.split(',')
    parts = ['...' + p if k < nslots else p for k, p in enumerate(parts)]
    return ','.join(parts) + '->...' + rhs

def eval_pattern_batch(stacks, slots, spec, neps):
    """stacks[(f, conj)] = array (npts, *shape)"""
    ops = [stacks[(f, cj)] for f, cj in slots] + [EPS] * neps
    return np.einsum(batch_spec(spec, len(slots)), *ops, optimize='greedy')

def build_basis(content, fields, npts=None, seed=1, tol=1e-9, verbose=True):
    rng = np.random.default_rng(seed)
    cand = []   # (slots, spec, neps, part)
    tlist = types_list(fields)
    for slots in tlist:
        pats = patterns_for(slots)
        for spec, neps in pats:
            cand.append((tuple(slots), spec, neps))
    if verbose:
        print(f'{len(tlist)} X-neutral types, {len(cand)} contraction patterns')
    npts = npts or 80
    pts = [rng.normal(size=content.n) for _ in range(npts)]
    stacks = {}
    for f in fields:
        T = np.array([content.tensor(p, f) for p in pts])
        stacks[(f, False)] = T; stacks[(f, True)] = T.conj()
    import scipy.linalg as sla
    basis = []
    vals_all = []
    Vtype = {}
    gmax = 0.0
    for slots in tlist:
        pats = [c for c in cand if c[0] == tuple(slots)]
        if not pats:
            continue
        V = np.array([eval_pattern_batch(stacks, c[0], c[1], c[2]) for c in pats])  # npat x npts
        Vtype[tuple(slots)] = (pats, V)
        gmax = max(gmax, np.abs(V).max())
    for slots in tlist:
        if tuple(slots) not in Vtype:
            continue
        pats, V = Vtype[tuple(slots)]
        R = np.concatenate([V.real, V.imag], axis=0)
        meta = [(c, 're') for c in pats] + [(c, 'im') for c in pats]
        nrm = np.linalg.norm(R, axis=1)
        ok = nrm > 1e-9 * gmax
        if not ok.any():
            continue
        Rn = R[ok] / nrm[ok, None]
        meta = [m for m, o in zip(meta, ok) if o]
        q, r, piv = sla.qr(Rn.T, pivoting=True, mode='economic')
        d = np.abs(np.diag(r))
        rank = int((d > tol * d[0]).sum())
        for i in piv[:rank]:
            c, part = meta[i]
            basis.append((c[0], c[1], c[2], part))
            v = eval_pattern_batch(stacks, c[0], c[1], c[2])
            vals_all.append(v)
        if verbose:
            print(f'  type {"".join(f + ("~" if cj else "") for f, cj in slots):10s}: {len(pats):5d} patterns -> rank {rank}', flush=True)
    # global rank check (conjugate types give the same span)
    V = np.array([v.real if b[3] == 're' else v.imag for v, b in zip(vals_all, basis)])
    s = np.linalg.svd(V / np.linalg.norm(V, axis=1, keepdims=True), compute_uv=False)
    grank = int((s > tol * s[0]).sum())
    if verbose:
        print(f'total selected {len(basis)}, global rank {grank}')
    # remove globally dependent ones (from conjugate-type duplicates)
    if grank < len(basis):
        import scipy.linalg as sla
        Vn = V / np.linalg.norm(V, axis=1, keepdims=True)
        q, r, piv = sla.qr(Vn.T, pivoting=True, mode='economic')
        keep = sorted(piv[:grank])
        basis = [basis[i] for i in keep]
    return basis

if __name__ == '__main__':
    import json
    sys.stdout.reconfigure(encoding='utf-8')
    withS = '--sigma' in sys.argv
    C = Content(with_sigma=withS)
    fields = ['R', 'L', 'P'] + (['S'] if withS else [])
    basis = build_basis(C, fields)
    fn = 'basis_sigma.pkl' if withS else 'basis.pkl'
    pickle.dump(basis, open(fn, 'wb'))
    print('saved', fn, len(basis))

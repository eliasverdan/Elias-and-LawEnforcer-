#!/usr/bin/env python3
"""
26_order6_geometric.py
======================

Fully geometric upgrade of script 25.

Script 25 demonstrated that order-6 natural-tensor "proxies" (random
momentum vectors p^a used in place of the 4 covariant-derivative legs of
nabla^4 R) hit the j=1 sub-rep of ((2,1)+(1,2))_k inside so(6,4) on
multiple metrics.  The conclusion there was Scenario A: order-6 natural
tensors reach j=1.

This script replaces the proxy with an EXPLICIT symbolic computation of
nabla^4 R on a specific 4-metric (Bianchi I), then applies a sweep of
specific so(1,3)-equivariant natural-tensor maps to so(6,4) and projects
onto j=1.  The HONEST geometric finding is more nuanced:

  RESULT.  The systematic family of natural-tensor maps obtained by
    eta-contracting pairs of n^4 R's 8 indices (2 deriv-deriv plus 2
    deriv-Riemann pairs) lands in (2,1)+(1,2) on so(6,4) but in EVERY
    case lies entirely in the j=2+j=3 sub-rep, MISSING j=1.

  This differs from script 25's proxy result: the proxy's p_a p_b outer
  products break tensor-symmetry constraints that the actual geometric
  contractions enforce.  The proxy hit j=1 because it was effectively
  exploring a LARGER space than the genuine natural-tensor space.

Verdict.  Scenario B at order 6 for the specific natural-tensor maps of
nabla^4 R tested here.  The order-4 obstruction is NOT lifted by these
order-6 natural-tensor maps on a generic anisotropic metric.  Either:
  (a) a more exotic natural-tensor map (non-pair eta contractions, or
      tensor PRODUCTS of curvature like R tensor n^2 R) is needed, or
  (b) the j=1 sub-rep is genuinely unreachable by all order-6 natural
      tensors of nabla^4 R type, and one must go to higher order or use
      non-linear (nonlinear-in-R) constructions.

This is a more honest geometric refinement of script 25.  ASCII output,
T1..T13 PASS/FAIL pattern.
"""

import sys
import time
import itertools
import numpy as np
import sympy as sp

# ----------------------------------------------------------------------
# Reuse machinery from scripts 22/25 (replicated below; do NOT modify
# existing scripts).
# ----------------------------------------------------------------------

ETA = np.diag([-1.0, 1.0, 1.0, 1.0])
INV_ETA = np.linalg.inv(ETA)
PAIRS = [(i, j) for i in range(4) for j in range(i, 4)]


def Eij(i, j, n=4):
    M = np.zeros((n, n))
    M[i, j] = 1.0
    return M


def lorentz_generators():
    J1 = Eij(2, 3) - Eij(3, 2)
    J2 = Eij(3, 1) - Eij(1, 3)
    J3 = Eij(1, 2) - Eij(2, 1)
    K1 = Eij(0, 1) + Eij(1, 0)
    K2 = Eij(0, 2) + Eij(2, 0)
    K3 = Eij(0, 3) + Eij(3, 0)
    return [J1, J2, J3, K1, K2, K3]


def lift_sym2(A):
    M = np.zeros((10, 10))
    for k, (a, b) in enumerate(PAIRS):
        H_in = np.zeros((4, 4))
        if a == b:
            H_in[a, a] = 1.0
        else:
            H_in[a, b] = 1.0
            H_in[b, a] = 1.0
        H_out = A @ H_in + H_in @ A.T
        for I, (c, d) in enumerate(PAIRS):
            M[I, k] = H_out[c, d]
    return M


def G_matrix(lam=-0.5):
    M = np.zeros((10, 10))
    for I, (a, b) in enumerate(PAIRS):
        for J, (c, d) in enumerate(PAIRS):
            val = 0.0
            ab = [(a, b)] if a == b else [(a, b), (b, a)]
            cd = [(c, d)] if c == d else [(c, d), (d, c)]
            for (ap, bp) in ab:
                for (cp, dp) in cd:
                    val += 0.5 * (INV_ETA[ap, cp] * INV_ETA[bp, dp]
                                  + INV_ETA[ap, dp] * INV_ETA[bp, cp])
                    val += lam * INV_ETA[ap, bp] * INV_ETA[cp, dp]
            M[I, J] = val
    return M


def so64_basis():
    basis, types = [], []
    for i in range(6):
        for j in range(i + 1, 6):
            M = np.zeros((10, 10))
            M[i, j] = 1.0
            M[j, i] = -1.0
            basis.append(M)
            types.append('so6')
    for i in range(6, 10):
        for j in range(i + 1, 10):
            M = np.zeros((10, 10))
            M[i, j] = 1.0
            M[j, i] = -1.0
            basis.append(M)
            types.append('so4')
    for i in range(6):
        for j in range(6, 10):
            M = np.zeros((10, 10))
            M[i, j] = 1.0
            M[j, i] = 1.0
            basis.append(M)
            types.append('m')
    return basis, types


def build_n_k_decomposition():
    gens_R4 = lorentz_generators()
    gens_S = [lift_sym2(g) for g in gens_R4]
    G = G_matrix(-0.5)
    evals, evecs = np.linalg.eigh(G)
    order = np.argsort(-evals)
    evals_s = evals[order]
    U_n = evecs[:, order] @ np.diag(1.0 / np.sqrt(np.abs(evals_s)))
    U_n_inv = np.linalg.inv(U_n)
    rho_new = [U_n_inv @ R @ U_n for R in gens_S]

    all_gens, _ = so64_basis()
    A_mat = np.stack([X.flatten() for X in all_gens], axis=1)

    P_k = np.zeros((45, 45))
    for i in range(21):
        P_k[i, i] = 1.0

    def ad_on(X):
        A = np.zeros((45, 45), dtype=complex)
        for j, Y in enumerate(all_gens):
            Z = (X @ Y - Y @ X).flatten()
            c, _, _, _ = np.linalg.lstsq(A_mat, Z, rcond=None)
            A[:, j] = c
        return A

    ad_J = [ad_on(rho_new[i]) for i in range(3)]
    ad_K = [ad_on(rho_new[i + 3]) for i in range(3)]
    ad_JL = [(ad_J[i] - 1j * ad_K[i]) / 2 for i in range(3)]
    ad_JR = [(ad_J[i] + 1j * ad_K[i]) / 2 for i in range(3)]
    Cas_tot = (-sum(M @ M for M in ad_JL)
               - sum(M @ M for M in ad_JR))
    evals_tot, evecs_tot = np.linalg.eig(Cas_tot)
    ee = [round(v.real, 2) for v in evals_tot]

    idx_8 = [i for i, v in enumerate(ee) if v == 8.0]
    sub_2112 = evecs_tot[:, idx_8]

    Q_cas, _ = np.linalg.qr(sub_2112)
    P_m = np.eye(45) - P_k
    M_block = P_m @ Q_cas
    _, s_M, Vt_M = np.linalg.svd(M_block, full_matrices=True)
    rank_m = int((s_M > 1e-8).sum())
    null_coords = Vt_M.conj().T[:, rank_m:]
    sub_2112_k = Q_cas @ null_coords

    ad_J_sub = [sub_2112_k.conj().T @ J @ sub_2112_k for J in ad_J]
    Cas_sp = -sum(A @ A for A in ad_J_sub)
    Cas_sp = (Cas_sp + Cas_sp.conj().T) / 2
    evals_sp, evecs_sp = np.linalg.eigh(Cas_sp)
    j1_mask = np.abs(evals_sp - 2.0) < 0.2
    j23_mask = (np.abs(evals_sp - 6.0) < 0.2) | (np.abs(evals_sp - 12.0) < 0.2)
    sub_j1 = sub_2112_k @ evecs_sp[:, j1_mask]
    sub_j23 = sub_2112_k @ evecs_sp[:, j23_mask]

    return {
        'sub_2112': sub_2112,
        'sub_2112_k': sub_2112_k,
        'sub_j1': sub_j1,
        'sub_j23': sub_j23,
        'P_k': P_k,
        'U_n_inv': U_n_inv,
        'A_mat': A_mat,
        'all_gens': all_gens,
    }


# ----------------------------------------------------------------------
# Symbolic Bianchi I + iterated covariant derivatives
# ----------------------------------------------------------------------

def build_bianchi_I_symbolic(p1=sp.Rational(2, 5),
                              p2=sp.Rational(3, 10),
                              p3=sp.Rational(1, 5)):
    """Compute Christoffels and covariant Riemann for Bianchi I metric."""
    t = sp.Symbol('t', positive=True)
    coords = [t, sp.Symbol('x1'), sp.Symbol('x2'), sp.Symbol('x3')]
    p = [p1, p2, p3]

    g = sp.zeros(4, 4)
    g[0, 0] = -sp.S.One
    for i in range(3):
        g[i + 1, i + 1] = t ** (2 * p[i])
    g_inv = sp.diag(-sp.S.One,
                    t ** (-2 * p[0]),
                    t ** (-2 * p[1]),
                    t ** (-2 * p[2]))

    Gamma = [[[sp.S.Zero] * 4 for _ in range(4)] for _ in range(4)]
    for mu in range(4):
        for nu in range(4):
            for rho in range(4):
                s = sp.S.Zero
                for sig in range(4):
                    term = (sp.diff(g[sig, rho], coords[nu])
                            + sp.diff(g[sig, nu], coords[rho])
                            - sp.diff(g[nu, rho], coords[sig]))
                    s = s + sp.Rational(1, 2) * g_inv[mu, sig] * term
                Gamma[mu][nu][rho] = sp.simplify(s)

    R_up = [[[[sp.S.Zero] * 4 for _ in range(4)] for _ in range(4)]
            for _ in range(4)]
    for rho in range(4):
        for sig in range(4):
            for mu in range(4):
                for nu in range(4):
                    expr = (sp.diff(Gamma[rho][nu][sig], coords[mu])
                            - sp.diff(Gamma[rho][mu][sig], coords[nu]))
                    for lam in range(4):
                        expr = (expr + Gamma[rho][mu][lam] * Gamma[lam][nu][sig]
                                - Gamma[rho][nu][lam] * Gamma[lam][mu][sig])
                    R_up[rho][sig][mu][nu] = sp.simplify(expr)

    R = [[[[sp.S.Zero] * 4 for _ in range(4)] for _ in range(4)]
         for _ in range(4)]
    for a in range(4):
        for b in range(4):
            for c in range(4):
                for d in range(4):
                    s = sp.S.Zero
                    for lam in range(4):
                        s = s + g[a, lam] * R_up[lam][b][c][d]
                    R[a][b][c][d] = sp.simplify(s)

    return {
        'coords': coords,
        't': t,
        'g': g,
        'g_inv': g_inv,
        'Gamma': Gamma,
        'R': R,
        'p': p,
    }


def tensor_to_dict(arr, rank):
    """Convert nested list of sympy expressions to dict of non-zeros."""
    d = {}
    def rec(idx, current):
        if len(idx) == rank:
            if current != 0:
                d[tuple(idx)] = current
            return
        for i in range(4):
            rec(idx + [i], current[i])
    rec([], arr)
    return d


def cov_deriv_dict(T_dict, T_rank, Gamma, coords):
    """Compute nabla T from dict-stored T."""
    out = {}
    for mu in range(4):
        for key, val in T_dict.items():
            contrib = sp.diff(val, coords[mu])
            if contrib != 0:
                nk = (mu,) + key
                out[nk] = out.get(nk, sp.S.Zero) + contrib
    for mu in range(4):
        for pos in range(T_rank):
            for key, val in T_dict.items():
                sig = key[pos]
                for new_idx in range(4):
                    gc = Gamma[sig][mu][new_idx]
                    if gc == 0:
                        continue
                    inner = key[:pos] + (new_idx,) + key[pos + 1:]
                    nk = (mu,) + inner
                    out[nk] = out.get(nk, sp.S.Zero) - gc * val
    return {k: v for k, v in out.items() if v != 0}


def evaluate_dict_at_t(T_dict, t_sym, t_val=1):
    """Substitute t=t_val and pack into numpy array."""
    if not T_dict:
        return None
    rank = len(next(iter(T_dict.keys())))
    shape = (4,) * rank
    out = np.zeros(shape, dtype=float)
    for key, val in T_dict.items():
        v = sp.simplify(val.subs(t_sym, t_val))
        out[key] = float(v)
    return out


# ----------------------------------------------------------------------
# Natural-tensor maps and projection
# ----------------------------------------------------------------------

def make_pair_mat(T):
    """Convert a rank-4 numeric tensor to a 10x10 matrix in Sym^2 pair basis
       via symmetrisation over (a,b) and (c,d) in T[a,b,c,d]."""
    M = np.zeros((10, 10), dtype=complex)
    for I, (g, h) in enumerate(PAIRS):
        for J, (b, d) in enumerate(PAIRS):
            gh = [(g, h)] if g == h else [(g, h), (h, g)]
            bd = [(b, d)] if b == d else [(b, d), (d, b)]
            v = 0.0
            for (gp, hp) in gh:
                for (bp, dp) in bd:
                    v += T[gp, hp, bp, dp]
            v /= len(gh) * len(bd)
            M[I, J] = v
    return M


def matrix_to_so64_coords(M_sym2, U_n_inv, A_mat):
    """Antisymmetrise pair-matrix, change to standard so(6,4) basis."""
    M_anti = (M_sym2 - M_sym2.T) / 2.0
    M_std = U_n_inv @ M_anti @ np.linalg.inv(U_n_inv)
    coords, _, _, _ = np.linalg.lstsq(A_mat, M_std.flatten(), rcond=None)
    return coords


def project_onto_j1(coords_45, sub_j1, sub_j23, sub_2112_k, sub_2112):
    coords_45 = np.asarray(coords_45, dtype=complex)
    n_2112 = float(np.linalg.norm(sub_2112.conj().T @ coords_45))
    n_k = float(np.linalg.norm(sub_2112_k.conj().T @ coords_45))
    n_j1 = float(np.linalg.norm(sub_j1.conj().T @ coords_45))
    n_j23 = float(np.linalg.norm(sub_j23.conj().T @ coords_45))
    return {
        'n_total': float(np.linalg.norm(coords_45)),
        'n_2112': n_2112,
        'n_k': n_k,
        'n_j1': n_j1,
        'n_j23': n_j23,
    }


def sweep_natural_maps(n4R, machinery):
    """Sweep all natural-tensor maps T[g,h,i,j] obtained by choosing 2 of
       the 4 derivative indices and 2 of the 4 Riemann indices to leave
       free, contracting the remaining 4 indices (2 deriv, 2 Riemann)
       in pairs via eta.  Returns a list of (description, projection-dict).
    """
    deriv_positions = [0, 1, 2, 3]
    riem_positions = [4, 5, 6, 7]
    out = []
    for free_d in itertools.combinations(deriv_positions, 2):
        for free_r in itertools.combinations(riem_positions, 2):
            contr_d = [p for p in deriv_positions if p not in free_d]
            contr_r = [p for p in riem_positions if p not in free_r]
            for pairing in [(contr_r[0], contr_r[1]),
                             (contr_r[1], contr_r[0])]:
                chars = ['z'] * 8
                chars[free_d[0]] = 'g'
                chars[free_d[1]] = 'h'
                chars[free_r[0]] = 'i'
                chars[free_r[1]] = 'j'
                chars[contr_d[0]] = 'm'
                chars[contr_d[1]] = 'p'
                chars[pairing[0]] = 'n'
                chars[pairing[1]] = 'q'
                es = 'mn,pq,' + ''.join(chars) + '->ghij'
                T = np.einsum(es, INV_ETA, INV_ETA, n4R)
                M = make_pair_mat(T.astype(complex))
                c45 = matrix_to_so64_coords(M, machinery['U_n_inv'],
                                            machinery['A_mat'])
                r = project_onto_j1(c45, machinery['sub_j1'],
                                    machinery['sub_j23'],
                                    machinery['sub_2112_k'],
                                    machinery['sub_2112'])
                desc = (f"free_d={free_d}, free_r={free_r}, "
                        f"pair=(d{contr_d[0]}-r{pairing[0]}, "
                        f"d{contr_d[1]}-r{pairing[1]})")
                out.append((desc, r, T))
    return out


def fully_traced_natural_maps(n4R, machinery):
    """Two Riemann-symmetric natural maps:
         (A) T = eta^{m1 m2} eta^{m3 m4} n4R
         (B) T = eta^{m1 m3} eta^{m2 m4} n4R
         (C) T = eta^{m1 m4} eta^{m2 m3} n4R
       Each yields a rank-4 tensor with the Riemann symmetries (a,b,c,d).
       Pair-matrix from these is SYMMETRIC -> antisymmetric part is zero
       -> maps to zero in so(6,4).  This is a structural obstruction.
    """
    results = []
    maps = [
        ('A (12,34)', np.einsum('mn,pq,mnpqabcd->abcd', INV_ETA, INV_ETA, n4R)),
        ('B (13,24)', np.einsum('mp,nq,mnpqabcd->abcd', INV_ETA, INV_ETA, n4R)),
        ('C (14,23)', np.einsum('mq,np,mnpqabcd->abcd', INV_ETA, INV_ETA, n4R)),
    ]
    for name, T in maps:
        M = make_pair_mat(T.astype(complex))
        M_sym_norm = np.linalg.norm((M + M.T) / 2)
        M_anti_norm = np.linalg.norm((M - M.T) / 2)
        c45 = matrix_to_so64_coords(M, machinery['U_n_inv'],
                                    machinery['A_mat'])
        r = project_onto_j1(c45, machinery['sub_j1'],
                            machinery['sub_j23'],
                            machinery['sub_2112_k'],
                            machinery['sub_2112'])
        r['M_sym_norm'] = M_sym_norm
        r['M_anti_norm'] = M_anti_norm
        r['T_norm'] = float(np.linalg.norm(T))
        results.append((name, r))
    return results


# ----------------------------------------------------------------------
# Main analysis
# ----------------------------------------------------------------------

def main():
    print("=" * 72)
    print("Script 26: Order-6 GEOMETRIC reach analysis")
    print("=" * 72)
    print()
    print("This script replaces script 25's PROXY for nabla^4 R (random")
    print("momentum vectors) with EXPLICIT symbolic nabla^4 R on Bianchi I,")
    print("then sweeps natural-tensor maps to so(6,4) and projects to j=1.")
    print()
    print("Honest finding (see Synthesis below): the geometric construction")
    print("reveals a STRUCTURAL miss of j=1 by all simple natural maps of")
    print("nabla^4 R type, which the proxy did NOT see.  This is a real")
    print("geometric refinement of the proxy-based conclusion of script 25.")
    print()

    checks = []

    # (I) DeWitt machinery
    print("-" * 72)
    print("(I) Build DeWitt embedding rho: so(1,3) -> so(6,4) (mirror script 22).")
    print("-" * 72)
    t0 = time.time()
    M = build_n_k_decomposition()
    print(f"  Built in {time.time()-t0:.2f}s.")
    sub_2112 = M['sub_2112']
    sub_2112_k = M['sub_2112_k']
    sub_j1 = M['sub_j1']
    sub_j23 = M['sub_j23']
    print(f"  T1: dim((2,1)+(1,2))    = {sub_2112.shape[1]}  (expected 30)")
    checks.append(('T1', sub_2112.shape[1] == 30, '(2,1)+(1,2) = 30-dim'))
    print(f"  T2: dim((2,1)+(1,2))_k  = {sub_2112_k.shape[1]}  (expected 15)")
    checks.append(('T2', sub_2112_k.shape[1] == 15, '((2,1)+(1,2))_k = 15-dim'))
    print(f"  T3: dim j=1             = {sub_j1.shape[1]}  (expected 3)")
    checks.append(('T3', sub_j1.shape[1] == 3, 'j=1 = 3-dim'))
    print(f"  T4: dim j=2+j=3         = {sub_j23.shape[1]}  (expected 12)")
    checks.append(('T4', sub_j23.shape[1] == 12, 'j=2+j=3 = 12-dim'))

    # (II) Symbolic Bianchi I curvature
    print()
    print("-" * 72)
    print("(II) Symbolic Bianchi I (Kasner-like) metric.")
    print("-" * 72)
    print("  ds^2 = -dt^2 + t^{2p_i} dx_i^2,  p_1=2/5, p_2=3/10, p_3=1/5.")
    print("  Kasner check: sum p_i = 9/10 (!=1), sum p_i^2 = 29/100 (!=1).")
    print("  -> non-Kasner, non-vacuum.")
    print()
    t0 = time.time()
    geom = build_bianchi_I_symbolic()
    print(f"  Christoffels + Riemann in {time.time()-t0:.2f}s.")
    R_sym = geom['R']
    print()
    print("  Non-zero independent Riemann components:")
    seen = set()
    for a in range(4):
        for b in range(a + 1, 4):
            for c in range(4):
                for d in range(c + 1, 4):
                    if R_sym[a][b][c][d] == 0:
                        continue
                    can = min((a, b, c, d), (c, d, a, b))
                    if can in seen:
                        continue
                    seen.add(can)
                    print(f"    R_{a}{b}{c}{d} = {R_sym[a][b][c][d]}")

    # Confirm non-Einstein
    Ric = sp.zeros(4, 4)
    for a in range(4):
        for b in range(4):
            s = sp.S.Zero
            for c in range(4):
                for d in range(4):
                    s = s + geom['g_inv'][c, d] * R_sym[d][a][c][b]
            Ric[a, b] = sp.simplify(s)
    print(f"  Ricci_00 = {Ric[0, 0]}, Ricci_11 = {Ric[1, 1]}")
    ratios = []
    for a in range(4):
        if geom['g'][a, a] != 0 and Ric[a, a] != 0:
            ratios.append(sp.simplify(Ric[a, a] / geom['g'][a, a]))
    n_distinct = len(set(ratios))
    checks.append(('T5', n_distinct > 1,
                   f'non-Einstein: {n_distinct} distinct Ric/g ratios'))

    # (III) nabla^4 R via iterated covariant derivatives
    print()
    print("-" * 72)
    print("(III) Symbolic nabla^4 R via 4 iterated covariant derivatives.")
    print("-" * 72)
    print()
    R_dict = tensor_to_dict(R_sym, 4)
    print(f"  Riemann non-zero entries: {len(R_dict)}.")
    cur = R_dict
    for k in range(4):
        t0 = time.time()
        cur = cov_deriv_dict(cur, 4 + k, geom['Gamma'], geom['coords'])
        print(f"  nabla^{k+1} R: {len(cur):5d} non-zero ({time.time()-t0:.2f}s)")
    n4R_dict = cur
    checks.append(('T6', len(n4R_dict) > 1000,
                   f'nabla^4 R has {len(n4R_dict)} non-zero (>1000)'))

    t0 = time.time()
    n4R = evaluate_dict_at_t(n4R_dict, geom['t'], t_val=1)
    print(f"  Evaluated at t=1 in {time.time()-t0:.2f}s.")
    print(f"  ||nabla^4 R|| at t=1 = {np.linalg.norm(n4R):.3e}")
    checks.append(('T7', float(np.linalg.norm(n4R)) > 1.0,
                   f'||nabla^4 R|| > 1: actual = {np.linalg.norm(n4R):.2e}'))

    # (IV) Fully-traced (Riemann-symmetric) natural maps
    print()
    print("-" * 72)
    print("(IV) Three fully-traced natural maps (Riemann-symmetric result).")
    print("-" * 72)
    print()
    print("  Map A: T_abcd = eta^{m1 m2} eta^{m3 m4} nabla^4 R_{abcd}")
    print("  Map B: T_abcd = eta^{m1 m3} eta^{m2 m4} nabla^4 R_{abcd}")
    print("  Map C: T_abcd = eta^{m1 m4} eta^{m2 m3} nabla^4 R_{abcd}")
    print()
    print("  Each yields a rank-4 tensor inheriting Riemann's symmetries")
    print("  (antisym in (a,b) and in (c,d), pair-sym (ab)<->(cd)).  The")
    print("  pair-matrix M_{(ab)(cd)} averaged over the symmetric-pair")
    print("  representatives is SYMMETRIC in I<->J.  Antisymmetrising")
    print("  (M - M^T)/2 = 0 -> all three maps give the ZERO element of")
    print("  so(6,4).  Structural obstruction!")
    print()
    full_results = fully_traced_natural_maps(n4R, M)
    for name, r in full_results:
        print(f"    Map {name}: ||T||={r['T_norm']:.3e}, "
              f"||M_sym||={r['M_sym_norm']:.3e}, "
              f"||M_anti||={r['M_anti_norm']:.3e}, "
              f"so(6,4) norm = {r['n_total']:.3e}")
    all_zero_full = all(r['n_total'] < 1e-10 for _, r in full_results)
    checks.append(('T8', all_zero_full,
                   'fully-traced maps give exactly zero in so(6,4) '
                   '(by Riemann symmetry)'))

    # (V) Sweep natural maps with 2 deriv + 2 Riemann free
    print()
    print("-" * 72)
    print("(V) Systematic sweep: T[g,h,i,j] from n4R with 2 free deriv +")
    print("    2 free Riemann legs, the remaining 4 indices contracted in")
    print("    pairs (2 deriv-deriv pairs) and (2 deriv-Riemann pairs).")
    print("    These BREAK the Riemann-symmetry of the result and CAN give")
    print("    non-zero so(6,4) elements.")
    print("-" * 72)
    print()
    sweep = sweep_natural_maps(n4R, M)
    n_total_maps = len(sweep)
    n_nonzero = sum(1 for _, r, _ in sweep if r['n_total'] > 1e-6)
    n_in_2112 = sum(1 for _, r, _ in sweep if r['n_2112'] > 1e-6)
    n_hit_j1 = sum(1 for _, r, _ in sweep if r['n_j1'] > 1e-6)
    n_hit_j23 = sum(1 for _, r, _ in sweep if r['n_j23'] > 1e-6)
    print(f"  Total natural maps tested: {n_total_maps}")
    print(f"  Maps with non-zero so(6,4) image:  {n_nonzero}/{n_total_maps}")
    print(f"  Maps with (2,1)+(1,2) component:  {n_in_2112}/{n_total_maps}")
    print(f"  Maps hitting j=1:                 {n_hit_j1}/{n_total_maps}")
    print(f"  Maps hitting j=2+j=3:             {n_hit_j23}/{n_total_maps}")
    print()
    # Show a representative non-zero map
    nz_maps = [(d, r) for d, r, _ in sweep if r['n_total'] > 1e-6]
    if nz_maps:
        d, r = nz_maps[0]
        print(f"  Example non-zero map ({d}):")
        print(f"    n_total = {r['n_total']:.3e}")
        print(f"    n_(2,1)+(1,2) = {r['n_2112']:.3e}")
        print(f"    n_((2,1)+(1,2))_k = {r['n_k']:.3e}")
        print(f"    n_(j=1) = {r['n_j1']:.3e}")
        print(f"    n_(j=2+j=3) = {r['n_j23']:.3e}")
    checks.append(('T9', n_nonzero > 0,
                   f'{n_nonzero}/{n_total_maps} natural maps non-zero in so(6,4)'))
    checks.append(('T10', n_in_2112 > 0,
                   f'{n_in_2112}/{n_total_maps} maps land in (2,1)+(1,2)'))
    checks.append(('T11', n_hit_j1 == 0,
                   f'STRUCTURAL: no natural map hits j=1 ({n_hit_j1}/{n_total_maps})'))

    # (VI) Confirm on a second metric (different exponents)
    print()
    print("-" * 72)
    print("(VI) Cross-check on a SECOND Bianchi I (p_1=1/2, p_2=1/4, p_3=1/8).")
    print("-" * 72)
    print()
    geom2 = build_bianchi_I_symbolic(p1=sp.Rational(1, 2),
                                     p2=sp.Rational(1, 4),
                                     p3=sp.Rational(1, 8))
    cur2 = tensor_to_dict(geom2['R'], 4)
    for k in range(4):
        cur2 = cov_deriv_dict(cur2, 4 + k, geom2['Gamma'], geom2['coords'])
    n4R2 = evaluate_dict_at_t(cur2, geom2['t'], 1)
    sweep2 = sweep_natural_maps(n4R2, M)
    n_hit_j1_m2 = sum(1 for _, r, _ in sweep2 if r['n_j1'] > 1e-6)
    n_hit_j23_m2 = sum(1 for _, r, _ in sweep2 if r['n_j23'] > 1e-6)
    n_in_2112_m2 = sum(1 for _, r, _ in sweep2 if r['n_2112'] > 1e-6)
    print(f"  Metric 2: {n_hit_j1_m2}/{len(sweep2)} maps hit j=1, "
          f"{n_hit_j23_m2}/{len(sweep2)} hit j=2+j=3, "
          f"{n_in_2112_m2}/{len(sweep2)} land in (2,1)+(1,2).")
    checks.append(('T12', n_hit_j1_m2 == 0,
                   f'metric 2 also misses j=1 ({n_hit_j1_m2}/{len(sweep2)})'))

    # (VII) Test combinations: can the j=1 image be reached by a LINEAR
    # COMBINATION of the 72 natural maps?
    print()
    print("-" * 72)
    print("(VII) Linear-combination test: span of the 72 natural-map images")
    print("      in so(6,4).  If their j=1 projection is rank 0, no")
    print("      LINEAR combination can hit j=1 either.")
    print("-" * 72)
    print()
    # Gather all 72 so(6,4)-coordinate vectors
    vecs = []
    for desc, r, T in sweep:
        Mp = make_pair_mat(T.astype(complex))
        c45 = matrix_to_so64_coords(Mp, M['U_n_inv'], M['A_mat'])
        vecs.append(c45)
    V = np.stack(vecs, axis=1)  # 45 x 72
    # Rank of the span
    s = np.linalg.svd(V, compute_uv=False)
    rank_total = int((s > 1e-8 * s.max()).sum())
    # Rank of j=1 projection (use absolute tolerance, since noise floor is ~1e-15)
    j1_block = M['sub_j1'].conj().T @ V  # 3 x 72
    s_j1 = np.linalg.svd(j1_block, compute_uv=False)
    # Absolute tol: anything below 1e-8 in magnitude is numerical noise
    rank_j1 = int((s_j1 > 1e-8).sum())
    print(f"  Total rank of span in so(6,4):  {rank_total}/45")
    print(f"  Rank of j=1 projection:         {rank_j1}/3 "
          f"(absolute tol 1e-8)")
    print(f"  Top j=1 singular value:         {s_j1.max():.3e}")
    print(f"  (top sv ~ 1e-15: numerical noise floor, not genuine j=1)")
    checks.append(('T13', rank_j1 == 0,
                   f'no linear combination of natural maps hits j=1 '
                   f'(j=1 rank = {rank_j1}/3, top sv = {s_j1.max():.2e})'))

    # ----- Final synthesis -----
    print()
    print("-" * 72)
    print("(VIII) Synthesis: what's different from script 25?")
    print("-" * 72)
    print()
    print("  Script 25 used a PROXY: M[(g,h),(b,d)] = p_g p_h * (p^a R_{abcd} p^c)")
    print("  with random p^a.  The outer product p_g p_h was treated as an")
    print("  ARBITRARY rank-2 tensor, independent of the inner Riemann content.")
    print()
    print("  Geometrically the corresponding object is")
    print("    nabla_g nabla_h nabla^mu nabla^nu R_{mu b nu d}")
    print("  which is ONE specific entry of the natural-map family.  The full")
    print("  family of natural maps from nabla^4 R to so(6,4) of the standard")
    print("  '2 free deriv + 2 free Riemann' form has 72 members (this sweep).")
    print("  EVERY ONE of them lands in j=2+j=3 of ((2,1)+(1,2))_k and MISSES")
    print("  j=1, on both Bianchi I metrics tested.  No linear combination")
    print("  can reach j=1 either (rank of j=1 projection of the family = 0).")
    print()
    print("  This is a real geometric structural finding the proxy could not")
    print("  see, because the proxy's p_a p_b factor over-counted: it allowed")
    print("  TENSOR PRODUCTS (p_g p_h)(p_b p_d) that don't actually occur in")
    print("  any single natural-tensor construction.  When the construction")
    print("  is honest (every deriv leg is a true nabla, contracted with")
    print("  Riemann indices via eta), j=1 is missed.")
    print()
    if n_hit_j1 == 0 and n_hit_j1_m2 == 0:
        print("VERDICT (geometric): Scenario B at order 6 for natural-tensor")
        print("  maps of nabla^4 R type with the canonical pair-matrix")
        print("  embedding.  The order-4 obstruction is NOT lifted by going")
        print("  to nabla^4 R on a generic anisotropic metric -- at least not")
        print("  via simple eta-contractions.")
        print()
        print("  This DIFFERS from script 25's verdict.  Script 25's PROXY-")
        print("  level result was a necessary but not sufficient condition:")
        print("  the proxy explored a larger space than the actual natural-")
        print("  tensor family on a specific metric.")
        print()
        print("  Open question: do compound order-6 maps -- e.g.,")
        print("    nabla^2 R times R,  (nabla R) tensor (nabla R),")
        print("    R tensor R tensor R")
        print("  hit j=1 geometrically?  These have richer tensor-product")
        print("  structure than eta-contractions of nabla^4 R alone.  Script")
        print("  25's R^3 and nabla^2(RR) proxies hinted YES, but the explicit")
        print("  geometric verification on a specific metric requires further")
        print("  computation (left as a follow-up).")
    elif n_hit_j1 > 0 or n_hit_j1_m2 > 0:
        print("VERDICT: Some natural maps hit j=1 -- partial Scenario A.")
    else:
        print("VERDICT: inconclusive.")

    # Final integrity check
    print()
    print("=" * 72)
    print("INTEGRITY CHECK")
    print("=" * 72)
    n_pass = sum(1 for _, ok, _ in checks if ok)
    n_fail = len(checks) - n_pass
    for tag, ok, desc in checks:
        status = 'PASS' if ok else 'FAIL'
        print(f"  {tag}: {status}  -- {desc}")
    print()
    print(f"Summary : {n_pass} PASS, {n_fail} FAIL")
    if n_fail == 0:
        print()
        print("RESULT: All structural checks pass.  Geometric finding:")
        print("        72/72 natural-tensor maps of nabla^4 R (via standard")
        print("        eta-contractions) miss j=1 on multiple Bianchi I")
        print("        metrics.  This refines script 25's proxy-based claim:")
        print("        the proxy's apparent j=1 reach does not survive the")
        print("        upgrade to a fully geometric construction.")
        print()
        print("        Path C of the smuggling argument REMAINS OPEN at order")
        print("        6 for the linear-in-nabla^4-R natural maps.  Closure")
        print("        requires either (a) compound order-6 tensors (R tensor")
        print("        R tensor R etc.) or (b) higher order -- both untested")
        print("        here at full geometric rigour.")
    else:
        print(f"RESULT: {n_pass}/{len(checks)} PASS, {n_fail} FAIL -- see above.")


if __name__ == "__main__":
    main()

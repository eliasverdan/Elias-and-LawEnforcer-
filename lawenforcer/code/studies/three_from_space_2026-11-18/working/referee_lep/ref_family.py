# Referee, 19 Nov 2026. Look-elsewhere test (task 4b): is the ring texture special among comparable real symmetric
# three-parameter textures, applied in BOTH lepton sectors in one family basis?
# Run: py -3.11 ref_family.py > ref_family_output.txt
#
# Families (symmetric 3x3, six independent entries (11)(12)(13)(22)(23)(33), three real parameters):
#   F: two entries zero, two of the remaining four equal up to a sign eps = +-1   (15 x 6 x 2 = 180 textures)
#   G: three entries zero, three free                                             (20 textures)
# The ring texture is the member of F with zeros (23),(33) and (13) = (22).
# Equivalence: simultaneous permutation of the family basis and conjugation by diag(+-1); classes are computed.
# Procedure per texture, same as for the ring texture (4 scale-free parameters, 6 observables):
#   1. all real parameter sets reproducing the charged mass ratios exactly (polynomial system in the invariants,
#      multi-start Newton, 4 sign patterns);
#   2. per charged branch, all neutrino parameter directions with r and s12^2 exact (dense grid on the sphere of
#      directions, cells where both conditions change sign, Newton refinement);
#   3. the predicted s13^2, s23^2 against the NuFIT 6.0 3-sigma ranges (normal ordering, IC24 with SK-atm):
#      s13^2 in [0.02030, 0.02388], s23^2 in [0.435, 0.585]; and against a loose window.
# Inputs: set B of ref_core.py. Completeness is NOT proved here (multi-start + grid); the ring texture itself is
# cross-checked against the closed-form enumeration of ref_core.py (must give 2 branches and 6 NO solutions).
import itertools, sys, time
import numpy as np
from scipy.optimize import fsolve, root
np.set_printoptions(linewidth=160, suppress=True)
POS = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
ME = np.array([0.48657, 102.718, 1746.24]); ME = ME / ME[2]
S12T = 0.308; R_NO = 7.49e-5 / 2.513e-3; R_IO = 7.49e-5 / 2.484e-3
W13 = (0.02030, 0.02388); W23 = (0.435, 0.585); L13 = (0.015, 0.030); L23 = (0.35, 0.65)
SIGNS = [(1, 1, 1), (-1, 1, 1), (1, -1, 1), (-1, -1, 1)]
rng = np.random.default_rng(11)

def make_basis(spec):
    """spec: 6 labels in {0, +-1, +-2, +-3}; returns B[k] (3x3) with M = sum p_k B[k]."""
    B = np.zeros((3, 3, 3))
    for (i, j), lab in zip(POS, spec):
        if lab != 0:
            k = abs(lab) - 1; B[k, i, j] += np.sign(lab);
            if i != j: B[k, j, i] += np.sign(lab)
    return B
def family_F():
    out = []
    for zeros in itertools.combinations(range(6), 2):
        rest = [q for q in range(6) if q not in zeros]
        for pair in itertools.combinations(rest, 2):
            for eps in (1, -1):
                spec = [0] * 6; k = 2
                for q in rest:
                    if q == pair[0]: spec[q] = 1
                    elif q == pair[1]: spec[q] = eps
                    else: spec[q] = k; k += 1
                out.append(tuple(spec))
    return out
def family_G():
    out = []
    for zeros in itertools.combinations(range(6), 3):
        spec = [0] * 6; k = 1
        for q in range(6):
            if q not in zeros: spec[q] = k; k += 1
        out.append(tuple(spec))
    return out
def canon(spec):
    """canonical key under basis permutations and sign conjugations (the linear space of matrices, as a projector)."""
    B = make_basis(spec); best = None
    for perm in itertools.permutations(range(3)):
        for s in itertools.product((1, -1), repeat=2):
            D = np.diag((1,) + s)
            vecs = []
            for k in range(3):
                Mk = D @ B[k][np.ix_(perm, perm)] @ D
                vecs.append([Mk[i, j] for (i, j) in POS])
            V = np.array(vecs); Q, _ = np.linalg.qr(V.T); Pr = np.round(Q @ Q.T, 6) + 0.0
            key = tuple(Pr.flatten())
            if best is None or key < best: best = key
    return best
def M_of(B, p): return np.tensordot(p, B, axes=1)
def eig_sorted(M):
    w, W = np.linalg.eigh(M); o = np.argsort(np.abs(w)); return w[o], W[:, o]
def invariants(M):
    return np.array([np.trace(M), 0.5 * (np.trace(M)**2 - np.trace(M @ M)), np.linalg.det(M)])
def charged_solutions(B, nstart=240):
    sols = []
    for sg in SIGNS:
        lam = np.array(sg) * ME
        E = np.array([lam.sum(), lam[0] * lam[1] + lam[0] * lam[2] + lam[1] * lam[2], lam.prod()])
        sc = np.array([1.0, ME[1], ME[0] * ME[1]])
        f = lambda p: (invariants(M_of(B, p)) - E) / sc
        for _ in range(nstart):
            p0 = 10 ** rng.uniform(-3.5, 0.3, 3) * rng.choice([-1, 1], 3)
            try: p, info, ier, msg = fsolve(f, p0, full_output=True, xtol=1e-13)
            except Exception: continue
            if ier != 1 or np.max(np.abs(f(p))) > 1e-9: continue
            w, W = eig_sorted(M_of(B, p))
            if not np.allclose(np.abs(w), ME, rtol=1e-6): continue
            if not any(np.allclose(p, q, rtol=1e-6, atol=1e-10) for q in sols): sols.append(p)
    return sols
# sphere grid, randomly rotated so that coordinate axes are not grid-special
NT, NP = 300, 600
Qrot, _ = np.linalg.qr(np.random.default_rng(5).normal(size=(3, 3)))
TH = (np.arange(NT) + 0.5) * np.pi / NT; PH = np.arange(NP) * 2 * np.pi / NP
def dirvec(th, ph): return Qrot @ np.array([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)])
GT, GP = np.meshgrid(TH, PH, indexing='ij')
DIRS = (np.stack([np.sin(GT) * np.cos(GP), np.sin(GT) * np.sin(GP), np.cos(GT)], axis=-1).reshape(-1, 3)) @ Qrot.T
def nu_grid(B):
    Ms = np.tensordot(DIRS, B, axes=1)                    # N x 3 x 3
    w, W = np.linalg.eigh(Ms); o = np.argsort(np.abs(w), axis=1)
    w = np.take_along_axis(w, o, axis=1); W = np.take_along_axis(W, o[:, None, :], axis=2)
    return np.abs(w), W
def obs_from(m, O, order):
    if order == 'NO': idx = [0, 1, 2]; r = (m[..., 1]**2 - m[..., 0]**2) / (m[..., 2]**2 - m[..., 0]**2 + 1e-300)
    else: idx = [1, 2, 0]; r = (m[..., 2]**2 - m[..., 1]**2) / (m[..., 2]**2 - m[..., 0]**2 + 1e-300)
    A = O[..., idx]**2; s13 = A[..., 0, 2]
    return r, A[..., 0, 1] / (1 - s13 + 1e-300), s13, A[..., 1, 2] / (1 - s13 + 1e-300)
def nu_solutions(B, We, m, W, order, cap=250):
    R0 = R_NO if order == 'NO' else R_IO
    O = np.einsum('ji,njk->nik', We, W)
    r, s12, s13, s23 = obs_from(m, O, order)
    F1 = (np.log(np.abs(r) + 1e-300) - np.log(R0)).reshape(NT, NP); F2 = (s12 - S12T).reshape(NT, NP)
    def mixed(F):
        S = F > 0; S2 = np.concatenate([S, S[:, :1]], axis=1)
        c = S2[:-1, :-1].astype(int) + S2[1:, :-1] + S2[:-1, 1:] + S2[1:, 1:]
        return (c > 0) & (c < 4)
    cand = np.argwhere(mixed(F1) & mixed(F2)); capped = False
    if len(cand) > cap: cand = cand[rng.choice(len(cand), cap, replace=False)]; capped = True
    def g(x):
        c = dirvec(x[0], x[1]); w, Wn = eig_sorted(M_of(B, c))
        rr, a12, a13, a23 = obs_from(np.abs(w), We.T @ Wn, order)
        return [np.log(abs(rr) + 1e-300) - np.log(R0), a12 - S12T]
    sols = []
    for (i, j) in cand:
        x0 = [TH[i] + 0.5 * np.pi / NT, PH[j] + np.pi / NP]
        try: s = root(g, x0, method='hybr', tol=1e-13)
        except Exception: continue
        if not s.success or np.max(np.abs(s.fun)) > 1e-9: continue
        c = dirvec(s.x[0], s.x[1]); w, Wn = eig_sorted(M_of(B, c))
        rr, a12, a13, a23 = obs_from(np.abs(w), We.T @ Wn, order)
        key = (round(float(a13), 5), round(float(a23), 4))
        if key not in [k for k, _ in sols]: sols.append((key, np.abs(w) / np.abs(w).max()))
    return sols, capped, len(cand)
def hit(k, w13, w23): return w13[0] <= k[0] <= w13[1] and w23[0] <= k[1] <= w23[1]

def run_pair(Be, Bn, orders=('NO', 'IO')):
    """charged texture Be, neutrino texture Bn. returns dict of results."""
    ch = charged_solutions(Be)
    res = dict(nch=len(ch), sol={o: [] for o in orders}, capped=False)
    if not ch: return res
    m, W = nu_grid(Bn)
    for p in ch:
        w, We = eig_sorted(M_of(Be, p))
        for o in orders:
            sols, capped, nc = nu_solutions(Bn, We, m, W, o); res['capped'] |= capped
            for k, mm in sols:
                if k not in [kk for kk, _ in res['sol'][o]]: res['sol'][o].append((k, mm))
    return res

if __name__ == '__main__':
    t0 = time.time()
    RING = (3, 2, 1, 1, 0, 0)        # (11)=a2, (12)=a1, (13)=a0=(22), (23)=(33)=0
    print('CROSS-CHECK on the ring texture (generic pipeline against the closed form of ref_core.py, input set B):')
    res = run_pair(make_basis(RING), make_basis(RING))
    print('  charged solutions found (with sign copies):', res['nch'])
    for o in ('NO', 'IO'):
        ks = sorted(k for k, _ in res['sol'][o]); print('  %s: %d distinct (s13^2, s23^2):' % (o, len(ks)), ks)
    print('  closed form (ref_core, set B, NO): (0.01835,0.0802) (0.04294,0.5104) (0.07864,0.0646) (0.02211,0.4558) (0.03828,0.1134) (0.20721,0.6191)')
    sys.stdout.flush()
    print('\nPLACEMENTS: charged = ring; neutrino = ring with the family basis permuted (6 placements), NO and IO')
    for perm in itertools.permutations(range(3)):
        Bn = make_basis(RING)[:, list(perm), :][:, :, list(perm)]
        res = run_pair(make_basis(RING), Bn)
        for o in ('NO', 'IO'):
            ks = sorted(k for k, _ in res['sol'][o])
            print('  perm %s %s: %2d solutions, strict hits %d, loose hits %d   %s' % (perm, o, len(ks), sum(hit(k, W13, W23) for k in ks),
                  sum(hit(k, L13, L23) for k in ks), [k for k in ks if hit(k, L13, L23)]))
        sys.stdout.flush()
    for fam_name, fam in (('F (two zeros + one equality up to sign)', family_F()), ('G (three zeros)', family_G())):
        print('\n' + '=' * 120); print('FAMILY', fam_name, ':', len(fam), 'textures')
        classes = {}
        for spec in fam: classes.setdefault(canon(spec), []).append(spec)
        print('  equivalence classes under basis permutations and sign conjugations:', len(classes))
        allk = {'NO': [], 'IO': []}; nfit = {'NO': 0, 'IO': 0}; nloose = {'NO': 0, 'IO': 0}; nsolv = {'NO': 0, 'IO': 0}; ncls = 0; nch_ok = 0
        for ic, (key, specs) in enumerate(classes.items()):
            spec = specs[0]; B = make_basis(spec)
            res = run_pair(B, B); ncls += 1; nch_ok += res['nch'] > 0
            line = '  class %3d  spec %s  (%d members)  charged sols %2d' % (ic, spec, len(specs), res['nch'])
            for o in ('NO', 'IO'):
                ks = sorted(k for k, _ in res['sol'][o]); allk[o] += ks
                h = [k for k in ks if hit(k, W13, W23)]; l = [k for k in ks if hit(k, L13, L23)]
                nfit[o] += bool(h); nloose[o] += bool(l); nsolv[o] += bool(ks)
                line += ' | %s: %2d sol, strict %d, loose %d %s' % (o, len(ks), len(h), len(l), l if l else '')
            print(line + ('  [CAPPED]' if res['capped'] else '') + ('   <== RING' if spec == RING or RING in specs else '')); sys.stdout.flush()
        print('  SUMMARY %s: classes %d; with a charged solution %d' % (fam_name, ncls, nch_ok))
        for o in ('NO', 'IO'):
            ks = allk[o]; n = len(ks)
            print('   %s: classes with any (r, s12) solution %d; classes with a STRICT hit %d; with a LOOSE hit %d' % (o, nsolv[o], nfit[o], nloose[o]))
            if n:
                a13 = np.array([k[0] for k in ks]); a23 = np.array([k[1] for k in ks])
                print('       all %d solutions: fraction with s13^2 in strict window %.4f, s23^2 in strict window %.4f, both %.4f; both loose %.4f'
                      % (n, np.mean((a13 >= W13[0]) & (a13 <= W13[1])), np.mean((a23 >= W23[0]) & (a23 <= W23[1])),
                         np.mean((a13 >= W13[0]) & (a13 <= W13[1]) & (a23 >= W23[0]) & (a23 <= W23[1])),
                         np.mean((a13 >= L13[0]) & (a13 <= L13[1]) & (a23 >= L23[0]) & (a23 <= L23[1]))))
                print('       quantiles of s13^2 (5,25,50,75,95%%): %s' % np.round(np.quantile(a13, [.05, .25, .5, .75, .95]), 4))
                print('       fraction with s13^2 < 0.05: %.3f; with s13^2 < 0.05 and 0.3 < s23^2 < 0.7: %.3f' % (np.mean(a13 < 0.05), np.mean((a13 < 0.05) & (a23 > 0.3) & (a23 < 0.7))))
        print('  elapsed %.0f s' % (time.time() - t0)); sys.stdout.flush()

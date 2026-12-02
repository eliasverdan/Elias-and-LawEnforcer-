"""cmk_run.py -- the frozen protocol RESULTS_2026-09-27_cm_enlarged_tangent_group.md (frozen at creation on 27 Sep 2026,
prefix sha256 64655d9b...482f): Chamseddine-Mukhanov's enlarged tangent group for the metric bundle, SO(7,7) with
spacetime soldered into a (1,3)-plane; controls SO(1,13) (CM) and SO(11,3) (Nesti-Percacci).

Tests C0 (Clifford module), T1 (metricity kinematics), T2 (gauge kinetic form), T3 (fermions), T4 (Stelle identities),
T5 (the majorant reduction). numpy only.
"""
import sys, pathlib, hashlib, json, time, itertools, traceback
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
RESULTS = ROOT / 'results'
PROTO = ROOT / 'RESULTS_2026-09-27_cm_enlarged_tangent_group.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = '64655d9b46062ed0320860a5e429d7f440fa2647380429ffde23e8163cad482f'
REL = 1e-10          # SVD rank threshold (relative)
ZERO = 1e-9          # eigenvalue zero threshold (relative to max |lambda|)
rng = np.random.default_rng(20260927)
REC = dict(tests={}, status={})
T0 = time.time()


def say(*a):
    print(*a, flush=True)


def startup():
    data = PROTO.read_bytes()
    h = hashlib.sha256(data[:data.index(MARKER) + len(MARKER)]).hexdigest()
    say('protocol', PROTO.name)
    say('frozen_prefix_sha256 =', h)
    if h != EXPECTED_SHA:
        say('ABORT: frozen prefix hash differs from', EXPECTED_SHA)
        sys.exit(2)
    say('frozen_prefix_check = PASS')
    say('source_sha256 cmk_run.py =', hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())
    say('python', sys.version.split()[0], 'numpy', np.__version__)
    say('run_started', time.strftime('%Y-%m-%d %H:%M:%S'))


def guarded(name):
    def deco(fn):
        def run():
            say('\n' + '=' * 100 + '\n' + name + '\n' + '=' * 100)
            try:
                ok = fn()
                REC['status'][name] = 'PASS' if ok else 'FAIL'
            except Exception:
                say(traceback.format_exc())
                REC['status'][name] = 'INCONCLUSIVE (crash)'
                ok = None
            say('-> %s: %s' % (name, REC['status'][name]))
            return ok
        run.__name__ = fn.__name__
        return run
    return deco


def check(label, cond, detail=''):
    say('  [%s] %s   %s' % ('PASS' if cond else 'FAIL', label, detail))
    return bool(cond)


def signature(M, sym=True):
    w = np.linalg.eigvalsh((M + M.T) / 2) if sym else np.linalg.eigvals(M).real
    tol = ZERO * max(1.0, np.max(np.abs(w)))
    return int(np.sum(w > tol)), int(np.sum(w < -tol)), int(np.sum(np.abs(w) <= tol)), w


def nullspace(A, rel=REL):
    u, s, vt = np.linalg.svd(A, full_matrices=True)
    tol = rel * (s[0] if s.size else 1.0)
    r = int(np.sum(s > tol))
    return vt[r:].conj().T, r, s


# ----------------------------------------------------------------------------------------------------------------
# signatures and Clifford modules
# ----------------------------------------------------------------------------------------------------------------
# index order: 0 t | 1 2 3 space | 4..9 internal I | 10..13 internal II
SIGS = {
    '(7,7)': np.array([+1, -1, -1, -1] + [+1] * 6 + [-1] * 4, float),
    '(1,13)': np.array([+1, -1, -1, -1] + [-1] * 6 + [-1] * 4, float),
    '(11,3)': np.array([+1, -1, -1, -1] + [+1] * 6 + [+1] * 4, float),
}
POS77 = [0, 4, 5, 6, 7, 8, 9]
NEG77 = [1, 2, 3, 10, 11, 12, 13]
SX = np.array([[0., 1.], [1., 0.]]); EP = np.array([[0., 1.], [-1., 0.]]); SZ = np.array([[1., 0.], [0., -1.]])
I2 = np.eye(2)


def kron_list(ms):
    out = np.array([[1.0]])
    for m in ms:
        out = np.kron(out, m)
    return out


def cl77():
    """Real 128x128 gammas of Cl(7,7): slot i carries sigma_x (square +1) or epsilon (square -1), with sigma_z grading
    on the earlier slots. Positive generators go to POS77, negative to NEG77."""
    k = 7
    G = [None] * 14
    for i in range(k):
        pre = [SZ] * i; post = [I2] * (k - i - 1)
        G[POS77[i]] = kron_list(pre + [SX] + post)
        G[NEG77[i]] = kron_list(pre + [EP] + post)
    return G


def prod(ms):
    out = np.eye(ms[0].shape[0], dtype=ms[0].dtype)
    for m in ms:
        out = out @ m
    return out


G77 = cl77()


def gammas(sig):
    if sig == '(7,7)':
        return [g.astype(float) for g in G77]
    G = [g.astype(complex) for g in G77]
    if sig == '(1,13)':
        for A in range(4, 10):
            G[A] = 1j * G[A]
    elif sig == '(11,3)':
        for A in range(10, 14):
            G[A] = 1j * G[A]
    return G


# ----------------------------------------------------------------------------------------------------------------
@guarded('C0 Clifford modules')
def C0():
    ok = True
    for sig, eta in SIGS.items():
        G = gammas(sig)
        err = 0.0
        for A in range(14):
            for B in range(14):
                ac = G[A] @ G[B] + G[B] @ G[A]
                err = max(err, np.max(np.abs(ac - 2 * (eta[A] if A == B else 0.0) * np.eye(128))))
        ok &= check('%s: {G_A, G_B} = 2 eta_AB' % sig, err < 1e-12, 'max err %.1e' % err)
    G = gammas('(7,7)')
    real = all(np.isrealobj(g) for g in G)
    tsign = all(np.allclose(g.T, SIGS['(7,7)'][A] * g) for A, g in enumerate(G))
    Gs = prod(G)
    ok &= check('(7,7): gammas real; transpose sign = sign of eta_AA', real and tsign)
    ok &= check('(7,7): Gamma_* real, square +1, traceless',
                np.allclose(Gs @ Gs, np.eye(128)) and abs(np.trace(Gs)) < 1e-9,
                '|G*^2 - 1| = %.1e, tr = %.1e' % (np.max(np.abs(Gs @ Gs - np.eye(128))), np.trace(Gs)))
    return ok


# ----------------------------------------------------------------------------------------------------------------
# T1: CM's metricity system d_b e_{A a} = -w_{bA}^B e_{B a} + Gam^n_{ab} e_{A n}
# ----------------------------------------------------------------------------------------------------------------
def so_basis(eta):
    """Basis of so(eta) in the lower-index action W = Y eta, Y antisymmetric (91 elements)."""
    n = len(eta); out = []
    for A in range(n):
        for B in range(A + 1, n):
            Y = np.zeros((n, n)); Y[A, B] = 1; Y[B, A] = -1
            out.append(Y @ np.diag(eta))
    return out


def random_lorentz_soldering(eta):
    e4 = np.eye(4) + 0.3 * rng.normal(size=(4, 4))
    if np.linalg.det(e4) < 0:
        e4[:, 0] *= -1
    e = np.zeros((14, 4)); e[:4, :] = e4
    return e


def random_group_element(eta, size=0.4):
    X = sum(rng.normal() * b for b in so_basis(eta)) * size / 3.0
    # exponential of W acting on lower-index objects; transform e (upper index) with the contragredient
    w, V = np.linalg.eig(X)
    L = (V @ np.diag(np.exp(w)) @ np.linalg.inv(V)).real
    return L


def metricity_system(eta, e, De):
    """Linear system in the unknowns (Gamma^n_{ab} symmetric: 40; Y_b antisymmetric: 4 x 91), 224 equations."""
    n = 14
    E = np.diag(eta) @ e                                   # lower-index soldering E_{A a}
    gam_idx = [(nu, a, b) for nu in range(4) for a in range(4) for b in range(a, 4)]
    basis = so_basis(eta)
    nG, nW = len(gam_idx), 4 * len(basis)
    cols = []
    # Gamma unknowns
    for (nu, a, b) in gam_idx:
        col = np.zeros((n, 4, 4))                           # (A, alpha, beta)
        for (al, be) in {(a, b), (b, a)}:
            col[:, al, be] += E[:, nu]
        cols.append(col.ravel())
    # omega unknowns: -W_b E
    for bta in range(4):
        for W in basis:
            col = np.zeros((n, 4, 4))
            col[:, :, bta] = -(W @ E)
            cols.append(col.ravel())
    Amat = np.array(cols).T                                 # (224, 404)
    rhs = (np.diag(eta) @ De.reshape(n, 16)).reshape(n, 4, 4).ravel()
    return Amat, rhs, gam_idx, basis, E


def stab(eta, e):
    """{W in so(eta): W E = 0} as a list of matrices, via the Y-parametrisation."""
    basis = so_basis(eta)
    E = np.diag(eta) @ e
    Mx = np.array([(W @ E).ravel() for W in basis]).T
    N, r, _ = nullspace(Mx)
    return [sum(c * W for c, W in zip(N[:, j], basis)) for j in range(N.shape[1])]


def lie_structure(B):
    """ad matrices of the Lie algebra spanned by the matrices B (assumed closed)."""
    Bm = np.array([b.ravel() for b in B]).T
    pinv = np.linalg.pinv(Bm)
    ads = []
    for X in B:
        cols = []
        for Y in B:
            C = X @ Y - Y @ X
            c = pinv @ C.ravel()
            cols.append(c)
        ads.append(np.array(cols).T)
    resid = 0.0
    for i, X in enumerate(B):
        for j, Y in enumerate(B):
            C = X @ Y - Y @ X
            resid = max(resid, np.max(np.abs(C - sum(ads[i][k, j] * B[k] for k in range(len(B))))))
    return ads, resid


def killing(ads):
    n = len(ads)
    return np.array([[np.trace(ads[i] @ ads[j]) for j in range(n)] for i in range(n)])


def projectors(eta, e):
    E = np.diag(eta) @ e
    g = e.T @ np.diag(eta) @ e
    QT = E @ np.linalg.inv(g) @ E.T @ np.diag(eta)
    return QT, np.eye(14) - QT


@guarded('T1 kinematics: CM metricity counting, stab(e), mixed components')
def T1():
    ok = True
    out = {}
    for sig, eta in SIGS.items():
        for frame in ('adapted', 'boosted'):
            e = random_lorentz_soldering(eta)
            if frame == 'boosted':
                L = random_group_element(eta)
                # e has an upper tangent index; W acts on lower-index objects, so transform with eta L^{-T} eta
                e = np.diag(eta) @ np.linalg.inv(L).T @ np.diag(eta) @ e
            g = e.T @ np.diag(eta) @ e
            sg = signature(g)
            # run 2 (deviation): the adapted gauge of CM's (62)-(63), e^I = 0 on an open set, so d e^I = 0 at the point;
            # in the boosted frame the same data boosted by the constant L. Run 1 used unrestricted random d e.
            De0 = rng.normal(size=(14, 4, 4)); De0[4:] = 0.0
            De = De0 if frame == 'adapted' else np.einsum('AB,Bab->Aab', L, De0)
            # recorded: unrestricted random d e (run 1's data); the tangent-normal block is then the second
            # fundamental form of the soldering, fixed by d e^I (formula check in the adapted frame)
            Dr = rng.normal(size=(14, 4, 4))
            if frame == 'adapted':
                Ar, rr, gi_r, bas_r, Er = metricity_system(eta, e, Dr)
                solr = np.linalg.lstsq(Ar, rr, rcond=None)[0]
                sff = 0.0
                for bta in range(4):
                    c = solr[len(gi_r) + bta * len(bas_r): len(gi_r) + (bta + 1) * len(bas_r)]
                    W = sum(ci * Wb for ci, Wb in zip(c, bas_r))
                    lhs = W[4:, :4] @ Er[:4, :]
                    sff = max(sff, np.max(np.abs(lhs + (np.diag(eta) @ Dr.reshape(14, 16)).reshape(14, 4, 4)[4:, :, bta])))
                say('    recorded %s, unrestricted random d e: W_b[I, a] E_{a alpha} = -d_b E_{I alpha} to %.1e '
                    '(the mixed block is the second fundamental form, fixed by d e^I and removable by the gauge)'
                    % (sig, sff))
            Amat, rhs, gam_idx, basis, E = metricity_system(eta, e, De)
            sol, res, rank, sv = np.linalg.lstsq(Amat, rhs, rcond=None)
            resid = np.max(np.abs(Amat @ sol - rhs))
            N, r, s = nullspace(Amat)
            dimh = N.shape[1]
            # homogeneous: Gamma part zero, omega parts in stab(e)
            S = stab(eta, e)
            Sm = np.array([W.ravel() for W in S]).T
            PS = Sm @ np.linalg.pinv(Sm)
            gam_max, stab_res = 0.0, 0.0
            for j in range(dimh):
                v = N[:, j]
                gam_max = max(gam_max, np.max(np.abs(v[:len(gam_idx)])))
                for bta in range(4):
                    c = v[len(gam_idx) + bta * len(basis): len(gam_idx) + (bta + 1) * len(basis)]
                    W = sum(ci * Wb for ci, Wb in zip(c, basis))
                    stab_res = max(stab_res, np.max(np.abs(W.ravel() - PS @ W.ravel())))
            ads, lres = lie_structure(S)
            K = killing(ads)
            kp, kn, kz, _ = signature(K)
            # tangent-normal blocks of the particular solution and of the homogeneous basis
            QT, QN = projectors(eta, e)
            mixed = 0.0
            for bta in range(4):
                c = sol[len(gam_idx) + bta * len(basis): len(gam_idx) + (bta + 1) * len(basis)]
                W = sum(ci * Wb for ci, Wb in zip(c, basis))
                mixed = max(mixed, np.max(np.abs(QT @ W @ QN)), np.max(np.abs(QN @ W @ QT)))
            mixed_h = max(np.max(np.abs(QT @ W @ QN)) + np.max(np.abs(QN @ W @ QT)) for W in S)
            # Christoffel check: Gamma from the solution against the Levi-Civita connection of g at the point
            Gam = np.zeros((4, 4, 4))
            for k_, (nu, a, b) in enumerate(gam_idx):
                Gam[nu, a, b] = Gam[nu, b, a] = sol[k_]
            dg = np.einsum('Aag,Ab,AB->abg', De, e, np.diag(eta)) + np.einsum('Aa,Abg,AB->abg', e, De, np.diag(eta))
            # dg[a,b,g] = d_g g_ab
            gi = np.linalg.inv(g)
            GamLC = np.zeros((4, 4, 4))
            for nu in range(4):
                for a in range(4):
                    for b in range(4):
                        GamLC[nu, a, b] = 0.5 * sum(gi[nu, s] * (dg[s, a, b] + dg[s, b, a] - dg[a, b, s])
                                                    for s in range(4))
            chris = np.max(np.abs(Gam - GamLC))
            key = '%s %s' % (sig, frame)
            good = (resid < 1e-10 and dimh == 180 and gam_max < 1e-10 and stab_res < 1e-9 and len(S) == 45
                    and lres < 1e-9 and mixed < 1e-10 and mixed_h < 1e-10 and chris < 1e-10)
            exp_k = (21, 24) if sig == '(7,7)' else (0, 45)
            good &= (kn, kp) == (exp_k[0], exp_k[1]) if sig == '(7,7)' else (kp, kn) in ((0, 45), (45, 0))
            ok &= check('%s: consistent, 180-dim homogeneous = {Gamma=0} x R^4 (x) stab(e), stab = 45, mixed = 0, '
                        'Gamma = Christoffel' % key, good,
                        'g sig (%d+,%d-); resid %.1e; rank %d; dim hom %d; |Gam_hom| %.1e; stab resid %.1e; '
                        'dim stab %d; Killing (+%d, -%d, 0:%d); mixed %.1e/%.1e; |Gam - LC| %.1e'
                        % (sg[0], sg[1], resid, r, dimh, gam_max, stab_res, len(S), kp, kn, kz, mixed, mixed_h,
                           chris))
            out[key] = dict(resid=resid, rank=r, dim_hom=dimh, gamma_hom=gam_max, stab_resid=stab_res,
                            dim_stab=len(S), killing=(kp, kn, kz), mixed=mixed, mixed_hom=mixed_h, christoffel=chris,
                            metric_signature=sg[:2])
    REC['tests']['T1'] = out
    return ok


# ----------------------------------------------------------------------------------------------------------------
# T2: gauge kinetic form
# ----------------------------------------------------------------------------------------------------------------
def adapted_stab(eta):
    e = np.zeros((14, 4)); e[:4, :4] = np.eye(4)
    return stab(eta, e), e


def invariant_forms(ads, nrand=3):
    n = len(ads)
    iu = [(i, j) for i in range(n) for j in range(i, n)]
    def eqs(ad):
        rows = []
        for (p, q) in iu:
            Bpq = np.zeros((n, n)); Bpq[p, q] = Bpq[q, p] = 1.0
            M = ad.T @ Bpq + Bpq @ ad
            rows.append(M[np.triu_indices(n)])
        return np.array(rows).T
    blocks = []
    for _ in range(nrand):
        c = rng.normal(size=n)
        blocks.append(eqs(sum(ci * a for ci, a in zip(c, ads))))
    A = np.vstack(blocks)
    N, r, s = nullspace(A)
    forms = []
    for j in range(N.shape[1]):
        B = np.zeros((n, n))
        for k_, (p, q) in enumerate(iu):
            B[p, q] = B[q, p] = N[k_, j]
        forms.append(B)
    resid = 0.0
    for B in forms:
        for ad in ads:
            resid = max(resid, np.max(np.abs(ad.T @ B + B @ ad)))
    return forms, resid


def induced_form(S):
    """-1/4 R^{AB} R_{AB} on the gauge part: Q(W) = -tr(W W) (mixed-index W = Y eta)."""
    n = len(S)
    return np.array([[-np.trace(S[i] @ S[j]) for j in range(n)] for i in range(n)])


def rot(n, i, j, eta):
    """Generator of the (i, j) plane in the lower-index action (Y = E_ij - E_ji, W = Y eta)."""
    Y = np.zeros((n, n)); Y[i, j] = 1; Y[j, i] = -1
    return Y @ np.diag(eta)


def spinor_rep(W, eta, G):
    """S(W) = 1/4 X^{AB} G_A G_B with X^{AB} = (eta W eta)... for W = Y eta: X^{AB} = eta^{AA} Y_AB eta^{BB}... we use
    S = 1/4 sum_{AB} Y_AB G^A G^B with G^A = eta^{AA} G_A (the sign conventions do not affect traces of squares)."""
    Y = W @ np.diag(eta)                      # recover Y (eta^2 = 1)
    S = np.zeros_like(G[0], dtype=complex)
    for A in range(14):
        for B in range(14):
            if Y[A, B] != 0:
                S = S + 0.25 * Y[A, B] * (eta[A] * G[A]) @ (eta[B] * G[B])
    return S


def eig_space(M, val, tol=1e-8):
    w, V = np.linalg.eig(M)
    idx = np.abs(w - val) < tol
    Q, _ = np.linalg.qr(V[:, idx])
    return Q


def dynkin_ratios(eta, G):
    """tr_vec(X^2)/tr_fund(X^2) for X in so(6) (4 = Gamma_(6) = +i), su(2)_L and su(2)_R (2's = Gamma_(4) eigenspaces)."""
    G6 = prod([G[A] for A in range(4, 10)]).astype(complex)
    G4 = prod([G[A] for A in range(10, 14)]).astype(complex)
    V6 = eig_space(G6, 1j)                    # 64-dim = 16 copies of the 4
    Vp = eig_space(G4, 1.0); Vm = eig_space(G4, -1.0)
    out = {}
    X = rot(14, 4, 5, eta)
    S = spinor_rep(X, eta, G)
    tv = np.trace(X @ X).real
    tf = np.trace(V6.conj().T @ S @ S @ V6).real / (V6.shape[1] / 4)
    out['su4'] = tv / tf
    XL = rot(14, 10, 11, eta) + rot(14, 12, 13, eta)
    XR = rot(14, 10, 11, eta) - rot(14, 12, 13, eta)
    for lab, Xs in (('su2_a', XL), ('su2_b', XR)):
        S = spinor_rep(Xs, eta, G)
        tv = np.trace(Xs @ Xs).real
        tp = np.trace(Vp.conj().T @ S @ S @ Vp).real / (Vp.shape[1] / 2)
        tm = np.trace(Vm.conj().T @ S @ S @ Vm).real / (Vm.shape[1] / 2)
        tf = tp if abs(tp) > abs(tm) else tm
        out[lab] = tv / tf
        out[lab + '_acts_on'] = '+1' if abs(tp) > abs(tm) else '-1'
        out[lab + '_other_trace'] = min(abs(tp), abs(tm))
    return out


@guarded('T2 gauge kinetic form: invariant forms, signature of -1/4 R^AB R_AB, unified normalisation')
def T2():
    ok = True
    out = {}
    for sig, eta in SIGS.items():
        S, e = adapted_stab(eta)
        ads, lres = lie_structure(S)
        forms, fres = invariant_forms(ads)
        Q = induced_form(S)
        qp, qn, qz, w = signature(Q)
        # the compact part (rotations within a same-sign block) vs boosts
        comp = [W for W in S if np.allclose(W @ np.diag(eta), -(W @ np.diag(eta)).T)]
        key = sig
        if sig == '(7,7)':
            good = len(forms) == 1 and (qp, qn) == (21, 24) and fres < 1e-9
            lab = 'indefinite (21+, 24-): the 24 non-compact directions are ghosts when PS is healthy'
        else:
            good = len(forms) == 1 and (qp, qn) == (45, 0) and fres < 1e-9
            lab = 'definite (45+)'
        ok &= check('%s: one invariant form; induced form %s' % (sig, lab), good,
                    'dim invariant forms %d (resid %.1e); induced signature (+%d, -%d, 0:%d); Lie closure %.1e'
                    % (len(forms), fres, qp, qn, qz, lres))
        # the invariant form is proportional to the induced one
        if forms:
            B = forms[0]
            c = np.sum(B * Q) / np.sum(Q * Q)
            prop = np.max(np.abs(B - c * Q)) / np.max(np.abs(B))
            say('    invariant form = %.4f x induced form (rel. deviation %.1e)' % (c, prop))
        out[key] = dict(dim_invariant_forms=len(forms), invariant_resid=fres, induced_signature=(qp, qn, qz),
                        lie_closure=lres)
    G = gammas('(7,7)')
    dr = dynkin_ratios(SIGS['(7,7)'], G)
    vals = [dr['su4'], dr['su2_a'], dr['su2_b']]
    ok &= check('(7,7): tr_vec/tr_fund equal on su(4), su(2)_a, su(2)_b (g4 = gL = gR)',
                max(vals) - min(vals) < 1e-12 * max(abs(v) for v in vals),
                'ratios %.12f, %.12f, %.12f; su(2)_a acts on Gamma_(4) = %s, su(2)_b on %s (other traces %.1e, %.1e)'
                % (vals[0], vals[1], vals[2], dr['su2_a_acts_on'], dr['su2_b_acts_on'], dr['su2_a_other_trace'],
                   dr['su2_b_other_trace']))
    out['dynkin'] = dr
    REC['tests']['T2'] = out
    return ok


# ----------------------------------------------------------------------------------------------------------------
# T3: fermions
# ----------------------------------------------------------------------------------------------------------------
def sym_class(M, tol=1e-10):
    s = np.max(np.abs(M - M.T)); a = np.max(np.abs(M + M.T)); n = max(np.max(np.abs(M)), 1e-300)
    if s / n < tol:
        return 'symmetric'
    if a / n < tol:
        return 'antisymmetric'
    return 'neither'


@guarded('T3 fermions: one family, the invariant kinetic term, the canonical form')
def T3():
    ok = True
    out = {}
    eta = SIGS['(7,7)']
    G = gammas('(7,7)')
    J = G[0] @ G[1] @ G[2] @ G[3]
    Gs = prod(G)
    Gint = prod([G[A] for A in range(4, 14)])
    G6 = prod([G[A] for A in range(4, 10)])
    G4 = prod([G[A] for A in range(10, 14)])
    # (i)
    c1 = np.max(np.abs(J @ J + np.eye(128)))
    cm = 0.0
    for A in range(14):
        for B in range(A + 1, 14):
            if (A < 4) == (B < 4):
                GAB = G[A] @ G[B]
                cm = max(cm, np.max(np.abs(J @ GAB - GAB @ J)))
    cm = max(cm, np.max(np.abs(J @ Gs - Gs @ J)))
    ok &= check('(i) J^2 = -1; J commutes with spin(1,3), spin(6,4) and Gamma_*', c1 < 1e-12 and cm < 1e-12,
                '|J^2+1| %.1e, max |[J, .]| %.1e' % (c1, cm))
    # S_+ (real) and the J = +i space
    w, V = np.linalg.eigh(Gs)
    P = V[:, w > 0]                                   # 128 x 64 real, orthonormal
    Jp = P.T @ J @ P
    Vi = eig_space(Jp.astype(complex), 1j)            # 64 x 32 complex (in S_+ coordinates)
    Gint_p = P.T @ Gint @ P
    GI = Vi.conj().T @ Gint_p @ Vi
    lam_int = np.diag(GI)
    unif = np.max(np.abs(GI - lam_int[0] * np.eye(32)))
    ok &= check('(ii) S_+ = 64 real; J = +i space 32 complex; internal chirality uniform on it',
                P.shape[1] == 64 and Vi.shape[1] == 32 and unif < 1e-10,
                'Gamma_int on J=+i space = %s (deviation %.1e)' % (np.round(lam_int[0], 12), unif))
    # (iii) joint (Gamma_(6), Gamma_(4)) multiplicities on the J = +i space
    G6i = Vi.conj().T @ (P.T @ G6 @ P) @ Vi
    G4i = Vi.conj().T @ (P.T @ G4 @ P) @ Vi
    comm = np.max(np.abs(G6i @ G4i - G4i @ G6i))
    joint = {}
    for v4 in (1.0, -1.0):
        W4 = eig_space(G4i, v4)
        if W4.shape[1] == 0:
            continue
        G6w = W4.conj().T @ G6i @ W4
        ev = np.linalg.eigvals(G6w)
        for v6 in (1j, -1j):
            joint['(%s, %+d)' % ('+i' if v6 == 1j else '-i', int(v4))] = int(np.sum(np.abs(ev - v6) < 1e-8))
    good3 = (sorted(joint.values()) == [0, 0, 16, 16] and comm < 1e-10 and
             ((joint.get('(+i, +1)', 0) == 16 and joint.get('(-i, -1)', 0) == 16) or
              (joint.get('(+i, -1)', 0) == 16 and joint.get('(-i, +1)', 0) == 16)))
    ok &= check('(iii) J=+i space = (4,2,1) + (4bar,1,2) (x) Weyl 2: joint multiplicities 16 + 16', good3,
                '%s (commutator %.1e)' % (joint, comm))
    # (iv) the SO(7,7)-invariant bilinears
    Cp = prod([G[A] for A in POS77]); Cm = prod([G[A] for A in NEG77])
    classes = {}
    for lab, C in (('C+', Cp), ('C-', Cm)):
        for withJ in (False, True):
            cl = []
            for a in range(4):
                M = C @ (J if withJ else np.eye(128)) @ G[a]
                cl.append(sym_class(P.T @ M @ P))
            classes['%s%s Gamma^a' % (lab, ' J' if withJ else '')] = cl
    for k_, v in classes.items():
        say('    %-14s on S_+: %s' % (k_, v))
    good4 = (all(c == 'antisymmetric' for c in classes['C+ Gamma^a']) and
             all(c == 'antisymmetric' for c in classes['C- Gamma^a']) and
             all(c == 'symmetric' for c in classes['C- J Gamma^a']))
    ok &= check('(iv) C_+- Gamma^a antisymmetric (MW kinetic term vanishes); C- J Gamma^a symmetric', good4)
    # (v) the canonical form K0 = C- J Gamma^0 on S_+
    K0 = P.T @ (Cm @ J @ G[0]) @ P
    kp, kn, kz, wk = signature(K0)
    dev = np.max(np.abs(K0 + P.T @ G4 @ P))
    # which PS component is negative: K0 = -Gamma_(4), so negative where Gamma_(4) = +1
    ok &= check('(v) K0 = C- J Gamma^0 = -Gamma_(4) on S_+, signature (32, 32)',
                (kp, kn) == (32, 32) and dev < 1e-10,
                'signature (+%d, -%d, 0:%d); |K0 + Gamma_(4)| = %.1e; negative part: Gamma_(4) = +1' % (kp, kn, kz,
                                                                                                    dev))
    # (vi) the majorant insertion Gamma_(4)
    cl6 = [sym_class(P.T @ (Cm @ J @ G[a] @ G4) @ P) for a in range(4)]
    K1 = P.T @ (Cm @ J @ G[0] @ G4) @ P
    k1p, k1n, k1z, _ = signature(K1)
    ps_comm, boost_comm, ps_anti, boost_sym = 0.0, np.inf, True, True
    for A in range(4, 14):
        for B in range(A + 1, 14):
            GAB = G[A] @ G[B]
            same = eta[A] == eta[B]
            cmv = np.max(np.abs(G4 @ GAB - GAB @ G4))
            if same:
                ps_comm = max(ps_comm, cmv)
                ps_anti &= sym_class(P.T @ GAB @ P) == 'antisymmetric'
            else:
                boost_comm = min(boost_comm, cmv)
                boost_sym &= sym_class(P.T @ GAB @ P) == 'symmetric'
    good6 = (all(c == 'symmetric' for c in cl6) and (k1p, k1n) in ((64, 0), (0, 64)) and ps_comm < 1e-12 and
             boost_comm > 1e-6 and ps_anti and boost_sym)
    ok &= check('(vi) with Gamma_(4): kinetic term non-vanishing, canonical form definite, PS unitary, boosts not',
                good6, 'C- J Gamma^a Gamma_(4): %s; K0 Gamma_(4) signature (+%d, -%d); max |[G4, PS]| %.1e, '
                       'min |[G4, boost]| %.1e; PS antisymmetric %s; boosts symmetric %s'
                % (cl6, k1p, k1n, ps_comm, boost_comm, ps_anti, boost_sym))
    # recorded: the (1,13) control (Dirac form Gamma^0)
    Gc = gammas('(1,13)')
    herm0 = np.allclose(Gc[0].conj().T, Gc[0])
    antih = all(np.allclose(Gc[A].conj().T, -Gc[A]) for A in range(1, 14))
    can = Gc[0] @ Gc[0]
    say('    recorded (1,13): Gamma_0 Hermitian %s, the others anti-Hermitian %s; canonical form (Gamma^0)^2 = 1: %s'
        % (herm0, antih, np.allclose(can, np.eye(128))))
    out.update(joint=joint, classes=classes, K0_signature=(kp, kn, kz), K0_plus_G4=dev, K1_signature=(k1p, k1n, k1z),
               ps_comm=ps_comm, boost_comm=boost_comm, ps_antisymmetric=ps_anti, boosts_symmetric=boost_sym,
               control_113=dict(gamma0_hermitian=herm0, others_antihermitian=antih))
    REC['tests']['T3'] = out
    return ok


# ----------------------------------------------------------------------------------------------------------------
# T4: 4D curvature identities (the Stelle ghost)
# ----------------------------------------------------------------------------------------------------------------
@guarded('T4 4D identities: Riem^2 = 2C^2 - GB + R^2/3, Ric^2 = (C^2 - GB)/2 + R^2/3; Weyl^2 coefficient')
def T4():
    ok = True
    g = np.diag([1.0, -1.0, -1.0, -1.0]); gi = np.linalg.inv(g)
    worst = 0.0
    for trial in range(5):
        R = rng.normal(size=(4, 4, 4, 4))
        R = R - R.transpose(1, 0, 2, 3); R = R - R.transpose(0, 1, 3, 2); R = R + R.transpose(2, 3, 0, 1)
        # remove the totally antisymmetric part (algebraic Bianchi)
        A = np.zeros_like(R)
        for p in itertools.permutations(range(4)):
            sgn = np.linalg.det(np.eye(4)[list(p)])
            A += sgn * R.transpose(p)
        R = R - A / 24.0
        bian = np.max(np.abs(R + R.transpose(0, 2, 3, 1) + R.transpose(0, 3, 1, 2)))
        Ric = np.einsum('ac,abcd->bd', gi, R)
        Rs = np.einsum('bd,bd->', gi, Ric)
        Rup = np.einsum('ae,bf,cg,dh,efgh->abcd', gi, gi, gi, gi, R)
        Riem2 = np.einsum('abcd,abcd->', R, Rup)
        Ricup = gi @ Ric @ gi
        Ric2 = np.einsum('ab,ab->', Ric, Ricup)
        n = 4
        C = (R - (1.0 / (n - 2)) * (np.einsum('ac,bd->abcd', g, Ric) - np.einsum('ad,bc->abcd', g, Ric)
                                   - np.einsum('bc,ad->abcd', g, Ric) + np.einsum('bd,ac->abcd', g, Ric))
             + Rs / ((n - 1) * (n - 2)) * (np.einsum('ac,bd->abcd', g, g) - np.einsum('ad,bc->abcd', g, g)))
        tr = np.max(np.abs(np.einsum('ac,abcd->bd', gi, C)))
        Cup = np.einsum('ae,bf,cg,dh,efgh->abcd', gi, gi, gi, gi, C)
        C2 = np.einsum('abcd,abcd->', C, Cup)
        GB = Riem2 - 4 * Ric2 + Rs ** 2
        e1 = abs(Riem2 - (2 * C2 - GB + Rs ** 2 / 3)) / max(1, abs(Riem2))
        e2 = abs(Ric2 - ((C2 - GB) / 2 + Rs ** 2 / 3)) / max(1, abs(Ric2))
        worst = max(worst, e1, e2, tr, bian)
    ok &= check('identities on 5 random algebraic curvature tensors (eta_4 = diag(1,-1,-1,-1)); Weyl traceless', worst < 1e-10,
                'worst relative deviation %.1e' % worst)
    # the Weyl^2 coefficient of a R^2 - b Ric^2 + c' Riem^2
    a_, b_, c_ = rng.normal(size=3)
    w2 = c_ * 2 + (-b_) * 0.5
    say('    Weyl^2 coefficient of a R^2 - b Ric^2 + c\' Riem^2 = 2c\' - b/2 (e.g. %.6f at (a, b, c\') = (%.3f, %.3f, %.3f)); '
        'ghost-free iff c = 1/4 + b/4; R^2 coefficient a - b/4 (the scalaron) vanishes at CM\'s Gauss-Bonnet choice'
        % (w2, a_, b_, c_))
    REC['tests']['T4'] = dict(worst=worst)
    return ok


# ----------------------------------------------------------------------------------------------------------------
# T5: the majorant reduction
# ----------------------------------------------------------------------------------------------------------------
@guarded('T5 the majorant reduction: nabla M = 0, healthy PS, massive boosts')
def T5():
    ok = True
    eta = SIGS['(7,7)']
    e = random_lorentz_soldering(eta)
    De = rng.normal(size=(14, 4, 4)); De[4:] = 0.0        # run 2: the adapted gauge (d e^I = 0), as in T1
    Amat, rhs, gam_idx, basis, E = metricity_system(eta, e, De)
    Mj = np.diag([0.0] * 4 + [1.0] * 10)           # the majorant on the normal block (adapted frame), dM = 0 at the point
    rows = []
    for bta in range(4):
        for p in range(14):
            for q in range(p, 14):
                row = np.zeros(Amat.shape[1])
                for k_, W in enumerate(basis):
                    D = W @ Mj + Mj @ W.T
                    row[len(gam_idx) + bta * len(basis) + k_] = D[p, q]
                rows.append(row)
    Aext = np.vstack([Amat, np.array(rows)])
    rext = np.concatenate([rhs, np.zeros(len(rows))])
    sol, *_ = np.linalg.lstsq(Aext, rext, rcond=None)
    resid = np.max(np.abs(Aext @ sol - rext))
    N, r, s = nullspace(Aext)
    dimh = N.shape[1]
    # the homogeneous space: omega parts in so(6) + so(4)
    ps = [rot(14, i, j, eta) for i in range(4, 14) for j in range(i + 1, 14) if eta[i] == eta[j]]
    Pm = np.array([W.ravel() for W in ps]).T
    Pp = Pm @ np.linalg.pinv(Pm)
    res_ps, gam_max = 0.0, 0.0
    for j in range(dimh):
        v = N[:, j]
        gam_max = max(gam_max, np.max(np.abs(v[:len(gam_idx)])))
        for bta in range(4):
            c = v[len(gam_idx) + bta * len(basis): len(gam_idx) + (bta + 1) * len(basis)]
            W = sum(ci * Wb for ci, Wb in zip(c, basis))
            res_ps = max(res_ps, np.max(np.abs(W.ravel() - Pp @ W.ravel())))
    ok &= check('(i) with nabla M = 0: consistent, homogeneous space 84 = R^4 (x) (so(6) + so(4))',
                resid < 1e-10 and dimh == 84 and len(ps) == 21 and res_ps < 1e-9 and gam_max < 1e-10,
                'resid %.1e; dim hom %d; PS dim %d; projection residual %.1e; |Gam_hom| %.1e'
                % (resid, dimh, len(ps), res_ps, gam_max))
    Q = induced_form(ps)
    qp, qn, qz, _ = signature(Q)
    ok &= check('(ii) induced form on so(6) + so(4) definite', (qp, qn) in ((21, 0), (0, 21)),
                'signature (+%d, -%d, 0:%d)' % (qp, qn, qz))
    dr = dynkin_ratios(eta, gammas('(7,7)'))
    vals = [dr['su4'], dr['su2_a'], dr['su2_b']]
    ok &= check('(iii) g4 = gL = gR survives', max(vals) - min(vals) < 1e-12 * max(abs(v) for v in vals),
                'ratios %s' % np.round(vals, 12))
    # (iv) the dynamical majorant: m^2(X) = |X^T M + M X|^2 on so(6,4) (vector action on the 10-dim normal space)
    etaN = eta[4:]
    SN = []
    for i in range(10):
        for j in range(i + 1, 10):
            Y = np.zeros((10, 10)); Y[i, j] = 1; Y[j, i] = -1
            SN.append(np.diag(etaN) @ Y)          # vector action X = eta Y: X^T eta + eta X = 0
    MN = np.eye(10)
    def dM(X):
        return X.T @ MN + MN @ X
    m2 = np.array([[np.sum(dM(X) * dM(Y)) for Y in SN] for X in SN])
    mp, mn, mz, wm = signature(m2)
    # the massive directions are exactly the boosts
    boosts = [k_ for k_, X in enumerate(SN) if not np.allclose(X, -X.T)]
    Bm = np.zeros((45, len(boosts)))
    for c, k_ in enumerate(boosts):
        Bm[k_, c] = 1
    wv, Vv = np.linalg.eigh(m2)
    massive = Vv[:, wv > 1e-9 * wv.max()]
    overlap = np.linalg.norm(massive - Bm @ (Bm.T @ massive))
    ok &= check('(iv) dynamical majorant: 24 positive masses (exactly the boosts), 21 zeros',
                (mp, mn, mz) == (24, 0, 21) and overlap < 1e-9,
                'mass form (+%d, -%d, 0:%d); boosts %d; overlap residual %.1e' % (mp, mn, mz, len(boosts), overlap))
    REC['tests']['T5'] = dict(dim_hom=dimh, induced=(qp, qn, qz), dynkin=dr, mass_form=(mp, mn, mz))
    return ok


# ----------------------------------------------------------------------------------------------------------------
startup()
res = {}
for part in (C0, T1, T2, T3, T4, T5):
    res[part.__name__] = part()

say('\n' + '=' * 100 + '\nVERDICT\n' + '=' * 100)
for k, v in REC['status'].items():
    say('  %-100s %s' % (k, v))
t1 = REC['tests'].get('T1', {})
t2 = REC['tests'].get('T2', {})
t3 = REC['tests'].get('T3', {})
if res['C0'] is not True or not t1 or any(v['dim_hom'] != 180 or v['resid'] > 1e-10 for v in t1.values()):
    overall = 'INCONCLUSIVE'
    inv = red = '-'
else:
    gauge_indef = t2.get('(7,7)', {}).get('induced_signature', (0, 0))[:2] == (21, 24)
    ferm_indef = tuple(t3.get('K0_signature', (0, 0, 0))[:2]) == (32, 32)
    inv = 'GHOSTS' if (gauge_indef or ferm_indef) else 'HEALTHY'
    red = 'HEALTHY-BY-REDUCTION' if (res['T5'] is True and t3.get('K1_signature', (0, 0, 0))[:2] in ((64, 0), (0, 64))
                                     and t3.get('ps_antisymmetric')) else 'FAIL'
    overall = inv + ' / ' + red
say('\n  invariant theory: %s (gauge form indefinite: %s; fermion canonical form indefinite: %s)'
    % (inv, t2.get('(7,7)', {}).get('induced_signature'), t3.get('K0_signature')))
say('  reduced theory:   %s' % red)
say('\n  OVERALL: %s' % overall)
REC['verdict'] = overall
REC['seconds'] = round(time.time() - T0, 1)
(RESULTS / 'cmk_run.json').write_text(json.dumps(REC, indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist')
                                                 else (float(o) if isinstance(o, (np.floating,)) else str(o))),
                                      encoding='utf-8')
say('record written: cmk_run.json; %.0f s' % (time.time() - T0))

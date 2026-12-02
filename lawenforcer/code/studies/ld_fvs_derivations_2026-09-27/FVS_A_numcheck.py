"""FVS_A_numcheck.py -- pointwise check of the hand-derived scalar-sector component equations against the FULL
nonlinear D-dimensional field equations, linearised by complex-step differentiation (exact to rounding).

Method.  Coordinates x^mu (flat, p of them), stereographic y on S^{n1}(R1), z on S^{n2}(R2).  Background metric,
background fluxes F_i = c_i vol(S^{n_i}), Lambda tuned to flat M_p (K = 0, our case).  Perturbation = the general
(un-gauge-fixed) scalar-sector ansatz of FVS_A_scalar.py with RANDOM amplitudes, 4D profile e^{kappa.x} (kappa a random
real p-vector, so box_x -> kappa^2), explicit harmonic polynomials Y_1(y) Y_2(z).  The full equations
     E_MN = R_MN - Tbar_MN ,   M_i = nabla^M F_{i, M N_2 .. N_{n_i}}
are evaluated with g -> g + i d h, F -> F + i d dB (d = 1e-30) at a random point; Im/d is the exact linearisation.
The (a_i b_i), (a_i b_j) blocks of E and the all-on-sphere component of M_i are then projected on the harmonic
structures g_ab Y, nabla_(a nabla_b) Y, nabla_a nabla_b Y, eps^g_{..} nabla_g Y and compared with
     coefficient(g_ab Y)            = -E80_i/(2 n_i)
     coefficient(nabla_(a nabla_b)Y)= -E79_i/2
     coefficient(nabla_a nabla_b Y) = -E83/2
     coefficient(eps^g nabla_g Y)   =  E84_i/c_i
(all times e^{kappa.x}), with E79..E84 the general-gauge expressions of FVS_A_scalar.py.  The residual of each
projection (the part of the numerical tensor NOT of the predicted harmonic form) is reported too.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
import sys, itertools, math, time
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
import sympy as sp

DEL = 1e-30


def say(*a):
    print(' '.join(str(x) for x in a), flush=True)


def perm_parity(seq):
    seq = list(seq); s = 1
    for i in range(len(seq)):
        while seq[i] != i:
            j = seq[i]; seq[i], seq[j] = seq[j], seq[i]; s = -s
    return s


def run(p, ns, R2s, ks, seed, harm_choice=0):
    t0 = time.time()
    rng = np.random.default_rng(seed)
    n1, n2 = ns
    D = p + n1 + n2
    xs = sp.symbols('x0:%d' % p)
    ys = sp.symbols('y0:%d' % n1)
    zs = sp.symbols('z0:%d' % n2)
    X = list(xs) + list(ys) + list(zs)
    idx_x = list(range(p)); idx_y = list(range(p, p + n1)); idx_z = list(range(p + n1, D))
    R = [sp.sqrt(sp.nsimplify(R2s[0])), sp.sqrt(sp.nsimplify(R2s[1]))]
    Rn = [float(R[0]), float(R[1])]
    c2 = [2.0 * (n1 - 1) / R2s[0], 2.0 * (n2 - 1) / R2s[1]]        # K = 0
    c = [math.sqrt(c2[0]), math.sqrt(c2[1])]
    Lam = sum((n - 1) * cc / 4.0 for n, cc in zip(ns, c2))
    # background conformal factors
    ry = sum(v ** 2 for v in ys); rz = sum(v ** 2 for v in zs)
    Om = [2 * R[0] / (1 + ry), 2 * R[1] / (1 + rz)]
    # embedding coordinates and harmonic polynomials
    u = [R[0] * 2 * v / (1 + ry) for v in ys] + [R[0] * (1 - ry) / (1 + ry)]
    w = [R[1] * 2 * v / (1 + rz) for v in zs] + [R[1] * (1 - rz) / (1 + rz)]

    def harm(e, k, alt):
        if k == 0:
            return sp.Integer(1)
        if k == 1:
            return e[0] + sp.Rational(3, 7) * e[1]
        if k == 2:
            return e[0] * e[1] + sp.Rational(2, 5) * (e[2] ** 2 - e[-1] ** 2) if alt == 0 else e[1] * e[2]
        if k == 3:
            return e[0] * e[1] * e[2] + sp.Rational(1, 3) * e[0] * (e[0] ** 2 - 3 * e[-1] ** 2) if len(e) > 3 else e[0] * (e[0] ** 2 - 3 * e[1] ** 2)
        raise ValueError
    Y1 = harm(u, ks[0], harm_choice); Y2 = harm(w, ks[1], harm_choice)
    lam = [-ks[0] * (ks[0] + n1 - 1) / R2s[0], -ks[1] * (ks[1] + n2 - 1) / R2s[1]]
    Y = Y1 * Y2
    kap = rng.normal(size=p) * 0.6
    eta = np.diag([-1.0] + [1.0] * (p - 1))
    kap2 = float(kap @ eta @ kap)
    pw = sp.exp(sum(float(kap[m]) * xs[m] for m in range(p)))       # e^{kappa_mu x^mu} (kappa with lower index)
    # random amplitudes
    amp = dict(A=rng.normal(), h0=rng.normal(), h1=rng.normal(), phi0=rng.normal(), phi1=rng.normal(),
               th=rng.normal(), C0=rng.normal(), C1=rng.normal(), b0=rng.normal(), b1=rng.normal())
    if ks[0] < 2: amp['phi0'] = 0.0
    if ks[1] < 2: amp['phi1'] = 0.0
    if ks[0] == 0: amp['C0'] = amp['b0'] = amp['th'] = 0.0
    if ks[1] == 0: amp['C1'] = amp['b1'] = amp['th'] = 0.0
    # background metric
    gb = sp.zeros(D, D)
    for m in idx_x: gb[m, m] = eta[m, m]
    for a in idx_y: gb[a, a] = Om[0] ** 2
    for a in idx_z: gb[a, a] = Om[1] ** 2
    # background Christoffels (symbolic, needed for nabla nabla Y) -- only within each sphere
    def sph_hess(Yf, coords, Omf):
        n = len(coords)
        H = sp.zeros(n, n)
        lo = sp.log(Omf)
        dl = [sp.diff(lo, v) for v in coords]
        for a in range(n):
            for b in range(n):
                # Gamma^c_ab = delta^c_a dl_b + delta^c_b dl_a - delta_ab dl^c   (conformally flat)
                gam = lambda cc: (dl[b] if cc == a else 0) + (dl[a] if cc == b else 0) - (dl[cc] if a == b else 0)
                H[a, b] = sp.diff(Yf, coords[a], coords[b]) - sum(gam(cc) * sp.diff(Yf, coords[cc]) for cc in range(n))
        return H
    # perturbation h (symbolic, general gauge)
    sumh = amp['h0'] + amp['h1']
    h = sp.zeros(D, D)
    for m in idx_x:
        h[m, m] = (amp['A'] - sumh / (p - 2)) * eta[m, m] * Y * pw
    Hy = sph_hess(Y1, ys, Om[0]); Hz = sph_hess(Y2, zs, Om[1])
    for a_, a in enumerate(idx_y):
        for b_, b in enumerate(idx_y):
            tr = sp.Integer(0)
            h[a, b] = (amp['h0'] / n1 * (Om[0] ** 2 if a == b else 0) * Y1
                       + amp['phi0'] * (Hy[a_, b_] - (Om[0] ** 2 if a == b else 0) * lam[0] / n1 * Y1)) * Y2 * pw
    for a_, a in enumerate(idx_z):
        for b_, b in enumerate(idx_z):
            h[a, b] = (amp['h1'] / n2 * (Om[1] ** 2 if a == b else 0) * Y2
                       + amp['phi1'] * (Hz[a_, b_] - (Om[1] ** 2 if a == b else 0) * lam[1] / n2 * Y2)) * Y1 * pw
    for a_, a in enumerate(idx_y):
        for b_, b in enumerate(idx_z):
            h[a, b] = h[b, a] = amp['th'] * sp.diff(Y1, ys[a_]) * sp.diff(Y2, zs[b_]) * pw
    for m in idx_x:
        for a_, a in enumerate(idx_y):
            h[m, a] = h[a, m] = amp['C0'] * float(kap[m]) * sp.diff(Y1, ys[a_]) * Y2 * pw
        for a_, a in enumerate(idx_z):
            h[m, a] = h[a, m] = amp['C1'] * float(kap[m]) * sp.diff(Y2, zs[a_]) * Y1 * pw
    # form potentials B_i (n_i - 1 legs on sphere i): b eps^g_{a2..an} d_g Y, eps_{g a2..} = Om^n epsbar, raise g: Om^-2
    def potential(sidx, coords, Omf, bamp):
        n = len(coords)
        comps = {}
        if bamp == 0.0:
            return comps
        for S in itertools.combinations(range(n), n - 1):
            gmiss = [g for g in range(n) if g not in S][0]
            sgn = perm_parity([gmiss] + list(S))
            comps[tuple(sidx[s] for s in S)] = bamp * sgn * Omf ** n * Omf ** (-2) * sp.diff(Y, coords[gmiss]) * pw
        return comps
    Bp = [potential(idx_y, ys, Om[0], amp['b0']), potential(idx_z, zs, Om[1], amp['b1'])]

    def dform(comps, rank):   # (dB)_{S} for sorted S of size rank+1, symbolic
        out = {}
        if not comps:
            return out
        for S in itertools.combinations(range(D), rank + 1):
            tot = 0
            for s in range(rank + 1):
                rest = S[:s] + S[s + 1:]
                if rest in comps:
                    tot += (-1) ** s * sp.diff(comps[rest], X[S[s]])
            if tot != 0:
                out[S] = tot
        return out
    dF = [dform(Bp[0], n1 - 1), dform(Bp[1], n2 - 1)]
    Fb = [{tuple(idx_y): c[0] * Om[0] ** n1}, {tuple(idx_z): c[1] * Om[1] ** n2}]
    say('   [%.1fs] symbolic ansatz built; |dF5 comps| = %d, |dF3 comps| = %d' % (time.time() - t0, len(dF[0]), len(dF[1])))
    # random evaluation point
    pt = np.concatenate([rng.normal(size=p) * 0.3, rng.normal(size=n1) * 0.5, rng.normal(size=n2) * 0.5])
    subs = dict(zip(X, pt))
    # numeric arrays: g, dg, ddg for background and h (lambdify with cse)
    # --- derivatives by a 50-digit central-difference stencil (step 1e-15; truncation ~1e-30, rounding ~1e-20) ---
    import mpmath as mp
    mp.mp.dps = 50
    HST = mp.mpf('1e-15')
    ptm = [mp.mpf(repr(float(v))) for v in pt]

    def jets(exprs):
        """value, first and second derivatives of a list of scalar expressions at pt (mpmath stencil)."""
        f = sp.lambdify(X, exprs, 'mpmath')
        def ev(dx):
            return [mp.mpf(v) for v in f(*[ptm[q] + dx.get(q, 0) for q in range(D)])]
        f0 = ev({})
        m = len(exprs)
        v0 = np.array([float(v) for v in f0])
        d1 = np.zeros((D, m)); d2 = np.zeros((D, D, m))
        fp = {}; fm = {}
        for q in range(D):
            fp[q] = ev({q: HST}); fm[q] = ev({q: -HST})
            d1[q] = [float((a - b) / (2 * HST)) for a, b in zip(fp[q], fm[q])]
            d2[q, q] = [float((a - 2 * c + b) / HST ** 2) for a, b, c in zip(fp[q], fm[q], f0)]
        for q in range(D):
            for r in range(q + 1, D):
                pp = ev({q: HST, r: HST}); pm = ev({q: HST, r: -HST}); mpp = ev({q: -HST, r: HST}); mm = ev({q: -HST, r: -HST})
                d2[q, r] = d2[r, q] = [float((a - b - c + d) / (4 * HST ** 2)) for a, b, c, d in zip(pp, pm, mpp, mm)]
        return v0, d1, d2

    def arrays(Mat):
        ent = [(a, b) for a in range(D) for b in range(a, D)]
        v0, d1, d2 = jets([Mat[a, b] for a, b in ent])
        G = np.zeros((D, D)); dG = np.zeros((D, D, D)); ddG = np.zeros((D, D, D, D))
        for e, (a, b) in enumerate(ent):
            G[a, b] = G[b, a] = v0[e]
            dG[:, a, b] = dG[:, b, a] = d1[:, e]
            ddG[:, :, a, b] = ddG[:, :, b, a] = d2[:, :, e]
        return G, dG, ddG
    Gb, dGb, ddGb = arrays(gb)
    Gh, dGh, ddGh = arrays(h)
    say('   [%.1fs] metric arrays evaluated' % (time.time() - t0))

    def form_arrays(comps, rank):
        """dense antisymmetric array of the form and its first derivatives at pt"""
        keys = list(comps)
        F = np.zeros((D,) * rank); dFa = np.zeros((D,) + (D,) * rank)
        if not keys:
            return F, dFa
        v0, d1, d2 = jets([comps[k] for k in keys])
        for ii, S in enumerate(keys):
            for perm in itertools.permutations(range(rank)):
                sgn = perm_parity(perm)
                T = tuple(S[q] for q in perm)
                F[T] = sgn * v0[ii]
                for q in range(D):
                    dFa[(q,) + T] = sgn * d1[q, ii]
        return F, dFa
    FbA = [form_arrays(Fb[0], n1), form_arrays(Fb[1], n2)]
    dFA = [form_arrays(dF[0], n1), form_arrays(dF[1], n2)]
    say('   [%.1fs] form arrays evaluated' % (time.time() - t0))

    # full nonlinear equations with complex-step perturbation
    eps = 1j * DEL
    g = Gb + eps * Gh; dg = dGb + eps * dGh; ddg = ddGb + eps * ddGh
    gi = np.linalg.inv(g)
    dgi = -np.einsum('ab,qbc,cd->qad', gi, dg, gi)
    # Gamma^a_{bc} = 1/2 g^{ad}(d_b g_dc + d_c g_db - d_d g_bc);   dg[q,a,b] = d_q g_ab
    Gl = 0.5 * (np.einsum('bdc->dbc', dg) + np.einsum('cdb->dbc', dg) - dg)     # Gamma_{d bc}
    Gam = np.einsum('ad,dbc->abc', gi, Gl)
    # d_e Gamma^a_bc
    dGl = 0.5 * (np.einsum('ebdc->edbc', ddg) + np.einsum('ecdb->edbc', ddg) - np.einsum('edbc->edbc', ddg))
    # careful: ddg[q,r,a,b] = d_q d_r g_ab ;  d_e (d_b g_dc) = ddg[e,b,d,c]
    dGl = 0.5 * (np.einsum('ebdc->edbc', ddg) + np.einsum('ecdb->edbc', ddg) - np.einsum('edbc->edbc', ddg))
    dGam = np.einsum('ead,dbc->eabc', dgi, Gl) + np.einsum('ad,edbc->eabc', gi, dGl)
    # R_bc = d_a Gam^a_bc - d_c Gam^a_ba + Gam^a_ad Gam^d_bc - Gam^a_cd Gam^d_ba
    Ric = (np.einsum('aabc->bc', dGam) - np.einsum('caba->bc', dGam)
           + np.einsum('aad,dbc->bc', Gam, Gam) - np.einsum('acd,dba->bc', Gam, Gam))
    sqrt_parts = None
    That = 2 * Lam / (D - 2) * g
    Max = []
    for i, n in enumerate(ns):
        F = FbA[i][0] + eps * dFA[i][0]
        dFf = FbA[i][1] + eps * dFA[i][1]
        Fu = F.copy()
        for ax in range(1, n):
            Fu = np.moveaxis(np.tensordot(gi, Fu, axes=([1], [ax])), 0, ax)
        FF = np.tensordot(F, Fu, axes=(list(range(1, n)), list(range(1, n))))
        Fup = np.tensordot(gi, Fu, axes=([1], [0]))
        F2 = np.sum(F * Fup)
        That = That + FF / (2 * math.factorial(n - 1)) - (n - 1) / (2 * (D - 2) * math.factorial(n)) * F2 * g
        # Maxwell: nabla^M F_{M N2..Nn} = g^{MA}(d_A F_{M..} - Gam^B_{AM} F_{B..} - sum_k Gam^B_{A N_k} F_{M..B..})
        covd = dFf.copy()
        covd = covd - np.einsum('bam,b...->am...', Gam, F)
        for k in range(1, n):
            # subtract Gam^B_{A N_k} F_{M .. B(at k) ..}
            t = np.tensordot(Gam, F, axes=([0], [k]))        # indices: A, N_k, [F without axis k]
            # t axes: (A, Nk, M, others...) with others in original order skipping k
            t = np.moveaxis(t, 1, k + 1)                      # put N_k back at position k (+1 for A)
            covd = covd - t
        div = np.einsum('am,am...->...', gi, covd)
        Max.append(div.imag / DEL)
    E = (Ric - That).imag / DEL
    say('   [%.1fs] field equations linearised' % (time.time() - t0))
    # zeroth-order check: background equations
    E0 = (Ric - That).real
    say('   background residual max|R - Tbar| = %.2e' % np.max(np.abs(E0)))

    # predictions
    ex = float(sp.exp(sum(float(kap[mm]) * pt[mm] for mm in range(p))))
    m2 = kap2
    lt = lam[0] + lam[1]
    B = [c[0] * amp['b0'], c[1] * amp['b1']]
    hh = [amp['h0'], amp['h1']]; ph = [amp['phi0'], amp['phi1']]
    Cd = [kap2 * amp['C0'], kap2 * amp['C1']]
    Psi = p * amp['A'] - 2.0 / (p - 2) * sumh
    R2 = list(R2s)
    gco = [(ns[i] - 1) / ns[i] * lam[i] + (ns[i] - 1) / R2[i] for i in range(2)]
    Dd = [Cd[i] + hh[i] / ns[i] + gco[i] * ph[i] + lam[1 - i] * amp['th'] for i in range(2)]
    PD = [Psi - 2 * Dd[i] for i in range(2)]
    ts = sum((ns[k] - 1) / (D - 2) * (c2[k] * hh[k] - 2 * lam[k] * B[k]) for k in range(2))
    E79 = [(m2 + lt + 2 * (ns[i] - 1) / R2[i]) * ph[i] + PD[i] for i in range(2)]
    E80 = [(m2 + lt) * hh[i] + lam[i] * PD[i] - (ns[i] - 1) * c2[i] * hh[i] + 2 * ns[i] * lam[i] * B[i] + ns[i] * ts for i in range(2)]
    E83 = (m2 + lt) * amp['th'] + Psi - Dd[0] - Dd[1] + B[0] + B[1]
    E84 = [(m2 + lt) * B[i] + c2[i] / 2 * PD[i] + c2[i] * gco[i] * ph[i] - (ns[i] - 1) / ns[i] * c2[i] * hh[i] for i in range(2)]
    # numeric harmonic structures at pt
    fY = sp.lambdify(X, [Y1, Y2] + [sp.diff(Y1, v) for v in ys] + [sp.diff(Y2, v) for v in zs]
                     + [Hy[a, b] for a in range(n1) for b in range(n1)] + [Hz[a, b] for a in range(n2) for b in range(n2)], 'numpy')
    vv = np.array(fY(*pt), dtype=float)
    y1, y2 = vv[0], vv[1]; o = 2
    dy1 = vv[o:o + n1]; o += n1
    dy2 = vv[o:o + n2]; o += n2
    Hyn = vv[o:o + n1 * n1].reshape(n1, n1); o += n1 * n1
    Hzn = vv[o:o + n2 * n2].reshape(n2, n2)
    res = {}
    ok = True

    def fit(Tnum, structs):
        A = np.array([s.ravel() for s in structs]).T
        coef, *_ = np.linalg.lstsq(A, Tnum.ravel(), rcond=None)
        resid = np.linalg.norm(Tnum.ravel() - A @ coef) / max(np.linalg.norm(Tnum), 1e-300)
        return coef, resid
    for i, (sid, n, Hn, gdiag, yv, yo) in enumerate([(idx_y, n1, Hyn, Gb[p, p], y1, y2), (idx_z, n2, Hzn, Gb[p + n1, p + n1], y2, y1)]):
        blk = E[np.ix_(sid, sid)]
        gs = gdiag * np.eye(n) * yv * yo
        lamv = lam[i]
        traceless = (Hn - gdiag * np.eye(n) * lamv / n * yv) * yo
        structs = [gs] + ([traceless] if ks[i] >= 2 else [])
        coef, resid = fit(blk, structs)
        predP = -E80[i] / (2 * n) * ex
        say('   sphere %d (n=%d): coef[g Y] = %+.12e  pred -E80/(2n) = %+.12e   rel.diff %.1e' % (i, n, coef[0], predP, abs(coef[0] - predP) / max(abs(predP), 1e-300)))
        ok &= abs(coef[0] - predP) <= 1e-8 * max(abs(predP), 1e-3)
        if ks[i] >= 2:
            predQ = -E79[i] / 2 * ex
            say('                coef[nabla_(a nabla_b)Y] = %+.12e  pred -E79/2 = %+.12e   rel.diff %.1e' % (coef[1], predQ, abs(coef[1] - predQ) / max(abs(predQ), 1e-300)))
            ok &= abs(coef[1] - predQ) <= 1e-8 * max(abs(predQ), 1e-3)
        say('                projection residual (non-harmonic part) %.1e' % resid)
        ok &= resid < 1e-8
    if ks[0] >= 1 and ks[1] >= 1:
        blk = E[np.ix_(idx_y, idx_z)]
        st = np.outer(dy1, dy2)
        coef, resid = fit(blk, [st])
        pred = -E83 / 2 * ex
        say('   mixed block: coef[nabla_a nabla_i Y] = %+.12e  pred -E83/2 = %+.12e  rel.diff %.1e ; residual %.1e' % (coef[0], pred, abs(coef[0] - pred) / max(abs(pred), 1e-300), resid))
        ok &= abs(coef[0] - pred) <= 1e-8 * max(abs(pred), 1e-3) and resid < 1e-8
    # Maxwell, all-on-sphere component: structure W_{a2..an} = eps_{g a2..an} g^{gd} d_d Y
    for i, (sid, n, dyv, yo, Omsq) in enumerate([(idx_y, n1, dy1, y2, Gb[p, p]), (idx_z, n2, dy2, y1, Gb[p + n1, p + n1])]):
        if ks[i] == 0:
            continue
        Mi = Max[i][np.ix_(*([sid] * (n - 1)))]
        W = np.zeros((n,) * (n - 1))
        for perm in itertools.permutations(range(n), n - 1):
            gmiss = [g_ for g_ in range(n) if g_ not in perm][0]
            W[perm] = perm_parity((gmiss,) + perm) * Omsq ** (n / 2) / Omsq * dyv[gmiss] * yo
        coef, resid = fit(Mi, [W])
        pred = E84[i] / c[i] * ex
        say('   Maxwell %d (F_%d): coef[eps^g nabla_g Y] = %+.12e  pred E84/c = %+.12e  rel.diff %.1e ; residual %.1e' % (i, n, coef[0], pred, abs(coef[0] - pred) / max(abs(pred), 1e-300), resid))
        ok &= abs(coef[0] - pred) <= 1e-8 * max(abs(pred), 1e-3) and resid < 1e-8
    say('   [%.1fs] -> %s' % (time.time() - t0, 'PASS' if ok else 'FAIL'))
    return ok


if __name__ == '__main__':
    allok = True
    cases = [
        (3, (3, 2), (1.0, 0.64), (2, 2), 1),
        (3, (3, 2), (1.0, 1.7), (2, 1), 2),
        (4, (5, 3), (1.0, 1 / 0.77 ** 2), (2, 2), 3),
        (4, (5, 3), (1.0, 1 / 0.77 ** 2), (3, 2), 4),
        (4, (5, 3), (1.0, 1 / 0.77 ** 2), (1, 2), 5),
        (4, (5, 3), (1.0, 1 / 0.77 ** 2), (2, 0), 6),
        (4, (5, 3), (1.0, 1 / 0.77 ** 2), (0, 3), 7),
    ]
    for (p, ns, R2s, ks, seed) in cases:
        say('=' * 100)
        say('case p=%d, (n1,n2)=%s, (R1^2,R2^2)=(%.4f,%.4f), harmonic levels (k,l)=%s, seed %d' % (p, ns, R2s[0], R2s[1], ks, seed))
        try:
            allok &= run(p, ns, R2s, ks, seed)
        except Exception as e:
            import traceback; traceback.print_exc(); allok = False
    say('\nNUMCHECK overall:', 'PASS' if allok else 'FAIL')

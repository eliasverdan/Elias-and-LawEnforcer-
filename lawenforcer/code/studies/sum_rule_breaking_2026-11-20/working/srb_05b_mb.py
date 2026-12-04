"""srb_05b_mb.py -- Test SRB, M-b continued: the heavy partner H' in consistent gauge settings, and both columns.

srb_05_mb.py run B2 put H' (the doublet orthogonal to the light Higgs in the up column of the spectral span) with its
spectral couplings into the PS phase, H' carrying the gauge interactions of the T15 component of a (15,2,2), but with the
gauge running of Test A's content (no other (15,2,2) components).  It found dM_t = -2.67 GeV.  The settings below make the
gauge content consistent with where H' lives:
 B4  H' in the (15,2,2) (as B2) and the whole (15,2,2) in the PS gauge running (content F1+F2+F3; = M-c set +F3 plus the
     spectral couplings of its colour-singlet doublets; its octet and triplet components carry no Yukawa couplings: the
     record declares their family matrices free, BIG Rem. "three-family menu");
 B5  the record's spectral-span reading ("a second bidoublet with the family matrices of the (15,2,2)"): H' a second
     complex (1,2,2) gauge-wise, light Higgs a mixture of two (1,2,2)'s (no SU(4) charge, as in Test A's scheme), PS gauge
     running with one more complex bidoublet;
 B6  B5 with the down columns as well (the SU(2)_R mirror: h_d with y_b = y_t(h), y_tau = y_nu(h), and H_d' with
     y_b(H_d') = y_t(H'), y_tau(H_d') = y_nu(H')); light Higgs = h at m_R (sin(beta) = 0.013 from P1 changes nothing at
     this level, P1 vs A').
Method, scheme, read-out as srb_05_mb.py (general one-loop formulas on explicit matrices, quartic tensor run directly,
gauge trajectory from the engine's fit with the stated content at each n, pole relation at mu = M_t).

EXPECTED OUTCOME (written before the first run): B4 lands near Test A (M-c +F3 gave +2.74, B2 gave -2.67: net within
about +-1 GeV of 181.3).  B5 is close to B2 (the SU(4) charge of H' mattered little in B1), i.e. about 178.5-179.5 GeV.
B6 adds the down-column portals (positive dM_t, as h_d did in P1) and a small negative wave-function effect: within 1 GeV
of B5.  None reaches 172.57 GeV.
Usage: py -3.11 -u srb_05b_mb.py > srb_05b_mb_output.txt
"""
import math, itertools
import numpy as np
from scipy.optimize import brentq
import srb_lib as L
E = L.E
say = L.say
L.provenance(__file__, call_engine_startup=False)
PI = math.pi
K1 = E.K1
I = E.INPUTS
rec = {}

T4 = E.su_gens(4); T2 = E.su_gens(2)
I2, I4, I15 = np.eye(2), np.eye(4), np.eye(15)
# z = [Phi (4) | Phi2 (4) | Sigma (60) | Delta (8)] -> 76 complex
OP, OP2, OS, OD, NC = 0, 4, 8, 68, 76
fABC = np.zeros((15, 15, 15))
for A in range(15):
    for B in range(15):
        comm = T4[A] @ T4[B] - T4[B] @ T4[A]
        for C in range(15):
            fABC[A, B, C] = (-2j * np.trace(comm @ T4[C])).real
Tadj = [-1j * fABC[B] for B in range(15)]


def gen(kind, T, B=None):
    t = np.zeros((NC, NC), complex)
    if kind == '4':
        t[OS:OD, OS:OD] = np.kron(Tadj[B], I4)
        t[OD:, OD:] = np.kron(T, I2)
    elif kind == 'L':
        for o in (OP, OP2):
            t[o:o + 4, o:o + 4] = np.kron(T, I2)
        t[OS:OD, OS:OD] = np.kron(I15, np.kron(T, I2))
    elif kind == 'R':
        for o in (OP, OP2):
            t[o:o + 4, o:o + 4] = -np.kron(I2, T.T)
        t[OS:OD, OS:OD] = np.kron(I15, -np.kron(I2, T.T))
        t[OD:, OD:] = np.kron(I4, T)
    return t


GENS = [gen('4', T4[B], B) for B in range(15)] + [gen('L', T) for T in T2] + [gen('R', T) for T in T2]
GRP = np.array([0] * 15 + [1] * 3 + [2] * 3)
SR = np.array([E.real_form(t) for t in GENS])
NS = 2 * NC
C2_unit = [-(SR[A] @ SR[A]) for A in range(21)]


def ferm_gen(kind, T):
    t = np.zeros((16, 16), complex)
    if kind == '4':
        t[:8, :8] = np.kron(T, I2); t[8:, 8:] = np.kron(-T.conj(), I2)
    elif kind == 'L':
        t[:8, :8] = np.kron(I4, T)
    elif kind == 'R':
        t[8:, 8:] = np.kron(I4, -T.conj())
    return t


FG = [ferm_gen('4', T) for T in T4] + [ferm_gen('L', T) for T in T2] + [ferm_gen('R', T) for T in T2]


def theta_of_n(n, branch=+1):
    r = branch * math.sqrt(n)
    return math.atan2(1 - r, math.sqrt(3) + r / math.sqrt(3))


def field_vectors(th, Hloc, col):
    """real basis vectors (4 per doublet: a0 x, a0 y, a1 x, a1 y) of the light (h) and heavy (H') doublets of column col.
    h = cos(th) Phi + sin(th) X, H' = -sin(th) Phi + cos(th) X with X = Sigma^{15} (Hloc 'S15') or Phi2 (Hloc 'P2')."""
    out = []
    for (ca, cb) in ((math.cos(th), math.sin(th)), (-math.sin(th), math.cos(th))):
        vs = []
        for a in (0, 1):
            iP = OP + 2 * a + col
            iX = (OS + 4 * 14 + 2 * a + col) if Hloc == 'S15' else (OP2 + 2 * a + col)
            for part in (0, 1):
                v = np.zeros(NS); v[part * NC + iP] = ca; v[part * NC + iX] = cb
                vs.append(v)
        out.append(vs)
    return out          # [h vectors (4), H' vectors (4)]


def setup(th, Hloc, with_down):
    hu, Hu = field_vectors(th, Hloc, 0)
    vecs = hu + Hu
    if with_down:
        hd, Hd = field_vectors(th, Hloc, 1)
        vecs += hd + Hd
    v = np.zeros(NS); v[OD + 6 + 0] = 1.0
    vecs.append(v)
    return np.array(vecs).T


def yukawas(cpl, f, with_down):
    """cpl: list of (column, y_quark, y_lepton) per doublet in the order of setup()."""
    nr = 4 * len(cpl) + 1
    Y = np.zeros((nr, 16, 16), complex)
    for k, (col, yq, yl) in enumerate(cpl):
        for a in (0, 1):
            for alpha in range(4):
                y = yq if alpha < 3 else yl
                Lf, Rf = 2 * alpha + a, 8 + 2 * alpha + col
                for part, ph in ((0, 1.0), (1, -1j)):
                    idx = 4 * k + 2 * a + part
                    Y[idx, Lf, Rf] += ph * y / math.sqrt(2); Y[idx, Rf, Lf] += ph * y / math.sqrt(2)
    Y[nr - 1, 14, 14] = f
    return Y


def sym4(Tn):
    out = np.zeros_like(Tn)
    for p in itertools.permutations(range(4)):
        out += Tn.transpose(p)
    return out / 24.0


def spectral_quartic(Y, g):
    Mb = Y[:, :8, 8:]; Rb = Y[:, 8:, 8:]
    Md = np.conj(Mb).transpose(0, 2, 1); Rd = np.conj(Rb).transpose(0, 2, 1)
    TD = np.einsum('aij,bjk,ckl,dli->abcd', Mb, Md, Mb, Md).real
    TP = np.einsum('aij,bjk,ckl,dli->abcd', Md, Mb, Rb, Rd).real
    TM = np.einsum('aij,bjk,ckl,dli->abcd', Rb, Rd, Rb, Rd).real
    return 24.0 * sym4(TD + 2 * TP + 0.5 * TM) / (4 * g * g)


class Model:
    def __init__(self, P):
        self.P = P
        self.nr = P.shape[1]
        Pm = np.einsum('Aab,Bbc->ABac', SR, SR)
        Pm = Pm + Pm.transpose(1, 0, 2, 3)
        self.PmR = np.einsum('ai,ABab,bj->ABij', P, Pm, P)
        self.C2R = [P.T @ C2_unit[A] @ P for A in range(21)]

    def beta(self, lam, Y, g):
        gw = g[GRP] ** 2
        nr = self.nr
        L2 = np.einsum('abef,efcd->abcd', lam, lam)
        L2 = L2 + L2.transpose(0, 2, 1, 3) + L2.transpose(0, 3, 2, 1)
        W = np.sqrt(gw)[:, None] * np.sqrt(gw)[None, :]
        Pw = self.PmR * W[:, :, None, None]
        A1 = np.einsum('ABab,ABcd->abcd', Pw, Pw)
        A = A1 + A1.transpose(0, 2, 1, 3) + A1.transpose(0, 3, 2, 1)
        Cs = sum(w * c for w, c in zip(gw, self.C2R))
        Yd = np.conj(Y).transpose(0, 2, 1)
        M = np.einsum('aij,bjk->abik', Y, Yd)
        Tt = (M.reshape(nr * nr, 256) @ M.transpose(0, 1, 3, 2).reshape(nr * nr, 256).T).real.reshape(nr, nr, nr, nr)
        H = 6.0 * sym4(Tt)
        Y2 = np.einsum('aij,bij->ab', np.conj(Y), Y).real

        def legs(Mx):
            return (np.einsum('ae,ebcd->abcd', Mx, lam) + np.einsum('be,aecd->abcd', Mx, lam)
                    + np.einsum('ce,abed->abcd', Mx, lam) + np.einsum('de,abce->abcd', Mx, lam))
        bl = L2 - 4 * H + 3 * A + legs(Y2) - 3 * legs(Cs)
        CF = sum(w * (t @ t) for w, t in zip(gw, FG))
        Y2F = np.einsum('bij,bjk->ik', Yd, Y)
        bY = (0.5 * (np.einsum('ij,ajk->aik', Y2F.T, Y) + np.einsum('aij,jk->aik', Y, Y2F))
              + 2 * np.einsum('bij,ajk,bkl->ail', Y, Yd, Y) + np.einsum('ba,bij->aij', Y2, Y)
              - 3 * (np.einsum('ij,ajk->aik', CF.T, Y) + np.einsum('aij,jk->aik', Y, CF)))
        return K1 * bl, K1 * bY


def run_ps(model, lam0, Y0, gsol, tL, tR):
    nr = model.nr; nl = nr ** 4; shY = Y0.shape

    def rhs(t, z):
        lam = z[:nl].reshape(nr, nr, nr, nr)
        Y = (z[nl:nl + Y0.size] + 1j * z[nl + Y0.size:]).reshape(shY)
        bl, bY = model.beta(lam, Y, gsol(t)[:3])
        return np.concatenate([bl.ravel(), bY.real.ravel(), bY.imag.ravel()])
    z0 = np.concatenate([lam0.ravel(), Y0.real.ravel(), Y0.imag.ravel()])
    sol = E.integrate(rhs, tL, tR, z0, rtol=1e-9, atol=1e-11)
    z = sol.y[:, -1]
    return z[:nl].reshape(nr, nr, nr, nr), (z[nl:nl + Y0.size] + 1j * z[nl + Y0.size:]).reshape(shY)


def evaluate(n, mode, cache):
    with L.swap('composite', mode['content']):
        cfg = E.default_cfg()
        x, _ = E.gauge_fit(n, cfg, cache.get('x'))
        cache['x'] = x
        trA = E.down_run(x, n, cfg, dense=True)
    seg = trA.segments[0][0]
    tR, tL = x[0], x[0] + x[1]
    g = math.sqrt(4 * PI / x[2])
    th = theta_of_n(n, mode.get('branch', 1))
    yq_h = g * math.cos(th) + g / math.sqrt(3) * math.sin(th); yl_h = g * math.cos(th) - math.sqrt(3) * g * math.sin(th)
    yq_H = -g * math.sin(th) + g / math.sqrt(3) * math.cos(th); yl_H = -g * math.sin(th) - math.sqrt(3) * g * math.cos(th)
    key = ('model', round(th, 12), mode['Hloc'], mode['down'])
    if key not in cache:
        cache.clear(); cache['x'] = x
        cache[key] = Model(setup(th, mode['Hloc'], mode['down']))
    model = cache[key]
    cpl = [(0, yq_h, yl_h), (0, yq_H, yl_H)]
    if mode['down']:
        cpl += [(1, yq_h, yl_h), (1, yq_H, yl_H)]
    Y0 = yukawas(cpl, 2 * g, mode['down'])
    lam0 = spectral_quartic(Y0, g)
    lam, Y = run_ps(model, lam0, Y0, seg.sol, tL, tR)
    ih, isx = 0, model.nr - 1
    lh, lhs, ls = lam[ih, ih, ih, ih] / 6, lam[ih, ih, isx, isx] / 2, lam[isx, isx, isx, isx] / 6
    lamSM = lh - lhs ** 2 / ls
    ytSM = math.sqrt(2) * Y[0, 0, 8].real
    g1, g2, g3 = E.match_ps_to_sm(trA.yps_m[:3])
    sm = E.integrate(E.sm_rhs, tR, math.log(I['MZ']), [g1, g2, g3, ytSM, lamSM], args=(2, False), dense=True)

    def sc(Mx):
        yy = sm.sol(math.log(Mx))
        return E.invert_pole(yy[4], yy[3], I['alphas'])[1] - Mx
    Ms = brentq(sc, 100, 320, xtol=1e-11)
    yy = sm.sol(math.log(Ms))
    Mh, Mt = E.invert_pole(yy[4], yy[3], I['alphas'])
    # PS boundedness proxy: quartic tensor positive on random directions at m_R and at Lambda (sampled)
    rng = np.random.default_rng(3)
    vmin = []
    for T in (lam0, lam):
        vals = []
        for k in range(4000):
            p = rng.normal(size=model.nr); p /= np.linalg.norm(p)
            vals.append(np.einsum('abcd,a,b,c,d->', T, p, p, p, p) / 24.0)
        vmin.append(min(vals))
    return dict(n=n, theta=th, Mh=Mh, Mt=Mt, lam_match=lamSM, lh=lh, lhs=lhs, ls=ls, yt_mR=ytSM, mR=math.exp(tR),
                Lambda=math.exp(tL), g=g, Vmin_Lambda=vmin[0], Vmin_mR=vmin[1])


def fit(mode, n0):
    cache = {}
    for w in (0.3, 0.6, 1.0):
        a, b = max(0.05, n0 - w), min(3.0, n0 + w)
        fa = evaluate(a, mode, cache)['Mh'] - L.MH_T
        fb = evaluate(b, mode, cache)['Mh'] - L.MH_T
        if fa * fb < 0:
            ns = brentq(lambda n: evaluate(n, mode, cache)['Mh'] - L.MH_T, a, b, xtol=1e-7)
            return evaluate(ns, mode, cache)
    return None


F1 = [('1', '2', '2', 1)]; F2 = [('4', '1', '2', 1)]; F3 = [('15', '2', '2', 1)]
MODES = [('B4', dict(Hloc='S15', down=False, content=F1 + F2 + F3), 2.3),
         ('B5', dict(Hloc='P2', down=False, content=F1 + F2 + F1), 2.25),
         ('B6', dict(Hloc='P2', down=True, content=F1 + F2 + F1), 2.25)]
for (lab, mode, n0) in MODES:
    try:
        r = fit(mode, n0)
    except Exception as ex:
        say('%s failed: %s' % (lab, ex)); rec[lab] = dict(error=str(ex)); continue
    if r is None:
        say('%s: no n*' % lab); rec[lab] = None; continue
    say('%s (H\' in %s, down columns %s, gauge content %s): n* = %.5f  M_t = %.3f  M_h = %.3f  lam(m_R) = %+.5f  '
        'y_t(m_R) = %.5f  m_R = %.4e  Lambda = %.4e  g = %.5f' %
        (lab, mode['Hloc'], mode['down'], [s[0] for s in mode['content']], r['n'], r['Mt'], r['Mh'], r['lam_match'],
         r['yt_mR'], r['mR'], r['Lambda'], r['g']))
    say('     quartic positivity on 4000 random tracked-field directions: min V4/|phi|^4 at Lambda %.4g, at m_R %.4g'
        % (r['Vmin_Lambda'], r['Vmin_mR']))
    rec[lab] = r
    L.save('srb_05b_mb.json', rec)
say('\nDONE')

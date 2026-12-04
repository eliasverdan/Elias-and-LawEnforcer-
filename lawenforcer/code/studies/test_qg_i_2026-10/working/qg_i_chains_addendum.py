"""Test QG-I, post-run sensitivity on ACT's released chains (20 Oct 2026; written after the referee pass; decides nothing).

P5 (QG_I_FROZEN.txt) approximates the P-ACT-LB-BK18 posterior as a Gaussian in n_s times a half-Gaussian in r. That stays
the frozen statistic: nothing here changes a frozen label or the verdict. This file re-evaluates the data label on ACT's
released MCMC chains (NOTE sec. 9 F3), downloaded with the user's permission on 20 Oct 2026.

Data (read as data only; nothing in the download is executed):
  ACT DR6.02 MCMC chains, R model, NASA LAMBDA, https://lambda.gsfc.nasa.gov/data/act/chains/r/ (dated 2025-03-18):
  - p-actlite-bk-l-b_r_camb (P-ACT-LB-BK18): Planck PR3 lite (ACT cuts) + low-l TT, EE + ACT DR6 + ACT/Planck lensing
    + DESI 2024 BAO + BK18; LCDM + r; CAMB 1.5.0 at its default pivots, k_* = 0.05 Mpc^-1 for n_s and for r.
  - p-actlite-bk_r_camb (P-ACT-BK18): the same without lensing and BAO. Context for referee S4, not deciding.
  LAMBDA lists no DESI DR2 counterpart (its only BAO tag is DESI 2024).
Points: run 1's N_* per B case (qg_i_run1.json; B5 and B6 have one N_* for both signs), r = 8/N^2, each with two n_s:
  1 - 2/N (frozen P4) and the referee's Mukhanov-Sasaki value (referee_checks/rc1_data_output.txt sec. C).
Method (fixed in this file before its first run):
  M1 Burn-in: the first 30 % of each chain's rows (Cobaya ran with burn_in 0). Variants: 20 % and 50 %.
  M2 Coordinates u = (n_s - mean)/sd, v = r/sd(r) (weighted chain moments). N_eff = weight-expanded rows / tau, with
     tau the integrated autocorrelation time (Sokal window, c = 5) averaged over n_s and r, per chain.
  M3 KDE: weighted Gaussian kernel with covariance h^2 Sigma (Sigma = weighted covariance of (u, v)), h = c N_eff^(-1/6)
     (Scott, d = 2), reflected at the prior edge r = 0 (p(z) + p(Rz), exactly normalised); linear binning on a 0.02
     grid and FFT convolution. Bandwidth check: c = 0.5, 0.7, 1, 1.4, 2.
  M4 KDE-vc: M3 after the variance-preserving shrinkage z -> zbar + sqrt(1 - h^2)(z - zbar) (West 1993). It removes the
     kernel's O(h^2) broadening of the tails, which biases plain M3 low in s by construction.
  M5 HPD level of a point z0: CL = mass of {p > p(z0)} on the grid; s = sqrt2 erfcinv(1 - CL) (P5's 2D convention).
     Labels as P5: CONSISTENT for s < 2, TENSION for 2 <= s <= 3, EXCLUDED for s > 3.
  M6 Cross-checks: SP = Gaussian n_s | r (weighted linear regression on the chains) times a reflected, variance-
     preserving 1D KDE of r (h = 1.06 sd(r) N_eff^(-1/5)); SP-tg = the same with a truncated-Gaussian fit of r; P5's own
     form with the chains' mean, sd and r_95/1.96; a leave-one-chain-out jackknife at c = 1; the burn-in variants.
  M7 Reading: the chains SETTLE a label if KDE-vc at c = 0.7, 1, 1.4 and SP, each +- its jackknife error, all lie in one
     P5 band. Otherwise the label is BOUNDARY on the chains.
Added after the first run (20 Oct 2026, 11:00; sections A-G and their code are unchanged):
  H  KDE resolution: the KDE resolves a point only if the chain weight outside its contour amounts to >= 5 independent
     samples (weight / tau). SP-CF: SP with a Cornish-Fisher conditional shape at the chains' measured skewness and
     excess kurtosis, at their 1-sigma heavy- and light-lower-tail ends (errors sqrt(6/N_eff), sqrt(24/N_eff)), and at
     the 2-sigma heavy end. Reason: on P-ACT-LB-BK18 the first run found no chain weight outside most points'
     contours, so the KDE there extrapolates, and SP's Gaussian tail carries the reading.
  V  Validation on synthetic draws from P5's own form (Gaussian x half-Gaussian; analytic HPD level known): KDE, KDE-vc
     and SP at the chains' N_eff (40 seeds) and at 1e5 and 1e6 draws.
  K  K8 on the chains: Starobinsky at N = 50, 55, 60 (r = 12/N^2; n_s = 1 - 2/N and the referee's MS values), against
     ACT's statements that it "lies on the 2 sigma boundary of P-ACT-LB" and is disfavoured at >~2 sigma for
     50 < N < 60 (2503.14454 v2 sec. IV.4, Fig. 10; I1).
Run: python -I qg_i_chains_addendum.py PLB_DIR P_DIR > qg_i_chains_addendum_output.txt
     PLB_DIR and P_DIR are the extracted chain folders. python -I keeps them, and the working directory, off sys.path.
     Writes qg_i_chains_addendum.json next to this file.
"""
import hashlib
import json
import math
import os
import platform
import site
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.append(site.getusersitepackages())        # numpy, scipy, yaml: python -I turns the user site off
sys.path.append(HERE)                              # qg_i_common; the chain folders never go on sys.path

import numpy as np  # noqa: E402
import scipy  # noqa: E402
import yaml  # noqa: E402
from scipy.optimize import minimize  # noqa: E402
from scipy.signal import fftconvolve  # noqa: E402
from scipy.special import erfc, erfcinv, ndtr  # noqa: E402

import qg_i_common as Q  # noqa: E402

DATASETS = (('P-ACT-LB-BK18', 'p-actlite-bk-l-b_r_camb'), ('P-ACT-BK18', 'p-actlite-bk_r_camb'))
FROZEN_FORM = {'P-ACT-LB-BK18': Q.DATA['P-ACT-LB-BK18'],          # I1, the frozen inputs
               'P-ACT-BK18': (0.9709, 0.0038, 0.038 / 1.96)}       # referee S4 context: P-ACT, 2503.14452 sec. VIII.3
CASES = (('B1a', 'B1a'), ('B1b', 'B1b'), ('B2', 'B2'), ('B3', 'B3'), ('B4', 'B4'), ('B5', 'B5ag+'), ('B6', 'B6ag+'))
VERSIONS = ('ABP', 'MS')                                          # n_s = 1 - 2/N (P4); Mukhanov-Sasaki (referee M1)
BURN = 0.3                                                        # M1
BURN_VARIANTS = (0.2, 0.5)
CS = (0.5, 0.7, 1.0, 1.4, 2.0)                                    # M3 bandwidth check
CS_READ = (0.7, 1.0, 1.4)                                         # M7
GRID_D = 0.02                                                     # M3 grid (units of sd)
GRID_L = 14.0
NODES = np.arange(-GRID_L, GRID_L + 0.5 * GRID_D, GRID_D)
NN = len(NODES)
J0 = NN // 2                                                      # node of v = 0
COLW = np.ones(NN - J0)
COLW[0] = 0.5                                                     # trapezoid weight of the v = 0 row
R_D = 2.5e-5                                                      # M6 1D r grid
R_L = 0.25
TAU_WINDOW = 5.0


# ------------------------------------------------------------------------------------------------------------ inputs
def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def load_points():
    """Run 1's N_*, r = 8/N^2 and 1 - 2/N per case; the referee's MS n_s from rc1_data_output.txt sec. C."""
    run = json.load(open(os.path.join(HERE, 'qg_i_run1.json')))
    byname = {c['name']: c for c in run['cases']}
    for a, b in (('B5ag+', 'B5ag-'), ('B6ag+', 'B6ag-')):
        if byname[a]['N'] != byname[b]['N'] or byname[a]['r'] != byname[b]['r']:
            raise SystemExit('ABORT: %s and %s differ' % (a, b))
    lines = open(os.path.join(HERE, 'referee_checks', 'rc1_data_output.txt')).read().splitlines()
    i0 = [i for i, ln in enumerate(lines) if ln.startswith('C. Exact Starobinsky')][0]
    i1 = [i for i, ln in enumerate(lines) if ln.startswith('D. ')][0]
    ms = {}
    for ln in lines[i0:i1]:
        f = ln.split()
        if len(f) == 8 and f[0] in byname:
            ms[f[0]] = (float(f[1]), float(f[2]), float(f[6]))
    pts = []
    for label, key in CASES:
        c = byname[key]
        N_tab, abp_tab, ns_ms = ms[key]
        if abs(N_tab - c['N']) > 6e-4 or abs(abp_tab - c['n_s']) > 6e-6:
            raise SystemExit('ABORT: rc1_data_output.txt row %s does not match run 1' % key)
        pts.append(dict(case=label, N=c['N'], r=c['r'], ns={'ABP': c['n_s'], 'MS': ns_ms},
                        s_run1=c['data']['P-ACT-LB-BK18']['s']))
    return pts


def load_ref_ms():
    """The referee's MS n_s at the reference N = 50, 55, 60 (rc1_data_output.txt sec. C, rows 'ref')."""
    lines = open(os.path.join(HERE, 'referee_checks', 'rc1_data_output.txt')).read().splitlines()
    i0 = [i for i, ln in enumerate(lines) if ln.startswith('C. Exact Starobinsky')][0]
    i1 = [i for i, ln in enumerate(lines) if ln.startswith('D. ')][0]
    out = {}
    for ln in lines[i0:i1]:
        f = ln.split()
        if len(f) == 8 and f[0] == 'ref':
            out[int(round(float(f[1])))] = float(f[6])
    if sorted(out) != [50, 55, 60]:
        raise SystemExit('ABORT: reference rows not found in rc1_data_output.txt')
    return out


class Chains:
    """The four Cobaya chains of one dataset: weight, n_s, r per row, plus configuration read from the yaml files."""

    def __init__(self, folder, root):
        self.parts, self.files = [], []
        for i in (1, 2, 3, 4):
            path = os.path.join(folder, '%s.%d.txt' % (root, i))
            with open(path) as f:
                names = f.readline().lstrip('#').split()
            data = np.loadtxt(path, comments='#')
            w = data[:, names.index('weight')]
            if not np.all(w == np.round(w)) or w.min() < 1:
                raise SystemExit('ABORT: non-integer weights in %s' % path)
            self.parts.append((w, data[:, names.index('ns')], data[:, names.index('r')]))
            self.files.append((os.path.basename(path), len(w), sha256_file(path)))
        y = yaml.safe_load(open(os.path.join(folder, root + '.updated.yaml')))
        self.likelihoods = list(y['likelihood'].keys())
        self.prior_ns = y['params']['ns']['prior']
        self.prior_r = y['params']['r']['prior']
        self.camb_version = y['theory']['camb'].get('version')
        self.pivot_keys = [k for k in (y['theory']['camb'].get('extra_args') or {}) if 'pivot' in k.lower()]
        self.rm1_stop = y['sampler']['mcmc'].get('Rminus1_stop')
        ck = yaml.safe_load(open(os.path.join(folder, root + '.checkpoint')))
        self.converged = ck['sampler']['mcmc']['converged']
        self.rm1_last = ck['sampler']['mcmc']['Rminus1_last']

    def cut(self, burn, drop=None):
        ws, ns, rs, ids = [], [], [], []
        for k, (w, n, r) in enumerate(self.parts):
            if k == drop:
                continue
            i0 = int(round(burn * len(w)))
            ws.append(w[i0:])
            ns.append(n[i0:])
            rs.append(r[i0:])
            ids.append(np.full(len(w) - i0, k))
        return np.concatenate(ws), np.concatenate(ns), np.concatenate(rs), np.concatenate(ids)


# ---------------------------------------------------------------------------------------------------- chain statistics
def tau_int(x, c=TAU_WINDOW):
    """Integrated autocorrelation time with Sokal's adaptive window (the emcee convention)."""
    x = np.asarray(x, float) - np.mean(x)
    n = len(x)
    f = np.fft.rfft(x, n=2 * n)
    acf = np.fft.irfft(f * np.conjugate(f))[:n]
    acf /= acf[0]
    taus = 2.0 * np.cumsum(acf) - 1.0
    m = np.arange(n) < c * taus
    win = int(np.argmin(m)) if not m.all() else n - 1
    return float(taus[win])


def neff_of(ch, burn):
    taus, total = [], 0.0
    for (w, n, r) in ch.parts:
        i0 = int(round(burn * len(w)))
        wi = w[i0:].astype(int)
        nn, rr = np.repeat(n[i0:], wi), np.repeat(r[i0:], wi)
        t = (tau_int(nn), tau_int(rr))
        taus.append(t)
        total += len(nn) / (0.5 * (t[0] + t[1]))
    return total, taus


def wmoments(w, ns, r):
    W = w.sum()
    mn, mr = (w * ns).sum() / W, (w * r).sum() / W
    sn = math.sqrt((w * (ns - mn)**2).sum() / W)
    sr = math.sqrt((w * (r - mr)**2).sum() / W)
    rho = (w * (ns - mn) * (r - mr)).sum() / (W * sn * sr)
    return mn, sn, mr, sr, rho


def wquant(x, w, q):
    o = np.argsort(x)
    cw = np.cumsum(w[o])
    cw = (cw - 0.5 * w[o]) / cw[-1]
    return float(np.interp(q, cw, x[o]))


def regression(w, ns, r):
    W = w.sum()
    mn, mr = (w * ns).sum() / W, (w * r).sum() / W
    beta = (w * (r - mr) * (ns - mn)).sum() / (w * (r - mr)**2).sum()
    mu0 = mn - beta * mr
    res = ns - mu0 - beta * r
    sc = math.sqrt((w * res**2).sum() / W)
    return mu0, beta, sc, res


def gelman_rubin(w, x, ids):
    means, var = [], []
    for k in np.unique(ids):
        m = ids == k
        mk = np.average(x[m], weights=w[m])
        means.append(mk)
        var.append(np.average((x[m] - mk)**2, weights=w[m]))
    return float(np.var(means, ddof=1) / np.mean(var))


# ----------------------------------------------------------------------------------------------------------- 2D KDE
def bin2d(u, v, w):
    fu, fv = (u - NODES[0]) / GRID_D, (v - NODES[0]) / GRID_D
    iu, iv = np.floor(fu).astype(np.int64), np.floor(fv).astype(np.int64)
    if iu.min() < 0 or iv.min() < 0 or iu.max() >= NN - 1 or iv.max() >= NN - 1:
        raise SystemExit('ABORT: samples outside the KDE grid')
    du, dv = fu - iu, fv - iv
    H = np.zeros(NN * NN)
    for a, b, ww in ((0, 0, (1 - du) * (1 - dv)), (1, 0, du * (1 - dv)), (0, 1, (1 - du) * dv), (1, 1, du * dv)):
        H += np.bincount((iu + a) * NN + (iv + b), weights=w * ww, minlength=NN * NN)
    return H.reshape(NN, NN)


def kernel2d(hcov):
    s = math.sqrt(max(hcov[0, 0], hcov[1, 1]))
    m = int(math.ceil(7.0 * s / GRID_D))
    off = np.arange(-m, m + 1) * GRID_D
    X, Y = np.meshgrid(off, off, indexing='ij')
    inv = np.linalg.inv(hcov)
    K = np.exp(-0.5 * (inv[0, 0] * X * X + 2.0 * inv[0, 1] * X * Y + inv[1, 1] * Y * Y))
    return K / (K.sum() * GRID_D**2)


def kde2d(u, v, w, h, Sigma, vc):
    """M3/M4: the reflected KDE on the v >= 0 nodes, and its raw integral (a check of binning and reflection)."""
    if vc:
        a = math.sqrt(1.0 - h * h)
        W = w.sum()
        ub, vb = (w * u).sum() / W, (w * v).sum() / W
        u, v = ub + a * (u - ub), vb + a * (v - vb)
    P = np.clip(fftconvolve(bin2d(u, v, w), kernel2d(h * h * Sigma), mode='same') / w.sum(), 0.0, None)
    Pr = P[:, J0:] + P[:, J0::-1]                  # p(u, v) + p(u, -v) for v >= 0
    raw = float((Pr * COLW[None, :]).sum() * GRID_D**2)
    return Pr, raw


def interp2d(Pr, u0, v0):
    fu, fv = (np.asarray(u0) - NODES[0]) / GRID_D, np.asarray(v0) / GRID_D
    iu, iv = np.floor(fu).astype(np.int64), np.floor(fv).astype(np.int64)
    du, dv = fu - iu, fv - iv
    return ((1 - du) * (1 - dv) * Pr[iu, iv] + du * (1 - dv) * Pr[iu + 1, iv]
            + (1 - du) * dv * Pr[iu, iv + 1] + du * dv * Pr[iu + 1, iv + 1])


def out_mass(Pr, p0):
    M = Pr * COLW[None, :]
    return float(M[Pr <= p0].sum() / M.sum())


def s_of_out(p):
    return math.sqrt(2.0) * float(erfcinv(p)) if p > 0.0 else float('inf')


def kde_points(u, v, w, h, Sigma, zuv, vc):
    Pr, raw = kde2d(u, v, w, h, Sigma, vc)
    out = []
    for (u0, v0) in zuv:
        p0 = float(interp2d(Pr, u0, v0))
        po = out_mass(Pr, p0)
        out.append(dict(s=s_of_out(po), out=po, p0=p0))
    return out, Pr, raw


def kde_exact(u, v, w, h, Sigma, u0, v0):
    """Direct summation of the reflected plain KDE at one point (checks the binned grid)."""
    hcov = h * h * Sigma
    inv = np.linalg.inv(hcov)
    tot = 0.0
    for pv in (v0, -v0):
        du, dv = u0 - u, pv - v
        tot += (w * np.exp(-0.5 * (inv[0, 0] * du * du + 2.0 * inv[0, 1] * du * dv + inv[1, 1] * dv * dv))).sum()
    return tot / (w.sum() * 2.0 * math.pi * math.sqrt(np.linalg.det(hcov)))


# --------------------------------------------------------------------------------------------- M6 semi-parametric
def rkde(r, w, h, vc=True):
    """Reflected (r >= 0) 1D KDE of r with the variance-preserving shrinkage; returns (grid, density)."""
    if vc:
        W = w.sum()
        rb = (w * r).sum() / W
        sd = math.sqrt((w * (r - rb)**2).sum() / W)
        r = rb + math.sqrt(1.0 - (h / sd)**2) * (r - rb)
    nodes = np.arange(-R_L, R_L + 0.5 * R_D, R_D)
    j0 = len(nodes) // 2
    f = (r - nodes[0]) / R_D
    i = np.floor(f).astype(np.int64)
    d = f - i
    H = (np.bincount(i, weights=w * (1 - d), minlength=len(nodes))
         + np.bincount(i + 1, weights=w * d, minlength=len(nodes)))[:len(nodes)]
    m = int(math.ceil(7.0 * h / R_D))
    off = np.arange(-m, m + 1) * R_D
    K = np.exp(-0.5 * (off / h)**2)
    K /= K.sum() * R_D
    P = np.clip(fftconvolve(H, K, mode='same') / w.sum(), 0.0, None)
    return nodes[j0:], P[j0:] + P[j0::-1]


def tg_fit(r, w):
    """Truncated-Gaussian (r >= 0) maximum-likelihood fit to the weighted r samples."""
    W = w.sum()
    m0, s0 = (w * r).sum() / W, math.sqrt((w * (r - (w * r).sum() / W)**2).sum() / W)

    def nll(p):
        m, ls = p
        s = math.exp(ls)
        z = (r - m) / s
        return float(-(w * (-0.5 * z * z - ls - math.log(ndtr(m / s)))).sum() / W)
    res = minimize(nll, [m0, math.log(s0)], method='Nelder-Mead',
                   options=dict(xatol=1e-10, fatol=1e-13, maxiter=20000))
    return float(res.x[0]), float(math.exp(res.x[1]))


def tg_pdf(rg, m, s):
    return np.exp(-0.5 * ((rg - m) / s)**2) / (math.sqrt(2.0 * math.pi) * s * ndtr(m / s))


def sp_points(w, ns, r, h_r, pts_nr, mode, vc_r=True):
    mu0, beta, sc, _ = regression(w, ns, r)
    if mode == 'kde':
        rg, f = rkde(r, w, h_r, vc=vc_r)
    else:
        m, s = tg_fit(r, w)
        rg = np.arange(0.0, R_L + 0.5 * R_D, R_D)
        f = tg_pdf(rg, m, s)
    return sp_from_f(rg, f, mu0, beta, sc, pts_nr), (mu0, beta, sc)


def sp_from_f(rg, f, mu0, beta, sc, pts_nr):
    """HPD out-mass of p = f(r) N(n_s; mu0 + beta r, sc^2) at each point (closed form per r column)."""
    f = f / np.trapezoid(f, rg)
    out = []
    for (n0, r0) in pts_nr:
        p0 = float(np.interp(r0, rg, f)) * math.exp(-0.5 * ((n0 - mu0 - beta * r0) / sc)**2) / (
            math.sqrt(2.0 * math.pi) * sc)
        A = f / (p0 * math.sqrt(2.0 * math.pi) * sc)
        t = np.sqrt(2.0 * np.log(np.maximum(A, 1.0)))
        po = float(np.trapezoid(f * erfc(t / math.sqrt(2.0)), rg))
        out.append(dict(s=s_of_out(po), out=po))
    return out


# ------------------------------------------------------------------ H (added after the first run): SP with a CF shape
def cf_shape(g1, g2):
    """Cornish-Fisher map y = g(z) of a standard normal (skewness g1, excess kurtosis g2), standardised numerically to
    mean 0 and sd 1. Returns the density of y on a uniform grid. Aborts if g is not increasing on |z| <= 8 (beyond,
    the normal mass is 1e-15 and negative excess kurtosis would fold the map)."""
    z = np.linspace(-8.0, 8.0, 320001)
    g = z + g1 / 6.0 * (z * z - 1.0) + g2 / 24.0 * (z**3 - 3.0 * z) - g1 * g1 / 36.0 * (2.0 * z**3 - 5.0 * z)
    dg = 1.0 + g1 / 3.0 * z + g2 / 8.0 * (z * z - 1.0) - g1 * g1 / 36.0 * (6.0 * z * z - 5.0)
    if dg.min() <= 0.0:
        raise SystemExit('ABORT: Cornish-Fisher map not monotone at (%g, %g)' % (g1, g2))
    phi = np.exp(-0.5 * z * z) / math.sqrt(2.0 * math.pi)
    m = float(np.trapezoid(g * phi, z))
    s = math.sqrt(float(np.trapezoid((g - m)**2 * phi, z)))
    yg = np.arange(-9.0, 9.0 + 5e-4, 1e-3)
    return yg, np.interp(yg, (g - m) / s, phi / dg * s, left=0.0, right=0.0)


def block_bootstrap_sp(ch, burn, h_r, pts_nr, block, nboot=200, seed=20261020):
    """Sampling error of SP and SP-tg on the chains: non-overlapping blocks of `block` rows (about 10 tau), resampled
    with replacement across the four chains."""
    blocks = []
    for (w, n, r) in ch.parts:
        i0 = int(round(burn * len(w)))
        w, n, r = w[i0:], n[i0:], r[i0:]
        for b in range(len(w) // block):
            sl = slice(b * block, (b + 1) * block)
            blocks.append((w[sl], n[sl], r[sl]))
    rng = np.random.default_rng(seed)
    vals = {'kde': [], 'tg': []}
    for _ in range(nboot):
        pick = rng.integers(0, len(blocks), len(blocks))
        wb = np.concatenate([blocks[j][0] for j in pick])
        nb = np.concatenate([blocks[j][1] for j in pick])
        rb = np.concatenate([blocks[j][2] for j in pick])
        for mode in vals:
            vals[mode].append([q['s'] for q in sp_points(wb, nb, rb, h_r, pts_nr, mode)[0]])
    return len(blocks), {m: np.std(np.array(v), axis=0, ddof=1) for m, v in vals.items()}


def sp_shape_points(w, ns, r, h_r, pts_nr, g1, g2):
    """SP with the conditional n_s | r shape cf_shape(g1, g2) in place of the Gaussian (same regression, same r KDE).
    The out-mass per r column is read from the level-sorted cumulative mass of the 1D shape."""
    mu0, beta, sc, _ = regression(w, ns, r)
    rg, f = rkde(r, w, h_r)
    f = f / np.trapezoid(f, rg)
    yg, q = cf_shape(g1, g2)
    o = np.argsort(q)
    qs = q[o]
    cm = np.cumsum(qs) / q.sum()                      # mass of {q <= qs[k]}
    out = []
    for (n0, r0) in pts_nr:
        p0 = float(np.interp(r0, rg, f)) * float(np.interp((n0 - mu0 - beta * r0) / sc, yg, q)) / sc
        M = np.interp(p0 * sc / np.maximum(f, 1e-300), qs, cm, left=0.0, right=1.0)
        out.append(s_of_out(float(np.trapezoid(f * M, rg))))
    return out


# ------------------------------------------------------------------------------------------------------- reporting
def label(s):
    return Q.label_from_s(s)


def band(s):
    return 0 if s < 2.0 else (1 if s <= 3.0 else 2)


def jk_se(vals):
    v = np.array(vals, float)
    n = len(v)
    return float(math.sqrt((n - 1) / n * ((v - v.mean())**2).sum()))


def analyse(name, root, folder, pts):
    print('\n' + '-' * 118)
    print('%s (%s)' % (name, root))
    print('-' * 118)
    ch = Chains(folder, root)
    print('A. Provenance and configuration (from the chain files, updated.yaml and checkpoint)')
    for fn, n, h in ch.files:
        print('   %s: %d rows, sha256 %s' % (fn, n, h))
    print('   likelihoods: %s' % ', '.join(ch.likelihoods))
    print('   priors: n_s %s, r %s; CAMB %s, pivot keys in extra_args: %s (none: CAMB defaults, k_* = 0.05 Mpc^-1)' % (
        ch.prior_ns, ch.prior_r, ch.camb_version, ch.pivot_keys or 'none'))
    print('   Cobaya checkpoint: converged %s, Rminus1_last %.4f (Rminus1_stop %s); sampler burn_in 0' % (
        ch.converged, ch.rm1_last, ch.rm1_stop))

    w, ns, r, ids = ch.cut(BURN)
    neff, taus = neff_of(ch, BURN)
    mn, sn, mr, sr, rho = wmoments(w, ns, r)
    mu0, beta, sc, res = regression(w, ns, r)
    W = w.sum()
    kish = W**2 / (w**2).sum()
    r68, r95, r99 = (wquant(r, w, q) for q in (0.68, 0.95, 0.99))
    skew = float((w * res**3).sum() / W / sc**3)
    kurt = float((w * res**4).sum() / W / sc**4 - 3.0)
    print('\nB. Chain diagnostics (burn-in %d %% of rows per chain)' % round(100 * BURN))
    print('   rows %d, total weight %d; tau (n_s, r) per chain: %s' % (
        len(w), W, ', '.join('(%.0f, %.0f)' % t for t in taus)))
    print('   N_eff = %.0f independent (n_s, r) samples (the Kish count from weights alone, %.0f, ignores the repeats'
          ' that Cobaya\'s fast-parameter oversampling leaves in n_s and r)' % (neff, kish))
    print('   R-1 (variance of chain means / mean chain variance): n_s %.4f, r %.4f' % (
        gelman_rubin(w, ns, ids), gelman_rubin(w, r, ids)))
    print('   n_s = %.5f +- %.5f (r free); r: mean %.4f, sd %.4f, 68 %% %.4f, 95 %% %.4f, 99 %% %.4f; rho(n_s, r) = %+.3f'
          % (mn, sn, mr, sr, r68, r95, r99, rho))
    print('   regression: n_s = %.5f %+.4f r, residual sd %.5f' % (mu0, beta, sc))
    print('   residual shape: skewness %+.3f +- %.3f, excess kurtosis %+.3f +- %.3f (errors sqrt(6/N_eff), '
          'sqrt(24/N_eff))' % (skew, math.sqrt(6.0 / neff), kurt, math.sqrt(24.0 / neff)))
    tails = []
    for k in (2.0, 2.5, 3.0):
        frac = float(w[res < -k * sc].sum() / W)
        g = float(ndtr(-k))
        tails.append('%.1f sd: %.2e (Gaussian %.2e +- %.1e)' % (k, frac, g, math.sqrt(g / neff)))
    print('   residual lower tail, weight below -k sd: %s' % '; '.join(tails))
    low = sorted(set(zip(np.round(ns, 5), np.round(r, 4))))[:6]
    print('   lowest distinct (n_s, r) sampled: %s' % ', '.join('(%.5f, %.4f)' % p for p in low))
    h_r = 1.06 * sr * neff**-0.2
    rg, f = rkde(r, w, h_r)
    imax = int(np.argmax(f))
    prof = ', '.join('%.3f: %.2f' % (rv, np.interp(rv, rg, f) / f[imax]) for rv in (0.0, 0.003, 0.006, 0.01, 0.02,
                                                                                    0.03, 0.04))
    print('   r profile f(r)/f(mode) (1D KDE-vc, h = %.4f): %s; mode at r = %.4f' % (h_r, prof, rg[imax]))
    fm, fs, fsr = FROZEN_FORM[name]
    print('   P5 inputs: frozen form %.4f +- %.4f, sigma_r %.4f; from the chains %.5f +- %.5f, sigma_r = r_95/1.96 = %.4f'
          % (fm, fs, fsr, mn, sn, r95 / 1.96))

    # points
    plist = [(p, ver) for p in pts for ver in VERSIONS]
    nr = [(p['ns'][ver], p['r']) for p, ver in plist]
    zuv = [((n0 - mn) / sn, r0 / sr) for n0, r0 in nr]
    u, v = (ns - mn) / sn, r / sr
    Sigma = np.array([[1.0, rho], [rho, 1.0]])
    h1 = neff ** (-1.0 / 6.0)
    plain, vcres, raws = {}, {}, []
    for c in CS:
        plain[c], Pr, raw = kde_points(u, v, w, c * h1, Sigma, zuv, vc=False)
        raws.append(raw)
        if c == 1.0:
            Pr1 = Pr
        vcres[c], _, raw = kde_points(u, v, w, c * h1, Sigma, zuv, vc=True)
        raws.append(raw)
    ex = [kde_exact(u, v, w, h1, Sigma, u0, v0) for u0, v0 in zuv]
    dev = max(abs(e / q['p0'] - 1.0) for e, q in zip(ex, plain[1.0]))
    p_samples = interp2d(Pr1, u, v)
    nout = [float(w[p_samples <= q['p0']].sum()) for q in plain[1.0]]
    tau_mean = float(np.mean([0.5 * (a + b) for a, b in taus]))

    jk = {'plain': [], 'vc': [], 'sp': []}
    for k in range(4):
        wk, nk, rk, _ = ch.cut(BURN, drop=k)
        uk, vk = (nk - mn) / sn, rk / sr
        jk['plain'].append([q['s'] for q in kde_points(uk, vk, wk, h1, Sigma, zuv, vc=False)[0]])
        jk['vc'].append([q['s'] for q in kde_points(uk, vk, wk, h1, Sigma, zuv, vc=True)[0]])
        jk['sp'].append([q['s'] for q in sp_points(wk, nk, rk, h_r, nr, 'kde')[0]])
    se = {key: [jk_se([jk[key][k][i] for k in range(4)]) for i in range(len(plist))] for key in jk}
    burnv = {}
    for b in BURN_VARIANTS:
        wb, nb, rb, _ = ch.cut(b)
        ub, vb = (nb - mn) / sn, rb / sr
        burnv[b] = dict(vc=[q['s'] for q in kde_points(ub, vb, wb, h1, Sigma, zuv, vc=True)[0]],
                        sp=[q['s'] for q in sp_points(wb, nb, rb, h_r, nr, 'kde')[0]])
    sp, _ = sp_points(w, ns, r, h_r, nr, 'kde')
    sptg, _ = sp_points(w, ns, r, h_r, nr, 'tg')
    tgm, tgs = tg_fit(r, w)

    print('\nC. KDE checks: h(c = 1) = N_eff^(-1/6) = %.3f sd; raw grid integrals %.5f-%.5f (1 = exact); grid p(z0) '
          'against direct summation (c = 1): max deviation %.1e' % (h1, min(raws), max(raws), dev))
    print('   SP: r KDE h = %.4f; truncated-Gaussian fit of r: centre %.4f, width %.4f' % (h_r, tgm, tgs))

    print('\nD. The points: frozen form (P5 inputs and chain inputs), and how much chain weight lies outside each'
          ' point\'s KDE contour (c = 1)')
    print('   %-4s %-4s %-8s %-9s %-7s %-6s | %-12s %-12s | %-9s %-8s' % (
        'case', 'n_s', 'n_s', 'r', 'u', 'v', 's P5 form', 's P5 form', 'w outside', 'outside'))
    print('   %-4s %-4s %-8s %-9s %-7s %-6s | %-12s %-12s | %-9s %-8s' % (
        '', 'form', '', '', '', '', 'P5 inputs', 'chain inputs', 'contour', '/ tau'))
    rows = []
    for i, ((p, ver), (n0, r0), (u0, v0)) in enumerate(zip(plist, nr, zuv)):
        sf = Q.statistic(n0, r0, fm, fs, fsr)['s']
        sc_in = Q.statistic(n0, r0, mn, sn, r95 / 1.96)['s']
        print('   %-4s %-4s %.5f  %.6f  %+.3f  %.3f  | %-12.3f %-12.3f | %-9.0f %-8.1f' % (
            p['case'], ver, n0, r0, u0, v0, sf, sc_in, nout[i], nout[i] / tau_mean))
        rows.append(dict(case=p['case'], version=ver, n_s=n0, r=r0, u=u0, v=v0, s_P5_frozen_inputs=sf,
                         s_P5_chain_inputs=sc_in, weight_outside=nout[i], outside_over_tau=nout[i] / tau_mean))

    print('\nE. Bandwidth check: s of the HPD level, plain KDE (M3) and variance-corrected KDE (M4), c = %s' % (
        ', '.join('%g' % c for c in CS)))
    print('   %-4s %-4s | %-39s | %-39s' % ('case', 'n_s', 'plain KDE', 'KDE-vc'))
    for i, (p, ver) in enumerate(plist):
        print('   %-4s %-4s | %s | %s' % (p['case'], ver, '  '.join('%6.3f' % plain[c][i]['s'] for c in CS),
                                         '  '.join('%6.3f' % vcres[c][i]['s'] for c in CS)))
        rows[i].update(s_plain={str(c): plain[c][i]['s'] for c in CS}, s_vc={str(c): vcres[c][i]['s'] for c in CS},
                       one_minus_CL_vc1=vcres[1.0][i]['out'])

    print('\nF. Cross-checks: SP, SP-tg; leave-one-chain-out jackknife errors (c = 1); burn-in 20 %% and 50 %%')
    print('   %-4s %-4s | %-6s %-6s | %-6s %-6s %-6s | %-13s %-13s' % ('case', 'n_s', 'SP', 'SP-tg', 'JK pl',
                                                                     'JK vc', 'JK SP', 'vc 20/50 %', 'SP 20/50 %'))
    for i, (p, ver) in enumerate(plist):
        print('   %-4s %-4s | %-6.3f %-6.3f | %-6.3f %-6.3f %-6.3f | %6.3f %6.3f  %6.3f %6.3f' % (
            p['case'], ver, sp[i]['s'], sptg[i]['s'], se['plain'][i], se['vc'][i], se['sp'][i],
            burnv[0.2]['vc'][i], burnv[0.5]['vc'][i], burnv[0.2]['sp'][i], burnv[0.5]['sp'][i]))
        rows[i].update(s_SP=sp[i]['s'], s_SP_tg=sptg[i]['s'], jk_se_plain=se['plain'][i], jk_se_vc=se['vc'][i],
                       jk_se_SP=se['sp'][i], s_vc_burn={str(b): burnv[b]['vc'][i] for b in BURN_VARIANTS},
                       s_SP_burn={str(b): burnv[b]['sp'][i] for b in BURN_VARIANTS})

    print('\nG. Reading (M7): KDE-vc at c = 0.7-1.4 and SP, each +- its jackknife error')
    print('   %-4s %-4s | %-20s %-15s | %-10s %-10s | %-s' % ('case', 'n_s', 'KDE-vc c=1 [0.7-1.4]', 'SP +- JK',
                                                            'lo', 'hi', 'reading'))
    for i, (p, ver) in enumerate(plist):
        vals = [vcres[c][i]['s'] for c in CS_READ]
        lo = min(min(vals) - se['vc'][i], sp[i]['s'] - se['sp'][i])
        hi = max(max(vals) + se['vc'][i], sp[i]['s'] + se['sp'][i])
        reading = ('SETTLED ' + label(vcres[1.0][i]['s'])) if band(lo) == band(hi) else (
            'BOUNDARY (%s to %s)' % (label(lo), label(hi)))
        print('   %-4s %-4s | %5.2f [%4.2f, %4.2f]   %4.2f +- %4.2f    | %-10.2f %-10.2f | %s' % (
            p['case'], ver, vcres[1.0][i]['s'], min(vals), max(vals), sp[i]['s'], se['sp'][i], lo, hi, reading))
        rows[i].update(range_lo=lo, range_hi=hi, reading=reading)

    # H: added after the first run
    se1, se2 = math.sqrt(6.0 / neff), math.sqrt(24.0 / neff)
    shapes = (('Gauss', 0.0, 0.0), ('meas', skew, kurt), ('heavy1', skew - se1, kurt + se2),
              ('heavy2', skew - 2.0 * se1, kurt + 2.0 * se2), ('light1', skew + se1, kurt - se2))
    spcf = {key: sp_shape_points(w, ns, r, h_r, nr, g1, g2) for key, g1, g2 in shapes}
    chk = max(abs(a - b['s']) for a, b in zip(spcf['Gauss'], sp))
    sppl, _ = sp_points(w, ns, r, h_r, nr, 'kde', vc_r=False)
    block = int(round(10.0 * tau_mean))
    nblocks, bb = block_bootstrap_sp(ch, BURN, h_r, nr, block)
    print('\nH. Added after the first run: KDE resolution, and SP with the conditional shapes the chains allow (SP-CF)')
    print('   shapes (skewness, excess kurtosis): %s; SP-CF(Gauss) against SP: max |ds| = %.1e' % (
        ', '.join('%s (%+.3f, %+.3f)' % (k, a, b) for k, a, b in shapes), chk))
    print('   SP-pl-r: SP with the plain reflected r KDE (no shrinkage); SP-tg is in F. BB: block-bootstrap sd of SP and'
          ' SP-tg (%d blocks of %d rows, 200 resamples). The reading uses SP +- max(JK, BB).' % (nblocks, block))
    print('   %-4s %-4s | %-8s | %-6s %-7s %-6s | %-9s | %-6s %-6s %-6s %-6s | %-s' % (
        'case', 'n_s', 'KDE', 'SP', 'SP-pl-r', 'SP-tg', 'BB SP, tg', 'meas', 'heavy1', 'light1', 'heavy2',
        'reading (SP, 1-sigma shapes)'))
    for i, (p, ver) in enumerate(plist):
        resolved = nout[i] / tau_mean >= 5.0
        err = max(se['sp'][i], float(bb['kde'][i]))
        vals = [spcf[k][i] for k in ('Gauss', 'meas', 'heavy1', 'light1')]
        lo1, hi1 = min(vals) - err, max(vals) + err
        rd = ('SETTLED ' + label(sp[i]['s'])) if band(lo1) == band(hi1) else (
            'BOUNDARY (%s to %s)' % (label(lo1), label(hi1)))
        if band(spcf['heavy2'][i]) != band(sp[i]['s']):
            rd += '; heavy2 %s' % label(spcf['heavy2'][i])
        print('   %-4s %-4s | %-8s | %-6.3f %-7.3f %-6.3f | %4.2f %4.2f | %-6.3f %-6.3f %-6.3f %-6.3f | %s' % (
            p['case'], ver, 'resolved' if resolved else 'no', sp[i]['s'], sppl[i]['s'], sptg[i]['s'], bb['kde'][i],
            bb['tg'][i], spcf['meas'][i], spcf['heavy1'][i], spcf['light1'][i], spcf['heavy2'][i], rd))
        rows[i].update(kde_resolved=bool(resolved), s_SP_plain_r=sppl[i]['s'], bb_sd_SP=float(bb['kde'][i]),
                       bb_sd_SP_tg=float(bb['tg'][i]), s_SPCF={k: spcf[k][i] for k, _, _ in shapes},
                       reading_post_run=rd)

    # K: added after the first run
    ref = load_ref_ms()
    kpts = [(N, form, n0, 12.0 / N**2) for N in (50, 55, 60) for form, n0 in (('LO', 1.0 - 2.0 / N), ('MS', ref[N]))]
    knr = [(n0, r0) for _, _, n0, r0 in kpts]
    kuv = [((n0 - mn) / sn, r0 / sr) for n0, r0 in knr]
    kpl = kde_points(u, v, w, h1, Sigma, kuv, vc=False)[0]
    kvc = kde_points(u, v, w, h1, Sigma, kuv, vc=True)[0]
    ksp = sp_points(w, ns, r, h_r, knr, 'kde')[0]
    ktg = sp_points(w, ns, r, h_r, knr, 'tg')[0]
    print('\nK. Added after the first run: K8 on the chains. Starobinsky, r = 12/N^2 (ACT 2503.14454: "on the 2 sigma'
          ' boundary of P-ACT-LB" at N = 60; >~2 sigma for 50 < N < 60). LO = 1 - 2/N; MS = the referee\'s values')
    print('   %-3s %-4s %-8s %-9s | %-6s %-6s %-6s %-6s | %-8s | %-8s' % ('N', 'n_s', 'n_s', 'r', 'plain', 'vc', 'SP',
                                                                   'SP-tg', 'P5 form', 'out/tau'))
    k8 = []
    for (N, form, n0, r0), a, b, c_, d in zip(kpts, kpl, kvc, ksp, ktg):
        sf = Q.statistic(n0, r0, fm, fs, fsr)['s']
        no = float(w[p_samples <= a['p0']].sum()) / tau_mean
        print('   %-3d %-4s %.5f  %.6f  | %-6.3f %-6.3f %-6.3f %-6.3f | %-8.3f | %-8.1f' % (
            N, form, n0, r0, a['s'], b['s'], c_['s'], d['s'], sf, no))
        k8.append(dict(N=N, form=form, n_s=n0, r=r0, s_plain=a['s'], s_vc=b['s'], s_SP=c_['s'], s_SP_tg=d['s'],
                       s_P5_form=sf, outside_over_tau=no))

    diag = dict(files=ch.files, likelihoods=ch.likelihoods, prior_r=ch.prior_r, converged=ch.converged,
                Rminus1_last=ch.rm1_last, rows=int(len(w)), weight=float(W), taus=taus, N_eff=neff, kish=kish,
                ns_mean=mn, ns_sd=sn, r_mean=mr, r_sd=sr, r68=r68, r95=r95, r99=r99, rho=rho, reg=(mu0, beta, sc),
                skew=skew, kurt=kurt, h1=h1, h_r=h_r, tg=(tgm, tgs), grid_dev=dev, raw_integrals=(min(raws), max(raws)))
    return dict(diag=diag, rows=rows, K8=k8)


V_KEYS = ('plain', 'vc', 'sp', 'sp-plain-r', 'sp-tg')


def v_estimates(nsx, rx, pts_nr):
    """All estimators at c = 1 on one set of i.i.d. draws (unit weights, N_eff = N)."""
    N = len(nsx)
    wx = np.ones(N)
    mn, sn, mr, srr, rho = wmoments(wx, nsx, rx)
    Sigma = np.array([[1.0, rho], [rho, 1.0]])
    zuv = [((n0 - mn) / sn, r0 / srr) for n0, r0 in pts_nr]
    h1, hr = N ** (-1.0 / 6.0), 1.06 * srr * N**-0.2
    ux, vx = (nsx - mn) / sn, rx / srr
    return {'plain': [q['s'] for q in kde_points(ux, vx, wx, h1, Sigma, zuv, vc=False)[0]],
            'vc': [q['s'] for q in kde_points(ux, vx, wx, h1, Sigma, zuv, vc=True)[0]],
            'sp': [q['s'] for q in sp_points(wx, nsx, rx, hr, pts_nr, 'kde')[0]],
            'sp-plain-r': [q['s'] for q in sp_points(wx, nsx, rx, hr, pts_nr, 'kde', vc_r=False)[0]],
            'sp-tg': [q['s'] for q in sp_points(wx, nsx, rx, hr, pts_nr, 'tg')[0]]}


def validation(diag):
    """V (added after the first run): the estimators on i.i.d. draws from two posteriors whose HPD level is known.
    V1: P5's own form (Gaussian x half-Gaussian; analytic). V2: chain-like (Gaussian n_s with the P-ACT-LB-BK18 chains'
    mean and sd, independent of r; r a truncated Gaussian with the chains' fit; level from the closed form, exact)."""
    pts_nr = [(0.96209, 0.003098), (0.96064, 0.003098), (0.96399, 0.002787)]     # B1b MS, B1b ABP, B6 MS
    mean, sig, sr = Q.DATA['P-ACT-LB-BK18']
    cm, cs = diag['ns_mean'], diag['ns_sd']
    tm, ts = diag['tg']
    rg = np.arange(0.0, R_L + 0.5 * R_D, R_D)
    truths = {'V1': [Q.statistic(n0, r0, mean, sig, sr)['s'] for n0, r0 in pts_nr],
              'V2': [q['s'] for q in sp_from_f(rg, tg_pdf(rg, tm, ts), cm, 0.0, cs, pts_nr)]}
    print('\nV. Added after the first run: the estimators (c = 1) on i.i.d. draws from posteriors whose level is known;'
          ' points B1b MS, B1b ABP, B6 MS')
    print('   V1 = P5\'s form (%.4f +- %.4f x half-Gaussian %.4f): s = %s' % (
        mean, sig, sr, ', '.join('%.3f' % t for t in truths['V1'])))
    print('   V2 = chain-like (%.5f +- %.5f x truncated Gaussian centre %.4f, width %.4f): s = %s' % (
        cm, cs, tm, ts, ', '.join('%.3f' % t for t in truths['V2'])))
    rng = np.random.default_rng(20261020)
    n_chain = int(round(diag['N_eff']))
    out = {}
    for case, N, seeds in (('V1', n_chain, 40), ('V1', 100000, 3), ('V1', 1000000, 1),
                           ('V2', n_chain, 40), ('V2', 1000000, 1)):
        res = {k: [] for k in V_KEYS}
        for _ in range(seeds):
            if case == 'V1':
                nsx = mean + sig * rng.standard_normal(N)
                rx = np.abs(sr * rng.standard_normal(N))
            else:
                nsx = cm + cs * rng.standard_normal(N)
                rx = tm + ts * rng.standard_normal(3 * N)
                rx = rx[rx >= 0.0][:N]
            for k, v in v_estimates(nsx, rx, pts_nr).items():
                res[k].append(v)
        print('   %s, N = %7d, %2d seed%s:' % (case, N, seeds, 's' if seeds > 1 else ''))
        for k in V_KEYS:
            a = np.array(res[k])
            if seeds > 1:
                txt = ', '.join('%.2f +- %.2f (bias %+.2f)' % (a[:, j].mean(), a[:, j].std(ddof=1),
                                                               a[:, j].mean() - truths[case][j])
                                for j in range(len(pts_nr)))
            else:
                txt = ', '.join('%.3f (bias %+.3f)' % (a[0, j], a[0, j] - truths[case][j]) for j in range(len(pts_nr)))
            print('      %-10s %s' % (k, txt))
        out['%s_%d' % (case, N)] = {k: np.array(v).tolist() for k, v in res.items()}
    return dict(points=pts_nr, truth=truths, draws=out)


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    sha = Q.check_freeze()
    print('=' * 118)
    print('Test QG-I: P5 on ACT DR6\'s released (n_s, r) chains. Post-run sensitivity, 20 Oct 2026; no frozen label and')
    print('not the verdict changes. Method M1-M7 in this script\'s docstring.')
    print('=' * 118)
    print('frozen prefix sha256 %s (matches); python %s, numpy %s, scipy %s, %s' % (
        sha, platform.python_version(), np.__version__, scipy.__version__, platform.platform()))
    pts = load_points()
    print('points (run 1 N_*, r = 8/N^2; n_s = 1 - 2/N and the referee\'s MS value):')
    for p in pts:
        print('   %-4s N_* %.4f  r %.6f  n_s(ABP) %.5f  n_s(MS) %.5f  run-1 s %.3f' % (
            p['case'], p['N'], p['r'], p['ns']['ABP'], p['ns']['MS'], p['s_run1']))
    out = {}
    for (name, root), folder in zip(DATASETS, sys.argv[1:3]):
        out[name] = analyse(name, root, folder, pts)
    val = validation(out['P-ACT-LB-BK18']['diag'])
    with open(os.path.join(HERE, 'qg_i_chains_addendum.json'), 'w') as f:
        json.dump(dict(sha256=sha, points=pts, results=out, validation=val), f, indent=1)
    print('\nwritten: qg_i_chains_addendum.json')


if __name__ == '__main__':
    main()

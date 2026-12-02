"""psg3_supertrace.py -- Test PSG part PSG-3: the gauge sector's own spectral action (31 Oct 2026).

S_w = S_F + w S_V at constant fields, phi = 0, one family, on the linear arena Sym^2(C^8), cutoff scale Lambda = 1:
  S_F density  = sum_k F(m_k),            m_k = sigma_k^2 (Takagi values of H)      [record's lem:density]
  S_V density  = n_V sum_mu F(mu),        mu in spec M_V^2(H), M_V^2 = (3/4) N(H), n_V = 3 (Landau gauge; in R_xi the
                 longitudinal mode, the two ghosts and the eaten Goldstone give F(xi mu) - 2F(xi mu) + F(xi mu) = 0
                 when the Goldstone's potential mass is assigned to the scalar sector, so n_V = 3 for every xi)
  w_stat = -1/2: Gamma_F = (1/8) Tr_H f = sum_k F(m_k) (one F per Majorana fermion); a real bosonic mode gives -(1/2) F.
Fixed norm sum_k m_k = M.  H-independent constants and the fermion's linear term are subtracted analytically:
  phi(H) = [ sum_k Ft(m_k) + 3 w sum_mu Fv(mu) ] / M,  Ft = F - F(0) - F'(0) m,  Fv = F - F(0).
(a) Health: induced F^2 form factor of factor G: Pi_G(q) = (k/8) pi_f(q) + w C_A(G) pi_V(q), k = 4, on q in [0, 4M].
(b) Exact potential: reference points (affine in w) -> eta(w), Li-vs-S8 threshold; (c) W_D5(M) with a two-competitor
    certificate and >= 200-start global minimisation at five w values; (d) overlap with W_health and w_stat.
Run:  python psg3_supertrace.py [nstarts]   (writes psg3_output.txt, psg3_output.json)
"""
import numpy as np, io, os, sys, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import psg_common as pc
from scipy.optimize import minimize

NST = int(sys.argv[1]) if len(sys.argv) > 1 else 200
SEL_CUT = sys.argv[2].split(',') if len(sys.argv) > 2 else None      # optional: run a subset (parallel blocks)
SEL_M = [float(v) for v in sys.argv[3].split(',')] if len(sys.argv) > 3 else None
TAG = ('_' + sys.argv[4]) if len(sys.argv) > 4 else ''
buf = io.StringIO()
def say(s=''):
    print(s, flush=True); buf.write(s + '\n')

# ---------------- subtracted densities (accurate at small arguments)
F0 = {c: float(pc.CUTOFFS[c]['F'](0.0)) for c in pc.CUTOFFS}
dF0 = {c: float(pc.CUTOFFS[c]['dF'](0.0)) for c in pc.CUTOFFS}

def Ft(c, m):           # F - F(0) - F'(0) m  and its derivative
    m = np.asarray(m, float)
    if c == 'exp':
        return np.expm1(-m) + m, -np.expm1(-m)
    if c == 'cubic':
        return m * m / (2 * (1 + m)), 0.5 * m * (2 + m) / (1 + m) ** 2
    lo = m <= pc.STEP_U0
    v = np.where(lo, 0.5 * m * m, pc.CUTOFFS['step']['F'](m) - F0['step'] - dF0['step'] * m)
    d = np.where(lo, m, pc.CUTOFFS['step']['dF'](m) - dF0['step'])
    return v, d

def Fv(c, mu):          # F - F(0) and F'
    mu = np.asarray(mu, float)
    if c == 'exp':
        return np.expm1(-mu), -np.exp(-mu)
    if c == 'cubic':
        return -mu / (2 * (1 + mu)), -0.5 / (1 + mu) ** 2
    lo = mu <= pc.STEP_U0
    v = np.where(lo, dF0['step'] * mu + 0.5 * mu * mu, pc.CUTOFFS['step']['F'](mu) - F0['step'])
    d = pc.CUTOFFS['step']['dF'](mu)
    return v, d

def parts(Hh, c, M):
    """(A, B) with phi = A + w B for a unit-norm Hh at norm M."""
    H = np.sqrt(M) * Hh
    x = np.clip(np.linalg.eigvalsh(H @ pc.dag(H)), 0, None)
    mu = np.clip(np.linalg.eigvalsh(pc.MV2(H)), 0, None)
    return float(np.sum(Ft(c, x)[0]) / M), float(3 * np.sum(Fv(c, mu)[0]) / M)

def phi_grad(Hh, w, c, M):
    sM = np.sqrt(M); H = sM * Hh
    G = H @ pc.dag(H)
    x, U = np.linalg.eigh(G); x = np.clip(x, 0, None)
    v1, d1 = Ft(c, x)
    Z1 = (U * d1) @ pc.dag(U) @ H
    Dl = pc.deltas(H)
    Nm = np.real(np.einsum('aij,bij->ab', Dl.conj(), Dl))
    mu, W = np.linalg.eigh(0.75 * Nm); mu = np.clip(mu, 0, None)
    v2, d2 = Fv(c, mu)
    Phi = (W * d2) @ W.T
    Kb = np.einsum('ab,aij->bij', Phi, Dl)
    Y = -(np.einsum('bij,bjk->ik', pc.A_ACT_ARR, Kb) + np.einsum('bij,bkj->ik', Kb, pc.A_ACT_ARR))
    Z = Z1 + w * 3 * 0.75 * Y
    return (np.sum(v1) + w * 3 * np.sum(v2)) / M, Z / sM

def obj(y, w, c, M):
    ny = np.linalg.norm(y); x = y / ny
    val, Z = phi_grad(pc.H_of_x(x), w, c, M)
    g = pc.grad_x(Z)
    return val, (g - (g @ x) * x) / ny

def classify(Hh):
    t2 = pc.takagi2(Hh)
    rank = int(np.sum(t2 > 1e-3 * t2[0]))
    q, pA, pB = pc.purities(Hh)
    return dict(rank=rank, s=pc.sextet_fraction(Hh), q=q, pA=pA, pB=pB, top=[float(v) for v in t2[:4]])

refs = pc.ref_points()
CUTS = ['exp', 'cubic', 'step']
MS = [1e-6, 3e-4, 1e-2, 0.3]
WS = [-0.5, -0.2, -0.05, 0.05, 0.5]
CA = {'SU(4)': 4.0, 'SU(2)_L': 2.0, 'SU(2)_R': 2.0}
T_SCAL = {'SU(4)': 10.0, 'SU(2)_L': 0.0, 'SU(2)_R': 20.0}   # Dynkin index of the complex Majorana scalar (10,1,3)+(6,1,1)
out = dict(nstarts=NST, runs={})

say(f'PSG-3  S_w = S_F + w S_V,  w_stat = -1/2,  n_V = 3,  M_V^2 = (3/4) N,  k = 4;  starts per point: {NST}')
for c in CUTS:
    if SEL_CUT is not None and c not in SEL_CUT: continue
    f = pc.CUTOFFS[c]['f']
    for M in MS:
        if SEL_M is not None and not any(abs(M - m) < 1e-15 for m in SEL_M): continue
        key = f'{c}|{M:g}'; rec = {}
        # (a) health
        qs = np.linspace(0, 4 * M, 41)
        r = np.array([pc.pi_f(f, q) / pc.pi_V(f, q) for q in qs])
        wh = {G: float(np.max(-(4 / 8) * r / CA[G])) for G in CA}
        # with the Majorana scalar's own loop at its statistics weight (complex scalar: + (T/4) int (1-2xi)^2 f)
        xi = np.linspace(0, 1, 4001); a = xi * (1 - xi)
        piS = np.array([np.trapezoid(0.25 * (1 - 2 * xi) ** 2 * f(a * q), xi) for q in qs])
        pif = np.array([pc.pi_f(f, q) for q in qs]); piV = np.array([pc.pi_V(f, q) for q in qs])
        whS = {G: float(np.max(-((4 / 8) * pif + T_SCAL[G] * piS) / (CA[G] * piV))) for G in CA}
        w_health = max(wh.values())
        rec['health'] = dict(w_min_per_factor=wh, w_health=w_health, with_scalar=whS)
        # (b) reference points
        AB = {nm: parts(Hh, c, M) for nm, Hh in refs.items()}
        rec['refs'] = AB
        A5, B5 = AB['D5']
        thr = {}
        for nm, (A, B) in AB.items():
            if nm == 'D5': continue
            dA, dB = A - A5, B - B5            # V(ref) - V(D5) = dA + w dB ; D5 lower iff dA + w dB > 0
            thr[nm] = dict(dA=dA, dB=dB, w0=(-dA / dB if abs(dB) > 1e-300 else None))
        rec['thresholds'] = thr
        # certificate: need eta > 0 (vs E) and Li vs S8 simultaneously
        dAE, dBE = thr['E']['dA'], thr['E']['dB']; dAS, dBS = thr['S8']['dA'], thr['S8']['dB']
        # sets {w: dA + w dB > 0}
        def halfline(dA, dB):
            if abs(dB) < 1e-300: return (-np.inf, np.inf) if dA > 0 else None
            w0 = -dA / dB
            return (w0, np.inf) if dB > 0 else (-np.inf, w0)
        hE, hS = halfline(dAE, dBE), halfline(dAS, dBS)
        if hE is None or hS is None: inter = None
        else:
            lo, hi = max(hE[0], hS[0]), min(hE[1], hS[1]); inter = (lo, hi) if lo < hi else None
        rec['certificate'] = dict(E=hE, S8=hS, intersection=inter)
        say(f'--- cutoff {c}, M = {M:g}')
        say(f'  (a) health: w > {wh["SU(4)"]:+.6f} (SU(4)), {wh["SU(2)_L"]:+.6f} (SU(2)_L), {wh["SU(2)_R"]:+.6f} (SU(2)_R) '
            f'-> W_health = ({w_health:+.6f}, inf);  w_stat = -0.5 {"inside" if -0.5 > w_health else "OUTSIDE"}.'
            f'  [with the Majorana scalar loop: {whS["SU(4)"]:+.4f}, {whS["SU(2)_L"]:+.4f}, {whS["SU(2)_R"]:+.4f}]')
        say(f'  (b) eta(w) = V(E) - V(D5) = {dAE:+.3e} + w ({dBE:+.6e})  -> eta > 0 iff w {">" if dBE > 0 else "<"} '
            f'{(-dAE / dBE):+.3e}')
        say(f'      Li vs S8: V(S8) - V(D5) = {dAS:+.6e} + w ({dBS:+.6e}) -> D5 below S8 iff w '
            f'{">" if dBS > 0 else "<"} {(-dAS / dBS):+.6f}')
        for nm in ('S-inv decuplet', 'rank-2 colour T', 'entangled decuplet', 'sextet Pf!=0', 'sextet rank-2'):
            t = thr[nm]
            say(f'      vs {nm:18s}: dA {t["dA"]:+.4e}, dB {t["dB"]:+.4e} -> D5 below iff w {">" if t["dB"] > 0 else "<"} '
                f'{t["w0"]:+.6f}')
        say(f'  (c) certificate: {{eta > 0}} = {hE}, {{D5 < S8}} = {hS} -> W_D5 subset of {inter}')
        # global multistart
        ms = {}
        for w in WS:
            rng = np.random.default_rng(31301 + int(1000 * (w + 1)) + 7 * MS.index(M) + 101 * CUTS.index(c))
            t0 = time.time(); best = None; vals = []
            for k in range(NST):
                y0 = pc.x_of_H(pc.rand_H(rng))
                res = minimize(obj, y0, args=(w, c, M), jac=True, method='L-BFGS-B',
                               options=dict(maxiter=3000, ftol=1e-15, gtol=1e-11))
                vals.append(res.fun)
                if best is None or res.fun < best[0]:
                    best = (res.fun, res.x / np.linalg.norm(res.x))
            vals = np.array(vals); Hb = pc.H_of_x(best[1]); cl = classify(Hb)
            vD5 = A5 + w * B5
            scale = max(1e-300, abs(best[0]) + abs(vD5))
            nhit = int(np.sum(vals < best[0] + 1e-7 * max(abs(best[0]), 1e-12)))
            ms[str(w)] = dict(best=float(best[0]), V_D5=float(vD5), best_minus_D5=float(best[0] - vD5), hits=nhit,
                              cls=cl, secs=time.time() - t0)
            say(f'      w = {w:+.2f}: global min {best[0]:+.8e} (V(D5) = {vD5:+.8e}, min - D5 = {best[0] - vD5:+.3e}); '
                f'{nhit}/{NST} starts at the min; rank {cl["rank"]}, sextet fraction {cl["s"]:.4f}, '
                f'(q,pA,pB) = ({cl["q"]:.3f},{cl["pA"]:.3f},{cl["pB"]:.3f}) [{time.time() - t0:.0f}s]')
        rec['multistart'] = ms
        out['runs'][key] = rec
        base = os.path.dirname(os.path.abspath(__file__))
        open(os.path.join(base, f'psg3_output{TAG}.txt'), 'w').write(buf.getvalue())
        json.dump(out, open(os.path.join(base, f'psg3_output{TAG}.json'), 'w'), indent=1, default=str)
say('done')
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), f'psg3_output{TAG}.txt'), 'w').write(buf.getvalue())

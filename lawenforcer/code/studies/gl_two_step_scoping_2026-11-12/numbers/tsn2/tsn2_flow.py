"""Test TS-N2: one grid point of the Gildener-Weinberg flow (protocol s.4-5). numpy only.

solve_point(E, mR, lamN, pattern, f, ynu_mode) does:
 1. inputs at m_R (one-loop SM running, protocol s.2); f, y_nu are values at mu = m_R; y_nu mode 'ht' means y_nu = h_t.
 2. iterate L = ln(Lam_b/m_R): gauge + Yukawa up to Lam_b, all couplings down from the norm-only quartic, the scale
    t*_N where lambda(NEUTRAL_R) = 0 (root to 1e-12), v = mu* exp(-A/2B - 1/4), M_WR from the vector masses at v n;
    L <- L - ln(M_WR/m_R) until |ln(M_WR/m_R)| < 2e-3.
 3. multi-start minimisation (11 named + 64 random starts, batched descent + Newton polish) at t*_N + 0.01 and
    t*_N - 0.01. If the upper minimum is negative, another direction went flat before NEUTRAL: the true first flat
    scale is then found by bisection with the multi-start on the stored trajectory.
 4. spectra, A, B, masses (tree with couplings at mu*, and the full one-loop Hessian by finite differences), controls.
"""
import math

import numpy as np

import lr_model as lr
from tsn2_engine import Engine, K16, K64, PI, rk4_step, sm_inputs

N = 20
H_STEP = 0.02
DELTA = 0.01


def start_state(E, mR, pattern, f, ynu_mode):
    s = sm_inputs(mR)
    ynu = {'0': 0.0, '0.01': 0.01, 'ht': s['yt']}[ynu_mode]
    f12 = f if pattern == 'D' else 0.0
    return np.array([s['g3'], s['g'], s['gB'], s['yt'], ynu, f12, f12, f]), s


def run_down(E, yL, c0, L, tmin=-12.0, h=H_STEP, keep=True):
    """joint run down from t = L; stops at the first step where lambda(NEUTRAL_R) <= 0; returns (t*, y*, traj)."""
    y = np.concatenate([yL, c0]); t = L
    traj_t = [t]; traj_y = [y.copy()]
    lam_prev = y[8:] @ E.vR
    maxc = np.abs(y[8:]).max()
    while t > tmin:
        yn = rk4_step(E.rhs, t, y, -h)
        if not np.all(np.isfinite(yn)):
            return None
        lam = yn[8:] @ E.vR
        if lam <= 0.0:
            lo, hi = 0.0, h                                  # partial step s in (0, h): lambda(s) crosses zero
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                ym = rk4_step(E.rhs, t, y, -mid)
                if ym[8:] @ E.vR > 0:
                    lo = mid
                else:
                    hi = mid
            s = 0.5 * (lo + hi)
            ystar = rk4_step(E.rhs, t, y, -s)
            return dict(tstar=t - s, ystar=ystar, traj_t=np.array(traj_t), traj_y=np.array(traj_y), maxc=maxc,
                        t_last=t, y_last=y)
        y = yn; t -= h; lam_prev = lam
        maxc = max(maxc, np.abs(y[8:]).max())
        if keep:
            traj_t.append(t); traj_y.append(y.copy())
    return None


def gw_at(E, ystar, n):
    g, gB = ystar[1], ystar[2]; yv = ystar[3:8]
    C2d = E.C2d(ystar[8:])
    A, B, parts = E.AB(C2d, n, g, gB, yv, parts=True)
    return A, B, parts, C2d


def mwr_unit(E, n, g, gB):
    """W_R mass at unit field: the doubly degenerate non-zero vector eigenvalue (checked), and Z_R."""
    ev = np.sort(E.vec_masses(n, g, g, gB))
    nz = ev[ev > 1e-9 * ev.max()]
    return nz, ev


def landau_pole(E, yL, c0, emax=60.0):
    """e-folds above Lam_b at which the one-loop flow diverges: the scale where max |coupling| passes 100 (the pole
    itself is then less than 0.03 e-folds further for the quartics) or the state stops being finite."""
    y = np.concatenate([yL, c0]); t = 0.0
    while t < emax:
        m = max(np.abs(y[8:]).max(), np.abs(y[:8]).max())
        h = min(0.1, 0.05 / max(m, 1e-9))
        yn = rk4_step(E.rhs, t, y, h)
        if (not np.all(np.isfinite(yn))) or np.abs(yn).max() > 1e2:
            return t + h, ('quartic' if (not np.all(np.isfinite(yn[8:]))) or np.abs(yn[8:]).max() > 1e2 else 'gauge/Yukawa')
        y = yn; t += h
    return emax, 'none below %g e-folds' % emax


def first_flat_generic(E, rd, seed=1):
    """bisection with the multi-start on the stored trajectory for the first scale with min V_4 <= 0."""
    tt, yy = rd['traj_t'], rd['traj_y']
    def mval(y):
        x, v, _ = E.multistart(y[8:], nrand=64, seed=seed)
        return v, x
    lo, hi = 0, len(tt) - 1                 # index lo: min > 0 (start, norm-only: positive); hi: min < 0 assumed
    vhi, xhi = mval(yy[hi])
    if vhi > 0:
        # the stored trajectory ends one step above t*_N; use the state at t*_N + DELTA instead (known negative)
        return None
    while hi - lo > 1:
        mid = (lo + hi) // 2
        v, x = mval(yy[mid])
        if v > 0:
            lo = mid
        else:
            hi = mid; xhi = x
    a, b = 0.0, tt[lo] - tt[hi]
    y0 = yy[lo]
    for _ in range(14):
        mid = 0.5 * (a + b)
        ym = rk4_step(E.rhs, tt[lo], y0, -mid)
        v, x = mval(ym)
        if v > 0:
            a = mid
        else:
            b = mid; xhi = x
    yfirst = rk4_step(E.rhs, tt[lo], y0, -b)
    return dict(t_first=tt[lo] - b, y_first=yfirst, x=xhi)


def vacuum_analysis(E, ystar, n, col_u, with_loop=True):
    """masses at the vacuum v n (units of v^2), from V_4 with couplings at mu* and from the one-loop Hessian."""
    g, gB = ystar[1], ystar[2]; yv = ystar[3:8]
    A, B, parts, C2d = gw_at(E, ystar, n)
    out = dict(A=A, B=B, B_scalar=parts[0], B_vector=parts[1], B_fermion=parts[2])
    H0 = 12.0 * (C2d @ np.outer(n, n).reshape(-1)).reshape(N, N)             # tree Hessian / v^2
    sP, sL, sR = lr.SL['P'], lr.SL['L'], lr.SL['R']
    offblock = max(np.abs(H0[sP, sL]).max(), np.abs(H0[sP, sR]).max(), np.abs(H0[sL, sR]).max())
    cu = E.column_coords(col_u); cd = E.column_coords(1 - col_u)
    def block_report(H):
        r = {}
        r['m2_u'] = np.linalg.eigvalsh(H[np.ix_(cu, cu)]).tolist()
        r['m2_d'] = np.linalg.eigvalsh(H[np.ix_(cd, cd)]).tolist()
        r['ud_mix'] = float(np.abs(H[np.ix_(cu, cd)]).max())
        r['m2_Phi'] = np.linalg.eigvalsh(H[sP, sP]).tolist()
        r['m2_L'] = np.linalg.eigvalsh(H[sL, sL]).tolist()
        r['m2_R'] = np.linalg.eigvalsh(H[sR, sR]).tolist()
        r['offblock'] = float(max(np.abs(H[sP, sL]).max(), np.abs(H[sP, sR]).max(), np.abs(H[sL, sR]).max()))
        return r
    out['tree'] = block_report(H0)
    out['lam_n'] = float(ystar[8:] @ E.B.val(n))
    if B > 0:
        v = math.exp(-A / (2 * B) - 0.25)                                    # in units of mu*
        out['v_over_mu'] = v
        out['scalon_m2_8B'] = 8 * B
        if with_loop:
            x0 = v * n
            # directions adapted to the vacuum: n itself, the three Goldstone directions t_A n, the two massive
            # Delta_R directions, and the coordinate axes of Phi and Delta_L. (With the coordinate axes of Delta_R
            # the stencil mixes the radial direction with delta_R^{++}, whose displacement splits the massless
            # scalars linearly: m^4 ln m^2 is then not twice differentiable and n.H.n comes out 0.15 % off 8B.)
            Q = np.eye(N)
            gold = [t @ n for t in E.gens]
            cols = [n]
            for w in gold:
                for c_ in cols:
                    w = w - (w @ c_) * c_
                if np.linalg.norm(w) > 1e-8:
                    cols.append(w / np.linalg.norm(w))
            for k in range(sR.start, sR.stop):
                w = np.zeros(N); w[k] = 1.0
                for c_ in cols:
                    w = w - (w @ c_) * c_
                if np.linalg.norm(w) > 1e-6 and len(cols) < 6:
                    cols.append(w / np.linalg.norm(w))
            Q[:, sR] = np.array(cols).T
            out['n_goldstone'] = len(cols) - 3
            H1, grad1 = E.hessian_V1(C2d, x0, g, gB, yv, h=2e-3 * v, Q=Q)
            Htot = (H0 * v * v + H1) / (v * v)
            gtree = 4.0 * (C2d @ np.outer(x0, x0).reshape(-1)).reshape(N, N) @ x0
            out['grad_resid'] = float(np.abs(gtree + grad1).max() / v ** 3)
            out['loop'] = block_report(Htot)
            out['scalon_m2_loop'] = float(n @ Htot @ n)
    return out


def solve_point(E, mR, lamN, pattern, f, ynu_mode, L0=None, with_loop=True, verify=True, tol=2e-3, maxit=12):
    y0, sm = start_state(E, mR, pattern, f, ynu_mode)
    rec = dict(mR=mR, lamN=lamN, pattern=pattern, f=f, ynu_mode=ynu_mode, g=sm['g'], gB=sm['gB'], g3=sm['g3'], ht=sm['yt'],
               ynu=float(y0[4]), status='ok')
    c0 = lamN * E.cN
    L = 8.0 if L0 is None else L0
    n = E.nR
    hist = []
    for it in range(maxit):
        yL = E.run_gy(y0, L)
        if yL is None:
            rec['status'] = 'gauge/Yukawa pole below Lam_b (L = %.2f)' % L; return rec
        rd = run_down(E, yL, c0, L)
        if rd is None:
            rec['status'] = 'no zero of lambda(NEUTRAL) above m_R e^-12 (L = %.2f)' % L; return rec
        ys = rd['ystar']
        A, B, parts, C2d = gw_at(E, ys, n)
        if B <= 0:
            rec.update(status='B <= 0 on NEUTRAL', B=B, B_scalar=parts[0], B_vector=parts[1], B_fermion=parts[2], L=L,
                       tstar=rd['tstar'])
            break
        v = math.exp(rd['tstar'] - A / (2 * B) - 0.25)                       # in units of m_R
        nz, ev = mwr_unit(E, n, ys[1], ys[2])
        mwr = math.sqrt(nz[0]) * v
        d = math.log(mwr)
        hist.append((L, d))
        if abs(d) < tol:
            break
        if len(hist) >= 2 and abs(hist[-1][1] - hist[-2][1]) > 1e-12:
            slope = (hist[-1][1] - hist[-2][1]) / (hist[-1][0] - hist[-2][0])
            step = -d / slope if 0.2 < slope < 5.0 else -d
        else:
            step = -d
        L = L + max(-6.0, min(6.0, step))
        if L < 0.02 or L > 38.0:
            rec['status'] = 'Lam_b iteration left [0.02, 38] e-folds (L = %.2f)' % L; rec['hist'] = hist; return rec
    else:
        rec['status'] = 'Lam_b iteration not converged'; rec['hist'] = hist; return rec
    rec.update(L=L, tstar=rd['tstar'], lnLb_mustar=L - rd['tstar'], maxc_down=float(rd['maxc']),
               g_star=float(ys[1]), gB_star=float(ys[2]), yv_star=ys[3:8].tolist(), yv_Lb=yL[3:8].tolist(),
               g_Lb=float(yL[1]), gB_Lb=float(yL[2]), c_star={nm: float(cv) for nm, cv in zip(E.B.names, ys[8:]) if abs(cv) > 1e-13},
               n_iter=len(hist))
    rec['unitarity'] = 2 * lamN * (N + 2) / (16 * PI)
    pole, kind = landau_pole(E, yL, c0)
    rec['pole_efolds'] = pole; rec['pole_kind'] = kind
    if B <= 0:
        return rec
    rec.update(MWR_over_mR=mwr, MWR_over_Lb=mwr * math.exp(-L), Lb_over_MWR=math.exp(L) / mwr, Lb_GeV=mR * math.exp(L),
               mustar_GeV=mR * math.exp(rd['tstar']), v_over_mustar=v * math.exp(-rd['tstar']),
               wr_degenerate=float(abs(nz[1] - nz[0]) / nz[0]) if len(nz) > 1 else None,
               MZR_over_MWR=float(math.sqrt(nz[-1] / nz[0])))
    # which column of Phi couples to nu^c (and to the top)
    col_u, w, s = E.nu_column(n)
    rec['col_u'] = col_u
    # engine d lambda/dt against 2B (second method, as W1's gw_check)
    dl = (E.rhs(rd['tstar'], ys)[8:] @ E.vR)
    rec['dlam_dt'] = float(dl); rec['twoB'] = 2 * B
    va = vacuum_analysis(E, ys, n, col_u, with_loop=with_loop)
    rec['vac'] = va
    # effective quartic of each doublet with the scalon exchange: V = B phi^4 (..) + K phi^2 h^2 + Lam_h h^4
    for tag, a in (('u', col_u), ('d', 1 - col_u)):
        e = np.zeros(N); e[E.column_coords(a)[0]] = 1.0
        Lam_h = float(ys[8:] @ E.B.val(e))
        Kt = float(np.mean(va['tree']['m2_' + tag])) / 2.0
        rec['Lam_h_' + tag] = Lam_h; rec['K_' + tag] = Kt
        rec['lam_eff_' + tag] = 4.0 * (Lam_h - Kt * Kt / (4 * B))
    if not verify:
        return rec
    # multi-start at the bracketing scales
    yup = rk4_step(E.rhs, rd['tstar'], ys, +DELTA); ydn = rk4_step(E.rhs, rd['tstar'], ys, -DELTA)
    xu, vu, fu = E.multistart(yup[8:], nrand=64, seed=11)
    xd, vd, fd = E.multistart(ydn[8:], nrand=64, seed=12)
    rec['ms_upper_min'] = vu; rec['ms_lower_min'] = vd
    rec['ms_upper_neutral_val'] = float(yup[8:] @ E.vR); rec['ms_lower_neutral_val'] = float(ydn[8:] @ E.vR)
    rec['ms_upper_dir'] = E.describe(xu, yup[1], yup[2]); rec['ms_lower_dir'] = E.describe(xd, ydn[1], ydn[2])
    if vu > -1e-11:
        rec['first_flat'] = dict(rec['ms_lower_dir']); rec['first_flat']['t'] = rd['tstar']
        rec['first_flat']['tracked'] = True
        rec['first_flat']['excess'] = vd - rec['ms_lower_neutral_val']
    else:
        # another direction is already negative above t*_N
        rd['traj_t'] = np.append(rd['traj_t'], rd['tstar'] + DELTA); rd['traj_y'] = np.vstack([rd['traj_y'], yup])
        ff = first_flat_generic(E, rd)
        if ff is None:
            rec['first_flat'] = dict(tracked=False, neutral=False, note='generic search failed')
        else:
            ybelow = rk4_step(E.rhs, ff['t_first'], ff['y_first'], -DELTA)
            xb, vb, _ = E.multistart(ybelow[8:], nrand=64, seed=13)
            dsc = E.describe(xb, ybelow[1], ybelow[2])
            dsc.update(t=ff['t_first'], tracked=False, val_below=vb, x=xb.tolist())
            xb2 = xb / np.linalg.norm(xb)
            Af, Bf, pf, _ = gw_at(E, ff['y_first'], xb2)
            dsc.update(A=Af, B=Bf, lnLb_mustar=L - ff['t_first'])
            rec['first_flat'] = dsc
    return rec


def controlled(rec):
    """protocol s.6; returns (flag with tree masses, flag with one-loop masses, reasons)."""
    why = []
    if rec.get('status') != 'ok' or 'first_flat' not in rec:
        return False, False, [rec.get('status', 'no first_flat')]
    if not rec['first_flat'].get('neutral', False):
        why.append('first flat direction not NEUTRAL')
    if not rec['vac']['B'] > 0:
        why.append('B <= 0')
    if not rec['unitarity'] < 0.5:
        why.append('unitarity')
    if not rec['pole_efolds'] >= 5.0:
        why.append('Landau pole < 5 e-folds')
    tol = 1e-9
    t = rec['vac']['tree']
    tach_tree = min(t['m2_L']) < -tol or min(t['m2_R']) < -tol
    base = len(why) == 0
    ctree = base and not tach_tree
    cloop = None
    if 'loop' in rec['vac']:
        l = rec['vac']['loop']
        scale = max(abs(x) for x in l['m2_L'] + l['m2_R']) + 1e-30
        tach_loop = min(l['m2_L']) < -1e-6 * scale - 1e-9 or min(l['m2_R']) < -1e-4 * scale - 1e-7
        cloop = base and not tach_loop
        if tach_loop:
            why.append('one-loop tachyon outside the doublets')
    if tach_tree:
        why.append('tree tachyon outside the doublets')
    return ctree, cloop, why


if __name__ == '__main__':
    import sys, time, json
    E = Engine()
    t0 = time.time()
    for args in ((3.162e13, 0.1, 'S', 0.0, '0'), (3.162e13, 0.1, 'S', 0.4, 'ht'), (3.236e10, 0.03, 'D', 0.6, 'ht'),
                 (3.162e13, 0.3, 'D', 0.8, 'ht'), (1e8, 0.01, 'S', 0.5, '0.01')):
        t1 = time.time()
        r = solve_point(E, *args)
        print(json.dumps(r, default=float)[:6000])
        print('controlled:', controlled(r), ' time %.1f s' % (time.time() - t1), flush=True)

"""Test EM: objectives and solver shared by the controls and the main run (protocol sections 2, 4, 5)."""
import numpy as np
from scipy.optimize import minimize
import em_lib as L

D = L.D
SEED_OPT, SEED_EVAL, SEED_REP = 2026111311, 2026111322, 2026111333
ST = np.load('em_structure.npz')
ETA_A, ETA_B, MINV, ALTS, TILT_S = ST['eta_A'], ST['eta_B'], ST['Minv'], ST['alts'], ST['tilt_S']
SYM, ASYM, SW = L.two_particle_projectors()
OPS = L.build_ops(SYM)
PSTACK = np.array([P for (P, _, _) in SYM])


def gram(ops):
    n = len(ops)
    K = np.zeros((n, n))
    for a in range(n):
        for b in range(a, n):
            K[a, b] = K[b, a] = np.real(L.e2_form(ops[a], ops[b]))
    return K


KGRAM = {ch: gram(OPS[ch]) for ch in ('C1', 'C2')}
_ENG = {}


def engine(ch, which, n):
    key = (ch, which, n)
    if key not in _ENG:
        seed = {'opt': SEED_OPT, 'eval': SEED_EVAL, 'rep': SEED_REP}[which]
        _ENG[key] = L.E1Engine(OPS[ch], seed, n)
    return _ENG[key]


def make_obj(measure, ch, angles, g4, gR, eng=None):
    """f(lam) -> (value, gradient); mean over the listed cos(theta)."""
    K = KGRAM[ch]
    def f(lam):
        v, g = 0.0, np.zeros(5)
        for c in angles:
            x = L.xvec(ch, c, g4, gR, lam)
            if measure == 'E2':
                Kx = K @ x
                v += x @ Kx; g += -4.0 * 2.0 * Kx[4:]
            else:
                vv, gg = eng.val_grad(x)
                v += vv; g += -4.0 * gg[4:]
        return v / len(angles), g / len(angles)
    return f


def per_sample(ch, angles, g4, gR, lam, eng):
    return np.mean([eng.per_sample(L.xvec(ch, c, g4, gR, lam)) for c in angles], axis=0)


def support_min(w, rng, nstart=12):
    """Global minimum of w . x(z) on the unit sphere (multi-start); returns (value, x at the minimiser)."""
    W = np.einsum('r,rab->ab', np.asarray(w, float), PSTACK)
    def fg(v):
        z = v[:D] + 1j * v[D:]
        nz = np.vdot(z, z).real
        u = np.kron(z, z)
        Wu = W @ u
        num = np.vdot(u, Wu).real
        gz = 2.0 * (Wu.reshape(D, D) @ z.conj())
        gr = 2.0 * (gz / nz ** 2 - 2.0 * num / nz ** 3 * z)
        return num / nz ** 2, np.concatenate([gr.real, gr.imag])
    best = None
    for _ in range(nstart):
        z0 = rng.normal(size=D) + 1j * rng.normal(size=D)
        r = minimize(fg, np.concatenate([z0.real, z0.imag]), jac=True, method='L-BFGS-B',
                     options={'maxiter': 2000, 'gtol': 1e-11})
        if best is None or r.fun < best[0]:
            z = r.x[:D] + 1j * r.x[D:]
            best = (r.fun, L.jvec(z / np.linalg.norm(z), SYM))
    return best


def slsqp(f, cuts, start, eq=None, box=100.0):
    cons = [{'type': 'ineq', 'fun': lambda l: cuts @ l, 'jac': lambda l: cuts}]
    if eq is not None:
        cons.append({'type': 'eq', 'fun': lambda l: np.array([eq @ l]), 'jac': lambda l: eq[None, :]})
    r = minimize(f, start, jac=True, method='SLSQP', bounds=[(-box, box)] * 5, constraints=cons,
                 options={'ftol': 1e-13, 'maxiter': 600})
    return r


def solve(f, cuts, starts, rng, eq=None, tol_same=1e-7, box=100.0, max_rounds=6):
    """Multi-start SLSQP with the bounded-below cutting-plane loop. Returns dict."""
    cuts = np.array(cuts)
    for rnd in range(max_rounds + 1):
        res = []
        for s in starts:
            r = slsqp(f, cuts, s, eq=eq, box=box)
            feas = (cuts @ r.x).min() > -1e-8 and (eq is None or abs(eq @ r.x) < 1e-8)
            res.append((r.fun, r.x, bool(r.success), feas))
        ok = [t for t in res if t[3]]
        if not ok:
            return {'status': 'no feasible result', 'cuts': cuts}
        ok.sort(key=lambda t: t[0])
        best = ok[0]
        bb, xb = support_min(best[1], rng)
        if bb < -1e-9:
            cuts = np.vstack([cuts, xb])
            continue
        break
    else:
        return {'status': 'bounded-below region not characterised', 'cuts': cuts}
    # cluster the local minima
    mins = []
    for t in ok:
        for m in mins:
            if abs(t[0] - m['val']) < 10 * tol_same and np.abs(t[1] - m['lam']).max() < 1e-3:
                m['count'] += 1
                break
        else:
            mins.append({'val': float(t[0]), 'lam': t[1].copy(), 'count': 1})
    n_same = sum(1 for t in ok if abs(t[0] - best[0]) < tol_same * max(1.0, abs(best[0])))
    return {'status': 'ok', 'val': float(best[0]), 'lam': best[1].copy(), 'bb_min': float(bb), 'rounds': rnd,
            'n_same': n_same, 'n_starts': len(starts), 'n_feasible': len(ok), 'mins': mins, 'cuts': cuts,
            'on_box': bool(np.abs(best[1]).max() > box * (1 - 1e-6)),
            'on_bb_boundary': bool(bb < 1e-7)}


def describe(lam):
    co = MINV @ lam
    return {'lam': [float(v) for v in lam], 'gam_c1_c3_c13_c5': [float(v) for v in co],
            'eta_A': float(ETA_A @ lam), 'eta_B': float(ETA_B @ lam), 'tilt_S': float(TILT_S @ lam),
            'eta_alt': [float(a @ lam) for a in ALTS]}

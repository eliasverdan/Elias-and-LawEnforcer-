"""Referee C: own E1 minimisations (Monte Carlo, own samples, own optimiser calls) for
  C1|E1|P1|cos 0,  C1|E1|P2|cos +0.6,  C1|E1|P1|avg (the 'marginal' entry),  and a look at C2|E1|P1|cos +0.3.
Run from working/referee_C/ after ref_structure.py:  python -E ref_e1.py > ref_e1_output.txt"""
import sys, time
import numpy as np
from scipy.optimize import minimize
import ref_lib as R

T0 = time.time()
st = np.load('ref_structure.npz')
P, Minv, etaA, etaB, etaC, alts, T4, T2 = st['P'], st['Minv'], st['etaA'], st['etaB'], st['etaC'], st['alts'], st['T4'], st['T2']
F5 = np.linalg.inv(Minv)                       # lam = F5 @ (gam, c1, c3, c13, c5)
ops = R.amp_ops(T4, T2, list(P))
D = 30
GRID = [0.0, 0.3, -0.3, 0.6, -0.6, 0.9, -0.9]
GP = {'P1': (1.0, 1.0), 'P2': (1.0, 0.540755 / 0.568090)}


class Eng:
    def __init__(self, ch, seed, n):
        rng = np.random.default_rng(seed)
        p1 = R.haar(rng, n); p2 = R.haar(rng, n)
        o = ops[ch]
        keys = ['t4', 's4', 'tR', 'sR'] if ch == 'C1' else ['t4', 'u4', 'tR', 'uR']
        lst = [o[k] for k in keys] + list(o['Y'])
        psi = np.einsum('si,sj->sij', p1, p2).reshape(n, D * D)
        self.W = np.stack([(psi @ M.reshape(D * D, D * D).T).reshape(n, D, D) for M in lst], axis=1)     # (n, 9, d, d)
        self.ch = ch; self.n = n

    def x(self, c, g4, gR, lam):
        if self.ch == 'C1':
            g = [g4 ** 2 * R.a_t(c), -g4 ** 2 * c, gR ** 2 * R.a_t(c), -gR ** 2 * c]
        else:
            g = [-g4 ** 2 * R.a_t(c), -g4 ** 2 * R.b_u(c), -gR ** 2 * R.a_t(c), -gR ** 2 * R.b_u(c)]
        return np.concatenate([g, -4.0 * np.asarray(lam, float)])

    def per_sample(self, angles, g4, gR, lam):
        return np.mean([R.lin_ent(np.einsum('m,smkl->skl', self.x(c, g4, gR, lam), self.W)) for c in angles], axis=0)

    def fg(self, angles, g4, gR, lam):
        d = D; v = 0.0; g = np.zeros(5); n = self.n
        if not hasattr(self, 'Wc'):
            self.Wflat = np.ascontiguousarray(self.W.reshape(n, 9, d * d))
            self.Wc = np.ascontiguousarray(self.Wflat[:, 4:, :])
        for c in angles:
            A = np.matmul(self.x(c, g4, gR, lam)[None, None, :].astype(complex), self.Wflat).reshape(n, d, d)
            G = np.matmul(A.conj().transpose(0, 2, 1), A)
            n2 = np.einsum('sii->s', G).real; n4 = np.sum(np.abs(G) ** 2, axis=(1, 2))
            C = np.matmul(A, G)
            dn4 = 4.0 * np.matmul(self.Wc, C.conj().reshape(n, d * d, 1))[:, :, 0].real
            dn2 = 2.0 * np.matmul(self.Wc, A.conj().reshape(n, d * d, 1))[:, :, 0].real
            v += np.mean(d / (d - 1.0) * (1.0 - n4 / n2 ** 2))
            gx = -d / (d - 1.0) * (dn4 / (n2 ** 2)[:, None] - 2.0 * (n4 / n2 ** 3)[:, None] * dn2)
            g += -4.0 * gx.mean(axis=0)
        return v / len(angles), g / len(angles)


def sphere_min(lam, rng, nstart=8):
    W = np.einsum('r,rab->ab', np.asarray(lam, float), P)
    def fg(v):
        z = v[:D] + 1j * v[D:]; nz = np.vdot(z, z).real; u = np.kron(z, z); Wu = W @ u
        num = np.vdot(u, Wu).real; gz = 2.0 * (Wu.reshape(D, D) @ z.conj())
        gr = 2.0 * (gz / nz ** 2 - 2.0 * num / nz ** 3 * z)
        return num / nz ** 2, np.concatenate([gr.real, gr.imag])
    best = np.inf
    for _ in range(nstart):
        z0 = rng.normal(size=D) + 1j * rng.normal(size=D)
        best = min(best, minimize(fg, np.concatenate([z0.real, z0.imag]), jac=True, method='L-BFGS-B', options={'maxiter': 3000}).fun)
    return best


def desc(lam):
    co = Minv @ lam
    return '(gam %+.3f c1 %+.3f c3 %+.3f c13 %+.3f c5 %+.3f) eta_A %+.4f eta_B %+.4f eta_C %+.3f alts[%s]' % (
        co[0], co[1], co[2], co[3], co[4], etaA @ lam, etaB @ lam, etaC @ lam, ' '.join('%+.2f' % (a @ lam) for a in alts))


def run(ch, gp, angles, label, n_opt, seeds, n_eval=2000, gam_list=(0.5, 1.5, 5, 15, 50), box=2e4, extra_gam=()):
    g4, gR = GP[gp]
    rng = np.random.default_rng(99)
    print('\n=== %s %s %s: optimisation samples N = %d (seeds %s), evaluation sample N = %d (seed 777001) ===' % (ch, gp, label, n_opt, seeds, n_eval), flush=True)
    ev = Eng(ch, 777001, n_eval)
    kbar = np.mean([(R.a_t(c) - c) if ch == 'C1' else (R.a_t(c) + R.b_u(c)) for c in angles])
    sgn = -1.0 if ch == 'C1' else +1.0
    mm = lambda k, gam: F5 @ np.array([gam, sgn * k * g4 ** 2, sgn * 2 * k * gR ** 2, 0, 0])   # gam t^2 -/+ (k/4) sum g^2 |mu|^2
    starts = [('zero', np.zeros(5))]
    starts += [('momentmap gam=%g k' % m, mm(kbar, m * kbar)) for m in list(gam_list) + list(extra_gam)]
    starts += [('OPPOSITE-sign momentmap gam=%g k' % m, mm(-kbar, m * kbar)) for m in (0.5, 5, 50)]
    starts += [('random', rng.normal(size=5) * 2.0) for _ in range(4)]
    starts += [('t^2 + random', F5 @ np.array([10 * kbar, 0, 0, 0, 0]) + rng.normal(size=5) * 2.0) for _ in range(2)]
    results = {}
    for seed in seeds:
        en = Eng(ch, seed, n_opt)
        f = lambda l: en.fg(angles, g4, gR, l)
        found = []
        for nm, s0 in starts:
            r = minimize(f, s0, jac=True, method='L-BFGS-B', bounds=[(-box, box)] * 5, options={'maxiter': 800, 'ftol': 1e-14, 'gtol': 1e-9})
            found.append((r.fun, r.x, nm))
        found.sort(key=lambda t: t[0])
        print(' seed %d: gauge-only %.5f ; t^2 ray (gam = 1e6) %.5f' % (seed, f(np.zeros(5))[0], f(F5 @ np.array([1e6, 0, 0, 0, 0]))[0]))
        clusters = []
        for v, x, nm in found:
            for cl in clusters:
                if abs(cl[0] - v) < 2e-6 and np.abs(Minv @ (cl[1] - x))[1:].max() < 5e-2:
                    cl[3] += 1; break
            else:
                clusters.append([v, x, nm, 1])
        for v, x, nm, cnt in clusters[:7]:
            print('   %.6f x%d [%s] %s  on box %s' % (v, cnt, nm, desc(x), bool(np.abs(x).max() > box * 0.999)))
        npos = [(v, nm) for v, x, nm in found if etaA @ x > 0]
        print('   local minima with eta_A > 0: %d of %d; lowest such value %s (best overall %.6f)' % (
            len(npos), len(found), ('%.6f' % min(npos)[0]) if npos else 'none', found[0][0]))
        best = found[0][1]
        # constrained eta_A = 0
        cons = [{'type': 'eq', 'fun': lambda l: np.array([etaA @ l]), 'jac': lambda l: etaA[None, :]}]
        cb = None
        for nm, s0 in starts[:9] + [('best projected', best - etaA * (etaA @ best) / (etaA @ etaA))]:
            s0 = s0 - etaA * (etaA @ s0) / (etaA @ etaA)
            r = minimize(f, s0, jac=True, method='SLSQP', constraints=cons, bounds=[(-box, box)] * 5, options={'maxiter': 2000, 'ftol': 1e-15})
            if cb is None or r.fun < cb[0]:
                cb = (r.fun, r.x)
        pb = ev.per_sample(angles, g4, gR, best); pc = ev.per_sample(angles, g4, gR, cb[1]); dd = pc - pb
        bbmin = sphere_min(best, rng)
        print('   best: opt %.6f, eval %.5f +- %.5f; min V4 on unit sphere %+.4f (bounded below: %s)' % (found[0][0], pb.mean(), pb.std() / np.sqrt(n_eval), bbmin, bbmin > 0))
        print('   best with eta_A = 0: opt %.6f %s' % (cb[0], desc(cb[1])))
        print('   depth: opt %.3e ; eval (paired) %.3e +- %.1e  (%.1f s.e.)' % (cb[0] - found[0][0], dd.mean(), dd.std() / np.sqrt(n_eval), dd.mean() / (dd.std() / np.sqrt(n_eval))))
        results[seed] = best
    if len(seeds) > 1:
        e = [etaA @ results[s] for s in seeds]
        print(' eta_A over the optimisation samples: %s ; spread (max-min) %.3f ; eta_B: %s' % (
            ' '.join('%+.4f' % v for v in e), max(e) - min(e), ' '.join('%+.4f' % (etaB @ results[s]) for s in seeds)))
    print(' (%.0f s)' % (time.time() - T0), flush=True)
    return results


which = sys.argv[1] if len(sys.argv) > 1 else 'all'
if which in ('all', 'a'):
    run('C1', 'P1', [0.0], 'cos 0.0', 512, [5101, 5102])
    run('C1', 'P2', [0.6], 'cos +0.6', 512, [5201, 5202])
if which in ('all', 'b'):
    run('C1', 'P1', GRID, 'avg', 256, [5301, 5302, 5303, 5304], gam_list=(5, 15, 50), extra_gam=(100, 300, 1000))
if which in ('all', 'c'):
    run('C2', 'P1', [0.3], 'cos +0.3', 512, [5401], gam_list=(1.5, 5, 50), extra_gam=(500,))
    run('C2', 'P1', [0.0], 'cos 0.0', 512, [5501], gam_list=(1.5, 5, 50))

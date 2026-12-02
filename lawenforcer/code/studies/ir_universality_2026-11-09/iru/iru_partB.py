"""Test IRU Part B: basins of the one-loop scalar flow (protocol s.4; deviations D1, D2 below the protocol's marker).
Usage: python iru_partB.py <W> <isigma> [nacc]    W in E0, E; isigma in 0..3 (sigma = 0.1, 0.3, 1.0, 3.0)
Writes partB_<W>_<isigma>.jsonl (one line per accepted start, then a header line with the acceptance counts)."""
import sys, json, time
import numpy as np
from scipy.integrate import solve_ivp
from iru_lib import IRU, A0, HERE, fmin

STOP = -1e-6          # relative threshold for "the minimum has reached zero" (D1)


class Searcher:
    """exit search shared by Parts B and C. cfun(t) -> coefficient vector; t increases towards the infrared."""
    def __init__(self, u, rngm):
        self.u = u; self.rngm = rngm
        self.fX = np.zeros((0, u.n)); self.fI = np.zeros((0, u.K))

    def add(self, x):
        self.fX = np.vstack([self.fX, x[None, :]]); self.fI = np.vstack([self.fI, self.u.w.M.B.val(x)[None, :]])

    def libmin(self, c):
        v1 = self.u.LibI @ c
        if len(self.fX):
            v2 = self.fI @ c
            if v2.min() < v1.min():
                return float(v2.min()), self.fX[int(np.argmin(v2))]
        return float(v1.min()), self.u.LibX[int(np.argmin(v1))]

    def cand(self, c, k=8, extra=()):
        v = np.concatenate([self.u.LibI @ c, self.fI @ c]); X = np.vstack([self.u.LibX, self.fX])
        out = [X[i] for i in np.argsort(v)[:k]] + [e for e in extra if e is not None]
        return np.array(out)

    def sign(self, c, extra=()):
        """(value, x): value < STOP means a negative direction exists; otherwise the refined minimum."""
        return fmin(self.u, c, self.cand(c, 8, extra), stop_below=STOP)[0]

    def glob(self, c, nrand=32, extra=(), stop=STOP):
        S = np.vstack([self.u.spS, self.rngm.normal(size=(nrand, self.u.n)), self.cand(c, 8, extra)])
        return fmin(self.u, c, S, stop_below=stop)[0]

    def exit(self, cfun, grid, rel=False):
        """first grid-parameter value at which min V reaches zero: returns (t_exit, x_exit, t_lo) or None."""
        jl = None
        for j, t in enumerate(grid):
            v, x = self.libmin(cfun(t))
            if v < 0:
                jl = j; x_hi = x; break
        if jl is None:
            v, x = self.sign(cfun(grid[-1]))
            if v >= STOP:
                return None
            jl = len(grid) - 1; x_hi = x
        if jl == 0:
            return grid[0], x_hi, grid[0]
        hi = grid[jl]; lo = None; x_lo = None; step = 4; j = jl
        while lo is None:
            j = max(0, j - step); step *= 2
            v, x = self.sign(cfun(grid[j]), [x_hi])
            if v < STOP:
                hi = grid[j]; x_hi = x
                if j == 0:
                    return grid[0], x_hi, grid[0]
            else:
                lo = grid[j]; x_lo = x
        while hi - lo > (1e-3 * hi if rel else 1e-3):
            mid = 0.5 * (lo + hi); v, x = self.sign(cfun(mid), [x_hi, x_lo])
            if v < STOP:
                hi = mid; x_hi = x
            else:
                lo = mid; x_lo = x
        return hi, x_hi, lo

    def exit_checked(self, cfun, grid, back=0.01, rel=False):
        """exit, with the protocol's final global checks. Returns dict or None."""
        ex = self.exit(cfun, grid, rel); redo = 0
        while ex is not None:
            t_ex, x_ex, t_lo = ex
            tb = t_ex * (1 - back) if rel else (t_ex - back if t_ex - back > grid[0] else 0.5 * (grid[0] + t_ex))
            vb, xb = self.glob(cfun(tb), 32, [x_ex])
            if vb < STOP and redo < 4 and tb > grid[0]:
                self.add(xb); redo += 1
                g2 = grid[grid < tb]
                ex = self.exit(cfun, np.append(g2, tb), rel)
                continue
            # label: tight polish from the exit direction, and a global look at the exit itself
            c = cfun(t_ex)
            v1, x1 = fmin(self.u, c, [x_ex], gtol=1e-10, ftol=1e-14)[0]
            v2, x2 = self.glob(c, 32, [x1], stop=None)
            if v2 < v1 - 1e-9:
                v1, x1 = fmin(self.u, c, [x2], gtol=1e-10, ftol=1e-14)[0]
            self.add(x1)
            return dict(t=float(t_ex), t_lo=float(t_lo), x=x1, minV=float(v1), minV_before=float(vb), redo=redo)
        return None


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    W = sys.argv[1]; isig = int(sys.argv[2]); SIG = [0.1, 0.3, 1.0, 3.0][isig]; iW = {'E0': 0, 'E': 1}[W]
    NACC = int(sys.argv[3]) if len(sys.argv) > 3 else 48
    u = IRU(); seed = 20261109 + 1000 * iW + 100 * isig
    rng = np.random.default_rng(seed); rngm = np.random.default_rng(seed + 7)
    Qy = u.Qy(W); dW = Qy.shape[1]
    yN = u.S * u.cN; nyN = np.linalg.norm(yN)
    rays = []
    for nm in ('E0', 'E'):
        rays += [np.array(r['c']) for r in json.load(open(HERE / f'partA_{nm}.json'))['rays']]
    S = Searcher(u, rngm)
    fout = open(HERE / f'partB_{W}_{isig}.jsonl', 'w', encoding='utf-8')
    ndraw = nacc = npre = 0; t00 = time.time()

    def rhs(tau, z):
        ch = z[:-1]; b = u.beta(ch); a = ch @ b
        return np.append(-(b - a * ch) / A0, -a / A0)

    while nacc < NACC and ndraw < 3000:
        eta = rng.normal(size=dW); eta /= np.linalg.norm(eta)
        y0 = yN / nyN + SIG * (Qy @ eta); y0 *= nyN / np.linalg.norm(y0)
        c0 = u.Sinv * y0; ndraw += 1
        if (u.LibI[:4011] @ c0).min() <= 0:
            continue
        npre += 1
        v0, _ = S.glob(c0, 32, stop=0.0)
        if v0 <= 0:
            continue
        nacc += 1; t0 = time.time()
        ch0 = c0 / np.linalg.norm(c0)
        sol = solve_ivp(rhs, (0.0, 400.0), np.append(ch0, 0.0), method='LSODA', rtol=1e-10, atol=1e-13, dense_output=True)
        # sink (D2): continue to tau = 20000 and take the nearest Part A ray
        sol2 = solve_ivp(rhs, (400.0, 20000.0), sol.y[:, -1], method='LSODA', rtol=1e-10, atol=1e-13)
        chf = sol2.y[:-1, -1]; chf /= np.linalg.norm(chf)
        best = (9.0, None, 0)
        for i, cs in enumerate(rays):
            for sg in (1, -1):
                a = u.ang_y(chf, sg * cs)
                if a < best[0]:
                    best = (a, i, sg)
        bf = u.beta(chf)
        sink = dict(kind=('RAY' if best[0] < 1e-3 else 'UNCONVERGED'), ray=best[1], branch=('free' if best[2] > 0 else 'runaway'),
                    angle=float(best[0]), rate=float(np.linalg.norm(rhs(0, sol2.y[:, -1])[:-1])), alpha=float(chf @ bf),
                    ray_c=(None if best[1] is None else rays[best[1]].tolist()))
        cfun = lambda tau: sol.sol(tau)[:-1]
        grid = np.unique(np.concatenate([np.linspace(0, 2.0, 41), np.geomspace(2.0, 400.0, 120)]))
        ex = S.exit_checked(cfun, grid)
        rec = dict(W=W, sigma=SIG, i=nacc - 1, draw=ndraw, c0=c0.tolist(), minV0=float(v0), sink=sink, ang_y_cN_start=u.ang_y(c0, u.cN))
        if ex is None:
            v, x = S.glob(chf, 32, stop=None)
            lab, sig, info = u.label(x)
            rec.update(exit=None, label=lab, sig=sig, info=info, minV_end=float(v), note='IN-CONE at tau = 400')
        else:
            lab, sig, info = u.label(ex['x'])
            rec.update(exit=dict(tau=ex['t'], tau_lo=ex['t_lo'], lnr=float(sol.sol(ex['t'])[-1]), minV=ex['minV'],
                                 minV_before=ex['minV_before'], redo=ex['redo']), label=lab, sig=sig, info=info)
        rec['sec'] = round(time.time() - t0, 1)
        fout.write(json.dumps(rec) + '\n'); fout.flush()
        print(f"{W} sigma {SIG} #{nacc - 1} draw {ndraw}: {rec['label']} {rec['sig']} | sink {sink['kind']} ray {sink['ray']} {sink['branch']} "
              f"ang {sink['angle']:.1e} | exit tau {None if rec['exit'] is None else round(rec['exit']['tau'], 4)} "
              f"lnr {None if rec['exit'] is None else round(rec['exit']['lnr'], 3)} | sec {rec['sec']}", flush=True)
    fout.write(json.dumps(dict(header=True, W=W, sigma=SIG, draws=ndraw, prescreen_pass=npre, accepted=nacc, sec=round(time.time() - t00, 1))) + '\n')
    fout.close()
    print(f'{W} sigma {SIG}: draws {ndraw}, prescreen pass {npre}, accepted {nacc}, sec {time.time() - t00:.0f}')

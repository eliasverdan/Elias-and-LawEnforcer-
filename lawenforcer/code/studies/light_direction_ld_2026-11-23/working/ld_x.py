"""Check LD: the one-loop light direction on Check VC's subspace X (PROTOCOL_LD s.2.1), vc_common imported read-only.

LDSub is vc_common.Sub at a given point (x, s0, m_t^2) (fields in m_R units, the couplings at mu = x m_R), with H's scalar
projection built on a given direction (set_dir). Its Hessian bilinears G come from Check VC's cache ($VC_CACHE): the exact
key, or else the newest file for that x that matches fresh engine Hessians to 1e-10 (a fresh process can hash the
couplings differently in the last bits). Otherwise they are built here, several x in one pass of B.hess calls.
light_direction runs PROTOCOL_LD s.2.1's rounds at the sub's point.
"""
import hashlib
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ld_common as LC   # noqa: E402
if str(LC.VCW) not in sys.path:
    sys.path.insert(0, str(LC.VCW))
import numpy as np   # noqa: E402
import vc_common as VC   # noqa: E402  (Check VC, read-only)

RC = VC.RC; B = VC.B; E = VC.E; DIM = VC.DIM; N = VC.N; S = VC.S; C = VC.C
VERIFY_PAIRS = ((0, 0), (0, 2), (2, 2), (1, 9), (5, 17), (17, 17))


def rdir_at_tau(tau):
    """own_matching's rdir at mu = m_R e^tau (the tree light direction, as vc_common.rdir_at)."""
    t = math.log(VC.MR) + tau
    om = VC.RF.own_matching(VC.R, RC.RUN, t=t, below=RC.BELOW if tau < 0 else None, modes=('proj',), do_dk1=False)
    return np.asarray(om['_rdir'], float)


def _cache_key(c, x):
    h = hashlib.sha256(np.ascontiguousarray(c).tobytes() + E.tobytes()).hexdigest()[:16]
    return VC.CACHE / f'G_x{float(x):g}_{h}.npy'


def verify_G(G, c):
    """worst relative difference between G's blocks and fresh engine Hessians on six basis vectors and pair sums."""
    worst = 0.0
    for a, b in VERIFY_PAIRS:
        v = E[:, a] if a == b else E[:, a] + E[:, b]
        H = np.tensordot(c, np.array(B.hess(v)), axes=1)
        Gx = G[a, a] if a == b else G[a, a] + G[b, b] + 2 * G[a, b]
        worst = max(worst, float(np.abs(Gx - H).max() / max(float(np.abs(H).max()), 1e-300)))
    return worst


def load_G(x, c, log=print):
    if VC.CACHE is None:
        return None, dict(source='no cache')
    k = _cache_key(c, x)
    if k.exists():
        return np.load(k), dict(source='exact', file=k.name)
    cands = sorted(VC.CACHE.glob(f'G_x{float(x):g}_*.npy'), key=lambda p: p.stat().st_mtime, reverse=True)
    for p in cands:
        G = np.load(p)
        w = verify_G(G, c)
        log(f'  cache {p.name}: worst relative difference against fresh engine Hessians {w:.2e}')
        if w < 1e-10:
            return G, dict(source='verified', file=p.name, worst=w)
    return None, dict(source='miss', tried=[p.name for p in cands])


def build_G(xs, log=print):
    """G_ab at several x in one pass: c(x) . B.hess on the 18 basis vectors and the 153 pair sums (vc_common's rule)."""
    t0 = time.time()
    cs = {x: np.asarray(RC.couplings(math.log(x))[0], float) for x in xs}
    Gs = {x: np.zeros((DIM, DIM, N, N)) for x in xs}
    diag = {x: [None] * DIM for x in xs}
    for a in range(DIM):
        Ha = np.array(B.hess(E[:, a]))
        for x in xs:
            diag[x][a] = np.tensordot(cs[x], Ha, axes=1)
            Gs[x][a, a] = diag[x][a]
    for a in range(DIM):
        for b in range(a + 1, DIM):
            Hab = np.array(B.hess(E[:, a] + E[:, b]))
            for x in xs:
                g = 0.5 * (np.tensordot(cs[x], Hab, axes=1) - diag[x][a] - diag[x][b])
                Gs[x][a, b] = g
                Gs[x][b, a] = g
        log(f'  build_G: row {a} done ({time.time() - t0:.0f} s)')
    for x in xs:
        Gs[x] = 0.5 * (Gs[x] + Gs[x].transpose(0, 1, 3, 2))
        if VC.CACHE is not None:
            np.save(_cache_key(cs[x], x), Gs[x])
    return Gs


class LDSub(VC.Sub):
    """vc_common.Sub at the point (x, s0, m_t^2), with the projection on a direction set by set_dir."""

    def __init__(self, x, s0, mt2, G=None, G_source=None, log=print):
        self.x = float(x); self.mu2 = self.x ** 2
        tau = math.log(self.x)
        c, self.g, self.fam = RC.couplings(tau)
        self.c = np.asarray(c, float)
        self.gg = {0: self.g['4'], 1: self.g['L'], 2: self.g['R']}
        self.s0 = float(s0); self.mt2 = float(mt2)
        self.y_fv = np.zeros(DIM); self.y_fv[0] = self.s0
        self.y_mirror = np.zeros(DIM); self.y_mirror[1] = self.s0
        t0 = time.time()
        if G is None:
            G, self.G_source = load_G(self.x, self.c, log)
            if G is None:
                G = build_G((self.x,), log)[self.x]
                self.G_source = dict(source='built')
        else:
            self.G_source = G_source or dict(source='given')
        self.G = G
        self.T4 = np.einsum('abij,ic,jd->abcd', self.G, E, E, optimize=True)
        gv = np.array([self.gg[f] for f in C.factor])
        self.Ua = np.array([(C.t @ E[:, a]).T * gv for a in range(DIM)])
        self.Fa = [np.array([sum(cpf[k] * S.M.ys[k](E[:, a]) for k in S.names) for a in range(DIM)])
                   for cpf in self.fam]
        self.r_tree = rdir_at_tau(tau)
        self.set_dir(self.r_tree)
        log(f'LDSub(x = {self.x:.6f}): s0 {self.s0:.8f} m_R, m_t^2 {self.mt2:+.8f} m_R^2; G {self.G_source}; '
            f'|r_tree in X| {np.linalg.norm(VC.coords(self.r_tree)):.12f}  ({time.time() - t0:.0f} s)')

    def set_dir(self, r):
        self.r = np.asarray(r, float)
        self.y_r = VC.coords(self.r)
        self._projections()


def light_direction(sub, tol=1e-9, max_rounds=10, log=print):
    """PROTOCOL_LD s.2.1 at sub's point: rounds of (projection on the current direction -> doublet block D -> the new
    direction P_light r_tree / |P_light r_tree|), until it changes by less than tol. Returns r1 (248 components) and the
    record of the rounds, with the final checks (LD-C3) made with the projection on r1."""
    yt = VC.coords(sub.r_tree)[2:]
    yt = yt / np.linalg.norm(yt)
    cur = sub.r_tree.copy()
    first = None
    rounds = []
    for it in range(max_rounds):
        sub.set_dir(cur)
        D = sub.doublet_hessian('H')
        w, U = np.linalg.eigh(D)
        P4 = U[:, :4]
        v = P4 @ (P4.T @ yt)
        wt = float(v @ v)
        v = v / math.sqrt(wt)
        new = E[:, 2:] @ v
        if float(new @ sub.r_tree) < 0:
            new = -new
        change = float(np.linalg.norm(new - cur))
        rounds.append(dict(round=it + 1, levels=w[:8].tolist(), tree_weight=wt, change=change))
        log(f'    round {it + 1}: levels {w[0]:+.8e} .. {w[3]:+.8e} | next {w[4]:+.6e}; r_tree weight {wt:.8f}; '
            f'change {change:.2e}')
        if first is None:
            first = new.copy()
        cur = new
        if change < tol:
            break
    sub.set_dir(cur)
    D = sub.doublet_hessian('H')
    w, U = np.linalg.eigh(D)
    y1 = VC.coords(cur)[2:]
    resid = float(np.linalg.norm(D @ y1 - float(y1 @ D @ y1) * y1))
    out = dict(rounds=rounds, n_rounds=len(rounds), converged=bool(rounds[-1]['change'] < tol),
               last_change=rounds[-1]['change'], levels=w[:16].tolist(), spread=float(w[3] - w[0]),
               gap=float(w[4] - w[3]), resid=resid, rayleigh=float(y1 @ D @ y1),
               norm_in_X=float(np.linalg.norm(VC.coords(cur))), norm_doublet=float(np.linalg.norm(y1)),
               angle_tree=float(math.acos(min(1.0, abs(float(cur @ sub.r_tree))))),
               angle_first=float(math.acos(min(1.0, abs(float(cur @ first))))),
               first_round=dict(level=rounds[0]['levels'][0], tree_weight=rounds[0]['tree_weight']))
    log(f'    r1: {out["n_rounds"]} rounds (last change {out["last_change"]:.1e}); angle to r_tree {out["angle_tree"]:.6f} '
        f'rad; to the first round {out["angle_first"]:.2e}; levels spread {out["spread"]:.1e}, gap {out["gap"]:.4e}; '
        f'residual {resid:.1e}')
    return cur, out

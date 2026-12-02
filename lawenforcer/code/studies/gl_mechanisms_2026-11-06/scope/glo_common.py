"""GL-O common code: W1's engine (imported read-only) and the tree-level matching of the light doublet's quartic.

W1 = spectral_route_2026-09/notes/gauge_loop_so77_2026-11-05/w1/ (protocol ../working/W1_PROTOCOL.txt). Nothing is
written there: bytecode writing is switched off before the import, and every output goes to this folder.

Normalisation (W1's): 128 real canonical scalars phi; V_4(phi) = c . I(phi), c the 37 coefficients, I the basis.
Along a unit direction n, V_4(r n) = (c . I(n)) r^4.  The D5 unit vector n = W1's special_starts 'D5_R'.
Light doublet: the up-type column a = 0 of Phi (W1's (ii) convention: Phi block indices [0, 2, 4, 6]; it is the column
that gives nu^c, the state carrying the D5 vev, and the top their Dirac masses).  n_h = a unit vector in it.
With rho^2 = |h|^2 (4 real components), H^dag H = rho^2/2, so V_SM = lambda (H^dag H)^2 gives lambda = 4 x [rho^4 coeff].

Tree-level matching (heavy fields at zero momentum):
  V_4(v n + eta + rho n_h) contains (1/2) v rho^2 D3 . eta,  D3_a = d^3 V_4(n)[e_a, n_h, n_h],
  D3 = G(n + n_h) + G(n - n_h) - 2 G(n) exactly (G = grad V_4 is a homogeneous cubic).
  Integrating out eta with mass matrix v^2 M2 (M2 dimensionless):  delta(rho^4 coeff) = -(1/8) D3_H^T M2_H^-1 D3_H,
  H = heavy subspace = complement of (Goldstone directions t_A n) + (the Phi block, 8 real).
  GW vacuum: at mu* (lambda_D5 = c.I(n) = 0) the tangent block is V_4''(n; mu*) and the radial (scalon) entry is 8 B.
"""
import sys, math, pathlib, hashlib
sys.dont_write_bytecode = True          # never write __pycache__ into W1's folder
import numpy as np
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
W1DIR = NOTES / 'gauge_loop_so77_2026-11-05' / 'w1'
sys.path.insert(0, str(W1DIR))
from w1_rg import W1, special_starts, orbit_info, is_D5      # noqa: E402  (W1's code, unchanged)

PI = math.pi
MR = 4.518000e13
G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}
Y3 = 0.458480
BAND_WR = (0.6 * MR, 1.7 * MR)
PATS = {'S': (0, 0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}
LB_TOP = 2.435e18                        # W1 runs every up-run to Mbar_Pl and reads it below Lambda_b

PROTO = HERE.parent / 'working' / 'GLO_PROTOCOL.txt'
MARKER = b'----- marker: everything above this line is frozen -----'


def protocol_hash():
    b = PROTO.read_bytes()
    return hashlib.sha256(b[:b.index(MARKER) + len(MARKER)]).hexdigest()


def file_sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


class GLO:
    def __init__(self):
        self.w = W1()
        C = self.w.C; self.C = C
        sp = special_starts(self.w)
        self.n = sp['D5_R']
        B = self.w.M.B
        self.H_D5 = np.array(B.hess(self.n))            # (37, 128, 128)
        self.vD5 = B.val(self.n)                         # (37,)
        o = C.off['P']
        self.Pidx = np.arange(o, o + 8)
        self.up = np.array([o + 0, o + 2, o + 4, o + 6])
        self.dn = np.array([o + 1, o + 3, o + 5, o + 7])
        self.nh = np.zeros(C.n); self.nh[o + 0] = 1.0
        self.set_light(self.nh)
        # Goldstone directions at D5: span of t_A n
        U = (C.t @ self.n)                               # 21 x 128
        u, s, vt = np.linalg.svd(U, full_matrices=False)
        r = int((s > 1e-10 * s.max()).sum())
        self.G = vt[:r].T                                # 128 x r, orthonormal
        self.nG = r
        # heavy subspace: orthogonal complement of (Goldstones + Phi block)
        E = np.zeros((C.n, 8)); E[self.Pidx, np.arange(8)] = 1.0
        X = np.concatenate([self.G, E], axis=1)
        q, _ = np.linalg.qr(X)
        P_comp = np.eye(C.n) - q @ q.T
        w_, V_ = np.linalg.eigh(P_comp)
        self.QH = V_[:, w_ > 0.5]                        # 128 x (128 - r - 8)
        # radial direction inside H (n is orthogonal to Goldstones and to Phi)
        self.nH = self.QH.T @ self.n

    def set_light(self, nh):
        """light-doublet unit vector (must lie in the up column) and the basis-level D3 matrix."""
        B = self.w.M.B
        self.nh = nh / np.linalg.norm(nh)
        self.Ih = B.val(self.nh)                                             # (37,)
        self.D3m = B.grad(self.n + self.nh) + B.grad(self.n - self.nh) - 2 * B.grad(self.n)   # (37, 128)

    # ---------- running (W1's) ----------
    def up_run(self, fmax, pat, y3=Y3):
        fam0 = [{'f': fmax * PATS[pat][i], 'y': (y3 if i == 2 else 0.0)} for i in range(3)]
        return self.w.run_up(MR, G0, fam0, LB_TOP)

    def down_run(self, su, lN, Lb):
        return self.w.run_down(su, lN * self.w.cN, Lb, MR)

    # ---------- GW vacuum (W1's method 1, as k3_scan.gw / gw_check) ----------
    def cw_AB(self, c, g, fam):
        w = self.w; C = self.C; n = self.n
        Vpp = np.tensordot(c, self.H_D5, axes=1); ms = np.linalg.eigvalsh(Vpp)
        MV = np.linalg.eigvalsh(C.mass2(n, {0: g['4'], 1: g['L'], 2: g['R']}))
        mf = []
        for cp in fam:
            MF = cp['f'] * w.M.ys['f'](n) + cp['y'] * w.M.ys['y'](n)
            mf += list(np.linalg.svd(MF, compute_uv=False) ** 2)
        mf = np.array(mf)

        def part(m2, cst, mult):
            m2 = m2[np.abs(m2) > 1e-14]
            return mult * np.sum(m2 ** 2), mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst))
        bS, aS = part(ms, 1.5, 1); bV, aV = part(MV, 5 / 6, 3); bF, aF = part(mf, 1.5, -2)
        K = 1 / (64 * PI * PI)
        return K * (aS + aV + aF), K * (bS + bV + bF), dict(B_S=K * bS, B_V=K * bV, B_F=K * bF)

    def gw(self, su, sd):
        vals = np.array([sd.y[:, k] @ self.vD5 for k in range(len(sd.t))])
        neg = np.where(vals <= 0)[0]
        if not len(neg):
            return None
        k = neg[0]; ts = sd.t
        tstar = ts[0] if k == 0 else brentq(lambda t: sd.sol(t) @ self.vD5, ts[k], ts[k - 1], xtol=1e-12)
        cs = sd.sol(tstar); g, fam = self.w.unpack(su.sol(tstar))
        A, B, parts = self.cw_AB(cs, g, fam)
        out = dict(tstar=tstar, mustar=math.exp(tstar), A=A, B=B, cs=cs, g=g, fam=fam, Bparts=parts)
        if B > 0:
            v = math.exp(tstar) * math.exp(-A / (2 * B) - 0.25)
            M2 = self.C.mass2(v * self.n, {0: g['4'], 1: g['L'], 2: g['R']})
            out.update(v=v, MWR=math.sqrt(M2[18, 18]))
        return out

    # ---------- matching ----------
    def heavy_M2(self, cs, B, scalon_factor=1.0):
        """dimensionless heavy mass matrix on H at the GW point: V_4''(n; mu*) + 8 B n n^T (radial entry x factor)."""
        Vpp = np.tensordot(cs, self.H_D5, axes=1)
        M = self.QH.T @ Vpp @ self.QH
        M = M + scalon_factor * 8.0 * B * np.outer(self.nH, self.nH)
        return 0.5 * (M + M.T)

    def match(self, c_m, M2H):
        """tree-level light quartic at the matching scale.  Returns dict in rho^4 units (Lam_*) and SM units (lam_*)."""
        Lam_h = float(c_m @ self.Ih)
        D3 = c_m @ self.D3m
        dH = self.QH.T @ D3
        # decomposition: radial (scalon) and tangent parts; M2H is block diagonal in (nH, tangent) when built at mu*
        x = np.linalg.solve(M2H, dH)
        T_all = 0.125 * float(dH @ x)
        ds = float(dH @ self.nH)
        Pt = np.eye(len(dH)) - np.outer(self.nH, self.nH)
        evr = np.linalg.eigvalsh(M2H)
        Mt = Pt @ M2H @ Pt + np.outer(self.nH, self.nH)          # tangent block with the radial entry set to 1
        dt = Pt @ dH
        T_t = 0.125 * float(dt @ np.linalg.solve(Mt, dt))
        m_s = float(self.nH @ M2H @ self.nH)
        T_s = 0.125 * ds * ds / m_s
        offblock = float(np.abs(Pt @ M2H @ self.nH).max())
        return dict(Lam_h=Lam_h, K=ds / 4.0, T_all=T_all, T_s=T_s, T_t=T_t, Lam_eff=Lam_h - T_all,
                    lam_tree=4 * Lam_h, lam_match=4 * (Lam_h - T_all), lam_T4=4 * (Lam_h - T_t),
                    r_s=(T_s / abs(Lam_h)) if Lam_h != 0 else float('inf'),
                    D3_G=float(np.linalg.norm(self.G.T @ D3)), D3_P=float(np.linalg.norm(D3[self.Pidx])),
                    D3_norm=float(np.linalg.norm(D3)), m2_scalon=m_s, M2H_min=float(evr.min()),
                    M2H_offblock=offblock)

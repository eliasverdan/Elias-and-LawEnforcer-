"""b2_controls.py -- Test BNL, Agent B: controls for the block engine (b_engine.py) before any three-family loop run.
 C1  the block contraction reproduces P2's full-tensor engine on P2's 80-field model (scal/vec/ferm/legs, up/down);
 C2  the nf = 1 limit of the three-family Model with P2's arena and P2's normalisation equals P2's Y2 and theta2;
 C3  GammaY in P2's model and in the CCM-normalised Model (normalisation note);
 C4  the CCM one-family table (same content as P2, CCM Dirac normalisation) -- for reference only;
 C5  three-family F and V models: Yukawa gauge invariance, arena closure, GammaY universality, sectors;
 C6  tree box in F (T0, Y_nu = 0; seesaw F): exact heat-kernel closed form (II-3F's numbers) and the leading-order
     tensor lam_tree (this method's tree), levels / s_max and couplings;
 C7  V: lam_tree_{ab,ww} on the box-null space (must be 0).
Writes only to working/B/ (b2_controls.json + stdout)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, json, time, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import b_engine as BE
import p2_common as P2
AUD_REF = pathlib.Path(str(_REPO / "code/studies/requirements_audit_2026-11-13/working/REF_A"))
sys.path.insert(0, str(AUD_REF))
import r_data as Dt          # read-only import (data, textures); no writes

OUT = {}
def show(k, v):
    OUT[k] = v
    print(k, '=', json.dumps(v, default=str) if not isinstance(v, str) else v, flush=True)
    (HERE / 'b2_controls.json').write_text(json.dumps(OUT, indent=1, default=str), encoding='utf-8')

rng = np.random.default_rng(11)
t00 = time.time()
# ---------------- C1: P2's 80-field model built by P2's own code (p2_t3_ew.py Part B, verbatim construction) -----
Cb = [P2.E(2, a, b) * ph for a in range(2) for b in range(2) for ph in (1, 1j)]
nS2 = 80
def theta2(dH, dPhi):
    th = np.zeros((nS2, nS2))
    for Bi in range(72):
        d_ = dH(P2.Hbasis[Bi])
        for A in range(72): th[A, Bi] = 2 * np.real(np.trace(P2.Hbasis[A].conj().T @ d_))
    for Bi in range(8):
        d_ = dPhi(Cb[Bi])
        for A in range(8): th[72 + A, 72 + Bi] = np.real(np.trace(Cb[A].conj().T @ d_))
    return th
th2 = []; tf2 = []; gr2 = []
for T in P2.T4:
    tau = P2.anti(T); tE = np.kron(tau, P2.I2)
    th2.append(theta2(lambda H, tE=tE: tE @ H + H @ tE.T, lambda P: np.zeros((2, 2)))); tf2.append(P2.blockdiag(np.kron(tau, P2.I2), np.kron(np.conj(tau), P2.I2))); gr2.append(0)
for T in P2.T2:
    tau = P2.anti(T)
    th2.append(theta2(lambda H: np.zeros((8, 8)), lambda P, tau=tau: tau @ P)); tf2.append(P2.blockdiag(np.kron(P2.I4, tau), np.zeros((8, 8)))); gr2.append(1)
for T in P2.T2:
    tau = P2.anti(T); tE = np.kron(P2.I4, tau)
    th2.append(theta2(lambda H, tE=tE: tE @ H + H @ tE.T, lambda P, tau=tau: -P @ tau)); tf2.append(P2.blockdiag(np.zeros((8, 8)), np.kron(P2.I4, np.conj(tau)))); gr2.append(2)
th2 = np.array(th2)
def build_Y2(yD, yM, conj_phi):
    Y = np.zeros((nS2, 16, 16), complex)
    for A in range(nS2):
        M = np.zeros((16, 16), complex)
        if A < 72: M[8:, 8:] = yM * P2.Hbasis[A]
        else:
            C_ = Cb[A - 72]; C_ = np.conj(C_) if conj_phi else C_
            BA = yD * np.kron(P2.I4, C_) / np.sqrt(2); M[:8, 8:] = BA; M[8:, :8] = BA.T
        Y[A] = M
    return Y
G0SQ = 0.28; g0 = np.sqrt(G0SQ); yD0 = g0 / np.sqrt(2); yM0 = np.sqrt(8) * g0
Y2 = build_Y2(yD0, yM0, True)
e = np.zeros(8); e[2 * 3 + 0] = 1.0
qH = np.zeros(nS2); qH[:72] = P2.q_of_H(np.outer(e, e))[:72]
upI = [i for i in range(8) if ((i // 2) % 2) == 0]; dnI = [i for i in range(8) if ((i // 2) % 2) == 1]

class P2Model:            # minimal adapter so that BE.beta_block can run on P2's own arrays
    pass
pm = P2Model()
pm.Y = Y2; pm.g2 = G0SQ; pm.qw = qH; pm.Yw = np.tensordot(qH, Y2, axes=(0, 0)); pm.nS = nS2
pm.theta = th2; pm.grp = np.array(gr2); pm.gvec = np.array([g0, g0, g0])
pm.gamma = lambda: np.real(np.einsum('aij,bij->ab', np.conj(Y2), Y2)) - 3 * (-np.einsum('x,xab,xbc->ac', pm.gvec[pm.grp] ** 2, th2, th2))
DE = np.eye(nS2)[72:]
t0 = time.time()
res = BE.beta_block(pm, DE)
def updown(M):
    return dict(up=[round(float(v), 6) for v in np.linalg.eigvalsh(M[np.ix_(upI, upI)])],
                down=[round(float(v), 6) for v in np.linalg.eigvalsh(M[np.ix_(dnI, dnI)])],
                cross=float(np.max(np.abs(M[np.ix_(upI, dnI)]))))
show('C1 block engine on P2 80-field model: seconds', round(time.time() - t0, 2))
for k in ('tree', 'scal', 'vec', 'ferm', 'legs', 'total'):
    show('C1 piece %s (P2: tree 0.56/0; scal 37.1616/10.5056; vec 0.4704/0.4704; ferm -1.2544/0; legs -5.6448/0; '
         'total 30.7328/10.976)' % k, updown(res[k]))
# direct comparison against P2's full engine (one beta evaluation of the 80^4 tensor)
eng2 = P2.Engine(th2, tf2, gr2, 3, 3, [4, 2, 2])
lam2 = P2.Engine.three_channels(eng2.fermion_tensor(Y2)) / G0SQ
t0 = time.time()
pcs, _, _ = eng2.beta(lam2, Y2, np.array([g0, g0, g0]), pieces=True)
def Bmass(T):
    return np.einsum('abcd,c,d->ab', T[72:, 72:, :, :], qH, qH) / 2
dev = {k: float(np.max(np.abs(Bmass(pcs[k]) - res[k]))) for k in ('scal', 'vec', 'ferm', 'legs')}
dev['tree'] = float(np.max(np.abs(Bmass(lam2) - res['tree'])))
show('C1 max |block - full-tensor P2 engine| per piece (8x8 bidoublet block)', dev)
# lam_set against full tensor entries
idx = rng.integers(0, nS2, size=(6, 4))
errs = []
for a, b, c, d in idx:
    v = BE.lam_set(Y2[[a]], Y2[[b]], Y2[c], Y2[d], G0SQ)[0, 0]
    errs.append(abs(v - lam2[a, b, c, d]))
show('C1 lam_set vs full lam2 at 6 random index quadruples (max abs err)', float(max(errs)))
del lam2, pcs
show('C1 seconds full engine', round(time.time() - t0, 1))

# ---------------- C2: nf = 1 limit of the Model with P2's arena and normalisation ----------------
mP2 = BE.Model(BE.arena_P2_bidoublet(), np.array([[1.0]]), 1, g0, cK=g0, cM=np.sqrt(8) * g0)
show('C2 nf=1 Model vs P2: max|Y - Y2|, max|theta - th2|, max|qw - qH|',
     [float(np.max(np.abs(mP2.Y - Y2))), float(np.max(np.abs(mP2.theta - th2))), float(np.max(np.abs(mP2.qw - qH)))])
show('C2 nf=1 Model: Yukawa gauge-invariance residual', float(mP2.invariance(rng)))
r2 = BE.beta_block(mP2, np.eye(mP2.nS)[72:])
show('C2 nf=1 Model, P2 normalisation: total up/down', updown(r2['total']))

# ---------------- C3: GammaY ----------------
GY = np.real(np.einsum('aij,bij->ab', np.conj(Y2), Y2))
show('C3 P2 model GammaY: H diagonal (min,max), bidoublet diagonal (min,max), in units of g^2',
     [float(np.min(np.diag(GY)[:72]) / G0SQ), float(np.max(np.diag(GY)[:72]) / G0SQ),
      float(np.min(np.diag(GY)[72:]) / G0SQ), float(np.max(np.diag(GY)[72:]) / G0SQ)])
# Stage D quaternionic engine (P2.build_Y_PS): GammaY of phi
YPS = P2.build_Y_PS(yD0, yM0, False, False)
GYq = np.real(np.einsum('aij,bij->ab', np.conj(YPS), YPS))
show('C3 Stage-D quaternionic model (P2.build_Y_PS): GammaY phi diagonal / g^2', [float(x / G0SQ) for x in np.diag(GYq)[72:]])

# ---------------- C4: CCM one-family table (reference) ----------------
mC = BE.Model(BE.arena_P2_bidoublet(), np.array([[1.0]]), 1, g0, cK=np.sqrt(2) * g0, cM=np.sqrt(8) * g0)
GYc = mC.GammaY()
show('C4 CCM nf=1: GammaY diag range / g^2', [float(np.min(np.diag(GYc)) / G0SQ), float(np.max(np.diag(GYc)) / G0SQ)])
rc = BE.beta_block(mC, np.eye(mC.nS)[72:])
for k in ('tree', 'scal', 'vec', 'ferm', 'legs', 'total'):
    show('C4 CCM-normalised one-family table, piece %s (g^2 = 0.28)' % k, updown(rc[k]))

# ---------------- C5-C7: three families ----------------
Yu, Yd, Ye = Dt.base_yukawas()
TEX = dict(Dt.textures())
Fs = np.diag([0.01, 0.1, 1.0]).astype(complex)
g = Dt.G_R
VCKM = Dt.VCKM

def closed_box(Kb, Fmat, wL=0.1, exact=True):
    """II-3F closed form B_ab = sum_k beta_k Re <K_a^dag p_k, K_b^dag p_k> (p_k right singular vectors of F),
    beta_k = 1 - exp(-(wL s_k)^2) (heat kernel, exact) or (wL s_k)^2 (leading order); own implementation."""
    U, s, Vh = np.linalg.svd(Fmat)
    P = Vh.conj().T
    beta = 1 - np.exp(-(wL * s) ** 2) if exact else (wL * s) ** 2
    rows = [BE.kidx(3, 0, f, 3) for f in range(3)]
    B = np.zeros((len(Kb), len(Kb)))
    for k in range(3):
        v = np.array([P[:, k].conj() @ K[rows, :] for K in Kb])
        B += beta[k] * np.real(v.conj() @ v.T)
    return B

def levels(M, Kc, tol_rel=1e-9):
    """cluster eigenlevels of the symmetric M (G = 1 on the orthonormal Kc), read out couplings per level."""
    ev, Z = np.linalg.eigh(0.5 * (M + M.T))
    out = []; i = 0
    scale = max(abs(ev).max(), 1e-300)
    while i < len(ev):
        j = i + 1
        while j < len(ev) and abs(ev[j] - ev[i]) <= tol_rel * scale:
            j += 1
        Ks = np.tensordot(Z[:, i:j].T, Kc, axes=1)
        yt = BE.level_max(Ks, lambda k: BE.ycouplings(k, 3, g, VCKM)[0])
        yb = BE.level_max(Ks, lambda k: BE.ycouplings(k, 3, g, VCKM)[1])
        ytau = BE.level_max(Ks, lambda k: BE.ycouplings(k, 3, g, VCKM)[2])
        out.append(dict(level=float(ev[i]), mult=j - i, ytt=round(yt, 5), ybb=round(yb, 5), ytautau=round(ytau, 5)))
        i = j
    return out

for tname in ('T0', 'Ynu=0', 'generic#1'):
    Ynu = TEX[tname]
    for arena in ('F', 'V'):
        Kb = BE.arena_F(Yu, Yd, Ynu, Ye) if arena == 'F' else BE.arena_V(Yu, Yd, Ynu, Ye)
        t0 = time.time()
        m = BE.Model(Kb, Fs, 3, g, cK=np.sqrt(2) * g, cM=np.sqrt(8) * g)
        GYm = m.GammaY()
        sec = BE.sector_bases(Kb, 3)
        info = dict(nD=m.nD, invariance=float(m.invariance(rng)), closure=float(m.closure_residual()),
                    GammaY_over_4g2_dev=float(np.max(np.abs(GYm / (4 * g * g) - np.eye(m.nS)))),
                    theta_antisym=float(np.max(np.abs(m.theta + np.transpose(m.theta, (0, 2, 1))))),
                    sector_dims={k: len(v) for k, v in sec.items() if k != 'casimir_values'},
                    casimir_values=sec['casimir_values'], build_s=round(time.time() - t0, 1))
        show('C5 %s %s model checks' % (arena, tname), info)
        S = sec['singlet']
        Kc = np.tensordot(S, Kb, axes=1)
        # tree from the method's tensor (leading order)
        DEs = np.zeros((len(S), m.nS)); DEs[:, 72:] = S
        Mt = 0.5 * BE.lam_set(np.tensordot(DEs, m.Y, axes=(1, 0)), np.tensordot(DEs, m.Y, axes=(1, 0)), m.Yw, m.Yw, m.g2)
        smax_t = float(np.linalg.eigvalsh(Mt).max())
        Bex = closed_box(Kc, Fs, exact=True); smax_e = float(np.linalg.eigvalsh(Bex).max())
        Blo = closed_box(Kc, Fs, exact=False); smax_l = float(np.linalg.eigvalsh(Blo).max())
        show('C6 %s %s colour-singlet levels / s_max: exact heat-kernel closed form (II-3F)' % (arena, tname),
             [dict(l, level=float('%.4g' % (l['level'] / smax_e))) for l in levels(Bex, Kc)])
        show('C6 %s %s colour-singlet levels / s_max: leading-order closed form' % (arena, tname),
             [dict(l, level=float('%.4g' % (l['level'] / smax_l))) for l in levels(Blo, Kc)])
        show('C6 %s %s colour-singlet levels / s_max: this method tree M = (1/2) lam_ab,ww' % (arena, tname),
             [dict(l, level=float('%.4g' % (l['level'] / smax_t))) for l in levels(Mt, Kc)])
        show('C6 %s %s proportionality tree M vs leading-order box: max|M/smax_t - Blo/smax_l|' % (arena, tname),
             float(np.max(np.abs(Mt / smax_t - Blo / smax_l))))
        # C7 V box-null space: lam_tree_ab,ww on the nu_R-row kernel (all colour sectors)
        if arena == 'V':
            rows = [BE.kidx(3, 0, f, 3) for f in range(3)]
            A = np.array([np.concatenate([K[rows, :].real.ravel(), K[rows, :].imag.ravel()]) for K in Kb]).T
            u, s_, vt = np.linalg.svd(A, full_matrices=True)
            r = int(np.sum(s_ > 1e-9 * s_[0]))
            Nn = vt[r:]
            DEn = np.zeros((len(Nn), m.nS)); DEn[:, 72:] = Nn
            YN = np.tensordot(DEn, m.Y, axes=(1, 0))
            Mn = 0.5 * BE.lam_set(YN, YN, m.Yw, m.Yw, m.g2)
            show('C7 V %s box-null space real dim; max |tree M| on it / s_max' % tname, [len(Nn), float(np.max(np.abs(Mn)) / smax_t)])
show('DONE seconds', round(time.time() - t00, 1))

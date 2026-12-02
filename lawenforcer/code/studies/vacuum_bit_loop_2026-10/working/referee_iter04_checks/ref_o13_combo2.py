"""Referee (iteration 4), O13 magnitude for COMBINATIONS of exchange channels, with the GLOBAL fixed-norm condition.

ref_o13_combo.py (run 2) imposed only the local LMI at D5 and the D5-ray condition; its optimum (0.875) leaned on huge
couplings of channels that vanish at D5 (Sym^2 S copies), which are unbounded along the sextet: a relaxation, not a
window. Here the full tree-level EFT condition is imposed (2 c4 = 1):
    D5 minimises Q(H) = q/|H|^4 + gamma - sum_c kappa_c F_c/|H|^4 on the unit sphere, and Q(D5) > 0, i.e.
    (G)  sum_c kappa_c (F0_c - Fhat_c(H)) >= 1 - qhat(H)   for every unit H,     (ray)  sum_c kappa_c F0_c < 1 + gamma.
min sum kappa F0 subject to (G), kappa >= 0 (single copies), K >= 0 (repeated ph channels): a window at gamma = 0
exists iff the minimum is < 1. Cutting planes: (G) at a growing set of points H (representatives, random points, and
the worst point of a multi-start gradient search at each LP solution) plus the local LMI at D5 (the limit H -> D5).
Every LP is a relaxation: an optimum >= 1 is a certificate of NO window (for the channels covered), whatever the
search missed.
"""
import math
import time
import ref_o13_common as C
import numpy as np                  # noqa: E402
from scipy.optimize import linprog, minimize  # noqa: E402

T0 = time.time()
rng = np.random.default_rng(42017)
Nb, rank = C.normal_space()
Aq = -2.0 * (C.quad_form_q(Nb) - 2.0 * np.eye(62))
H0 = C.H0

# ---------------------------------------------------------------- copies (as ref_o13_combo.py)
R4, R2 = C.R4, C.R2
I36 = np.eye(36)
lift_pp = lambda R: np.kron(R, I36) + np.kron(I36, R)
C4pp = sum(lift_pp(R) @ lift_pp(R) for R in R4)
C2pp = sum(lift_pp(R) @ lift_pp(R) for R in R2)
swap = np.zeros((1296, 1296))
for j in range(36):
    for k in range(36):
        swap[j * 36 + k, k * 36 + j] = 1
Psym = (np.eye(1296) + swap) / 2
P10 = C.Q10 @ C.Q10.conj().T
P6 = C.Q6 @ C.Q6.conj().T
blocks_pp = {'DD': Psym @ np.kron(P10, P10), 'DS': Psym @ (np.kron(P10, P6) + np.kron(P6, P10)), 'SS': Psym @ np.kron(P6, P6)}
VARS = []    # dict(name, space, U or None, kind, E, fam)
for bn, P in blocks_pp.items():
    w, U = np.linalg.eigh((P + P.conj().T) / 2)
    Bb = U[:, w > 0.5]
    c4 = Bb.conj().T @ C4pp @ Bb
    c2 = Bb.conj().T @ C2pp @ Bb
    ww, UU = np.linalg.eigh((c4 + c4.conj().T) / 2 + 0.01 * (c2 + c2.conj().T) / 2)
    for v in np.unique(np.round(ww, 5)):
        sel = np.abs(ww - v) < 1e-4
        sub = Bb @ UU[:, sel]
        cc4 = np.real(np.trace(sub.conj().T @ C4pp @ sub)) / sub.shape[1]
        cc2 = np.real(np.trace(sub.conj().T @ C2pp @ sub)) / sub.shape[1]
        j = (-1 + math.sqrt(1 + 4 * max(cc2, 0))) / 2
        nm = [k for k, c in C.SU4_CAS.items() if abs(c - cc4) < 1e-6][0]
        VARS.append(dict(name=f"pp ({nm},1,{int(round(2 * j + 1))}) {bn}", space='pp', U=sub, kind='pos'))
C4ph, C2ph = C.casimir_ph()
PH = C.ph_blocks(C4ph, C2ph)
names = {}
for (blk, nm4, n2) in PH:
    names.setdefault((nm4, n2), []).append(blk)
for (blk, nm4, n2), sub in sorted(PH.items()):
    if len(names[(nm4, n2)]) == 1 or nm4 == '45':
        VARS.append(dict(name=f"ph ({nm4},1,{n2}) {blk}", space='ph', U=sub, kind='pos'))
FAMS = {}
for key, blks in sorted(names.items()):
    if len(blks) < 2 or key[0] == '45':
        continue
    Pend = C.end8_projector(*key)
    Ws = []
    for blk in blks:
        X, Y = {'1010': ('10', '10'), '106': ('10', '6'), '610': ('6', '10'), '66': ('6', '6')}[blk]
        Phi = Pend @ C.kappa_matrix(X, Y)
        cc = np.real(np.trace(Phi @ Phi.conj().T)) / np.real(np.trace(Pend))
        Ws.append(Phi / math.sqrt(cc))
    m = len(Ws)
    Es = []
    for k in range(m):
        E = np.zeros((m, m), complex)
        E[k, k] = 1
        Es.append(E)
    for k in range(m):
        for l in range(k + 1, m):
            E = np.zeros((m, m), complex)
            E[k, l] = E[l, k] = 1
            Es.append(E)
            E = np.zeros((m, m), complex)
            E[k, l] = 1j
            E[l, k] = -1j
            Es.append(E)
    ids = []
    for E in Es:
        ids.append(len(VARS))
        VARS.append(dict(name=f"ph ({key[0]},1,{key[1]}) family", space='ph', U=None, kind='free', E=E, fam=key))
    FAMS[key] = dict(W=Ws, ids=ids)
nv = len(VARS)


def Pi_of(vr):
    if vr['U'] is not None:
        return vr['U'] @ vr['U'].conj().T
    Ws = FAMS[vr['fam']]['W']
    E = vr['E']
    m = len(Ws)
    Pi = sum(E[k, l] * Ws[k].conj().T @ Ws[l] for k in range(m) for l in range(m))
    return (Pi + Pi.conj().T) / 2


for vr in VARS:
    Pi = Pi_of(vr)
    if vr['space'] == 'pp':
        F2, F0 = C.quad_form_pp(Pi, Nb), C.F_pp(Pi, H0)
    else:
        F2, F0 = C.quad_form_ph(Pi, Nb), C.F_ph(Pi, H0)
    vr['B'] = -C.hess_normalised(F2, F0)
    vr['F0'] = F0
Bs = np.array([vr['B'] for vr in VARS])
F0s = np.array([vr['F0'] for vr in VARS])
print(f"{nv} LP variables ({sum(1 for v in VARS if v['kind'] == 'pos')} single copies, "
      f"{sum(len(f['ids']) for f in FAMS.values())} family coordinates)  ({time.time() - T0:.0f} s)", flush=True)

# fast evaluation of every Fhat_c at a point
UPP = np.hstack([vr['U'] for vr in VARS if vr['space'] == 'pp' and vr['U'] is not None])
SPP = [(i, vr['U'].shape[1]) for i, vr in enumerate(VARS) if vr['space'] == 'pp' and vr['U'] is not None]
UPH = np.hstack([vr['U'] for vr in VARS if vr['space'] == 'ph' and vr['U'] is not None])
SPH = [(i, vr['U'].shape[1]) for i, vr in enumerate(VARS) if vr['space'] == 'ph' and vr['U'] is not None]


def fhat_all(h):
    n2 = float(np.real(np.vdot(h, h)))
    out = np.zeros(nv)
    v = np.kron(h, h)
    a = UPP.conj().T @ v
    o = 0
    for i, d in SPP:
        out[i] = np.real(np.vdot(a[o:o + d], a[o:o + d]))
        o += d
    u = np.kron(h, h.conj())
    b = UPH.conj().T @ u
    o = 0
    for i, d in SPH:
        out[i] = np.real(np.vdot(b[o:o + d], b[o:o + d]))
        o += d
    for key, f in FAMS.items():
        wv = [W @ u for W in f['W']]
        G = np.array([[np.vdot(wv[k], wv[l]) for l in range(len(wv))] for k in range(len(wv))])
        for vi in f['ids']:
            out[vi] = np.real(np.sum(VARS[vi]['E'] * G))
        # sum_kl E_kl <w_k, w_l>
    return out / n2 ** 2


def qhat(h):
    H = C.to_mat(h)
    G = H @ H.conj().T
    return float(np.real(np.trace(G @ G))) / float(np.real(np.vdot(h, h))) ** 2


chk = max(abs(fhat_all(H0)[i] - F0s[i]) for i in range(nv))
print(f"   fhat_all at D5 reproduces F0 to {chk:.1e}")


def combined_ops(x):
    Ppp = np.zeros((1296, 1296), complex)
    Pph = np.zeros((1296, 1296), complex)
    for i, vr in enumerate(VARS):
        if abs(x[i]) < 1e-14:
            continue
        if vr['space'] == 'pp':
            Ppp += x[i] * (vr['U'] @ vr['U'].conj().T)
        elif vr['U'] is not None:
            Pph += x[i] * (vr['U'] @ vr['U'].conj().T)
    for key, f in FAMS.items():
        K = sum(x[vi] * VARS[vi]['E'] for vi in f['ids'])
        Ws = f['W']
        for k in range(len(Ws)):
            for l in range(len(Ws)):
                if abs(K[k, l]) > 1e-14:
                    Pph += K[k, l] * Ws[k].conj().T @ Ws[l]
    return (Ppp + Ppp.conj().T) / 2, (Pph + Pph.conj().T) / 2


def viol_and_grad(xr, Ppp, Pph, cost):
    """violation (1 - qhat) - (cost - Fhat_tot) at h = cplx(xr) (maximise; returns minus it and its gradient)."""
    h = C.cplx(xr)
    n2 = float(np.real(np.vdot(h, h)))
    H = C.to_mat(h)
    Gm = H @ H.conj().T
    q = float(np.real(np.trace(Gm @ Gm)))
    cq = np.einsum('jab,ab->j', C.BAS.conj(), Gm @ H)
    gq = np.concatenate([4 * cq.real, 4 * cq.imag])
    v = np.kron(h, h)
    wv = Ppp @ v
    Fp = float(np.real(np.vdot(v, wv)))
    W = wv.reshape(36, 36)
    g = W.conj() @ h + W.conj().T @ h
    gFp = np.concatenate([2 * g.real, -2 * g.imag])
    u = np.kron(h, h.conj())
    wu = Pph @ u
    Fh = float(np.real(np.vdot(u, wu)))
    W2 = wu.reshape(36, 36)
    g1 = W2.conj() @ h.conj()
    g2 = W2.conj().T @ h
    gFh = np.concatenate([2 * (g1.real + g2.real), 2 * (-g1.imag + g2.imag)])
    F = Fp + Fh
    gF = gFp + gFh
    gn = 2 * xr
    qh, Fhh = q / n2 ** 2, F / n2 ** 2
    gqh = gq / n2 ** 2 - 2 * q / n2 ** 3 * gn
    gFhh = gF / n2 ** 2 - 2 * F / n2 ** 3 * gn
    val = (1 - qh) - (cost - Fhh)
    grad = -gqh + gFhh
    return -val, -grad


# representative points
EPS2 = np.array([[0, 1], [-1, 0]], complex)
e4, e2 = C.e4, C.e2
reps = [np.eye(8, dtype=complex), np.kron(np.outer(e4(3), e4(3)), np.eye(2)),
        np.kron(np.outer(e4(3), e4(3)) + np.outer(e4(0), e4(0)), np.outer(e2(0), e2(0))),
        np.kron(np.outer(e4(0), e4(1)) - np.outer(e4(1), e4(0)), EPS2),
        np.kron(np.outer(e4(3), e4(0)) - np.outer(e4(0), e4(3)), EPS2),
        np.kron(np.eye(4), np.outer(e2(0), e2(0)))]
X = np.zeros((4, 2), complex)
X[3, 0] = X[0, 1] = 1 / math.sqrt(2)
reps.append(C.composite(X))
PTS = [C.to_vec(Hm) / np.linalg.norm(C.to_vec(Hm)) for Hm in reps]
for _ in range(300):
    z = rng.normal(size=36) + 1j * rng.normal(size=36)
    PTS.append(z / np.linalg.norm(z))
PROWS = [(fhat_all(h), qhat(h)) for h in PTS]
ZCUTS = [np.eye(62)[i] for i in range(62)] + [np.linalg.eigh(Aq)[1][:, i] for i in range(62)]
UCUTS = {key: [np.eye(len(f['W']))[i].astype(complex) for i in range(len(f['W']))] for key, f in FAMS.items()}
bounds = [(0, 1e6) if vr['kind'] == 'pos' else (-1e6, 1e6) for vr in VARS]

hist = []
for it in range(60):
    A_ub, b_ub = [], []
    for fh, qh in PROWS:                        # -(sum x (F0 - fh)) <= -(1 - qh)
        A_ub.append(-(F0s - fh))
        b_ub.append(-(1 - qh))
    for z in ZCUTS:
        A_ub.append(-np.einsum('i,cij,j->c', z, Bs, z))
        b_ub.append(-(z @ Aq @ z))
    for key, us in UCUTS.items():
        for uu in us:
            row = np.zeros(nv)
            for vi in FAMS[key]['ids']:
                row[vi] = -np.real(np.vdot(uu, VARS[vi]['E'] @ uu))
            A_ub.append(row)
            b_ub.append(0.0)
    res = linprog(F0s, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=bounds, method='highs')
    if res.status != 0:
        print("LP status", res.status, res.message)
        break
    x = res.x
    cost = res.fun
    new = 0
    M = np.einsum('c,cij->ij', x, Bs) - Aq
    lm, V = np.linalg.eigh(M)
    for k in range(4):
        if lm[k] < -1e-9:
            ZCUTS.append(V[:, k])
            new += 1
    for key, f in FAMS.items():
        K = sum(x[vi] * VARS[vi]['E'] for vi in f['ids'])
        lk, Vk = np.linalg.eigh(K)
        if lk[0] < -1e-9 * max(1, abs(lk).max()):
            UCUTS[key].append(Vk[:, 0])
            new += 1
    Ppp, Pph = combined_ops(x)
    worst = 0.0
    starts = [C.real(h) for h in PTS[:7]] + [C.real(rng.normal(size=36) + 1j * rng.normal(size=36)) for _ in range(10)] + \
             [C.real(H0) + 0.4 * rng.normal(size=72) for _ in range(5)]
    for x0 in starts:
        r = minimize(viol_and_grad, x0, args=(Ppp, Pph, cost), jac=True, method='L-BFGS-B', options={'maxiter': 500})
        vmax = -r.fun
        if vmax > 1e-7:
            h = C.cplx(r.x)
            h = h / np.linalg.norm(h)
            PROWS.append((fhat_all(h), qhat(h)))
            new += 1
        worst = max(worst, vmax)
    hist.append((it, cost, lm[0], worst, new))
    print(f"   iteration {it:2d}: LP minimum {cost:.6f} ; LMI lambda_min {lm[0]:+.2e} ; worst global violation {worst:.2e} ; "
          f"new cuts {new}", flush=True)
    if new == 0:
        break

print(f"\nresult: minimum of sum kappa F0 (units 2 c4) = {cost:.6f}")
print("   non-zero couplings:")
for i, vr in enumerate(VARS):
    if abs(x[i]) > 1e-7 and vr['kind'] == 'pos':
        print(f"      {vr['name']:30s} kappa {x[i]:.5f}  F0 {vr['F0']:.5f}")
for key, f in FAMS.items():
    K = sum(x[vi] * VARS[vi]['E'] for vi in f['ids'])
    ev = np.linalg.eigvalsh(K)
    if np.max(np.abs(ev)) > 1e-7:
        print(f"      family ({key[0]},1,{key[1]}) K eigenvalues {np.round(ev, 6)}")
lb = cost
print(f"   every LP is a relaxation, so the true minimum is >= {lb:.6f}; " +
      ("NO tree-level window at gamma = 0 for these channels (certificate)" if lb >= 1 - 1e-9 else
       "the LP optimum is below 1: candidate window at gamma = 0 (global search found no violation)"))
print(f"   gamma needed (EFT, these channels): gamma > 2 c4 x {max(0.0, lb - 1):.4f}")
print(f"\n({time.time() - T0:.0f} s)")

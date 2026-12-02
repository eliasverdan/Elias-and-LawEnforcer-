"""Referee (iteration 4), O13: which channel sets give a tree-level EFT window at gamma = 0 on the strict-K2 linear arena?

Same LP as ref_o13_combo2.py (global fixed-norm condition (G), the local LMI, K >= 0 for repeated ph channels), restricted
to subsets of channels, with an optional strictness margin m:
    sum kappa (F0 - Fhat(H)) >= (1 - qhat(H)) + m (1 - F35hat(H))   for all unit H   (and the LMI with + m B_35),
so that m > 0 demands D5 strictly below every other orbit by m times the (35,5) distance. A window at gamma = 0 exists
iff the minimum of sum kappa F0 is < 1 (units 2 c4). Also: the H H^dagger copies on the record's cone composite(X).
"""
import math
import numpy as np
import ref_o13_lp_lib as L
import ref_o13_common as C
from scipy.optimize import linprog, minimize

VARS, FAMS, Bs, F0s, nv = L.VARS, L.FAMS, L.Bs, L.F0s, L.nv
i35 = [i for i, v in enumerate(VARS) if v['name'] == 'pp (35,1,5) DD'][0]
U35 = VARS[i35]['U']
Pi35 = U35 @ U35.conj().T
B35 = VARS[i35]['B']
rng = np.random.default_rng(777)


def f35hat(h):
    v = np.kron(h, h)
    a = U35.conj().T @ v
    return float(np.real(np.vdot(a, a))) / float(np.real(np.vdot(h, h))) ** 2


def viol_and_grad(xr, Ppp, Pph, cost, m):
    val, grad = L.viol_and_grad(xr, Ppp, Pph, cost)          # returns -(1 - qhat - cost + Fhat_tot) and its gradient
    if m == 0:
        return val, grad
    h = C.cplx(xr)
    n2 = float(np.real(np.vdot(h, h)))
    v = np.kron(h, h)
    w = Pi35 @ v
    F = float(np.real(np.vdot(v, w)))
    W = w.reshape(36, 36)
    g = W.conj() @ h + W.conj().T @ h
    gF = np.concatenate([2 * g.real, -2 * g.imag])
    Fh = F / n2 ** 2
    gFh = gF / n2 ** 2 - 2 * F / n2 ** 3 * (2 * xr)
    return val - m * (1 - Fh), grad + m * gFh


def solve(allowed, m=0.0, label="", maxit=60):
    bounds = []
    for i, vr in enumerate(VARS):
        ok = allowed(vr)
        if vr['kind'] == 'pos':
            bounds.append((0, 1e6) if ok else (0, 0))
        else:
            bounds.append((-1e6, 1e6) if ok else (0, 0))
    PROWS = list(L.PROWS)
    PTS35 = [f35hat(h) for h in L.PTS]
    P35 = list(PTS35)
    ZC = list(L.ZCUTS)
    UC = {k: list(v) for k, v in L.UCUTS.items()}
    cost, x = None, None
    for it in range(maxit):
        A_ub, b_ub = [], []
        for (fh, qh), f35 in zip(PROWS, P35):
            A_ub.append(-(F0s - fh))
            b_ub.append(-((1 - qh) + m * (1 - f35)))
        for z in ZC:
            A_ub.append(-np.einsum('i,cij,j->c', z, Bs, z))
            b_ub.append(-(z @ L.Aq @ z + m * (z @ B35 @ z)))
        for key, us in UC.items():
            for uu in us:
                row = np.zeros(nv)
                for vi in FAMS[key]['ids']:
                    row[vi] = -np.real(np.vdot(uu, VARS[vi]['E'] @ uu))
                A_ub.append(row)
                b_ub.append(0.0)
        res = linprog(F0s, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=bounds, method='highs')
        if res.status != 0:
            print(f"   {label}: LP infeasible or failed at iteration {it} ({res.message.strip()[:60]})")
            return math.inf, None
        x, cost = res.x, res.fun
        new = 0
        M = np.einsum('c,cij->ij', x, Bs) - L.Aq - m * B35
        lm, V = np.linalg.eigh(M)
        for k in range(4):
            if lm[k] < -1e-9:
                ZC.append(V[:, k])
                new += 1
        for key, f in FAMS.items():
            K = sum(x[vi] * VARS[vi]['E'] for vi in f['ids'])
            lk, Vk = np.linalg.eigh(K)
            if lk[0] < -1e-9 * max(1, abs(lk).max()):
                UC[key].append(Vk[:, 0])
                new += 1
        Ppp, Pph = L.combined_ops(x)
        worst = 0.0
        starts = [C.real(h) for h in L.PTS[:7]] + [C.real(rng.normal(size=36) + 1j * rng.normal(size=36)) for _ in range(10)] \
            + [C.real(L.H0) + 0.4 * rng.normal(size=72) for _ in range(5)]
        for x0 in starts:
            r = minimize(viol_and_grad, x0, args=(Ppp, Pph, cost, m), jac=True, method='L-BFGS-B', options={'maxiter': 500})
            if -r.fun > 1e-7:
                h = C.cplx(r.x)
                h = h / np.linalg.norm(h)
                PROWS.append((L.fhat_all(h), L.qhat(h)))
                P35.append(f35hat(h))
                new += 1
            worst = max(worst, -r.fun)
        if new == 0 or (it > 20 and worst < 1e-7 and lm[0] > -1e-7):
            break
    used = [(VARS[i]['name'], x[i]) for i in range(nv) if abs(x[i]) > 1e-7 and VARS[i]['kind'] == 'pos']
    fam = {}
    for key, f in FAMS.items():
        K = sum(x[vi] * VARS[vi]['E'] for vi in f['ids'])
        ev = np.linalg.eigvalsh(K)
        if np.max(np.abs(ev)) > 1e-7:
            fam[f"({key[0]},1,{key[1]})"] = np.round(ev, 5).tolist()
    print(f"   {label:62s} m = {m:4.2f}: min sum kappa F0 = {cost:.6f}  -> " +
          ("WINDOW at gamma = 0" if cost < 1 - 1e-6 else f"no window at gamma = 0 (gamma > {2 * (cost - 1):.4f} c4 needed)") +
          f"   [{it + 1} its; singles {[(n, round(v, 4)) for n, v in used]}; families {fam}]", flush=True)
    return cost, x


is_ = lambda *names: (lambda vr: any(vr['name'].startswith(n) for n in names))
print("LP over channel subsets (units 2 c4 = 1; strictness margin m (1 - F35hat)):")
solve(lambda vr: True, 0.0, "all channels")
solve(lambda vr: vr['name'] != 'pp (35,1,5) DD', 0.0, "all channels except the (35,1,5)")
solve(lambda vr: vr['name'] != 'pp (35,1,5) DD', 0.02, "all channels except the (35,1,5), strict")
solve(lambda vr: True, 0.02, "all channels, strict")
solve(is_('pp (35,1,5)'), 0.0, "the (35,1,5) alone (the draft: 3/2)")
solve(is_('ph (1,1,3)', 'ph (15,1,1)'), 0.0, "TJ's pair: (1,1,3) + (15,1,1) family")
solve(is_('ph (1,1,3)', 'ph (15,1,1)', 'pp (35,1,5)'), 0.0, "TJ's pair + (35,1,5)")
solve(is_('ph (15,1,3)'), 0.0, "the (15,1,3) family alone")
solve(is_('ph (15,1,3)'), 0.02, "the (15,1,3) family alone, strict")
solve(is_('ph (15,1,3)', 'pp (35,1,5)'), 0.0, "(15,1,3) family + (35,1,5)")
solve(is_('ph (1,1,3)', 'ph (15,1,1)', 'ph (15,1,3)'), 0.02, "su(8) pieces (1,1,3) + (15,1,1) + (15,1,3), strict")

# ---------------------------------------------------------------- the H H^dagger copies on the record's cone
print("\nthe H H^dagger copies on the cone composite(X), X with singular values (x, y), z = x^2 + y^2 = 1, d = x^2 y^2:")
print("   delta    |G_(15,1)|^2      |G_(1,3)|^2       |G_(15,3)|^2      q - t^2/8")
okc = True
for delta in (0.0, 0.05, 0.1, 0.2, 0.25):
    # x^2 + y^2 = 1, x^2 y^2 = delta
    s = math.sqrt(max(0.0, 1 - 4 * delta))
    x2, y2 = (1 + s) / 2, (1 - s) / 2
    U, _ = np.linalg.qr(rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)))
    Vr, _ = np.linalg.qr(rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)))
    X = U[:, :2] @ np.diag([math.sqrt(x2), math.sqrt(y2)]) @ Vr
    H = C.composite(X)
    G = H @ H.conj().T
    parts = {}
    for nm4, n2 in (('15', 1), ('1', 3), ('15', 3), ('1', 1)):
        P = C.end8_projector(nm4, n2)
        g = P @ G.reshape(-1)
        parts[(nm4, n2)] = float(np.real(np.vdot(g, g)))
    q = C.q_of(H)
    pred = (0.5 * (0.75 - 2 * delta), 0.25 * (0.5 - 2 * delta), 3 / 8 - 2.5 * delta + 4 * delta ** 2)
    okc &= all(abs(a - b) < 1e-10 for a, b in zip((parts[('15', 1)], parts[('1', 3)], parts[('15', 3)]), pred))
    print(f"   {delta:5.3f}   {parts[('15', 1)]:.6f}         {parts[('1', 3)]:.6f}         {parts[('15', 3)]:.6f}         "
          f"{q - 1 / 8:.6f}")
print("   [PASS]" if okc else "   [FAIL]", "closed forms on the cone: (1/2)(3/4 - 2 delta), (1/4)(1/2 - 2 delta), "
      "3/8 - (5/2) delta + 4 delta^2; so with the spectral single trace b (1 - 2 delta)^2 the (15,1,3) piece alone has the "
      "window 2b <= c < 8b/3 at gamma = 0, and the whole su(8) adjoint b < c < 8b/7")

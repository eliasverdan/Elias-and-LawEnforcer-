"""Referee check for ITER_05 sec. 4 ("c3 > 2b/3: the (1,1,3) charge current is indispensable"): is the (1,1,3)
indispensable at gamma = 0 when EVERY other tree-exchange channel on the strict-K2 linear arena is allowed?

Tool reuse, stated: this script imports the iteration-4 referee's channel library (working/referee_iter04_checks/
ref_o13_lp_lib.py and ref_o13_common.py: Schur-Weyl pp projectors and block-Casimir ph projectors, general Hermitian
K >= 0 over the repeated ph copies (1,1,1)x2, (15,1,1)x2, (15,1,3)x3; pp copies as single channels) and copies its
cutting-plane LP (the solve() of ref_o13_subsets.py, unchanged in substance). Nothing in that folder is edited.
LP: minimise sum kappa F0 (= W(D5) in units 2c4 = 1) subject to D5 being the fixed-norm minimum (global cuts, the
local LMI on the 62-dim normal space, K >= 0); a window at gamma = 0 iff the optimum is < 1.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import math
import os
import sys
import time

sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/studies/vacuum_bit_loop_2026-10/working/referee_iter04_checks"))
import numpy as np  # noqa: E402
import ref_o13_lp_lib as L  # noqa: E402
import ref_o13_common as C  # noqa: E402
from scipy.optimize import linprog, minimize  # noqa: E402

T0 = time.time()
VARS, FAMS, Bs, F0s, nv = L.VARS, L.FAMS, L.Bs, L.F0s, L.nv
rng = np.random.default_rng(5171020)
print("channel variables:", sorted(set(v['name'] for v in VARS)))


def solve(allowed, label="", maxit=80):
    bounds = []
    for i, vr in enumerate(VARS):
        ok = allowed(vr)
        if vr['kind'] == 'pos':
            bounds.append((0, 1e6) if ok else (0, 0))
        else:
            bounds.append((-1e6, 1e6) if ok else (0, 0))
    PROWS = list(L.PROWS)
    ZC = list(L.ZCUTS)
    UC = {k: list(v) for k, v in L.UCUTS.items()}
    cost, x = None, None
    for it in range(maxit):
        A_ub, b_ub = [], []
        for (fh, qh) in PROWS:
            A_ub.append(-(F0s - fh))
            b_ub.append(-(1 - qh))
        for z in ZC:
            A_ub.append(-np.einsum('i,cij,j->c', z, Bs, z))
            b_ub.append(-(z @ L.Aq @ z))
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
            return math.inf, None, it
        x, cost = res.x, res.fun
        new = 0
        M = np.einsum('c,cij->ij', x, Bs) - L.Aq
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
        starts = [C.real(h) for h in L.PTS[:7]] + [C.real(rng.normal(size=36) + 1j * rng.normal(size=36))
                                                   for _ in range(14)] + [C.real(L.H0) + 0.4 * rng.normal(size=72)
                                                                         for _ in range(6)]
        for x0 in starts:
            r = minimize(L.viol_and_grad, x0, args=(Ppp, Pph, cost), jac=True, method='L-BFGS-B',
                         options={'maxiter': 600})
            if -r.fun > 1e-7:
                h = C.cplx(r.x)
                h = h / np.linalg.norm(h)
                PROWS.append((L.fhat_all(h), L.qhat(h)))
                new += 1
            worst = max(worst, -r.fun)
        if new == 0:
            break
    used = [(VARS[i]['name'], round(x[i], 4)) for i in range(nv) if abs(x[i]) > 1e-7 and VARS[i]['kind'] == 'pos']
    fam = {}
    for key, f in FAMS.items():
        K = sum(x[vi] * VARS[vi]['E'] for vi in f['ids'])
        ev = np.linalg.eigvalsh(K)
        if np.max(np.abs(ev)) > 1e-7:
            fam[f"({key[0]},1,{key[1]})"] = np.round(ev, 5).tolist()
    print(f"   {label:58s}: min sum kappa F0 = {cost:.6f} -> " +
          ("WINDOW at gamma = 0" if cost < 1 - 1e-6 else f"no window at gamma = 0 (gamma > {2 * (cost - 1):.4f} c4)") +
          f"   [{it + 1} its, converged {new == 0}; singles {used}; families {fam}]", flush=True)
    return cost, x, it


not113 = lambda vr: not vr['name'].startswith('ph (1,1,3)')
out = {}
out['all'] = solve(lambda vr: True, "control: all channels (iteration-4 referee: 7/8)")
out['no113'] = solve(not113, "every channel except the ph (1,1,3)")
out['no113_no35'] = solve(lambda vr: not113(vr) and vr['name'] != 'pp (35,1,5) DD',
                          "every channel except the (1,1,3) and the (35,1,5)")
out['su8_no113'] = solve(lambda vr: vr['name'].startswith('ph (15,1,1)') or vr['name'].startswith('ph (15,1,3)')
                         or vr['name'].startswith('ph (1,1,1)'),
                         "ph (15,1,1)x2 + (15,1,3)x3 + (1,1,1)x2 families only")
print("\nSUMMARY:")
for k_, v_ in out.items():
    print(f"   {k_:12s}: {v_[0]:.6f}")
print(f"\n({time.time() - T0:.0f} s)")

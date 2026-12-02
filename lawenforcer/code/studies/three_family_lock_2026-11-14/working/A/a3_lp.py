"""a3_lp.py -- Test L3F, Agent A, DV7: adversarial linear programme.
f = sum_j c_j phi_j over ~120 admissible atoms (exponentials, damped cosines and sines, C^2 bumps, C^2 steps).
Objective (linear in f): Obj[f] = V(top) - V(m'); constraints pi_f(q_k) >= 0 on a grid of [0, 4 M_1] (cutting planes
added from a fine-grid check, up to 10 rounds), pi_f(0) = 1 (healthy gauge coupling), |c_j| <= 50.
Theorem prediction: min Obj >= 0 whenever m' is tail-dominated by top (sec. 3 strong form, weak form inside the
per-family class); controls with m' NOT tail-dominated should give Obj < 0 with pi_f >= 0 verified on the fine grid.
Scale covariance (f(u) -> f(u/lam) maps (M, f) to (M/lam, f) up to positive factors) lets M_1 be fixed at 1 and 0.3.
Output: a3_lp_output.txt, a3_lp.json."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, json, math, time, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.append(str(_REPO / "code/scripts/_deps"))
import numpy as np
from scipy.optimize import linprog
import l3f_lib as L
import a3_common as A

t0 = time.time()
out_lines = []; res = []


def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out_lines.append(s)


def atoms_basis():
    at = []
    for tau in np.logspace(-1, 2.5, 18):
        at.append(L.Exp(1.0, tau))
    for a in (0.3, 1.0, 3.0):
        for om in (1.0, 2.5, 6.0, 15.0):
            at.append(L.DampOsc(1.0, a, om, 0.0)); at.append(L.DampOsc(1.0, a, om, -math.pi / 2))
    for u0 in np.linspace(0.0, 3.0, 31):
        for w in (0.1, 0.3):
            at.append(L.Bump(1.0, u0, w))
    for u0 in (0.0, 0.01, 0.03, 0.05):
        for w in (0.02, 0.05):
            at.append(L.Bump(1.0, u0, w))
    for Ls in (0.05, 0.2, 0.5, 1.0, 2.0, 4.0):
        at.append(L.PolyStep(1.0, Ls))
    return at


def scaled(atom, s):
    if isinstance(atom, L.Exp):
        return L.Exp(atom.c * s, atom.tau)
    if isinstance(atom, L.DampOsc):
        return L.DampOsc(atom.c * s, atom.a, atom.om, atom.ph)
    if isinstance(atom, L.Bump):
        return L.Bump(atom.c * s, atom.u0, atom.w)
    if isinstance(atom, L.PolyStep):
        return L.PolyStep(atom.c * s, atom.L)
    raise ValueError


basis = atoms_basis()
J = len(basis)
singles = [L.Cutoff([a], "b%d" % j) for j, a in enumerate(basis)]
P("basis atoms: %d" % J)


XG, WG = L.gl(12)          # exact for polynomials of degree <= 23 in t
EDGES = [0, 0.5, 0.8, 0.9, 0.96, 0.99, 0.996, 0.999, 0.9996, 1.0]


def pi_vec(atom, qs):
    """vectorised pi for one atom: exact Gauss on the single polynomial piece for bumps/steps, composite Gauss
    (clustered at t = 1) for exponentials and damped oscillations."""
    qs = np.asarray(qs, float)
    if isinstance(atom, (L.Exp, L.DampOsc)):
        tot = np.zeros(len(qs))
        x, w = L.gl(40)
        for a, b in zip(EDGES[:-1], EDGES[1:]):
            t = 0.5 * (b - a) * x + 0.5 * (a + b); wt = 0.5 * (b - a) * w
            tot = tot + (atom.f(np.outer(qs, (1 - t * t) / 4.0)) * (1 - t * t)) @ wt
        return tot
    if isinstance(atom, L.Bump):
        lo_v, hi_v = max(atom.u0 - atom.w, 0.0), atom.u0 + atom.w
    else:
        lo_v, hi_v = 0.0, atom.L
    qq = np.where(qs > 0, qs, 1.0)
    vb = np.minimum(hi_v, qs / 4.0)
    ok = (qs / 4.0 > lo_v) & (qs > 0)
    ta = np.sqrt(np.clip(1 - 4 * vb / qq, 0, 1))
    tb = np.sqrt(np.clip(1 - 4 * lo_v / qq, 0, 1))
    T = ta[:, None] + (tb - ta)[:, None] * (XG[None, :] + 1) / 2
    W = (tb - ta)[:, None] * WG[None, :] / 2
    val = np.sum(W * (1 - T * T) * atom.f(qs[:, None] * (1 - T * T) / 4.0), axis=1)
    val = np.where(ok, val, 0.0)
    return np.where(qs == 0, (2.0 / 3.0) * float(atom.f(np.array([0.0]))[0]), val)


def pi_matrix(qs):
    return np.array([pi_vec(a, qs) for a in basis]).T          # (len(qs), J)


# sanity: vectorised pi vs the library's split Gauss pi
_qs = np.array([0.0, 1e-6, 0.01, 0.3, 1.0, 2.7, 4.0, 9.0])
_dev = max(float(np.max(np.abs(pi_vec(a, _qs) - singles[j].pi(_qs, n=600)))) for j, a in enumerate(basis))
P("vectorised pi vs library pi: max abs dev over the basis %.1e" % _dev)


def solve(obj, Q, rounds=10, B=50.0):
    qf = np.unique(np.concatenate([np.linspace(0, Q, 6000), Q * np.logspace(-9, 0, 400)]))
    Pf = pi_matrix(qf)
    p0 = Pf[0]                                   # q = 0 row: pi(0) = (2/3) f(0)
    sel = np.zeros(len(qf), bool); sel[::10] = True; sel[0] = True; sel[-1] = True
    hist = []
    c = None
    for rd in range(rounds):
        r = linprog(obj, A_ub=-Pf[sel], b_ub=np.zeros(sel.sum()), A_eq=p0[None, :], b_eq=[1.0],
                    bounds=[(-B, B)] * J, method="highs")
        if r.status != 0:
            hist.append(dict(round=rd, status=int(r.status), msg=str(r.message), failed=True)); break
        c = r.x
        pf = Pf @ c
        pmin = float(pf.min())
        hist.append(dict(round=rd, obj=float(r.fun), pmin_fine=pmin, ncons=int(sel.sum())))
        bad = pf < -1e-12
        if not bad.any():
            break
        sel |= bad
    Cf = L.Cutoff([scaled(a, s) for a, s in zip(basis, c) if abs(s) > 1e-14], "lp") if c is not None else None
    # final local refinement of min pi around the fine-grid minimum (library pi, split Gauss)
    if Cf is not None:
        pf = Pf @ c
        k = int(np.argmin(pf))
        lo, hi = qf[max(k - 2, 0)], qf[min(k + 2, len(qf) - 1)]
        qloc = np.linspace(lo, hi, 201)
        ploc = Cf.pi(qloc, n=600)
        hist[-1]["pmin_local"] = float(min(ploc.min(), pf.min()))
    solve.last = (qf, Pf)
    return c, Cf, hist


def obj_vector(top, mp):
    return np.array([L.dV_kernel(C, top, mp, n=96) for C in singles])


if __name__ == "__main__":
    cases = []
    for Fn, F in L.F_matrices()[:3]:
        for M1 in (1.0,):
            Ms = A.family_norms(F, M1)
            mSM = np.r_[Ms, np.zeros(21)]
            fact = np.concatenate([np.full(8, M / 8) for M in Ms])
            rng = np.random.default_rng(int(1e6 * M1) + len(Fn))
            rshape = np.concatenate([M * rng.dirichlet(0.5 * np.ones(8)) for M in Ms])
            d = 0.15 * (Ms[0] - Ms[1])
            democ = np.r_[Ms[0] - d, Ms[1] + d, Ms[2], np.zeros(21)]
            hier = np.r_[Ms[0] + 0.3 * Ms[1], 0.7 * Ms[1], Ms[2], np.zeros(21)]
            cases += [
                (Fn, M1, "O1 m_SM vs m'_fact (sec.3 strong form)", mSM, fact, True),
                (Fn, M1, "O2 family 1 only: (M1,0^7) vs uniform", np.r_[Ms[0], np.zeros(7)], np.full(8, Ms[0] / 8), True),
                (Fn, M1, "O3 lightest family only", np.r_[Ms[2], np.zeros(7)], np.full(8, Ms[2] / 8), True),
                (Fn, M1, "O4 m_SM vs random per-family shapes", mSM, rshape, True),
                (Fn, M1, "CTRL-a m_SM vs democratised (not tail-dom.)", mSM, democ, False),
                (Fn, M1, "CTRL-b m_SM vs hierarchical (not tail-dom.)", mSM, hier, False),
            ]
    cases.append(("S4 numbers", 1.0, "CTRL-c audit S4: (.6,.25,.15) vs (.45,.4,.15)", np.r_[0.6, 0.25, 0.15, np.zeros(5)], np.r_[0.45, 0.4, 0.15, np.zeros(5)], False))
    def last_ok(hist):
        ok = [h for h in hist if not h.get("failed")]
        out = dict(ok[-1]) if ok else {}
        if "pmin_local" in hist[-1]:
            out["pmin_local"] = hist[-1]["pmin_local"]
        if hist[-1].get("failed"):
            out["final_round_failed"] = hist[-1].get("msg")
        return out


    for Fn, M1, lab, top, mp, theorem in cases:
        td = L.tail_dominated(mp, top)
        obj = obj_vector(top, mp)
        Q = 4 * float(max(top.max(), mp.max())) if lab.startswith("O3") is False else 4 * float(top.max())
        c, Cf, hist = solve(obj, Q)
        last = last_ok(hist)
        # independent recomputation of the objective for the final cutoff
        chk = L.dV_kernel(Cf, top, mp, n=200) if "obj" in last else None
        rec = dict(F=Fn, M1=M1, case=lab, tail_dominated=td, theorem_applies=theorem, hist=hist, obj_recomputed=chk)
        rec["final"] = last
        res.append(rec)
        (HERE / "a3_lp.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
        P("%-28s M1=%-4g %-46s tail-dom %-5s rounds %2d  min Obj = %+.4e (recomputed %+.4e)  min pi_f fine/local = %+.3e/%+.3e  %s"
          % (Fn[:28], M1, lab, td, len(hist), last.get("obj", float("nan")), chk if chk is not None else float("nan"),
             last.get("pmin_fine", float("nan")), last.get("pmin_local", float("nan")),
             ("ghost-free optimum with Obj<0: m_SM PREFERRED" if last.get("obj", 0) < -1e-9 and last.get("pmin_local", last.get("pmin_fine", -1)) >= -1e-12 else "")))
    P("")
    bad = [r for r in res if r["theorem_applies"] and r["final"].get("obj", 0) < -1e-9 and r["final"].get("pmin_local", r["final"].get("pmin_fine", -1)) >= -1e-12]
    ctrl = [r for r in res if not r["theorem_applies"] and r["final"].get("obj", 0) < -1e-9 and r["final"].get("pmin_local", r["final"].get("pmin_fine", -1)) >= -1e-12]
    P("theorem cases: min Obj over all (ghost-free or not) = %+.3e ; largest |min pi_f| among them = %.2e" % (min(r["final"].get("obj", 1) for r in res if r["theorem_applies"]), max(abs(min(0, r["final"].get("pmin_local", 0))) for r in res if r["theorem_applies"])))
    P("theorem cases with a ghost-free optimum below zero (would be a counterexample): %d of %d" % (len(bad), sum(r["theorem_applies"] for r in res)))
    P("control cases (m' not tail-dominated) where the LP finds a ghost-free preference for the top: %d of %d" % (len(ctrl), sum(not r["theorem_applies"] for r in res)))
    P("runtime %.1f s" % (time.time() - t0))
    (HERE / "a3_lp_output.txt").write_text("\n".join(out_lines) + "\n", encoding="utf-8")
    (HERE / "a3_lp.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")

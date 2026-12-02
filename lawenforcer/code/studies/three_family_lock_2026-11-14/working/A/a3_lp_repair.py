"""a3_lp_repair.py -- Test L3F, Agent A, DV7 follow-up.  The LP optima of a3_lp.py are ghost-free only on the
constraint grid; between grid points pi_f can dip to ~1e-6..1e-4 below zero.  Repair: add the smallest multiple of the
strictly positive atom e^{-0.1 u} (pi > 0 on the window) that makes pi_f >= 0 on a 6400-point grid AND on 201-point
local refinements around EVERY local minimum (library split-Gauss pi), renormalise pi_f(0) = 1, recompute the objective.
Run for the four control cases that came out nearly ghost-free and for the twelve theorem cases.
Output: a3_lp_repair_output.txt, a3_lp_repair.json."""
import sys, json, math, time, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import l3f_lib as L
import a3_common as A
import a3_lp as LP

t0 = time.time()
out_lines = []; res = []


def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out_lines.append(s)


def certify(c, Q, qf, Pf):
    """min pi over the fine grid and over 201-point local refinements around the 60 deepest local minima of the
    fine-grid pi (vectorised exact atom pi: exact Gauss on polynomial pieces, composite Gauss for exponentials)."""
    pf = Pf @ c
    Cf = L.Cutoff([LP.scaled(a, s) for a, s in zip(LP.basis, c) if abs(s) > 1e-14], "rep")
    mins = [k for k in range(1, len(qf) - 1) if pf[k] <= pf[k - 1] and pf[k] <= pf[k + 1]]
    mins = sorted(mins, key=lambda k: pf[k])[:60] + [0, len(qf) - 1]
    pts = np.unique(np.concatenate([np.linspace(qf[max(k - 2, 0)], qf[min(k + 2, len(qf) - 1)], 201) for k in mins]))
    ploc = LP.pi_matrix(pts) @ c
    return float(min(pf.min(), ploc.min())), Cf


k_pos = 0                       # basis[0] = Exp(1, 0.1)
assert isinstance(LP.basis[k_pos], L.Exp) and abs(LP.basis[k_pos].tau - 0.1) < 1e-12
cases = []
for Fn, F in L.F_matrices()[:3]:
    Ms = A.family_norms(F, 1.0)
    mSM = np.r_[Ms, np.zeros(21)]
    fact = np.concatenate([np.full(8, M / 8) for M in Ms])
    rng = np.random.default_rng(int(1e6 * 1.0) + len(Fn))
    rshape = np.concatenate([M * rng.dirichlet(0.5 * np.ones(8)) for M in Ms])
    d = 0.15 * (Ms[0] - Ms[1])
    democ = np.r_[Ms[0] - d, Ms[1] + d, Ms[2], np.zeros(21)]
    cases += [(Fn, "O1 m_SM vs m'_fact", mSM, fact, True, 4 * Ms[0]),
              (Fn, "O2 family 1 only", np.r_[Ms[0], np.zeros(7)], np.full(8, Ms[0] / 8), True, 4 * Ms[0]),
              (Fn, "O3 lightest family only", np.r_[Ms[2], np.zeros(7)], np.full(8, Ms[2] / 8), True, 4 * Ms[2]),
              (Fn, "O4 m_SM vs random per-family shapes", mSM, rshape, True, 4 * Ms[0]),
              (Fn, "CTRL-a m_SM vs democratised", mSM, democ, False, 4 * Ms[0])]
cases.append(("S4 numbers", "CTRL-c audit S4", np.r_[0.6, 0.25, 0.15, np.zeros(5)], np.r_[0.45, 0.4, 0.15, np.zeros(5)], False, 4 * 0.6))
for Fn, lab, top, mp, theorem, Q in cases:
    obj = LP.obj_vector(top, mp)
    c, Cf, hist = LP.solve(obj, Q, rounds=10)
    qf, Pf = LP.solve.last
    worst, _ = certify(c, Q, qf, Pf)
    ppos = float(LP.pi_vec(LP.basis[k_pos], np.array([Q]))[0])
    delta = 0.0 if worst >= 0 else 1.5 * (-worst) / ppos
    c2 = c.copy(); c2[k_pos] += delta
    c2 /= float(Pf[0] @ c2)                      # renormalise pi_f(0) = 1
    worst2, Cf2 = certify(c2, Q, qf, Pf)
    obj2 = float(obj @ c2)
    chk = L.dV_kernel(Cf2, top, mp, n=200)
    res.append(dict(F=Fn, case=lab, theorem=theorem, obj_lp=float(obj @ c), minpi_lp=worst, delta=delta,
                    obj_repaired=obj2, obj_repaired_kernel=chk, minpi_repaired=worst2))
    P("%-28s %-36s LP: Obj %+.4e, min pi %+.2e | repaired (delta %.2e): Obj %+.4e (kernel %+.4e), certified min pi %+.2e  %s"
      % (Fn[:28], lab, float(obj @ c), worst, delta, obj2, chk, worst2,
         ("GHOST-FREE PREFERENCE" if (obj2 < -1e-9 and worst2 >= 0) else ("ghost-free, Obj >= 0" if worst2 >= 0 else "not certified"))))
    (HERE / "a3_lp_repair.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
P("")
th = [r for r in res if r["theorem"]]
ct = [r for r in res if not r["theorem"]]
P("theorem cases: certified ghost-free after repair %d of %d; min repaired Obj %+.3e (a counterexample would be < 0)"
  % (sum(r["minpi_repaired"] >= 0 for r in th), len(th), min(r["obj_repaired"] for r in th)))
P("control cases: certified ghost-free preferences (Obj < 0) %d of %d" % (sum(r["minpi_repaired"] >= 0 and r["obj_repaired"] < -1e-9 for r in ct), len(ct)))
P("runtime %.1f s" % (time.time() - t0))
(HERE / "a3_lp_repair_output.txt").write_text("\n".join(out_lines) + "\n", encoding="utf-8")

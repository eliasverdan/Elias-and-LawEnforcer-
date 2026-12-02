"""a3_threshold.py -- Test L3F, Agent A, DV8: near-threshold scan.
One-parameter admissible cutoff families f_lam that cross from ghost-free to ghost on the window.  For each family,
each of the brief's three F and M_1 in {0.1, 0.3, 1}: scan lam, then bisect for
  lam_g   = first lam with min pi_f < 0 on [0, 4 M_1]       and   lam_D = first lam with D_fact < 0,
and per family i: lam_g,i on [0, 4 M_i] and lam_D,i (D_i < 0).  thm:lock (per family) predicts lam_D,i >= lam_g,i,
with D_i(lam_g,i) > 0.  Output: a3_threshold_output.txt, a3_threshold.json."""
import sys, json, math, time, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import l3f_lib as L
import a3_common as A

t0 = time.time()
out_lines = []; res = []


def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out_lines.append(s)


fams = [
    ("TH1 e^-u cos(a u)", lambda a: L.Cutoff([L.DampOsc(1, 1, a)], "th1"), (0.0, 20.0)),
    ("TH2 (1-u/1.5)^3_+ - lam bump(.9,.3)", lambda l: L.Cutoff([L.PolyStep(1, 1.5), L.Bump(-l, 0.9, 0.3)], "th2"), (0.0, 4.0)),
    ("TH3 e^-3u - lam e^-u", lambda l: L.Cutoff([L.Exp(1, 3), L.Exp(-l, 1)], "th3"), (0.0, 0.999)),
    ("TH4 bump(.1,.14)/k - bump(.425,.17)", lambda k: L.Cutoff([L.Bump(1.0 / k, 0.10, 0.14), L.Bump(-1.0, 0.425, 0.17)], "th4"), (1.0 / 40, 1.0)),
    ("TH5 e^-u cos(a u + 0.5) + 0.3 e^-2u", lambda a: L.Cutoff([L.DampOsc(1, 1, a, 0.5), L.Exp(0.3, 2)], "th5"), (0.0, 20.0)),
]


def minpi(C, Q):
    qs = np.unique(np.concatenate([np.linspace(0, Q, 700), Q * np.logspace(-8, 0, 120)]))
    ps = C.pi(qs, n=300)
    return A.min_on(qs, ps, Q, C)[0]


def Dterms(C, Ms):
    return [L.dV_kernel(C, np.r_[M, np.zeros(7)], np.full(8, M / 8)) for M in Ms]


def first_cross(fun, lo, hi, n=80):
    """first lam in [lo, hi] (grid then bisection) where fun(lam) < 0; None if none on the grid."""
    xs = np.linspace(lo, hi, n)
    prev = xs[0]
    if fun(prev) < 0:
        return prev
    for x in xs[1:]:
        if fun(x) < 0:
            a, b = prev, x
            for _ in range(40):
                m = 0.5 * (a + b)
                if fun(m) < 0:
                    b = m
                else:
                    a = m
            return b
        prev = x
    return None


rows = []
for fname, maker, (lo, hi) in fams:
    for Fn, F in L.F_matrices()[:3]:
        for M1 in (0.1, 0.3, 1.0):
            Ms = A.family_norms(F, M1)
            scale = lambda C: float(C.pi([0.0])[0])
            gfun = lambda l: minpi(maker(l), 4 * Ms[0]) + 1e-12 * abs(scale(maker(l)))
            Dfun = lambda l: sum(Dterms(maker(l), Ms))
            lg = first_cross(gfun, lo, hi); lD = first_cross(Dfun, lo, hi)
            r = dict(fam=fname, F=Fn, M1=M1, lam_g=lg, lam_D=lD)
            if lg is not None:
                r["D_at_lam_g"] = Dfun(lg)
            if lD is not None:
                r["minpi_at_lam_D"] = minpi(maker(lD), 4 * Ms[0])
            per = []
            for i, M in enumerate(Ms):
                gi = first_cross(lambda l: minpi(maker(l), 4 * M) + 1e-12 * abs(scale(maker(l))), lo, hi)
                di = first_cross(lambda l: Dterms(maker(l), [M])[0], lo, hi)
                per.append(dict(i=i + 1, lam_g=gi, lam_D=di,
                                D_at_g=(Dterms(maker(gi), [M])[0] if gi is not None else None),
                                minpi_at_D=(minpi(maker(di), 4 * M) if di is not None else None)))
            r["per_family"] = per
            ok = (lD is None) or (lg is not None and lD > lg)
            ok_i = all((p["lam_D"] is None) or (p["lam_g"] is not None and p["lam_D"] > p["lam_g"]) for p in per)
            r["order_ok"] = bool(ok and ok_i)
            rows.append(r)
            P("%-40s %-10s M1=%-4g lam_g=%-10s lam_D=%-10s D(lam_g)=%-11s minpi(lam_D)=%-11s per-family (lam_g,lam_D): %s  order %s"
              % (fname[:40], Fn[:10], M1, "%.6g" % lg if lg is not None else "none", "%.6g" % lD if lD is not None else "none",
                 "%+.3e" % r["D_at_lam_g"] if "D_at_lam_g" in r else "-", "%+.3e" % r["minpi_at_lam_D"] if "minpi_at_lam_D" in r else "-",
                 " ".join("(%s,%s)" % ("%.4g" % p["lam_g"] if p["lam_g"] is not None else "-", "%.4g" % p["lam_D"] if p["lam_D"] is not None else "-") for p in per),
                 "OK" if r["order_ok"] else "VIOLATED"))
P("")
P("cases %d ; order lam_D > lam_g violated (total or some family): %d" % (len(rows), sum(not r["order_ok"] for r in rows)))
gaps = [(r["lam_D"] - r["lam_g"]) for r in rows if r["lam_D"] is not None and r["lam_g"] is not None]
P("min gap lam_D - lam_g over cases with both: %s" % ("%.4g" % min(gaps) if gaps else "n/a"))
P("runtime %.1f s" % (time.time() - t0))
(HERE / "a3_threshold_output.txt").write_text("\n".join(out_lines) + "\n", encoding="utf-8")
(HERE / "a3_threshold.json").write_text(json.dumps(rows, indent=1, default=float), encoding="utf-8")

"""a4_bidoublet.py -- Test L3F, Agent A, item A4: the bidoublet on.  Size of the correction to sec. 3's inequality
V(m_SM) - V(m'_fact) >= 0 when the Dirac blocks are on, at three families.
Setup: three-family D_E (l3f_lib.DE3) with Dirac matrix Phi = eps * m_R,max * kron(phi_hat, Y_hat) in every colour
(one Dirac-type sector, as in BIG's setting and the audit's S5), phi_hat = 1_2 (quaternion-unitary bidoublet) or a
random normalised M2(C), Y_hat a 3x3 family Yukawa with max |entry| 1; H_D5 = w kron(zz^T, F), H_fact = w kron(1_8/sqrt8, F)
at the same w (same per-family norms), m_R,max = w sigma_1(F), M_1 = (w sigma_1)^2.  Same Phi for both, so
Tr D_E^2 is equal and V-differences are sums of Ft over the 96 eigenvalues of D_E^2 (each appearing once here).
 (1) double precision, eps = 0.3 ... 1e-4: kernel w(t) = sum (e_D5 - t)_+ - sum (e_fact - t)_+ (its negative part is
     the violation of the phi = 0 kernel positivity), and delta = D(eps) - D(0) for five cutoffs; power-law fits.
 (2) 50-digit check (mpmath, colour blocks of size 24) at eps = 1e-4, 1e-8, 1e-12 for the seesaw, aligned and
     anti-aligned Yukawas: delta/D(0) directly at the physical hierarchy v/w ~ 1e-12 (BIG l.3204, l.5100).
Output: a4_bidoublet_output.txt, a4_bidoublet.json."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, json, math, time, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.append(str(_REPO / "code/scripts/_deps"))
import numpy as np
import mpmath as mp
import l3f_lib as L

t0 = time.time()
out_lines = []; res = {}


def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out_lines.append(s)


def configs(F, M1):
    s = L.takagi_vals(F)
    w = math.sqrt(M1) / s[0]
    return L.H_D5(F, w), L.H_fact(F, w), w * s[0]


def Phis(eps, mRmax, phi_hat, Yhat):
    Phi = eps * mRmax * np.kron(phi_hat, Yhat)
    return [Phi] * 4


def spec(H, Phi):
    return np.sort(np.linalg.eigvalsh(L.DE3(H, Phi)) ** 2)


def kernel_w(e1, e2):
    bps = np.unique(np.concatenate([e1, e2, [0.0]]))
    tt = np.unique(np.concatenate([bps, 0.5 * (bps[:-1] + bps[1:])]))
    w = np.array([np.sum(np.clip(e1 - x, 0, None)) - np.sum(np.clip(e2 - x, 0, None)) for x in tt])
    return tt, w


cuts = [L.Cutoff([L.Exp(1, 1)], "e^-u"), L.Cutoff([L.Power(1, 1, 3)], "(1+u)^-3"),
        L.Cutoff([L.DampOsc(1, 1, 1)], "e^-u cos u"),
        L.Cutoff([L.Exp(2, 2), L.Exp(-1, 1)], "2e^-2u-e^-u"),
        L.Cutoff([L.Bump(20, .1, .14), L.Bump(-1, .425, .17)], "20bump-bump")]
Fs = L.F_matrices()
rng = np.random.default_rng(61114)
Rorth = np.linalg.qr(rng.normal(size=(3, 3)))[0]
phi_rand = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)); phi_rand /= np.linalg.norm(phi_rand, 2)
Ycases = [("aligned diag(.01,.1,1)", np.diag([0.01, 0.1, 1.0])),
          ("anti-aligned diag(1,.1,.01)", np.diag([1.0, 0.1, 0.01])),
          ("random orthogonal x diag(1,.1,.01)", Rorth @ np.diag([1.0, 0.1, 0.01]) @ Rorth.T / np.abs(Rorth @ np.diag([1.0, 0.1, 0.01]) @ Rorth.T).max())]
EPS = [0.3, 0.1, 0.03, 0.01, 3e-3, 1e-3, 3e-4, 1e-4]

P("=" * 120)
P("(1) double precision scan: kernel violation and delta = D(eps) - D(0), D = V(D5) - V(fact)")
P("=" * 120)
scan = []
for fname, F in [Fs[0], Fs[1], Fs[2]]:
    for yname, Yh in Ycases:
        for phname, ph in [("phi=1_2", np.eye(2)), ("phi random", phi_rand)]:
            if phname == "phi random" and not yname.startswith("anti"):
                continue
            for M1 in [0.01, 0.1, 1.0]:
                HD, HS, mR = configs(F, M1)
                e10, e20 = spec(HD, None), spec(HS, None)
                D0 = [L.V_t(C, e10) - L.V_t(C, e20) for C in cuts]
                rows = []
                for eps in EPS:
                    Ph = Phis(eps, mR, ph, Yh)
                    e1, e2 = spec(HD, Ph), spec(HS, Ph)
                    tt, w = kernel_w(e1, e2)
                    D = [L.V_t(C, e1) - L.V_t(C, e2) for C in cuts]
                    rows.append(dict(eps=eps, wmin=float(w.min()), wmax=float(w.max()), t_at_min=float(tt[np.argmin(w)]),
                                     trace_dev=float(abs(e1.sum() - e2.sum()) / e1.sum()),
                                     rel_delta=[(d - d0) / d0 for d, d0 in zip(D, D0)], D=D))
                # power fits on the small-eps end (last 4 points)
                ee = np.array([r["eps"] for r in rows])
                rat = np.array([-r["wmin"] / r["wmax"] for r in rows])
                fits = {}
                ok = rat[-4:] > 0
                fits["kernel"] = float(np.polyfit(np.log(ee[-4:][ok]), np.log(rat[-4:][ok]), 1)[0]) if ok.sum() >= 2 else None
                coef = {}
                for k, C in enumerate(cuts):
                    rd = np.array([abs(r["rel_delta"][k]) for r in rows])
                    good = rd[-4:] > 1e-13
                    fits[C.label] = float(np.polyfit(np.log(ee[-4:][good]), np.log(rd[-4:][good]), 1)[0]) if good.sum() >= 2 else None
                    coef[C.label] = float(rows[-3]["rel_delta"][k] / rows[-3]["eps"] ** 2)   # at eps = 1e-3
                scan.append(dict(F=fname, Y=yname, phi=phname, M1=M1, D0=D0, rows=rows, fits=fits, coef_eps2=coef))
                P("%-32s %-34s %-10s M1=%-5g kernel: -min/max at eps=1e-3 %.2e (power %.2f), t_min/M1 %.1e | delta/D0 at eps=1e-3: %s ; powers %s"
                  % (fname[:32], yname, phname, M1, -rows[-3]["wmin"] / rows[-3]["wmax"], fits["kernel"] or float("nan"), rows[-3]["t_at_min"] / M1,
                     " ".join("%+.1e" % x for x in rows[-3]["rel_delta"]), " ".join("%.2f" % (fits[C.label] or float("nan")) for C in cuts)))
res["scan"] = scan
cmax = max(abs(c) for s in scan for c in s["coef_eps2"].values())
kmax = max(-s["rows"][-3]["wmin"] / s["rows"][-3]["wmax"] / 1e-6 for s in scan)
P("largest |delta/D0| / eps^2 over the scan (eps = 1e-3): %.2e ; largest kernel violation / eps^2: %.2e" % (cmax, kmax))
res["cmax"] = cmax; res["kmax"] = kmax

# ------------------------------------------------------------------------------------------------ (2) mpmath
P("")
P("=" * 120)
P("(2) 50-digit check at the physical hierarchy (colour blocks, mpmath eigsy); seesaw F, phi = 1_2, M_1 = 0.1")
P("=" * 120)
mp.mp.dps = 60


def colour_block(H, Phi6, I):
    """24x24 real block of D_E for colour I: particle (j,f) 12 + antiparticle 12; H, Phi real here."""
    D = L.DE3(H, [Phi6] * 4)
    idx_p = [12 * I + k for k in range(12)]
    idx = idx_p + [48 + k for k in idx_p]
    return D[np.ix_(idx, idx)]


def check_block_decomposition(H, Phi6):
    D = L.DE3(H, [Phi6] * 4)
    e_full = np.sort(np.linalg.eigvalsh(D))
    e_blk = np.sort(np.concatenate([np.linalg.eigvalsh(colour_block(H, Phi6, I)) for I in range(4)]))
    return float(np.max(np.abs(e_full - e_blk)))


def mp_spec_sq(H, eps, mR, Yh):
    """eigenvalues^2 of D_E at 60 digits, building the blocks in mpmath (entries exact from the parameters)."""
    out = []
    for I in range(4):
        # build the 24x24 block symbolically: Phi6 = eps*mR*kron(1_2, Yh)
        Bf = colour_block(H, np.kron(np.eye(2), Yh), I)       # Dirac part scaled to 1 here, Majorana part exact
        # split Dirac / Majorana parts using a zero-Dirac copy
        B0 = colour_block(H, np.zeros((6, 6)), I)
        Bd = Bf - B0
        Mb = mp.matrix(24, 24)
        for a in range(24):
            for b in range(24):
                Mb[a, b] = mp.mpf(repr(float(B0[a, b].real))) + mp.mpf(eps) * mp.mpf(repr(float(mR))) * mp.mpf(repr(float(Bd[a, b].real)))
        ev = mp.eigsy(Mb, eigvals_only=True)
        out += [x ** 2 for x in ev]
    return out


def mp_V(C, ev):
    return mp.fsum(C.F_mp(x, mp) for x in ev)


mpres = []
F = Fs[0][1]
HD, HS, mR = configs(F, 0.1)
P("block decomposition check (double): max eigenvalue dev %.1e" % check_block_decomposition(HD, 0.1 * mR * np.kron(np.eye(2), Ycases[1][1])))
cuts_mp = [cuts[0], cuts[1], cuts[3]]
e10 = mp_spec_sq(HD, 0, mR, Ycases[0][1]); e20 = mp_spec_sq(HS, 0, mR, Ycases[0][1])
D0mp = [mp_V(C, e10) - mp_V(C, e20) for C in cuts_mp]
for yname, Yh in Ycases[:2]:
    for eps in ["1e-4", "1e-8", "1e-10", "1e-12"]:
        e1 = mp_spec_sq(HD, eps, mR, Yh); e2 = mp_spec_sq(HS, eps, mR, Yh)
        rel = [float((mp_V(C, e1) - mp_V(C, e2) - d0) / d0) for C, d0 in zip(cuts_mp, D0mp)]
        epsf = float(eps)
        mpres.append(dict(Y=yname, eps=epsf, rel_delta=rel, rel_over_eps2=[r / epsf ** 2 for r in rel]))
        P("%-34s eps=%-6s delta/D0 = %s   (delta/D0)/eps^2 = %s" % (yname, eps, " ".join("%+.3e" % r for r in rel),
          " ".join("%+.3f" % (r / epsf ** 2) for r in rel)))
res["mp"] = mpres
P("")
P("runtime %.1f s" % (time.time() - t0))
(HERE / "a4_bidoublet_output.txt").write_text("\n".join(out_lines) + "\n", encoding="utf-8")
(HERE / "a4_bidoublet.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")

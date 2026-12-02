"""ref_a4.py -- REFEREE, Test L3F: independent check of A4 (bidoublet on).
Three-family finite Dirac operator on (pL, pR, aL, aR) x (colour 4 x weak 2 x family 3) = 96 dims:
   D[pR,pL] = K, D[pL,pR] = K^dag, D[aR,aL] = conj K, D[aL,aR] = K^T   (Dirac block, from the bidoublet),
   D[aR,pR] = MR, D[pR,aR] = MR^dag                                     (Majorana block, symmetric).
K = 1_colour (x) eps sqrt(M_1) phi_hat (x) Y_hat (colour-universal, one Dirac-type sector), ||phi_hat||_2 = ||Y_hat||_2 = 1.
MR = D5: w (z z^T) (x) F (z = nu_R slot), or fact: (w/sqrt 8) 1_8 (x) F; equal norms. Colour blocks decouple (24 x 24).
D(eps) = V(D5) - V(fact) with V = sum over spec D^2 of F (equal traces, equal counts -> Ft sums).
delta = D(eps) - D(0); check delta/D(0) = c eps^2 (double precision, eps = 3e-2 .. 1e-4) and evaluate it at the
physical hierarchy eps = v/w ~ 1e-12 in 50-digit arithmetic (mpmath eigsy, real symmetric blocks, e^-u cutoff).
Output: ref_a4_output.txt"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, math, time
sys.dont_write_bytecode = True
sys.path.append(str(_REPO / "code/scripts/_deps"))
import numpy as np
import mpmath as mpm
import ref_lib as R
import ref_cutoffs as RC

out = []
def P(s=""):
    print(s, flush=True); out.append(s)

t0 = time.time()
P("ref_a4.py -- referee A4 (bidoublet on), Test L3F; %s" % time.strftime("%Y-%m-%d %H:%M"))


def blocks(eps, M1, F, phi_hat, Y_hat, which):
    """the four 24 x 24 colour blocks of D_F (order pL, pR, aL, aR; inside: weak 2 x family 3)."""
    sig = R.takagi(F)
    w = math.sqrt(M1) / sig[0]
    K = eps * math.sqrt(M1) * np.kron(phi_hat, Y_hat)
    out_ = []
    for c in range(4):
        if which == "D5":
            if c == 3:
                z = np.array([1.0, 0.0])
                MR = w * np.kron(np.outer(z, z), F)
            else:
                MR = np.zeros((6, 6), complex)
        else:
            MR = (w / math.sqrt(8.0)) * np.kron(np.eye(2), F)
        Z = np.zeros((6, 6), complex)
        D = np.block([[Z, K.conj().T, Z, Z],
                      [K, Z, Z, MR.conj().T],
                      [Z, Z, Z, K.T],
                      [Z, MR, K.conj(), Z]])
        out_.append(D)
    return out_


def Vdiff(C, eps, M1, F, ph, Y):
    ev = {}
    for which in ("D5", "fact"):
        e = []
        for D in blocks(eps, M1, F, ph, Y, which):
            assert np.abs(D - D.conj().T).max() < 1e-14
            e.append(np.linalg.eigvalsh(D @ D))
        ev[which] = np.clip(np.concatenate(e), 0, None)
    s1, s2 = ev["D5"].sum(), ev["fact"].sum()
    assert abs(s1 - s2) < 1e-12 * max(1.0, s1), (s1, s2)
    return float(np.sum(C.Ft(np.sort(ev["D5"]))) - np.sum(C.Ft(np.sort(ev["fact"]))))


rng = np.random.default_rng(424242)
F = R.SEESAW
ph_list = [("phi=1_2", np.eye(2))]
A_ = rng.standard_normal((2, 2))
ph_list.append(("phi=random real", A_ / np.linalg.norm(A_, 2)))
Y_list = [("Y aligned diag(.01,.1,1)", np.diag([0.01, 0.1, 1.0])),
          ("Y anti-aligned diag(1,.1,.01)", np.diag([1.0, 0.1, 0.01]))]
Q, _ = np.linalg.qr(rng.standard_normal((3, 3)))
Yr = Q @ np.diag([0.01, 0.1, 1.0]) @ Q.T
Y_list.append(("Y rotated (real orth.)", Yr / np.linalg.norm(Yr, 2)))
cuts = [RC.named()[i] for i in (0, 1, 3, 4, 7)]
eps_list = [3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4]
P("")
P("=" * 110)
P("(1) double precision: delta/D0 = [D(eps) - D(0)]/D(0), fitted power p and c = (delta/D0)/eps^2 at the smallest eps")
P("   %-30s %-17s %-30s %5s %13s %7s %10s" % ("cutoff", "phi", "Y", "M_1", "D0", "power", "c"))
cmax = 0.0
rows = []
for C in cuts:
    for M1 in (0.01, 0.1, 1.0):
        for phl, ph in ph_list:
            for Yl, Y in Y_list:
                D0 = Vdiff(C, 0.0, M1, F, ph, Y)
                rat = []
                for e in eps_list:
                    rat.append((Vdiff(C, e, M1, F, ph, Y) - D0) / D0)
                rat = np.array(rat)
                # power from the two smallest-but-reliable eps (3e-3, 1e-3)
                pw = math.log(abs(rat[3] / rat[2])) / math.log(eps_list[3] / eps_list[2]) if rat[2] != 0 else float('nan')
                c = rat[3] / eps_list[3] ** 2
                c4 = rat[5] / eps_list[5] ** 2
                cmax = max(cmax, abs(c))
                rows.append((C.name[:30], phl, Yl, M1, D0, pw, c, c4))
for r in rows:
    if r[1] == "phi=1_2" or abs(r[6]) > 5:
        P("   %-30s %-17s %-30s %5g %+13.5e %7.3f %+10.4f" % r[:7])
P("   (rows shown: phi = 1_2, and every row with |c| > 5)")
P("   max |c| over %d configurations: %.3f ; c at eps = 1e-4 vs 1e-3 agree to %.1e (relative, worst)"
  % (len(rows), cmax, max(abs(r[7] - r[6]) / max(abs(r[6]), 1e-300) for r in rows)))
P("   sign of c for the positive cutoffs (C01, C02): %s" % sorted(set(np.sign([r[6] for r in rows if r[0][:3] in ("C01", "C02")]))))

# ------------------------------------------------------------------------------------------------ (2) 50 digits
P("")
P("=" * 110)
P("(2) 50-digit check at the physical hierarchy (e^-u: Ft(x) = e^-x - 1 + x exactly), seesaw, M_1 = 0.1")
mpm.mp.dps = 50


def Vdiff_mp(eps, M1, Fr, ph, Y):
    tot = {}
    for which in ("D5", "fact"):
        s = mpm.mpf(0)
        for D in blocks(eps, M1, Fr.astype(complex), ph, Y, which):
            Dm = mpm.matrix(D.real.tolist())
            ev = mpm.eigsy(Dm * Dm, eigvals_only=True)
            for x in ev:
                x = x if x > 0 else mpm.mpf(0)
                s += mpm.exp(-x) - 1 + x
        tot[which] = s
    return tot["D5"] - tot["fact"]


Fr = np.diag([0.01, 0.1, 1.0])
for Yl, Y in Y_list[:2]:
    ph = np.eye(2)
    # eps enters K in double precision; at eps = 1e-12 the entries are exact binary numbers times O(1): fine
    D0 = Vdiff_mp(0.0, 0.1, Fr, ph, Y)
    for e in (1e-4, 1e-8, 1e-12):
        De = Vdiff_mp(e, 0.1, Fr, ph, Y)
        P("   %-30s eps = %-6g D0 = %s  delta/D0 = %s  (delta/D0)/eps^2 = %s"
          % (Yl, e, mpm.nstr(D0, 12), mpm.nstr((De - D0) / D0, 6), mpm.nstr((De - D0) / D0 / mpm.mpf(e) ** 2, 6)))
P("")
P("runtime %.1f s" % (time.time() - t0))
open(__file__.replace(".py", "_output.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")

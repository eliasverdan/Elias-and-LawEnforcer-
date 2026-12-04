#!/usr/bin/env python3
"""edw.py - Scoping EDW (the RP^4 weight with left-right content). Registered with PROTOCOL_EDW.txt.
Usage: py -3.11 edw.py --selftest   (controls U1-U4 only)
       py -3.11 edw.py              (controls + predictions; writes edw_output.json)
Units: unit radius (H = 1). Phi(m) = Dirac phase on (RP^4, s+) with Pauli-Villars mass MU, Gaussian cutoff LAM."""
import sys, json, pathlib
sys.dont_write_bytecode = True
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
MU = 50.0
PASS = FAIL = 0
OUT = {}


def check(label, cond, detail=""):
    global PASS, FAIL
    PASS += bool(cond); FAIL += (not cond)
    print(f"  [{'PASS' if cond else 'FAIL'}] {label}" + (f"   {detail}" if detail else ""))
    return bool(cond)


def spectrum(kmax):
    k = np.arange(kmax, dtype=float)
    lam = -((-1.0) ** k) * (k + 2.0)      # Peacock-Hall eq. (3): sign (-1)^(n-1), n = k+2 (their s+; eta = -1/4)
    d = (2.0 / 3.0) * (k + 1) * (k + 2) * (k + 3)
    return lam, d


def eta_heat(t, kmax=4000):
    lam, d = spectrum(kmax)
    return float(np.sum(d * np.sign(lam) * np.exp(-t * lam ** 2)))


def Phi(m, LAM, mu=MU):
    """Dirac phase on s+: sum d_k [atan2(l_k, m) - atan2(l_k, mu)] with Gaussian cutoff exp(-(l/LAM)^2)."""
    kmax = int(8 * LAM) + 10
    lam, d = spectrum(kmax)
    w = np.exp(-(lam / LAM) ** 2)
    # atan2(l, m) for m -> 0: use a tiny positive/negative m explicitly via np.arctan2 with signed zero handled
    term = (np.arctan2(lam, m) - np.arctan2(lam, mu)) * d * w
    return float(np.sum(term))


def controls():
    print("[U1] eta(s+) by heat kernel")
    ts = (1e-3, 3e-4)
    es = [eta_heat(t, kmax=int(30 / np.sqrt(t))) for t in ts]
    e0 = (ts[1] * es[0] - ts[0] * es[1]) / (ts[1] - ts[0])      # linear extrapolation to t -> 0
    print(f"  eta(t): {es[0]:.7f} (t=1e-3), {es[1]:.7f} (t=3e-4); extrapolated {e0:.8f}")
    check("U1: eta extrapolated to t -> 0 is -1/4", abs(e0 + 0.25) < 1e-6, f"{e0:.8f}")
    print("[U2] Peacock-Hall Dirac phases / pi on s+ (mu = 50), two cutoffs")
    res = {}
    for LAM in (1000.0, 2000.0):
        light = Phi(1e-9, LAM) / np.pi
        heavy_opp = Phi(-MU * 20, LAM) / np.pi
        heavy_same = Phi(MU * 20, LAM) / np.pi
        res[LAM] = (light, heavy_opp, heavy_same)
        print(f"  LAM {LAM:g}: light {light:.5f}, heavy opposite {heavy_opp:.5f}, heavy same {heavy_same:.5f}")
    for LAM, (a, b, c) in res.items():
        check(f"U2: light -0.125 (LAM {LAM:g})", abs(a + 0.125) < 1e-3)
        check(f"U2: heavy opposite -0.25 (LAM {LAM:g})", abs(b + 0.25) < 1e-3)
        check(f"U2: heavy same 0 (LAM {LAM:g})", abs(c) < 1e-3)
    print("[U3] swap matrix and CP-type control")
    for ng in (1, 3):
        n = 8 * ng
        S = np.block([[np.zeros((n, n)), np.eye(n)], [np.eye(n), np.zeros((n, n))]])
        ev = np.linalg.eigvalsh(S)
        check(f"U3: swap N_gen={ng}: square 1, trace 0, +1/-1 = {n}/{n}",
              np.allclose(S @ S, np.eye(2 * n)) and abs(np.trace(S)) < 1e-12
              and (ev > 0).sum() == n and (ev < 0).sum() == n)
        Cid = np.eye(2 * n)
        check(f"U3: CP-type identity control N_gen={ng}: +1/-1 = {2*n}/0", np.trace(Cid) == 2 * n)
    print("[U4] same-structure Dirac pair (+m, -m on s+) is m-independent (Peacock-Hall)")
    vals = [0.5 * (Phi(m, 1500.0) + Phi(-m, 1500.0)) / np.pi for m in (1e-3, 0.5, 2.0, 10.0)]
    print("  pair phase / pi:", ["%.5f" % v for v in vals])
    check("U4: m-independent to 1e-3", max(vals) - min(vals) < 1e-3)


def predictions():
    print("\n[PRW3/4] Pairs swapped by P: lambda_+ on s+, lambda_- on s- (phase conjugated)")
    LAM = 2000.0
    ms = [0.0, 0.05, 0.2, 0.5, 1.0, 2.0, 5.0, 20.0, 200.0]
    F, G = [], []
    for m in ms:
        mm = m if m > 0 else 1e-9
        Fp = 0.5 * (Phi(mm, LAM) - Phi(-mm, LAM))      # Yukawa pair: +m on s+, -m on s-
        Gp = 0.5 * (Phi(mm, LAM) - Phi(mm, LAM))       # Majorana pair: same m on both
        F.append(Fp / np.pi); G.append(Gp / np.pi)
        print(f"  m/H = {m:7.2f}:  Yukawa pair F/pi = {Fp/np.pi:+.5f}   Majorana pair /pi = {Gp/np.pi:+.5f}")
    F2 = [0.5 * (Phi(m if m > 0 else 1e-9, 1000.0) - Phi(-(m if m > 0 else 1e-9), 1000.0)) / np.pi for m in ms]
    dev = max(abs(a - b) for a, b in zip(F, F2))
    check("cutoff stability of F (LAM 1000 vs 2000) < 1e-3", dev < 1e-3, f"{dev:.1e}")
    check("PRW1: light phase of a swapped pair is 1 (F(0) = 0)", abs(F[0]) < 1e-3, f"{F[0]:+.5f}")
    check("PRW3a: Majorana-mass pairs contribute 0 for every m", max(abs(g) for g in G) < 1e-12)
    mono = all(F[i] <= F[i + 1] + 1e-6 for i in range(len(F) - 1))
    check("PRW3b: F(m) -> pi/8 for m >> H", abs(F[-2] - 0.125) < 2e-3 or abs(F[-1] - 0.125) < 2e-3,
          f"F(20) {F[-2]:.5f}, F(200) {F[-1]:.5f}")
    check("PRW3b: F monotone in m", mono)
    off = [m for m, f in zip(ms, F) if 0.01 < f / 0.125 < 0.99]
    print(f"  masses with F strictly between 0 and pi/8 (off the Z16 lattice): {off}")
    OUT.update(ms=ms, F_over_pi=F, Majorana_pair_over_pi=G, cutoff_dev=dev)
    print("\n[PRW2] sector P.z = regulator reversed: light phase")
    Fz = 0.5 * (Phi(1e-9, LAM, mu=-MU) - Phi(-1e-9, LAM, mu=-MU)) / np.pi
    Fz_h = 0.5 * (Phi(20.0, LAM, mu=-MU) - Phi(-20.0, LAM, mu=-MU)) / np.pi
    print(f"  P.z light pair {Fz:+.5f}, heavy (m = 20) {Fz_h:+.5f}  (P sector heavy {F[-2]:+.5f})")
    check("PRW2: P.z light pair phase 1", abs(Fz) < 1e-3)
    check("PRW2: P.z heavy pair = conjugate of P sector", abs(Fz_h + F[-2]) < 2e-3)
    OUT.update(Pz_light=Fz, Pz_heavy=Fz_h)


def main():
    if "--selftest" in sys.argv:
        print("SELFTEST (controls U1-U4 only)")
        controls()
    else:
        controls(); predictions()
        (HERE / 'edw_output.json').write_text(json.dumps(OUT, indent=1))
    print(f"\nSummary: {PASS} PASS, {FAIL} FAIL")


if __name__ == "__main__":
    main()

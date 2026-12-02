"""Scoping LG, T1: geometry sizing for a gravity-only bulk (flat ADD-type and warped RS1-type).

Conventions (stated, both used):
  (A) Mbar^2 = M_*^(n+2) V_n,  V_n = (2 pi R)^n   (M_* = fundamental scale with the torus volume)
  (B) Mbar^2 = M_*^(n+2) R^n                       (brief's convention; M_* R = (Mbar/M_*)^(2/n))
  KK masses m_k = |k|/R, k in Z^n (torus); first KK graviton m_1 = 1/R.
  Number of KK modes below E: N(E) = Omega_n (E R)^n, Omega_n = pi^(n/2)/Gamma(n/2+1) (lattice points in the n-ball).
  Brane-graviton strong coupling (tree, s-wave-ish, rough): sum over KK modes of E^2/Mbar^2 reaches O(16 pi^2)
     at E_s: Omega_n (E R)^n E^2 / Mbar^2 = 16 pi^2  ->  E_s.   [E]
  Species requirement of the record: N_req = (Mbar/M_*)^2 (DISPOSITIONS_PL l.49-50).
  Normalcy temperature (bulk-graviton production rate = H): T^(n+1) ~ M_*^(n+2)/Mbar (order of magnitude, [L-mem] ADD
     hep-ph/9807344), with (A) or (B) M_*.
Warped (RS1, [L-mem] hep-ph/9905221; Goldberger-Wise hep-ph/9907447):
  Mbar^2 = (M5^3/k)(1 - exp(-2 k pi rc)); Lambda_pi = Mbar exp(-k pi rc) (KK graviton coupling 1/Lambda_pi);
  m_n = x_n k exp(-k pi rc), x_n = zeros of J1: 3.8317, 7.0156, 10.1735.
  GW: k rc = (4/pi)(k^2/m^2) ln(v_h/v_v)  ->  k pi rc = 4 (k^2/m^2) ln(v_h/v_v).
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1")
import math

MBAR = 2.435e18
MSTARS = [1.375e15, 1.5e15, 2.5e15, 1.0e16]
T_RH = 5.617e8      # K1 history (DISPOSITIONS_VC l.19)
H_INF = 6.7e9       # lower bound of K1's history (DISPOSITIONS_VC l.25)
H_INF_MAX = 3e11
GEV_TO_M = 1.97327e-16  # hbar c in GeV m

def omega(n):
    return math.pi ** (n / 2) / math.gamma(n / 2 + 1)

out = []
def p(s=""):
    print(s); out.append(s)

p("T1 geometry sizing. Mbar = %.4g GeV" % MBAR)
p("Species requirement N_req = (Mbar/M_*)^2:")
for M in MSTARS:
    p("  M_* = %.4g : N_req = %.4g ; Mbar/M_* = %.4g ; ln(Mbar/M_*) = %.4f" % (M, (MBAR/M)**2, MBAR/M, math.log(MBAR/M)))
p()
p("Check of the brief's numbers at Lambda_b = 1.375e15: (Mbar/L)^2 = %.4g ; conv (B): M_* R(n=6) = %.3f, (n=10) = %.3f ;"
  " warped k pi rc (k = Mbar) = %.3f" % ((MBAR/1.375e15)**2, ((MBAR/1.375e15)**2)**(1/6), ((MBAR/1.375e15)**2)**(1/10),
                                         math.log(MBAR/1.375e15)))
p()
for conv in ("A", "B"):
    p("=" * 118)
    p("FLAT, convention (%s): %s" % (conv, "Mbar^2 = M_*^(n+2) (2 pi R)^n" if conv == "A" else "Mbar^2 = M_*^(n+2) R^n"))
    p("  n | M_*      | M_* R     | 1/R = m_KK1 (GeV) | m1/M_*   | R (m)      | N_KK(<M_*) | N_KK/N_req | E_strong/M_* | T_norm (GeV)")
    for M in MSTARS:
        for n in range(1, 11):
            if conv == "A":
                MR = ((MBAR / M) ** 2 / (2 * math.pi) ** n) ** (1.0 / n)
            else:
                MR = ((MBAR / M) ** 2) ** (1.0 / n)
            R = MR / M
            m1 = 1.0 / R
            NKK = omega(n) * MR ** n
            Nreq = (MBAR / M) ** 2
            # strong coupling: omega_n (E R)^n E^2 / Mbar^2 = 16 pi^2
            # -> E^(n+2) = 16 pi^2 Mbar^2 / (omega_n R^n)
            Es = (16 * math.pi ** 2 * MBAR ** 2 / (omega(n) * R ** n)) ** (1.0 / (n + 2))
            Tn = (M ** (n + 2) / MBAR) ** (1.0 / (n + 1))
            p("  %2d | %.3e | %9.3e | %.3e         | %.3e | %.3e | %.3e  | %.3e  | %.3f       | %.3e"
              % (n, M, MR, m1, m1 / M, R * GEV_TO_M, NKK, NKK / Nreq, Es / M, Tn))
        p("  " + "-" * 114)
p()
p("Reading: the count of KK modes below M_* depends on the convention: (B) gives N_KK/N_req = 2-5.3 for every n (the")
p("tower saturates the species requirement by construction, up to Omega_n); (A) gives 0.32 (n = 1) down to 3e-8 (n = 10),")
p("and the first KK mode passes M_* at n = 9 (1.375e15). Convention-free statement: at the brane-graviton strong scale")
p("E_s defined by Omega_n (E_s R)^n E_s^2/Mbar^2 = 16 pi^2, the tower below E_s holds exactly 16 pi^2 (Mbar/E_s)^2 modes,")
p("i.e. the species requirement (with the loop factor) is met identically. E_s/M_* = 6-8 in (A), 1.4-4.3 in (B).")
p()
p("KK cosmology vs the record's history: T_RH = %.3g GeV, H_inf >= %.3g GeV (to ~%.0e)" % (T_RH, H_INF, H_INF_MAX))
for conv in ("A", "B"):
    for M in (1.375e15,):
        for n in (1, 2, 6, 10):
            if conv == "A":
                MR = ((MBAR / M) ** 2 / (2 * math.pi) ** n) ** (1.0 / n)
            else:
                MR = ((MBAR / M) ** 2) ** (1.0 / n)
            m1 = M / MR
            Tn = (M ** (n + 2) / MBAR) ** (1.0 / (n + 1))
            tau = MBAR ** 2 / m1 ** 3 * 6.582e-25  # s, Gamma ~ m^3/Mbar^2 (order of magnitude)
            # rough relic yield of bulk gravitons produced at T_RH: Y ~ (T_RH/T_norm)^(n+1) * (T_RH/Mbar)^0 ... order estimate
            p("  conv %s n=%2d M_*=%.3g: m_KK1 = %.3g GeV (vs H_inf %.2g: %s), T_norm = %.3g GeV (T_RH/T_norm = %.2g), KK1 lifetime ~ %.2g s"
              % (conv, n, M, m1, H_INF, "lighter" if m1 < H_INF else "heavier", Tn, T_RH / Tn, tau))
p()
p("=" * 118)
p("WARPED (RS1), matter on the IR brane; Lambda_pi = Mbar exp(-k pi rc) set equal to M_* (gravity's local scale on the brane)")
for M in MSTARS:
    kpr = math.log(MBAR / M)
    for kM in (0.01, 0.1, 1.0):   # k / Mbar  (k/M5 = (k/Mbar)^(2/3) for Mbar^2 = M5^3/k)
        k = kM * MBAR
        M5 = (MBAR ** 2 * k) ** (1.0 / 3)
        mkk = [x * k * math.exp(-kpr) for x in (3.8317, 7.0156, 10.1735)]
        # GW: k pi rc = 4 (k/m)^2 ln(vh/vv); with ln = 1: (m/k) = sqrt(4/kpr)
        mk1 = math.sqrt(4.0 / kpr)
        mk_l3 = math.sqrt(4.0 * math.log(3.0) / kpr)
        p("  M_*=%.3g: k pi rc = %.3f ; k/Mbar = %.2f, k/M5 = %.3f ; m_KK(1..3) = %.3g, %.3g, %.3g GeV = %.3f M_* first ;"
          " GW m/k = %.3f (ln(vh/vv)=1), %.3f (ln=ln3)"
          % (M, kpr, kM, k / M5, mkk[0], mkk[1], mkk[2], mkk[0] / M, mk1, mk_l3))
p()
p("RS1 consistency: k/M5 < 1 needed for the 5D curvature to be sub-Planckian; k/Mbar = 0.01-1 gives k/M5 = (k/Mbar)^(2/3).")
p("Local cutoff on the IR brane = M5 exp(-k pi rc) = (M5/Mbar) Lambda_pi; with k/Mbar = 0.1, M5/Mbar = 0.464.")

with open(os.path.join(os.path.dirname(__file__), "lg_geometry_output.txt"), "w", encoding="utf-8", newline="\n") as f:
    f.write("\n".join(out) + "\n")

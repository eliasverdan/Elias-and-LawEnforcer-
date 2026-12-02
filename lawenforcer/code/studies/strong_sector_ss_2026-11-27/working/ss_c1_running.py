"""C1 - hypercolour SO(N_hc) with 16 Weyl fermions in the vector (x the PS 16): running, phase, anomalies.
Conventions: T(vec) = 1 for SO(N) in the formulas (C_A = N-2, C_F = (N-1)/2); alpha quoted also in the
SO(N) c SU(N) normalisation (T(vec)=1/2), alpha_emb = 2 alpha_T1 ... careful: g^2 T is invariant, so
alpha(T=1/2) = 2 alpha(T=1).  Beta: d alpha/d ln mu = -(b0/2pi) alpha^2 - (b1/8pi^2) alpha^3 (Dirac counting n_D = n_W/2).
"""
import numpy as np

MPL = 2.435e18
LB = 1.375e15
NF = 16  # Weyl vectors
L = np.log(MPL / LB)
print(f"ln(Mbar_Pl/Lambda_b) = {L:.4f}  ({MPL/LB:.1f})")

def coeffs(N, nW=NF):
    CA, CF, T = N - 2.0, (N - 1) / 2.0, 1.0
    nD = nW / 2.0
    b0 = 11.0 / 3 * CA - 4.0 / 3 * T * nD
    b1 = 34.0 / 3 * CA**2 - (20.0 / 3 * CA + 4 * CF) * T * nD
    return b0, b1, CA, CF

def run_up(alpha_low, mu_low, mu_high, b0, b1, n=4000):
    """integrate 2-loop from mu_low to mu_high in ln mu."""
    t = np.linspace(0, np.log(mu_high / mu_low), n)
    a = alpha_low
    dt = t[1] - t[0]
    f = lambda a: -(b0 / (2 * np.pi)) * a**2 - (b1 / (8 * np.pi**2)) * a**3
    for _ in range(n - 1):
        k1 = f(a); k2 = f(a + dt / 2 * k1); k3 = f(a + dt / 2 * k2); k4 = f(a + dt * k3)
        a = a + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return a

print("\n(a1) SO(N_hc), 16 Weyl vectors. alpha in T(vec)=1 normalisation; alpha_emb = 2*alpha (SO(N) in SU(N)).")
print(" N  b0     b1      alpha_*BZ  a*C_F  phase(ladder a*C_F>pi/3)  Z3:4N%3  1/a_T1(MPl)1L  1/a_emb(MPl)1L"
      "  1/a_T1(MPl)2L[a C_F=pi/3 at Lb]  1/a_T1(MPl)2L[a=1 at Lb]")
rows = []
for N in range(4, 25):
    b0, b1, CA, CF = coeffs(N)
    if b0 <= 0:
        print(f"{N:2d} not AF (b0 {b0:.2f})"); continue
    ast = -4 * np.pi * b0 / b1 if b1 < 0 else np.inf
    phase = "conformal" if ast * CF < np.pi / 3 else "chiSB"
    inv1 = b0 / (2 * np.pi) * L  # one loop, pole at Lb
    # two loop: start at Lb with alpha_c = pi/(3 C_F) (ladder critical) or alpha=1, run up
    ac = np.pi / (3 * CF)
    if phase == "chiSB":
        a2 = run_up(ac, LB, MPL, b0, b1); a3 = run_up(1.0, LB, MPL, b0, b1)
        s2, s3 = f"{1/a2:8.2f}", f"{1/a3:8.2f}"
    else:
        s2 = s3 = "   (no scale: IR fixed point below critical)"
    print(f"{N:2d} {b0:6.2f} {b1:8.2f} {ast:9.3f} {ast*CF:6.2f}  {phase:9s}               {4*N%3}     {inv1:8.2f}     {inv1/2:8.2f}      {s2}   {s3}")
    rows.append((N, b0, b1, ast, phase, inv1))

# sensitivity
print("\nSensitivity: d ln Lambda_hc / d(1/alpha_T1(MPl)) = 2 pi / b0 (one loop):")
for N in (6, 9, 12, 15, 18, 21):
    b0 = coeffs(N)[0]
    print(f"  N={N:2d}: {2*np.pi/b0:.3f} e-fold per unit of 1/alpha; 10% change of alpha at MPl moves Lambda by "
          f"{0.1*(b0/(2*np.pi)*L)*2*np.pi/b0:.2f} e-fold")

# PS couplings above Lambda_hc with the hyperquarks replacing the scalars
print("\nPS couplings at Mbar_Pl (one loop), start 1/alpha = 37.5 at Lambda_hc = Lambda_b; above Lambda_hc:"
      " gauge + 3 families + N_hc 16s (scalars are composites, absent above).")
print(" screening sign: d(1/alpha)/dln mu = -b/(2pi); b4 = -44/3 + 4 + 4N/3, bL = -22/3 + 4 + 4N/3")
for N in (4, 5, 6, 9, 12, 15, 18, 21, 24):
    b4 = -44 / 3 + 4 + 4 * N / 3; bL = -22 / 3 + 4 + 4 * N / 3
    i4 = 37.5 - b4 / (2 * np.pi) * L; iL = 37.5 - bL / (2 * np.pi) * L
    b0 = coeffs(N)[0]
    ihc = b0 / (2 * np.pi) * L
    print(f"  N={N:2d}: b4 {b4:6.2f} bL {bL:6.2f} -> 1/a4(MPl) {i4:6.2f}, 1/aL(MPl) {iL:6.2f};"
          f"  hypercolour 1/a_emb(MPl) for Lambda_hc=Lb: {ihc/2:6.2f} (T1: {ihc:6.2f})")
# for comparison: record's content (scalars elementary up to MPl), TD note: 26.9 and 36.3
print("  record (elementary scalars to MPl): 1/aL ~ 26.9, 1/a4 ~ 36.3 [R: TD s.1]")

# equality alpha_hc(MPl) = alpha_L(MPl) or alpha_4(MPl): solve for Lambda_hc at each N (one loop, emb normalisation)
print("\nIf alpha_hc(MPl) [T(vec)=1, = standard SU(2), SU(4), SO(10) normalisation] := alpha_L(MPl) or alpha_4(MPl):"
      " implied Lambda_hc (one loop)")
for N in range(5, 25):
    b0 = coeffs(N)[0]
    b4 = -44 / 3 + 4 + 4 * N / 3; bL = -22 / 3 + 4 + 4 * N / 3
    out = []
    for name, b in (("L", bL), ("4", b4)):
        # 1/a_PS(MPl) = 37.5 - b/2pi * ln(MPl/Lhc) (approx: PS 1/alpha at Lhc ~ 37.5 for Lhc near Lb)
        # 1/a_hc(MPl) = b0/2pi ln(MPl/Lhc).  equal: ln = 37.5 / ((b0 + b)/2pi)
        x = 37.5 * 2 * np.pi / (b0 + b)
        out.append(f"{name}: Lambda_hc {MPL/np.exp(x):.2e} (ln {x:.2f})")
    print(f"  N={N:2d}: " + " ; ".join(out))

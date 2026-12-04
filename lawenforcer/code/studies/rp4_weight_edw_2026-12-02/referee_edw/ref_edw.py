#!/usr/bin/env python3
"""ref_edw.py - independent referee checks for Scoping EDW. numpy only. py -3.11 ref_edw.py
Own spectrum taken from Peacock-Hall eq. (3): s+ eigenvalue sign (-1)^(n-1), n = k+2, mult (2/3)(n^3-n).
Different regulator from edw.py (exponential/Abel cutoff exp(-|l|/L) instead of Gaussian) and an
independent closed form for the cross-structure pair phase F(m)."""
import numpy as np, math
P = F = 0
def chk(lbl, c, d=""):
    global P, F
    P += bool(c); F += (not c)
    print(f"  [{'PASS' if c else 'FAIL'}] {lbl}" + (f"   {d}" if d else ""))

def spec(nmax, sgn=+1):
    n = np.arange(2, nmax + 2, dtype=float)
    return sgn * (-1.0) ** (n - 1) * n, (2.0 / 3.0) * (n ** 3 - n)

# ---------- R1: eta exactly, and the O(t) term of the Gaussian heat kernel ----------
print("[R1] eta(s+) from Dirichlet eta: (2/3)[eta_D(-3) - eta_D(-1)]")
z = {-1: -1/12, -3: 1/120, -5: -1/252}
etaD = lambda s: (1 - 2 ** (1 - s)) * z[s]
eta_exact = (2/3) * (etaD(-3) - etaD(-1))
chk("eta(s+) = -1/4 exactly", abs(eta_exact + 0.25) < 1e-15, f"{eta_exact}")
lin = -(2/3) * (etaD(-5) - etaD(-3))          # coefficient of t in sum d sign e^{-t l^2}
print(f"  Gaussian heat kernel: eta(t) = -1/4 + ({lin:+.4f}) t + O(t^2)")
lam, d = spec(6000)
for t in (1e-3, 3e-4):
    v = np.sum(d * np.sign(lam) * np.exp(-t * lam ** 2))
    chk(f"heat kernel t={t:g} matches -1/4 + lin*t (edw.py U1 numbers)", abs(v - (-0.25 + lin * t)) < 1e-6, f"{v:.7f}")
lam_m, _ = spec(6000, -1)
v = np.sum(d * np.sign(lam_m) * np.exp(-1e-3 * lam_m ** 2))
chk("protocol 0.3/D2 literal sign (-1)^k(k+2) gives eta = +1/4 (s-): the prefix text has the s- sign", abs(v - 0.25025) < 1e-5, f"{v:.6f}")
# exponential (Abel) kernel has no O(t) term -> PH's '-0.2499999 at t=1e-3'
lamE, dE = spec(60000)
v = math.fsum(dE * np.sign(lamE) * np.exp(-1e-3 * np.abs(lamE)))
chk("exp(-t|l|) kernel at t=1e-3 gives -0.2499999-ish (PH's quoted number)", abs(v + 0.25) < 1e-6, f"{v:.8f}")

# ---------- Phase with an exponential (Abel) cutoff, different from edw.py ----------
def Phi(m, mu, L=3000.0, sgn=+1):
    lam, d = spec(int(60 * L), sgn)
    w = np.exp(-np.abs(lam) / L)
    # atan2(l, x) = sign(l) pi/2 - arctan(x/l) for l != 0: the difference without cancellation
    return math.fsum(d * w * (np.arctan(mu / lam) - np.arctan(m / lam)))   # exact summation (fsum)

print("[R2] PH Prop. 4 phases / pi, own regulator (exp cutoff), mu = 50, two cutoffs")
for L in (2000.0, 4000.0):
    a = Phi(1e-12, 50, L) / np.pi; b = Phi(-1e4, 50, L) / np.pi; c = Phi(1e4, 50, L) / np.pi
    print(f"  L={L:g}: light {a:+.6f}  heavy-opp {b:+.6f}  heavy-same {c:+.6f}")
    chk(f"U2 values reproduced (L={L:g})", abs(a + 0.125) < 1e-4 and abs(b + 0.25) < 1e-4 and abs(c) < 1e-4)
a = Phi(1e-12, -50) / np.pi
chk("PH Prop. 4(ii): mu<0 conjugates the light phase (+0.125)", abs(a - 0.125) < 1e-4, f"{a:+.6f}")
s_m = Phi(1e-12, 50, sgn=-1) / np.pi
chk("s- spectrum (negated) conjugates the phase at the same mu", abs(s_m - 0.125) < 1e-4, f"{s_m:+.6f}")

# ---------- R3: F(m) independently ----------
# Closed form (derived by hand, see report): F(m) = (pi/3) int_0^m x(1+x^2)/sinh(pi x) dx
def F_closed(m, N=20001):
    x = np.linspace(1e-12, m, N)
    f = x * (1 + x ** 2) / np.sinh(np.pi * x)
    return (np.pi / 3) * np.trapezoid(f, x)
edw = {0.05: 0.00530, 0.2: 0.02104, 0.5: 0.05036, 1.0: 0.08762, 2.0: 0.11884, 5.0: 0.12499, 20.0: 0.12500}
print("[R3] F(m)/pi: closed form | own direct sum (exp cutoff, mu=+50) | edw.py")
for m, e in edw.items():
    fc = F_closed(m) / np.pi
    fd = 0.5 * (Phi(m, 50) - Phi(-m, 50)) / np.pi
    print(f"  m={m:5.2f}: {fc:.6f} | {fd:.6f} | {e:.5f}")
    chk(f"F({m}) closed form = direct sum = edw.py", abs(fc - fd) < 2e-5 and abs(fc - e) < 1e-5 + 5e-6)
chk("F(inf) = pi/8 exactly: (pi/3)(1/4 + 1/8)", abs((np.pi / 3) * (0.25 + 0.125) - np.pi / 8) < 1e-15)
chk("small m: F ~ m/3 (F(0.01)/pi vs 0.01/(3 pi))", abs(F_closed(0.01) - 0.01 / 3) < 1e-7)

# ---------- R4: regulator dependence of a swapped pair ----------
print("[R4] Swapped pair (lambda_+ on s+, lambda_- on s-) with two P-invariant regulators")
for m in (1e-12, 0.5, 2.0, 30.0):
    maj = 0.5 * (Phi(m, 50) - Phi(-m, 50)) / np.pi          # PV +mu on both (Majorana-type psi.psi + chi.chi)
    dir_ = 0.5 * (Phi(m, 50) - Phi(-m, -50)) / np.pi        # PV +mu, -mu (Dirac-type psi.chi)
    rev = 0.5 * (Phi(m, -50) - Phi(-m, -50)) / np.pi        # regulator reversed on both (NOTE's P.z model)
    flip = 0.5 * (Phi(-m, 50) - Phi(m, 50)) / np.pi         # physical mass reversed (P.z with sign-flipped vev)
    print(f"  m={m:6.2f}: Maj-reg {maj:+.5f}  Dirac-reg {dir_:+.5f}  reg-reversed {rev:+.5f}  mass-reversed {flip:+.5f}")
    chk(f"Dirac-type regulator = Majorana-type - pi/8 per pair (one Z16 unit) at m={m:g}", abs(dir_ - (maj - 0.125)) < 1e-4)
    chk(f"NOTE identity: regulator reversal leaves the pair phase unchanged at m={m:g}", abs(rev - maj) < 1e-4)
print("  => per family (8 pairs) Dirac-type regulator light phase e^{-i pi}: (-1)^N_gen, a K shift of 8 N_gen")

# ---------- R5: residual symmetry and regulator covariance ----------
print("[R5] SU(4) singlets: psi.psi in 4x4 vs psi.chi in 4x4bar (null space of su(4) generators)")
rng = np.random.default_rng(1)
gens = []
for _ in range(15):
    A = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)); A = A - A.conj().T; A -= np.trace(A) / 4 * np.eye(4)
    gens.append(A)
I = np.eye(4)
def ninv(rep2):
    M = np.vstack([rep2(g) for g in gens]); s = np.linalg.svd(M, compute_uv=False)
    return int(np.sum(s < 1e-9))
n44 = ninv(lambda g: np.kron(g, I) + np.kron(I, g))
n4b = ninv(lambda g: np.kron(g, I) + np.kron(I, -g.T))
chk("4 x 4 has no SU(4) singlet (Majorana-type PV psi.psi not covariant under residual SU(4))", n44 == 0, f"{n44}")
chk("4 x 4bar has one singlet (Dirac-type PV psi.chi is covariant)", n4b == 1, f"{n4b}")

# ---------- R6: unfolding: twisted pair on RP^4 = one field on S^4 ----------
print("[R6] Spectrum of the swapped pair = union of s+ and s- spectra = S^4 spectrum (eta = 0)")
lp, d = spec(3000); lm, _ = spec(3000, -1)
e = np.sum(d * np.sign(lp) * np.exp(-1e-3 * lp ** 2)) + np.sum(d * np.sign(lm) * np.exp(-1e-3 * lm ** 2))
chk("eta(pair) = eta(s+) + eta(s-) = 0 at finite t (exactly symmetric)", abs(e) < 1e-9, f"{e:.1e}")
# chiral twist (z-type) in the unfolded picture: a local complex Majorana mass m e^{i th g5} on S^4
# gives det on each +-l block = m^2 + l^2 > 0 (no phase), for any theta
for th in (0.3, 1.2, 2.9):
    l = 3.0; m = 0.7
    D = np.array([[0, 1j * l], [1j * l, 0]]); M = np.diag([m * np.exp(1j * th), m * np.exp(-1j * th)])
    dt = np.linalg.det(D + M)
    chk(f"S^4 chirality block det(D + m e^(i th g5)) real positive, th={th}", abs(dt.imag) < 1e-12 and dt.real > 0, f"{dt:.4f}")

print(f"\nSummary: {P} PASS, {F} FAIL")

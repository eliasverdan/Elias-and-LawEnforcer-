"""Referee check C3 (18 Oct 2026): candidate A5, the one-particle Gibbs state rho1 = exp(-beta D^2)/Tr exp(-beta D^2).

On a product geometry with constant fields rho1 = rho_M (x) rho_F, so purity and entropy of the finite factor
separate exactly. Finite factor at phi = 0: spec D_F^2 = {sigma_k^2 (twice)} + 16 zeros.
Rank one: {M, M, 0 x 30}; spread: {M/8 x 16, 0 x 16} (equal norm sum sigma_k^2 = M).
Which one has the larger purity tr rho^2, and which the larger von Neumann entropy, for every beta M?
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np

PASS = []


def check(name, ok, detail):
    PASS.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")


def stats(mu, beta):
    w = np.exp(-beta * mu)
    p = w / w.sum()
    purity = np.sum(p ** 2)
    S = -np.sum(p * np.log(p))
    return purity, S


r1 = lambda M: np.array([M, M] + [0.0] * 30)
sp = lambda M: np.array([M / 8] * 16 + [0.0] * 16)
# Run 1 expected one ordering for every beta M and FAILED: the ordering flips with beta M (log kept as
# c3_gibbs_purity_run1_output_expectation_wrong.txt). Run 2 tests the two regimes and the high-T expansion.
hiT_ok, loT_ok = True, True
for bM in (0.01, 0.1, 0.5, 1, 2, 5, 10, 30, 100):
    P1, S1 = stats(r1(1.0), bM)
    P2, S2 = stats(sp(1.0), bM)
    if bM <= 2:
        hiT_ok &= (P1 > P2) and (S2 > S1)
    if bM >= 10:
        loT_ok &= (P2 > P1) and (S1 > S2)
    print(f"  beta M = {bM:6}: purity rank one {P1:.6f}, spread {P2:.6f};  entropy rank one {S1:.6f}, spread {S2:.6f}")
check("beta M <= 2: rank one has the larger purity and the smaller entropy", hiT_ok, "")
check("beta M >= 10: the spread has the larger purity, rank one the larger entropy", loT_ok, "")


def var(mu):
    n = len(mu)
    return np.sum(mu ** 2) / n - (np.sum(mu) / n) ** 2


errs = []
for mu in (r1(1.0), sp(1.0)):
    b = 0.01
    P, _ = stats(mu, b)
    pred = 1 / 32 + b ** 2 * var(mu) / 32
    errs.append(abs(P - pred) / (b ** 2 * var(mu) / 32))
check("high-T expansion purity = 1/32 + beta^2 Var(spec D_F^2)/32 (beta M = 0.01)", max(errs) < 0.05,
      f"relative error of the beta^2 term {max(errs):.3e}")
print()
print(f"{sum(PASS)}/{len(PASS)} checks passed")

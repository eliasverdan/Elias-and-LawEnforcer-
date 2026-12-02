"""Main-session checks of scoping TB (11 Nov 2026). Own toy model; no code of the scoping imported.

1. The alpha_2-type identity in the minimal left-right lepton sector, derived by hand and checked numerically.
   Fields: nu_L, nu_R with Dirac matrix M = Y k1 + Yt k2 exp(-i a) (Y, Yt Hermitian by parity; bidoublet vevs
   k1, k2 exp(i a)) and right-handed Majorana matrix F v (F complex symmetric). Majorana mass matrix
   MM = [[0, M], [M^T, F v]]. Hand derivation: the v^2 part of tr[(MM^dag MM)^2] is 4 v^2 Tr(H M^dag M) with
   H = F^dag F, and its part odd in a is  8 v^2 k1 k2 sin(a) Im Tr(H Y Yt).
2. Sizes: the leading log with the scoping's quoted trace, and the bound it quotes.
3. The stored boundary of point A: the PQ-charged entries and their parity images.
Run: python -B check_tb.py   (numpy from the project's _deps)
"""
import json
import math
import pathlib

import numpy as np

rng = np.random.default_rng(20261111)


def herm(n):
    a = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    return (a + a.conj().T) / 2


def csym(n):
    a = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    return (a + a.T) / 2


def v4(Y, Yt, F, k1, k2, a, v):
    M = Y * k1 + Yt * k2 * np.exp(-1j * a)
    n = Y.shape[0]
    MM = np.block([[np.zeros((n, n)), M], [M.T, F * v]])
    X = MM.conj().T @ MM
    return np.trace(X @ X).real


print('1. THE IDENTITY (toy: minimal left-right lepton sector)')
worst = 0.0
for trial in range(20):
    n = 3
    Y, Yt, F = herm(n), herm(n), csym(n)
    k1, k2, a, v = rng.uniform(0.3, 1.5), rng.uniform(0.3, 1.5), rng.uniform(0.2, 1.2), rng.uniform(0.5, 2.0)
    odd = (v4(Y, Yt, F, k1, k2, a, v) - v4(Y, Yt, F, k1, k2, -a, v)) / 2
    odd0 = (v4(Y, Yt, F, k1, k2, a, 0.0) - v4(Y, Yt, F, k1, k2, -a, 0.0)) / 2
    H = F.conj().T @ F
    pred = 8 * v * v * k1 * k2 * math.sin(a) * np.trace(H @ Y @ Yt).imag
    worst = max(worst, abs(odd - odd0 - pred) / max(abs(pred), 1e-30), abs(odd0))
print('  20 random draws, three families: |odd part - 8 v^2 k1 k2 sin(a) Im Tr(H Y Yt)| / |pred| and the v = 0 odd'
      ' part, worst: %.1e' % worst)


def odd_part(Y, Yt, F):
    k1, k2, a, v = 0.9, 0.7, 0.6, 1.3
    return (v4(Y, Yt, F, k1, k2, a, v) - v4(Y, Yt, F, k1, k2, -a, v)) / 2 \
        - (v4(Y, Yt, F, k1, k2, a, 0.0) - v4(Y, Yt, F, k1, k2, -a, 0.0)) / 2


Y, Yt, F = herm(3), herm(3), csym(3)
print('  generic three families: %+.3e' % odd_part(Y, Yt, F))
print('  one family: %+.1e' % odd_part(herm(1), herm(1), csym(1)))
print('  commuting Dirac matrices (Yt a polynomial in Y): %+.1e' % odd_part(Y, 0.3 * Y + 0.2 * Y @ Y, F))
U, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
Fu = U @ U.T
print('  F^dag F = 1 (F = U U^T): %+.1e' % odd_part(Y, Yt, Fu))
print('  real symmetric Y, Yt, F: %+.1e' % odd_part(Y.real, Yt.real, F.real))
print('  two families: %+.3e (non-zero: two suffice in the toy)' % odd_part(herm(2), herm(2), csym(2)))

print('2. SIZES (arithmetic on the scoping\'s quoted numbers)')
L = math.log(1.5e15 / 4.518e13)
print('  ln(Lambda_b/m_R) = %.3f' % L)
tr = 2.09e-6
c12 = 8 * tr * L / (16 * math.pi ** 2)
print('  |c_12(m_R)| = 8 x 2.09e-6 x ln / 16 pi^2 = %.2e (scoping: 3.7e-7)' % c12)
for b in (3e-12, 8e-12):
    print('  with the bound |c_12| < %.0e for 1e-10: theta-bar = %.1e' % (b, c12 / b * 1e-10))
print('  my own rough size of the dominant term: y_t |H_23| |S_32| = 0.46 x 2.1e-3 x 2.0e-3 = %.1e'
      % (0.46 * 2.1e-3 * 2.0e-3))
print('  Kuchimanchi-type bound on the trace, 3e-11, against 2e-6: factor %.0e' % (2.09e-6 / 3e-11))

print('3. THE STORED BOUNDARY OF POINT A')
A = pathlib.Path(__file__).resolve().parents[3] / 'gl_mechanisms_2026-11-06' / 'glhe' / 'out' / 'A.json'
d = json.loads(A.read_text(encoding='utf-8'))
keys = [k for k in d if 'b' in k.lower()][:40]
print('  keys with b:', keys)
for k in ('b_nonzero', 'b', 'b0', 'c0'):
    if k in d:
        val = d[k]
        if isinstance(val, dict):
            print('  %s: %s' % (k, val))
        elif isinstance(val, list):
            arr = np.array(val, dtype=float)
            nz = [(i, float(x)) for i, x in enumerate(arr) if abs(x) > 0]
            print('  %s: length %d, non-zero entries %d; entries 84, 85, 86, 93: %s ; entries 125, 127, 128, 136: %s'
                  % (k, len(arr), len(nz), [arr[i] for i in (84, 85, 86, 93)] if len(arr) > 136 else 'n/a',
                     [arr[i] for i in (125, 127, 128, 136)] if len(arr) > 136 else 'n/a'))

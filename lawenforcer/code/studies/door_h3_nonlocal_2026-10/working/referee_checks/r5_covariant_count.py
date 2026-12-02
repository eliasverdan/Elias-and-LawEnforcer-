"""Referee check R5: number of Lorentz-covariant polynomial maps (h, k^d) -> Lambda^2, d = 0..8, by a method
independent of the NOTE's L3a (no SVD of the Lie-algebra action): Weyl character integration for the compact real form
SO(4) of SO(4,C) = so(1,3)_C. The real dimension of real so(1,3)-invariants in a real representation W equals the
complex dimension of so(4,C)-invariants in W (x) C, which equals the number of SO(4)-invariants (unitary trick; SO(4)
is connected, so parity-odd invariants built with eps are included, as for SO+(1,3)).

count(d) = (1/4) (2 pi)^-2 int chi_{Sym2}(t) chi_{Sym^d}(t) chi_{Lambda2}(t) |2 sin((t1+t2)/2)|^2 |2 sin((t1-t2)/2)|^2
on the maximal torus; the integrand is a trigonometric polynomial, so a uniform grid with N > its degree is exact.

Expected (representation theory: Sym^d = sum_i u^i H_{d-2i}, and only the harmonic H_2 maps Sym2 into Lambda^2):
0, 0, 2, 0, 2, 0, 2, 0, 2, i.e. the covariant polynomial maps are exactly u^i (a P + b Q). Control: one-form maps
(h, k^d) -> V give 0, 2, 0, 3 for d = 0..3 (LN check K5a).
Run: python r5_covariant_count.py > r5_covariant_count_output.txt
"""
import numpy as np

RES = []


def rep(name, ok, detail=''):
    RES.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  | {detail}" if detail else ''), flush=True)


N = 128
th = 2 * np.pi * np.arange(N) / N
T1, T2 = np.meshgrid(th, th, indexing='ij')
x = [np.exp(1j * T1), np.exp(-1j * T1), np.exp(1j * T2), np.exp(-1j * T2)]
DMAX = 10
pw = [None] + [sum(xi ** r for xi in x) for r in range(1, DMAX + 3)]
h = [np.ones_like(T1, dtype=complex)]
for d in range(1, DMAX + 3):
    h.append(sum(pw[i] * h[d - i] for i in range(1, d + 1)) / d)
e2 = (pw[1] ** 2 - pw[2]) / 2
chiV = pw[1]
weight = (np.abs(2 * np.sin((T1 + T2) / 2)) ** 2) * (np.abs(2 * np.sin((T1 - T2) / 2)) ** 2) / 4


def integ(f):
    val = np.mean(f * weight)
    return val.real, abs(val.imag)


# sanity: trivial rep 1, V (x) V has 1 invariant (eta), Lambda^2 has 0, Lambda^4 = e4 = 1 has 1
s_triv = integ(np.ones_like(T1))[0]
s_VV = integ(chiV * chiV)[0]
s_L2 = integ(e2)[0]
rep('R5-sanity Weyl integration: trivial 1, V(x)V 1, Lambda^2 0', np.allclose([s_triv, s_VV, s_L2], [1, 1, 0]),
    f'{s_triv:.6f}, {s_VV:.6f}, {s_L2:.6f}')
one_forms = [integ(h[2] * h[d] * chiV)[0] for d in range(4)]
rep('R5-control one-form maps (h, k^d) -> V: 0, 2, 0, 3 for d = 0..3 (agrees with LN K5a)',
    np.allclose(one_forms, [0, 2, 0, 3]), str([round(v, 6) for v in one_forms]))
two_forms = [integ(h[2] * h[d] * e2)[0] for d in range(DMAX - 1)]
expected = [0 if (d % 2 or d == 0) else 2 for d in range(DMAX - 1)]
rep('R5 two-form maps (h, k^d) -> Lambda^2: 0, 0, 2, 0, 2, 0, 2, 0, 2 for d = 0..8, so every covariant polynomial '
    'map is u^i (a P + b Q) (this extends L3a beyond d = 3 and closes the k = 0 zero-mode question with R-Z)',
    np.allclose(two_forms, expected), str([round(v, 6) for v in two_forms]))

print()
print(f'{sum(RES)}/{len(RES)} checks passed')

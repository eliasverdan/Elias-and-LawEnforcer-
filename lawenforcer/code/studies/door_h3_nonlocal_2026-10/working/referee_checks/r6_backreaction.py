"""Referee check R6: the back-reaction behind the NOTE's C3 remark ("the charge current projected on X also enters
Einstein's equations through dA/dg, but at gravitational strength").

Coupling S_int = int j^a (E * V(h))_a, with V the de Donder vector. In Fourier space (factors of i dropped):
  (a) the source it adds to the linearised Einstein equation is S^{ab} = k^(a w^b) - (1/2) eta^{ab} (k.w), with
      w ~ E^ j supported on k^2 = 0 (E^ ~ sgn(k0) delta(k^2)); it is conserved there: k_a S^{ab} = (1/2) k^2 w^b = 0;
  (b) on the cone, G_lin(k)[h] = kappa S has a finite solution, and every solution has v(h) = kappa w (no resonance in h);
  (c) hence the light-cone field of the back-reacted metric is E^ v ~ sgn(k0) delta(k^2) * kappa sgn(k0) delta(k^2) j,
      i.e. it contains delta(k^2)^2: ill-defined. (c) is a statement about supports; (a)-(b) are checked here.
Dropping the factors of i is not homogeneous here (G has two derivatives, S one), so v = kappa w holds up to a phase;
the structural conclusion (v proportional to w on the cone, finite) does not depend on it.
Run: python r6_backreaction.py > r6_backreaction_output.txt
"""
import sympy as sp

ETA = sp.diag(-1, 1, 1, 1)
RES = []


def rep(name, ok, detail=''):
    RES.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  | {detail}" if detail else ''), flush=True)


def dot(a, b):
    return (a.T * ETA * b)[0, 0]


p, q, w_ = sp.symbols('p q w', positive=True)
k = w_ * sp.Matrix([-(1 + p ** 2 + q ** 2), 2 * p, 2 * q, 1 - p ** 2 - q ** 2])      # lower, null
assert sp.simplify(dot(k, k)) == 0
hs = sp.symbols('h0:10')
H = sp.zeros(4, 4)
n = 0
for a in range(4):
    for b in range(a, 4):
        H[a, b] = H[b, a] = hs[n]
        n += 1
W = sp.Matrix(sp.symbols('W0:4'))      # lower-index w_a
kappa = sp.Symbol('kappa')
trH = (ETA * H).trace()
v = H * ETA * k - k * trH / 2
# (a) source from varying int w^a v_a (lower-index form): dS/dh_ab = k_(a w_b) - (1/2) eta_ab (k.w)
S = (k * W.T + W * k.T) / 2 - ETA * dot(k, W) / 2
pairing = (W.T * ETA * v)[0, 0]
IDX = {}
n = 0
for a in range(4):
    for b in range(a, 4):
        IDX[(a, b)] = IDX[(b, a)] = n
        n += 1
grad = sp.Matrix(4, 4, lambda a, b: sp.diff(pairing, hs[IDX[(a, b)]]) * (sp.Rational(1, 2) if a != b else 1))
# grad is with lower h_ab; raise both indices of S for comparison: S^{ab} = eta S_ab eta
okS = (grad - ETA * S * ETA).applyfunc(sp.simplify) == sp.zeros(4, 4)
cons = (ETA * S * ETA * k).applyfunc(sp.simplify)          # k_a S^{ab} on the cone
rep('R6a the coupling int w.V(h) sources Einstein with S = k(.)w/2 - eta (k.w)/2, conserved on the cone',
    okS and cons == sp.zeros(4, 1))
# (b) linearised Einstein tensor at null k: G = (k v + v k)/2 - eta (k.v)/2 (Ricci = (kv+vk)/2, R = k.v)
Ric = (k * v.T + v * k.T) / 2
Rsc = (ETA * Ric).trace()
Gt = Ric - ETA * Rsc / 2
eqs = list((Gt - kappa * S).applyfunc(sp.expand))
sol = sp.solve(eqs, hs, dict=True)
okb = len(sol) > 0 and all((v.subs(s) - kappa * W).applyfunc(sp.simplify) == sp.zeros(4, 1) for s in sol)
rep('R6b on the cone G_lin(k)[h] = kappa S is solvable with finite h, and every solution has v(h) = kappa w, so the '
    'back-reacted light-cone field is E^ v = kappa E^ w ~ kappa delta(k^2)^2 j (ill-defined), not a finite '
    '"gravitational-strength" term', okb, f'{len(sol)} solution branch(es)')

print()
print(f'{sum(RES)}/{len(RES)} checks passed')

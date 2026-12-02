"""Referee checks R2/R3: the strict-K2 conditions, the lifts of (-1)^F, and the weight floors, in exact arithmetic.
Independent of g5_scan.py (nothing imported from it). Run: python -B r2_partA.py"""
from fractions import Fraction as Fr
import itertools, math

# ---------------------------------------------------------------- central elements of G_3221 acting on the content
# element (a, b, c, n): (w^a, (-1)^b in SU(2)_L, (-1)^c in SU(2)_R, exp(i pi n (B-L))), phases on a state
# (triality t, 2jL, 2jR, B-L) = exp(2 pi i [a t/3 + b jL + c jR + n (B-L)/2]).
content = {'Q_L': (1, 1, 0, Fr(1, 3), 'F'), 'Q_R': (1, 0, 1, Fr(1, 3), 'F'), 'L_L': (0, 1, 0, Fr(-1), 'F'),
           'L_R': (0, 0, 1, Fr(-1), 'F'), 'Delta_R': (0, 0, 2, Fr(2), 'B'), 'Delta_L': (0, 2, 0, Fr(2), 'B'),
           'Phi': (0, 1, 1, Fr(0), 'B')}
def phase(el, st):      # phase as a fraction mod 1
    a, b, c, n = el
    t, jl2, jr2, bl, _ = st
    return (Fr(a * t, 3) + Fr(b * jl2, 2) + Fr(c * jr2, 2) + Fr(n, 2) * bl) % 1
els = list(itertools.product(range(3), range(2), range(2), range(6)))
kern = [e for e in els if all(phase(e, s) == 0 for s in content.values())]
fer = [e for e in els if all(phase(e, s) == (Fr(1, 2) if s[4] == 'F' else 0) for s in content.values())]
print('R2a. central elements (w^a, (-1)^b, (-1)^c, e^{i pi n (B-L)}), n mod 6, acting on the minimal content')
print('   acting trivially (kernel):', kern, ' order', len(kern))
print('   acting as (-1)^F         :', fer)
print('   q = (0,1,1,3) in kernel:', (0, 1, 1, 3) in kern, '; r = (1,0,0,4) [= e^{-2 pi i (B-L)}] in kernel:',
      (1, 0, 0, 4) in kern, '; c = (0,0,0,3) realises (-1)^F:', (0, 0, 0, 3) in fer)

# ---------------------------------------------------------------- weights of the flows
# U(1): flow implementing exp(i pi n (B-L)) = exp(2 pi i alpha T15), T15 = sqrt(3/8)(B-L): alpha = n/(2 sqrt(3/8)),
# weight alpha^2 kt/4 = n^2 kt/6 (kappa = kt/2). SU(3): J^a weight k3 a(3-a)/6. SU(2): J weight k/4.
def h_flow(el, k3, k, kt):
    a, b, c, n = el
    return Fr(k3 * a * (3 - a), 6) + Fr(k * b, 4) + Fr(k * c, 4) + Fr(n * n, 6) * kt
def cond_K(kt): return (Fr(3, 2) * kt) % 1 == Fr(1, 2)
def cond_Q(kt, k): return (Fr(3, 2) * kt + Fr(k, 2)) % 1 == 0
def cond_R(k3, kt): return (Fr(k3, 3) + Fr(2, 3) * kt) % 1 == 0
print('\nR2b. protocol weights reproduced: h(c) = 3kt/2, h(q) = 3kt/2 + k/2, h(r) = k3/3 + 2kt/3 (r as n = -2 = 4 mod 6)')
ok = all(h_flow((0, 0, 0, 3), 1, 1, kt) == Fr(3, 2) * kt and h_flow((0, 1, 1, 3), 1, k, kt) - Fr(3, 2) * kt == Fr(k, 2)
         and h_flow((1, 0, 0, -2), k3, 1, kt) == Fr(k3, 3) + Fr(2, 3) * kt
         for k3 in range(1, 25) for k in range(2, 25) for kt in [Fr(2 * m + 1, 3) for m in range(42)])
print('   all match:', ok)
# B-L charge carried by the U(1) flow: alpha kappa / sqrt(3/8) = n kt (for exp(i pi n (B-L))): c -> 3kt? check: n = 3
# gives B-L = ... computed: q_T15 = kappa alpha = (kt/2) n/(2 sqrt(3/8)); B-L = q/sqrt(3/8) = n kt /(4 * 3/8) = 2 n kt/3
print('   B-L of the c flow (n=3): 2kt; of the r flow (n=-2): -4kt/3  [B-L = 2 n kt / 3]')

# ---------------------------------------------------------------- consequences of the conditions
kts = [Fr(2 * m + 1, 3) for m in range(42)]
c1 = all((cond_K(kt) and cond_R(k3, kt)) == (cond_K(kt) and kt.denominator == 1 and kt % 2 == 1 and (k3 - kt) % 3 == 0)
         for k3 in range(1, 25) for kt in kts)
c2 = all((cond_K(kt) and cond_Q(kt, k)) == (cond_K(kt) and k % 2 == 1) for k in range(2, 25) for kt in kts)
print('\nR2c. (K)+(R) <=> kt odd integer and k3 = kt mod 3:', c1, ';  (K)+(Q) <=> k odd:', c2)

# ---------------------------------------------------------------- do other lifts of c give other conditions?
# Any element z with z = (-1)^F on the content differs from c by a kernel element. Under the strict reading (q, r
# trivial on every state, their currents of integer weight) the lifts must agree mod 1; under noR/noQR they need not.
def lifts_agree(k3, k, kt):
    hc = h_flow((0, 0, 0, 3), k3, k, kt) % 1
    out = {}
    for e in fer:
        out[e] = h_flow(e, k3, k, kt) % 1
    return hc, out
bad_strict = 0
for k3, k, kt in itertools.product(range(1, 25), range(2, 25), kts):
    if cond_K(kt) and cond_Q(kt, k) and cond_R(k3, kt):
        # representatives: U(1) parameter n is defined mod 6 only on the content; the weight mod 1 of n and n + 6
        # differ by (12 n + 36) kt / 6, an integer when kt is an integer (strict). Check all fer lifts with n in 0..5.
        hc, out = lifts_agree(k3, k, kt)
        if any(v != hc for v in out.values()):
            bad_strict += 1
print('\nR2d. strict sets where some lift of (-1)^F has a different weight mod 1:', bad_strict)
ex = (8, 7, Fr(25, 3))
hc, out = lifts_agree(*ex)
print('   example noR set (8;7,7; kt 25/3): h(J_c) = %s mod 1; other lifts:' % hc,
      {e: str(v) for e, v in out.items()})
# alternative relaxed premises: z = c r (n = 1 with a = 1, i.e. (1,0,0,1)) or z = c q = (-1_L,-1_R) [(0,1,1,0)]
for name, z in (('c r ', (1, 0, 0, 1)), ('c r2', (2, 0, 0, 5)), ('cq = (-1_L,-1_R)', (0, 1, 1, 0))):
    print('   z = %-17s weight = %s' % (name, 'k3 a(3-a)/6 + k(b+c)/4 + n^2 kt/6 with (a,b,c,n) = ' + str(z)))
# window-relevant k = 7, k3 = 8: which kt in 23/3..9 satisfy each alternative premise (+ (Q))?
for name, z in (('c', (0, 0, 0, 3)), ('c r', (1, 0, 0, 1)), ('c r^2', (2, 0, 0, 5)), ('(-1_L,-1_R)', (0, 1, 1, 0))):
    good = [str(kt) for kt in [Fr(n, 3) for n in range(15, 31)] if h_flow(z, 8, 7, kt) % 1 == Fr(1, 2)]
    print('   (8;7,7), z = %-11s : kt in [5, 10] with h(J_z) = 1/2 mod 1: %s' % (name, ', '.join(good)))

# ---------------------------------------------------------------- monodromy consistency of the strict currents
# flowed vacua: J_c (U(1) n=3), J_q (n=3 with SU(2) currents), J_r (SU(3) a=1, n=-2). Their charges, in the
# convention where the monodromy charge of the flow equals the phase of the element it implements:
#   SU(3): J1^a = (k3 L1)^a has Q(lambda) = a t/3 and triality a k3;  SU(2): J has Q(j) = j and 2j = k;
#   U(1): Q_{J_alpha}(V_q) = -alpha q (from h(J) + h(V) - h(JV)), so the flow implementing exp(i pi n (B-L)) carries
#   B-L = -2 n kt / 3 (the protocol's "+2kt" for c is the other orientation; weights are unchanged).
def charges(el, k3, k, kt):
    a, b, c, n = el
    return ((a * k3) % 3, b * k, c * k, -Fr(2 * n, 3) * kt)      # (triality, 2jL, 2jR, B-L)
# cross-check of the convention with the simple-current identity Q_J(J) = 2 h(J) - h(J^2) mod 1
def selfQ(el, k3, k, kt):
    a, b, c, n = el
    J2 = ((2 * a) % 3, 0, 0, 2 * n)
    return (2 * h_flow(el, k3, k, kt) - h_flow(J2, k3, k, kt)) % 1
okc = all(phase(e, charges(e, k3, k, kt) + (None,)) == selfQ(e, k3, k, kt)
          for e in ((0, 0, 0, 3), (1, 0, 0, -2), (1, 0, 0, 1), (2, 0, 0, 5))
          for k3 in range(1, 13) for k in (3, 5) for kt in [Fr(2 * m + 1, 3) for m in range(12)])
print('\n   sign convention check, phase_g(J_g) = 2h(J_g) - h(J_g^2) mod 1 for U(1)/SU(3) flows:', okc)
badm = 0
for k3, k, kt in itertools.product(range(1, 25), range(2, 25), kts):
    if not (cond_K(kt) and cond_Q(kt, k) and cond_R(k3, kt)):
        continue
    for J in ((0, 0, 0, 3), (0, 1, 1, 3), (1, 0, 0, -2)):
        t, jl2, jr2, bl = charges(J, k3, k, kt)
        st = (t, jl2, jr2, bl, None)
        for g in ((0, 1, 1, 3), (1, 0, 0, 4)):               # q and r must be trivial on every class
            if phase(g, st) != 0:
                badm += 1
        if J != (0, 0, 0, 3) and phase((0, 0, 0, 3), st) != 0:   # J_q, J_r are bosons (integer weight, NS)
            badm += 1
print('\nR2e. strict sets with an inconsistent monodromy among J_c, J_q, J_r:', badm)

# ---------------------------------------------------------------- R3: floors, exact
def floors(k3, k, kt):
    hu = lambda bl: Fr(3, 8) * bl * bl / kt
    h2 = lambda j2: Fr(j2 * (j2 + 2), 4 * (k + 2))          # j(j+1)/(k+2) with j = j2/2
    h3 = Fr(4, 3) / (k3 + 3)
    return {'Delta_R': hu(2) + h2(2), 'Delta_L': hu(2) + h2(2), 'Phi': 2 * h2(1),
            'Q_L': h3 + h2(1) + hu(Fr(1, 3)), 'Q_R': h3 + h2(1) + hu(Fr(1, 3)), 'L_L': h2(1) + hu(-1),
            'L_R': h2(1) + hu(-1)}
cnt = {'strict': 0, 'noR': 0, 'noQR': 0}
binding = {}
exact_one = []
fl_float_disagree = 0
for k3, k, kt in itertools.product(range(1, 25), range(2, 25), kts):
    if not cond_K(kt):
        continue
    f = floors(k3, k, kt)
    m = max(f.values())
    # the script's float test
    hf = 3.0 / 8.0 * 4 / float(kt) + 2 / (k + 2)
    if (m > 1) != (max(hf, 0) > 1 and m >= 1 or m > 1):
        pass
    if m == 1:
        exact_one.append((k3, k, kt))
    if m > 1:
        continue
    binding[max(f, key=f.get)] = binding.get(max(f, key=f.get), 0) + 1
    if cond_Q(kt, k) and cond_R(k3, kt):
        cnt['strict'] += 1
    if cond_Q(kt, k):
        cnt['noR'] += 1
    cnt['noQR'] += 1
print('\nR3. exact recount of Part A:', cnt, '(script: 1144, 10344, 21648)')
print('   binding state counts:', binding)
print('   sets with max h exactly 1 (boundary, kept by h <= 1):', len(exact_one), exact_one[:8])
# float version of the boundary sets, as the script computes them
def floors_float(k3, k, kt):
    hu = lambda bl: 3.0 / 8.0 * bl * bl / float(kt)
    h2 = lambda j: j * (j + 1) / (k + 2)
    h3 = (4.0 / 3.0) / (k3 + 3)
    return max(hu(2) + h2(1), 2 * h2(0.5), h3 + h2(0.5) + hu(1 / 3), h2(0.5) + hu(-1))
print('   float max h at those boundary sets:', sorted({repr(floors_float(*s)) for s in exact_one}))
print('   control floors: (3;3,3;3) %s, (5;5,5;5) %s' % (floors(3, 3, Fr(3))['Delta_R'], floors(5, 5, Fr(5))['Delta_R']))
# lower-bound check: unitary affine L0 >= C2/(k+h) for any state in finite rep R; the (10,1,3) control
print('   (10,1,3) at SU(4)_3 x SU(2)_3: %s' % (Fr(9, 2) / 7 + Fr(2, 5)))
# Sugawara central charge, strict sets near the window
for s in ((8, 7, Fr(25, 3)), (10, 9, Fr(7)), (12, 11, Fr(9)), (8, 7, Fr(5))):
    k3, k, kt = s
    print('   Sugawara c at (%d;%d,%d; kt %s) = %.3f' % (k3, k, k, kt, 8 * k3 / (k3 + 3) + 6 * k / (k + 2) + 1))

# binding state by reading
for name, test in (('strict', lambda k3, k, kt: cond_Q(kt, k) and cond_R(k3, kt)), ('noR', lambda k3, k, kt: cond_Q(kt, k)),
                   ('noQR', lambda k3, k, kt: True)):
    bd = {}
    for k3, k, kt in itertools.product(range(1, 25), range(2, 25), kts):
        if not cond_K(kt) or not test(k3, k, kt):
            continue
        f = floors(k3, k, kt)
        if max(f.values()) > 1:
            continue
        key = max(f, key=f.get)
        bd[key] = bd.get(key, 0) + 1
    print('   binding state, reading %-6s: %s' % (name, bd))

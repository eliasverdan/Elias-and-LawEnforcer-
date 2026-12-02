"""r2a_controls.py - controls for cb_lib.py (Scoping CB, route R2). 20 Nov 2026.

EXPECTED OUTCOME (written before the first run):
 C1 SU(4) dims, indices, anomalies equal the Stage-III table (out_s2a.txt E1): 4: 1/2, 1; 6: 1, 0; 10: 3, 8;
    15: 4, 0; 20=[1,1,0]: 13/2, 7; 20': 8, 0; 20''=[3,0,0]: 21/2, 35; 36=[2,0,1]: 33/2, 21; 64: 32, 0; 50: 35, 0.
    (10,1,3) has T_R = 20. One family 16 has (T4,TL,TR) = (2,2,2), SU(4)^3 = 0.
 C2 16 x 16: Sym^2 = (10,3,1)+(10b,1,3)+(15,2,2)+(6,1,1)+(1,2,2) [dim 136]; Lambda^2 = (10,1,1)+(10b,1,1)+(6,3,1)+
    (6,1,3)+(15,2,2)+(1,2,2) [dim 120] (up to which of 10/10b sits with which chirality). The wanted singlet
    occurs once, in the (10b,1,3) [or (10,1,3) for the conjugate family], and not in Lambda^2.
 C3 QCD control: SU(3), 3 + 3b: channels 3x3b -> 1 (Delta C2 = 8/3), -> 8 (-1/3); 3x3 -> 3b (4/3), -> 6 (-2/3).
    MAC = colour-singlet 3 x 3b.
 C4 SU(5) control: 5b + 10: 10x10 -> 5b (24/5) is the MAC; 10x5b -> 5 (18/5); 5bx5b -> 10b (6/5).
 C5 Group data: C2(adj) = n for SU(n), n+1 for Sp(2n), n-2 for SO(n); T(vector SO(n)) = 1; spinor dims 4, 8, 8, 16, 16
    for SO(5), SO(7), SO(8), SO(9), SO(10) and T = 1/2, 1, 1, 2, 2; FS: SO(5) spinor -1, SO(7), SO(8), SO(9) spinor +1,
    SO(10) spinor 0, Sp fund -1, SU(2) fund -1, SU(4) 6 +1. Anomaly A(10 of SU(5)) = 1, A(S of SU(n)) = n+4,
    A(A of SU(n)) = n-4.
 C6 SM branching: 16 -> Q(3,2,1/6) + L(1,2,-1/2) + (3b,1,-2/3) + (3b,1,1/3) + (1,1,1) + (1,1,0).
All asserted; the script prints PASS lines and stops at the first failure.
"""
from fractions import Fraction as Fr
from cb_lib import *

F = Fr
A3 = PS.f[0]
tab = {(1, 0, 0): (4, F(1, 2), 1), (0, 1, 0): (6, 1, 0), (2, 0, 0): (10, 3, 8), (1, 0, 1): (15, 4, 0),
       (1, 1, 0): (20, F(13, 2), 7), (0, 2, 0): (20, 8, 0), (3, 0, 0): (20, F(21, 2), 35), (2, 0, 1): (36, F(33, 2), 21),
       (1, 1, 1): (64, 32, 0), (0, 3, 0): (50, 35, 0), (0, 1, 1): (20, F(13, 2), -7), (1, 2, 0): (60, F(71, 2), 27),
       (2, 1, 0): (45, 24, 48), (4, 0, 0): (35, 28, 112)}
for l, (d, t, a) in tab.items():
    assert (A3.dim_weyl(l), A3.T(l), A3.anomaly(l)) == (d, t, a), l
print('C1 PASS: 14 SU(4) irreducibles (dim, T, A) equal the Stage-III table')
assert ps_T(ps((2, 0, 0), 1, 3)) == (9, 0, 20)
fam = [ps((1, 0, 0), 2, 1), ps((0, 0, 1), 1, 2)]
assert tuple(sum(ps_T(r)[i] for r in fam) for i in range(3)) == (2, 2, 2) and sum(ps_A(r) for r in fam) == 0
print('C1 PASS: (10,1,3) has T = (9, 0, 20); one family has T = (2,2,2), SU(4)^3 = 0')

# C2: Sym^2 and Lambda^2 of the 16
S1, A1 = PS.symalt(fam[0])
S2, A2 = PS.symalt(fam[1])
X = PS.tensor(fam[0], fam[1])
Sym = PG._sum(PG._sum(S1, S2), X)
Alt = PG._sum(PG._sum(A1, A2), X)
print('   Sym^2 16 =', ' + '.join(ps_name(r) for r in Sym), ' dim', sum(PS.dim(r) * m for r, m in Sym.items()))
print('   Lam^2 16 =', ' + '.join(ps_name(r) for r in Alt), ' dim', sum(PS.dim(r) * m for r, m in Alt.items()))
assert sum(PS.dim(r) * m for r, m in Sym.items()) == 136 and sum(PS.dim(r) * m for r, m in Alt.items()) == 120
assert set(Sym) == {ps((2, 0, 0), 3, 1), ps((0, 0, 2), 1, 3), ps((1, 0, 1), 2, 2), ps((0, 1, 0), 1, 1), ps((0, 0, 0), 2, 2)}
assert set(Alt) == {ps((2, 0, 0), 1, 1), ps((0, 0, 2), 1, 1), ps((0, 1, 0), 3, 1), ps((0, 1, 0), 1, 3),
                    ps((1, 0, 1), 2, 2), ps((0, 0, 0), 2, 2)}
assert [wanted(r) for r in Sym if wanted(r)] == [1] and wanted(ps((0, 0, 2), 1, 3)) == 1
assert not any(wanted(r) for r in Alt)
assert wanted(ps((2, 0, 0), 1, 3)) == 1 and wanted(ps((1, 0, 1), 1, 3)) == 0 and wanted(ps((2, 0, 0), 1, 1)) == 0
print('C2 PASS: Sym^2/Lambda^2 of the 16 as expected; wanted singlet once in Sym^2 (in (10b,1,3)), none in Lambda^2')

# C3 QCD
g = hc_group('SU3')
f, fb = HC['SU3']['reps']['F'], HC['SU3']['reps']['Fb']


def dC(G, r1, r2):
    return {rp: G.C2(r1) + G.C2(r2) - G.C2(rp) for rp in G.tensor(r1, r2)}


d1, d2 = dC(g, f, fb), dC(g, f, f)
print('   QCD 3x3b:', {(G_ := g).dim(k): str(v) for k, v in d1.items()}, ' 3x3:', {g.dim(k): str(v) for k, v in d2.items()})
assert d1[g.trivial()] == F(8, 3) and sorted(d1.values()) == [F(-1, 3), F(8, 3)]
assert sorted(d2.values()) == [F(-2, 3), F(4, 3)]
print('C3 PASS: QCD most attractive channel is the colour singlet 3 x 3b (8/3); 3 x 3 -> 3b is 4/3')

# C4 SU(5)
g = hc_group('SU5')
R = HC['SU5']['reps']
a = dC(g, R['A'], R['A'])
b = dC(g, R['A'], R['Fb'])
c = dC(g, R['Fb'], R['Fb'])
allc = [(v, 'AxA', g.dim(k)) for k, v in a.items()] + [(v, 'AxFb', g.dim(k)) for k, v in b.items()] + \
       [(v, 'FbxFb', g.dim(k)) for k, v in c.items()]
allc.sort(reverse=True)
print('   SU(5) 5b+10 channels:', [(str(v), n, d) for v, n, d in allc])
assert allc[0] == (F(24, 5), 'AxA', 5) and (F(18, 5), 'AxFb', 5) in allc and (F(6, 5), 'FbxFb', 10) in allc
sy, al = g.symalt(R['A'])
assert R['Fb'] in sy and R['Fb'] not in al
print('C4 PASS: SU(5) 5b + 10: MAC is 10 x 10 -> 5b (24/5), in Sym^2 10; then 10 x 5b -> 5 (18/5)')

# C5 group data
for n in range(2, 7):
    G = hc_group('SU%d' % n)
    assert G.C2(HC['SU%d' % n]['reps']['Adj']) == n and G.Tf(HC['SU%d' % n]['reps']['F'])[0] == F(1, 2)
    if n >= 3:
        assert G.anomf(HC['SU%d' % n]['reps']['S'])[0] == n + 4
    if n >= 4:
        assert G.anomf(HC['SU%d' % n]['reps']['A'])[0] == n - 4
for n in (2, 3, 4):
    G = hc_group('Sp%d' % (2 * n))
    R = HC['Sp%d' % (2 * n)]['reps']
    assert G.C2(R['Adj']) == n + 1 and G.Tf(R['F'])[0] == F(1, 2) and G.FS(R['F']) == -1 and G.dim(R['F']) == 2 * n
    assert G.dim(R['A']) == n * (2 * n - 1) - 1 and G.FS(R['A']) == 1
for n in range(5, 11):
    G = hc_group('SO%d' % n)
    R = HC['SO%d' % n]['reps']
    assert G.C2(R['Adj']) == n - 2 and G.Tf(R['V'])[0] == 1 and G.dim(R['V']) == n and G.dim(R['Adj']) == n * (n - 1) // 2
    assert G.dim(R['S2']) == n * (n + 1) // 2 - 1
G = hc_group('SO3')
assert G.dim(HC['SO3']['reps']['V']) == 3 and G.Tf(HC['SO3']['reps']['V'])[0] == 2   # SU(2) normalisation, C2(G) = 2
G = hc_group('SO4')
assert G.dim(HC['SO4']['reps']['V']) == 4 and G.Tf(HC['SO4']['reps']['V']) == [1, 1]
sp = {5: (4, F(1, 2), -1), 7: (8, 1, 1), 8: (8, 1, 1), 9: (16, 2, 1), 10: (16, 2, 0), 6: (4, F(1, 2), 0)}
for n, (d, t, fs) in sp.items():
    G = hc_group('SO%d' % n)
    r = HC['SO%d' % n]['reps']['Sp']
    assert (G.dim(r), G.Tf(r)[0], G.FS(r)) == (d, t, fs), n
assert hc_group('SU2').FS(((1,),)) == -1 and hc_group('SU4').FS(((0, 1, 0),)) == 1
assert hc_group('SU5').anomf(HC['SU5']['reps']['A'])[0] == 1
print('C5 PASS: C2(adj), T(fund/vector), spinor dims/indices/reality, anomalies of S and A as expected')

# C6 SM branching
sm = {}
for r in fam:
    for k, m in ps_to_sm(r).items():
        sm[k] = sm.get(k, 0) + m
exp = {((1, 0), (1,), 1): 1, ((0, 0), (1,), -3): 1, ((0, 1), (0,), -4): 1, ((0, 1), (0,), 2): 1,
       ((0, 0), (0,), 6): 1, ((0, 0), (0,), 0): 1}
assert sm == exp, sm
print('C6 PASS: 16 -> Q + L + u^c + d^c + e^c + nu^c with 6Y = 1, -3, -4, 2, 6, 0')
print('ALL CONTROLS PASS')
